#
# Persephone: Epidemics Spread in Hierarchical Network Models
# Copyright (C) 2020-2026  Jimmy Dubuisson <jimmy.dubuisson@gmail.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# Loading the Copenhagen Networks Study Bluetooth data.
#
# The data are released under the MIT License; see data/LICENSE.
#

using LightGraphs, SparseArrays

const DATA_DIR = joinpath(@__DIR__, "data")
const RAW_BT_CSV = joinpath(DATA_DIR, "bt_symmetric.csv")
const FILTERED_BT_CSV = joinpath(DATA_DIR, "bt-detected-internal.csv")

# One time bin is one 5-minute Bluetooth scan period.
const BIN_SECONDS = 300

"""
    ContactStream

Internal Bluetooth detections, grouped by 5-minute bin.

- `raw_ids[v]` is the study ID of vertex `v` (vertices are numbered 1..n by first
  appearance in the unfiltered internal detections, which is the numbering of the
  2020 analysis).
- Detections of bin `b` (0-based) are `src[k], dst[k], rssi[k]` for `k in bin_range(cs, b)`.
- `n_bins` is the length of the observation window, including bins without any
  retained detection.
"""
struct ContactStream
	raw_ids::Vector{Int}
	src::Vector{Int32}
	dst::Vector{Int32}
	rssi::Vector{Int16}
	bin_start::Vector{Int}   # length n_bins + 1, offsets into src/dst/rssi
	n_bins::Int
end

n_people(cs::ContactStream) = length(cs.raw_ids)
n_contacts(cs::ContactStream) = length(cs.src)
bin_range(cs::ContactStream, b::Integer) = cs.bin_start[b+1]:(cs.bin_start[b+2]-1)

"""
    load_contacts(; path=RAW_BT_CSV, rssi_min=nothing, cohort=:internal)

Read the Bluetooth detections and return a `ContactStream`.

`path` is either the raw file `bt_symmetric.csv` (timestamp,user_a,user_b,rssi) or
the 2020 export `bt-detected-internal.csv` (s,t,time). The format is detected from
the header. The raw file is preferred: it keeps the signal strength and the empty
scans, so the observation window is known exactly.

- Empty scans (user_b = -1) and scans of devices outside the study (user_b = -2) are
  dropped, as in the 2020 notebook.
- `rssi_min`: keep only detections with RSSI >= rssi_min (dBm). Needs the raw file.
- `cohort`: `:internal` (default) keeps the people with at least one internal detection
  in the unfiltered data (692 people); `:all` adds the participants seen only as
  scanners. The cohort never depends on `rssi_min`, so filtered and unfiltered runs
  share one population and one vertex numbering.
"""
function load_contacts(; path::AbstractString=RAW_BT_CSV, rssi_min::Union{Nothing,Integer}=nothing,
		cohort::Symbol=:internal)
	cohort in (:internal, :all) || error("cohort must be :internal or :all")
	header = open(readline, path)
	raw = occursin("rssi", header)
	if !raw
		occursin("time", header) || error("unrecognised header in $path: $header")
		rssi_min === nothing || error("rssi_min needs the raw file bt_symmetric.csv")
		cohort == :internal || error("cohort=:all needs the raw file bt_symmetric.csv")
	end

	ts = Int[]; as = Int[]; bs = Int[]; rs = Int16[]
	scanners = Set{Int}()
	max_time = 0
	for line in Iterators.drop(eachline(path), 1)
		isempty(line) && continue
		f = split(line, ',')
		if raw
			t, a, b, r = parse(Int, f[1]), parse(Int, f[2]), parse(Int, f[3]), parse(Int16, f[4])
			push!(scanners, a)
		else
			a, b, t = parse(Int, f[1]), parse(Int, f[2]), parse(Int, f[3])
			r = Int16(0)
		end
		max_time = max(max_time, t)
		b < 0 && continue                         # -1 empty scan, -2 external device
		push!(ts, t); push!(as, a); push!(bs, b); push!(rs, r)
	end
	issorted(ts) || error("detections are not sorted by time in $path")

	# Cohort and vertex numbering, from the unfiltered internal detections.
	oni = Dict{Int,Int32}()
	raw_ids = Int[]
	for k in eachindex(as), x in (as[k], bs[k])
		if !haskey(oni, x)
			push!(raw_ids, x)
			oni[x] = Int32(length(raw_ids))
		end
	end
	if cohort == :all
		for x in sort!(collect(setdiff(scanners, keys(oni))))
			push!(raw_ids, x)
			oni[x] = Int32(length(raw_ids))
		end
	end

	keep = rssi_min === nothing ? trues(length(ts)) : rs .>= rssi_min
	ts, as, bs, rs = ts[keep], as[keep], bs[keep], rs[keep]

	# The raw file ends on the last scan of the study, so this is the full window.
	# The 2020 export only has detections; its last bin holds a detection, so the
	# window it gives is the same for the unfiltered data.
	n_bins = max_time ÷ BIN_SECONDS + 1
	bins = ts .÷ BIN_SECONDS
	counts = zeros(Int, n_bins)
	for b in bins
		counts[b+1] += 1
	end
	bin_start = vcat(1, 1 .+ cumsum(counts))

	src = Int32[oni[a] for a in as]
	dst = Int32[oni[b] for b in bs]
	return ContactStream(raw_ids, src, dst, rs, bin_start, n_bins)
end

"""
    static_graph(cs; bins=0:cs.n_bins-1)

Undirected graph of everyone who met at least once during `bins`, with all
`n_people(cs)` vertices.
"""
function static_graph(cs::ContactStream; bins=0:(cs.n_bins-1))
	g = SimpleGraph{UInt32}(n_people(cs))
	for b in bins, k in bin_range(cs, b)
		add_edge!(g, UInt32(cs.src[k]), UInt32(cs.dst[k]))
	end
	return g
end

"""
    contact_matrix(cs; bins=0:cs.n_bins-1)

Symmetric sparse matrix W, with W[u,v] the number of 5-minute bins in `bins` in which
u and v detected each other.
"""
function contact_matrix(cs::ContactStream; bins=0:(cs.n_bins-1))
	I = Int[]; J = Int[]
	for b in bins, k in bin_range(cs, b)
		u, v = cs.src[k], cs.dst[k]
		push!(I, u, v); push!(J, v, u)
	end
	n = n_people(cs)
	return sparse(I, J, ones(Float64, length(I)), n, n)
end
