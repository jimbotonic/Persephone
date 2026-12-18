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
# Contact streams: time-binned person-to-person detections, shared by the datasets.
#

using LightGraphs, SparseArrays

# One time bin is 5 minutes (one Bluetooth scan period of the Copenhagen study).
const BIN_SECONDS = 300

"""
    ContactStream

Person-to-person detections, grouped by 5-minute bin.

- `raw_ids[v]` is the study ID of vertex `v`.
- Detections of bin `b` (0-based) are `src[k], dst[k], rssi[k]` for `k in bin_range(cs, b)`
  (`rssi` is 0 when the data have no signal strength).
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
