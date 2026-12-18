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
# Loading the Operation Outbreak experimental epidemic of Wenzhou-Kean University
# (20 November - 4 December 2023): phone-to-phone Bluetooth contacts, and the
# infections of a virtual pathogen spread by the app, each logged with its infector.
#
# The data are released under CC BY 4.0 on Zenodo, doi:10.5281/zenodo.10674401.
# They are not part of this repository: run operation-outbreak/fetch-data.sh.
#

using LightGraphs, SparseArrays

@isdefined(ContactStream) || include(joinpath(@__DIR__, "..", "common", "contacts.jl"))

const OO_DATA_DIR = joinpath(@__DIR__, "data")
const OO_HISTORIES_CSV = joinpath(OO_DATA_DIR, "histories.csv")

"""
Infections logged by the app, by vertex of the contact stream.

- `time[v]`: seconds from the start of the stream of v's first infection (-1 if never).
- `bin[v]`: the 5-minute bin of that infection (-1 if never).
- `infector[v]`: the vertex that infected v; 0 for index cases (infected by the game,
  not by a person) and for people never infected.
- `index_case[v]`: whether v was infected by the game.
- `repeated`: number of infection events dropped because the person was already infected.
"""
struct InfectionLog
	time::Vector{Float64}
	bin::Vector{Int}
	infector::Vector{Int32}
	index_case::BitVector
	repeated::Int
end

infected(log::InfectionLog) = findall(>=(0), log.bin)

"""
    load_operation_outbreak(; path=OO_HISTORIES_CSV)

Return `(cs, log, t0)`: the `ContactStream` of app contacts, the `InfectionLog`, and
the Unix time of the start of bin 0.

- The app logs a contact from one phone or from both; a pair counts once per bin.
- People are every user or peer that appears in a contact or an infection, numbered
  by first appearance in time.
- The window runs from the first to the last event of any type, in 5-minute bins
  aligned on Unix time.
"""
function load_operation_outbreak(; path::AbstractString=OO_HISTORIES_CSV)
	isfile(path) || error("$path not found: run operation-outbreak/fetch-data.sh")
	header = split(open(readline, path), ',')
	col(name) = findfirst(==(name), header)
	c_user, c_time, c_type, c_inf, c_peer = col("user_id"), col("time"), col("type"), col("inf"), col("peer_id")
	nothing in (c_user, c_time, c_type, c_inf, c_peer) && error("unexpected header in $path")

	contacts = Tuple{Float64,Int,Int}[]
	infections = Tuple{Float64,Int,String}[]
	tmin, tmax = Inf, -Inf
	for line in Iterators.drop(eachline(path), 1)
		isempty(line) && continue
		f = split(line, ',')
		t = parse(Float64, f[c_time])
		tmin, tmax = min(tmin, t), max(tmax, t)
		if f[c_type] == "contact"
			u, v = parse(Int, f[c_user]), parse(Int, f[c_peer])
			u != v && push!(contacts, (t, u, v))
		elseif f[c_type] == "infection"
			push!(infections, (t, parse(Int, f[c_user]), String(f[c_inf])))
		end
	end
	sort!(contacts, by=first)
	sort!(infections, by=first)

	t0 = floor(tmin / BIN_SECONDS) * BIN_SECONDS
	n_bins = Int((tmax - t0) ÷ BIN_SECONDS) + 1

	# people, numbered by first appearance in time
	events = sort!(vcat([(t, u, v) for (t, u, v) in contacts], [(t, u, -1) for (t, u, _) in infections]), by=first)
	oni = Dict{Int,Int32}()
	raw_ids = Int[]
	number!(x) = haskey(oni, x) || (push!(raw_ids, x); oni[x] = Int32(length(raw_ids)))
	for (_, u, v) in events
		number!(u)
		v >= 0 && number!(v)
	end
	for (_, _, inf) in infections
		m = match(r"^PEER\[(\d+):", inf)
		m === nothing || number!(parse(Int, m.captures[1]))
	end
	n = length(raw_ids)

	# one undirected pair per bin
	seen = Set{Tuple{Int,Int32,Int32}}()
	src = Int32[]; dst = Int32[]
	counts = zeros(Int, n_bins)
	for (t, u, v) in contacts
		b = Int((t - t0) ÷ BIN_SECONDS)
		a, c = minmax(oni[u], oni[v])
		key = (b, a, c)
		key in seen && continue
		push!(seen, key)
		push!(src, c); push!(dst, a)
		counts[b+1] += 1
	end
	cs = ContactStream(raw_ids, src, dst, zeros(Int16, length(src)), vcat(1, 1 .+ cumsum(counts)), n_bins)

	time = fill(-1.0, n); bin = fill(-1, n); infector = zeros(Int32, n); index_case = falses(n)
	repeated = 0
	for (t, u, inf) in infections
		v = oni[u]
		if bin[v] >= 0
			repeated += 1
			continue
		end
		time[v] = t - t0
		bin[v] = Int((t - t0) ÷ BIN_SECONDS)
		m = match(r"^PEER\[(\d+):", inf)
		if m === nothing
			startswith(inf, "CASE0") || error("unknown infection source: $inf")
			index_case[v] = true
		else
			infector[v] = oni[parse(Int, m.captures[1])]
		end
	end
	return cs, InfectionLog(time, bin, infector, index_case, repeated), t0
end
