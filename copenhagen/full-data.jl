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
# Load the whole-period contact graph, print its statistics, save it with Adjacently
# (plain MGS v3 and compressed BG) and check that both files decode to the same graph.
#
# Run from the repository root:
#     julia --project=. copenhagen/full-data.jl [rssi_min]
#

using LightGraphs, Printf, GraphPlot, Compose
using Adjacently.CustomLightGraphs: SimpleDiGraph
using Adjacently.MGS: write_mgs3_graph, load_mgs3_graph, write_bg_mgs3_graph, load_compressed_mgs3_graph

include(joinpath(@__DIR__, "data.jl"))

const OUT_DIR = joinpath(@__DIR__, "out")

"Both arcs of every edge of the undirected graph `g`."
function to_digraph(g::SimpleGraph{UInt32})
	d = SimpleDiGraph{UInt32}(nv(g))
	for e in edges(g)
		add_edge!(d, src(e), dst(e)); add_edge!(d, dst(e), src(e))
	end
	return d
end

same_arcs(a, b) = nv(a) == nv(b) && ne(a) == ne(b) &&
	all(sort(collect(outneighbors(a, v))) == sort(collect(outneighbors(b, v))) for v in vertices(a))

function main(rssi_min)
	mkpath(OUT_DIR)
	cs = load_contacts(rssi_min=rssi_min)
	g = static_graph(cs)
	tag = rssi_min === nothing ? "all" : "rssi$(-rssi_min)"
	deg = degree(g)

	@info "Contact stream" people=n_people(cs) detections=n_contacts(cs) bins=cs.n_bins days=cs.n_bins * BIN_SECONDS / 86400
	@info "Static graph" vertices=nv(g) edges=ne(g) isolated=count(==(0), deg) mean_degree=round(2ne(g) / nv(g), digits=1) max_degree=maximum(deg) components=length(connected_components(g))

	d = to_digraph(g)
	base = joinpath(OUT_DIR, "copenhagen_$tag")
	write_mgs3_graph(d, base)
	write_bg_mgs3_graph(d, base; integer_encoding=:context_range)
	same_arcs(load_mgs3_graph(base * ".mgs"), d) || error("MGS v3 round trip failed")
	same_arcs(load_compressed_mgs3_graph(base * ".mgz"), d) || error("BG round trip failed")
	for ext in (".mgs", ".mgz")
		bytes = filesize(base * ext)
		@printf("%s%s: %d bytes, %.2f bits per arc (round trip OK)\n", base, ext, bytes, 8bytes / ne(d))
	end

	layout = (args...) -> spring_layout(args...; C=40)
	draw(SVG(base * ".svg", 16cm, 16cm), gplot(g, layout=layout))
	println("drawing: ", base, ".svg")
end

main(isempty(ARGS) ? nothing : parse(Int, ARGS[1]))
