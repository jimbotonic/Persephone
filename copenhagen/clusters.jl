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
# Clusters of the contact graph: MCL on the whole-period graph, then MCL and
# hierarchical clustering on the contact counts of the first WINDOW_BINS bins.
#
# Run from the repository root:
#     julia --project=. copenhagen/clusters.jl
#
# Vertex v is study ID cs.raw_ids[v]. The MATLAB tables in clusters/ are indexed by
# study ID, not by vertex number.
#

using LightGraphs, Clustering, SparseArrays
using Adjacently.Graph: get_sparse_adj_matrix

include(joinpath(@__DIR__, "data.jl"))

const WINDOW_BINS = 100   # bins 0..99, i.e. the first 8h20

cs = load_contacts()
g = static_graph(cs)

A = Matrix(get_sparse_adj_matrix(g))
mres = mcl(A)
@info "MCL, whole-period graph" clusters=length(mres.counts) sizes=sort(mres.counts, rev=true)

W = Matrix(contact_matrix(cs; bins=0:(WINDOW_BINS-1)))
active = findall(>(0), vec(sum(W, dims=2)))
Wa = W[active, active]
@info "Window" bins=WINDOW_BINS active_people=length(active) detections=Int(sum(Wa) / 2)

mres2 = mcl(Wa)
@info "MCL, window contact counts" clusters=length(mres2.counts) sizes=sort(mres2.counts, rev=true)

# hclust needs distances: pairs that met in more bins are closer.
D = 1 ./ (1 .+ Wa)
for i in axes(D, 1)
	D[i, i] = 0.0
end
hres = hclust(D; linkage=:average)
for k in (2, 5, 10)
	a = cutree(hres; k=k)
	@info "Average-linkage clusters" k sizes=sort([count(==(c), a) for c in 1:k], rev=true)
end
