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
# Discrete-time SEIR model on a temporal contact stream.
#

using Random, LightGraphs
using Adjacently.Graph: get_sparse_P_matrix
using Adjacently.PageRank: PR

# susceptible (S), exposed (E), infectious (I), recovered (R)
@enum Status S=1 E=2 I=3 R=4

"""
    SEIRParams(latent_bins, infectious_bins, p)

Time is counted in 5-minute bins.

- A person exposed during bin `b` is latent for the next `latent_bins` bins, infectious
  for the `infectious_bins` bins after that, then recovered: infectious on the bins
  `b+latent_bins+1 : b+latent_bins+infectious_bins`.
- A seed is infectious on bins `0 : infectious_bins-1`.
- In each bin, every detection between an infectious and a susceptible person
  transmits independently with probability `p`. Only people already infectious at
  the start of the bin transmit, so a susceptible person with k such detections in
  a bin is exposed with probability 1-(1-p)^k, whatever the order of the detections.
"""
struct SEIRParams
	latent_bins::Int
	infectious_bins::Int
	p::Float64
	function SEIRParams(latent_bins, infectious_bins, p)
		latent_bins >= 0 || error("latent_bins must be >= 0")
		infectious_bins >= 1 || error("infectious_bins must be >= 1")
		0 <= p <= 1 || error("p must be in [0, 1]")
		new(latent_bins, infectious_bins, p)
	end
end

"""
Result of one run over `n_bins` bins.

- `counts[b+1, :]` is (S, E, I, R) at the end of bin `b`; `counts[1, :]` is the state
  before bin 0. So there are n_bins+1 rows.
- `exposed_at[v]` is the bin in which v was exposed (-1 for seeds and for people never
  infected); `infector[v]` is the person whose detection infected v (0 for seeds,
  introductions and people never infected).
"""
struct SEIRRun
	counts::Matrix{Int}
	exposed_at::Vector{Int}
	infector::Vector{Int32}
	seeds::Vector{Int}
end

"Number of people ever infected, seeds included."
attack_size(r::SEIRRun) = sum(@view r.counts[end, 2:4])

"""
    simulate(cs, prm, seeds; rng, n_bins=cs.n_bins, introductions=[])

Run the SEIR model on the contact stream `cs`, starting with the people `seeds`
infectious at bin 0. Every random draw comes from `rng`.

`introductions` lists `(person, bin)` pairs: each person still susceptible at the end
of that bin is exposed from outside the network in that bin, then follows the same
latent and infectious periods. Use it for index cases that arrive during the study.
"""
function simulate(cs::ContactStream, prm::SEIRParams, seeds::AbstractVector{<:Integer};
		rng::AbstractRNG, n_bins::Int=cs.n_bins,
		introductions::AbstractVector{<:Tuple{Integer,Integer}}=Tuple{Int,Int}[])
	n = n_people(cs)
	n_bins <= cs.n_bins || error("n_bins exceeds the observation window ($(cs.n_bins))")
	allunique(seeds) && all(1 .<= seeds .<= n) || error("invalid seeds")
	all(1 <= v <= n && 0 <= b < n_bins for (v, b) in introductions) || error("invalid introductions")
	arrivals = Dict{Int,Vector{Int}}()
	for (v, b) in introductions
		push!(get!(arrivals, b, Int[]), v)
	end

	status = fill(S, n)
	infectious_from = zeros(Int, n)
	recovered_at = zeros(Int, n)
	exposed_at = fill(-1, n)
	infector = zeros(Int32, n)
	for v in seeds
		status[v] = I
		infectious_from[v] = 0
		recovered_at[v] = prm.infectious_bins
	end

	nE = 0; nI = length(seeds); nR = 0
	counts = zeros(Int, n_bins + 1, 4)
	counts[1, :] .= (n - nI, 0, nI, 0)
	newly = Int32[]

	for b in 0:(n_bins-1)
		# progressions due at the start of bin b
		for v in 1:n
			if status[v] == E && b >= infectious_from[v]
				status[v] = I; nE -= 1; nI += 1
			end
			if status[v] == I && b >= recovered_at[v]
				status[v] = R; nI -= 1; nR += 1
			end
		end

		# transmission: infectious set frozen at the start of the bin
		empty!(newly)
		for k in bin_range(cs, b)
			u, v = cs.src[k], cs.dst[k]
			if status[u] == I && status[v] == S
				x, y = u, v
			elseif status[v] == I && status[u] == S
				x, y = v, u
			else
				continue
			end
			if rand(rng) < prm.p && infector[y] == 0
				infector[y] = x
				push!(newly, y)
			end
		end
		for y in get(arrivals, b, Int[])
			if status[y] == S && !(y in newly)
				push!(newly, y)
			end
		end
		for y in newly
			status[y] = E
			exposed_at[y] = b
			infectious_from[y] = b + prm.latent_bins + 1
			recovered_at[y] = infectious_from[y] + prm.infectious_bins
		end
		nE += length(newly)
		counts[b+2, :] .= (n - nE - nI - nR, nE, nI, nR)
	end
	return SEIRRun(counts, exposed_at, infector, collect(Int, seeds))
end

"""
    simulate_ensemble(cs, prm, n_runs; seed=1, seeds_per_run=1, fixed_seeds=nothing)

`n_runs` independent runs; run `i` uses `Xoshiro(seed + i - 1)`, so any single run
can be replayed. Seeds are drawn uniformly from the cohort, unless `fixed_seeds`
is given (pass `fixed_seeds=Int[]` to start only from `introductions`).
"""
function simulate_ensemble(cs::ContactStream, prm::SEIRParams, n_runs::Int; seed::Int=1,
		seeds_per_run::Int=1, fixed_seeds=nothing, n_bins::Int=cs.n_bins,
		introductions=Tuple{Int,Int}[])
	runs = Vector{SEIRRun}(undef, n_runs)
	for i in 1:n_runs
		rng = Xoshiro(seed + i - 1)
		s = fixed_seeds === nothing ? randperm(rng, n_people(cs))[1:seeds_per_run] : fixed_seeds
		runs[i] = simulate(cs, prm, s; rng=rng, n_bins=n_bins, introductions=introductions)
	end
	return runs
end

"""
    pagerank_scores(g; epsilon=1e-8)

PageRank of the undirected graph `g`, with Adjacently.

Choosing the seed with the highest PageRank of the whole-window graph uses contacts
that happen after the start of the epidemic: it is a retrospective stress test, not
a strategy an observer could follow.
"""
function pagerank_scores(g::AbstractGraph; epsilon::Float64=1e-8)
	any(degree(g) .== 0) && @warn "graph has isolated vertices; PR does not redistribute their mass"
	P = get_sparse_P_matrix(g)            # row-stochastic, the form PR expects
	return PR(P; epsilon=epsilon)
end
