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
# SEIR epidemics on the Copenhagen Bluetooth contacts.
#
# Run from the repository root:
#     julia --project=. copenhagen/time-data.jl [rssi_min]
#
# Two scenarios, each N_RUNS seeded runs over the whole 28-day window:
#   - random: one seed drawn uniformly from the cohort in each run;
#   - pagerank: the person with the highest PageRank of the whole-period graph
#     (as in the 2020 run 3). This uses future contacts; see pagerank_scores.
#

using LightGraphs, Plots, Printf, Statistics

include(joinpath(@__DIR__, "data.jl"))
include(joinpath(@__DIR__, "..", "common", "seir.jl"))

##########
# parameters
##########

# The 2020 values. Incubation 5.1 days and infectious period 3.3 days, in 5-minute bins.
# P_I is a per-detection probability: it is not calibrated to any reproduction number.
const LATENT_BINS = 1469
const INFECTIOUS_BINS = 950
const P_I = 0.4

const N_RUNS = 100
const RNG_SEED = 20200401
const OUT_DIR = joinpath(@__DIR__, "out")

# S, E, I, R
const COLORS = [:blue :orange :red :grey]

##########
# runs
##########

function summarize(name, runs, n)
	sizes = attack_size.(runs)
	q = quantile(sizes, [0.1, 0.5, 0.9])
	@printf("%-9s attack size: median %d (10%%-90%%: %d-%d) of %d; large outbreaks (>10%%): %d/%d\n",
		name, q[2], q[1], q[3], n, count(>(0.1n), sizes), length(runs))
end

function plot_runs(runs, title, path)
	t = (0:size(runs[1].counts, 1)-1) .* BIN_SECONDS ./ 86400
	p = plot(title=title, xlabel="Day", ylabel="# people", legend=:right)
	for (j, lab) in enumerate(["S", "E", "I", "R"])
		m = reduce(hcat, [r.counts[:, j] for r in runs])
		lo = [quantile(row, 0.1) for row in eachrow(m)]
		hi = [quantile(row, 0.9) for row in eachrow(m)]
		md = [median(row) for row in eachrow(m)]
		plot!(p, t, md, ribbon=(md .- lo, hi .- md), fillalpha=0.2, label=lab, color=COLORS[j])
	end
	savefig(p, path)
end

function main(rssi_min)
	mkpath(OUT_DIR)
	cs = load_contacts(rssi_min=rssi_min)
	n = n_people(cs)
	tag = rssi_min === nothing ? "all" : "rssi$(-rssi_min)"
	@info "Loaded" people=n detections=n_contacts(cs) bins=cs.n_bins rssi_min

	prm = SEIRParams(LATENT_BINS, INFECTIOUS_BINS, P_I)

	pr = pagerank_scores(static_graph(load_contacts()))   # unfiltered graph, same cohort
	top = argmax(pr)
	@info "Highest PageRank" vertex=top raw_id=cs.raw_ids[top] score=pr[top]

	random_runs = simulate_ensemble(cs, prm, N_RUNS; seed=RNG_SEED)
	pr_runs = simulate_ensemble(cs, prm, N_RUNS; seed=RNG_SEED, fixed_seeds=[top])
	summarize("random", random_runs, n)
	summarize("pagerank", pr_runs, n)

	plot_runs(random_runs, "SEIR, random seed ($tag)", joinpath(OUT_DIR, "seir_random_$tag.png"))
	plot_runs(pr_runs, "SEIR, highest-PageRank seed ($tag)", joinpath(OUT_DIR, "seir_pagerank_$tag.png"))
	println("plots in ", OUT_DIR)
end

main(isempty(ARGS) ? nothing : parse(Int, ARGS[1]))
