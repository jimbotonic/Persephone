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
# Operation Outbreak (Wenzhou-Kean University, 2023): the contacts and the logged
# transmission tree of a virtual pathogen.
#
# Run from the repository root, after operation-outbreak/fetch-data.sh:
#     julia --project=. operation-outbreak/analysis.jl
#
# 1. How often a logged transmission follows a logged contact between the two people.
# 2. Recovering each infector from the contacts and infection times only.
# 3. The SEIR model, started from the logged index cases at their logged times, with
#    the per-contact probability chosen to match the number of people infected; then
#    whether its per-person infection risk predicts who was infected.
#

using LightGraphs, Plots, Printf, Random, Statistics

include(joinpath(@__DIR__, "data.jl"))
include(joinpath(@__DIR__, "..", "common", "seir.jl"))

const OUT_DIR = joinpath(@__DIR__, "out")
const HOUR_BINS = 3600 ÷ BIN_SECONDS

# SEIR timing, in hours. The app's own rules are not published with the data; the
# shortest logged generation interval is 2.9 h and half of the infectors stop
# transmitting within 48 h of their own infection.
const LATENT_H = 3
const INFECTIOUS_H = 72
const P_GRID = [0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2]
const N_RUNS = 100
const RNG_SEED = 20231120

"Partners of each person per bin: contacts[v] is a sorted vector of (bin, partner)."
function partner_lists(cs::ContactStream)
	L = [Tuple{Int,Int32}[] for _ in 1:n_people(cs)]
	for b in 0:(cs.n_bins-1), k in bin_range(cs, b)
		u, v = cs.src[k], cs.dst[k]
		push!(L[u], (b, v)); push!(L[v], (b, u))
	end
	return L
end

"Area under the ROC curve of `score` for the positives `y` (ties count one half)."
function auc(score::AbstractVector, y::AbstractVector{Bool})
	pos = score[y]; neg = score[.!y]
	s = 0.0
	for p in pos, q in neg
		s += p > q ? 1.0 : p == q ? 0.5 : 0.0
	end
	return s / (length(pos) * length(neg))
end

function main()
	mkpath(OUT_DIR)
	cs, log, t0 = load_operation_outbreak()
	n = n_people(cs)
	inf = infected(log)
	peer = filter(v -> log.infector[v] > 0, inf)
	g = static_graph(cs)

	println("== Data")
	@printf("%d people, %d contact pair-bins over %.1f days (%d bins)\n", n, n_contacts(cs), cs.n_bins / (24HOUR_BINS), cs.n_bins)
	@printf("%d infected: %d index cases, %d by a person; %d repeated infection events dropped\n",
		length(inf), count(log.index_case), length(peer), log.repeated)
	@printf("contact graph: %d pairs, %d people with no contact, largest component %d\n",
		ne(g), count(==(0), degree(g)), maximum(length.(connected_components(g))))

	L = partner_lists(cs)

	println("\n== 1. Logged transmissions and logged contacts")
	for w in (0, 1, HOUR_BINS, 24HOUR_BINS)
		hit = count(peer) do y
			x = log.infector[y]; b = log.bin[y]
			any(p == x && b - w <= c <= b for (c, p) in L[y])
		end
		@printf("contact with the infector within %4d bins before the infection: %d/%d (%.1f%%)\n",
			w, hit, length(peer), 100hit / length(peer))
	end

	println("\n== 2. Recovering the infector from contacts and infection times")
	println("candidates: people infected before y, at least `gap` hours earlier, met by y in the window")
	println("rule: the candidate met most recently (ties: most bins together in the window)")
	for gap_h in (0, 2), w in (1, HOUR_BINS, 24HOUR_BINS)
		found = 0; correct = 0; chance = 0.0; ncand = Int[]
		for y in peer
			b = log.bin[y]
			last = Dict{Int32,Int}(); nb = Dict{Int32,Int}()
			for (c, p) in L[y]
				b - w <= c <= b || continue
				0 <= log.time[p] <= log.time[y] - 3600gap_h || continue
				last[p] = max(get(last, p, -1), c); nb[p] = get(nb, p, 0) + 1
			end
			isempty(last) && continue
			push!(ncand, length(last))
			found += haskey(last, log.infector[y])
			best = argmax(p -> (last[p], nb[p]), collect(keys(last)))
			correct += best == log.infector[y]
			chance += haskey(last, log.infector[y]) / length(last)
		end
		@printf("gap %dh, window %4d bins: true infector among candidates %3d/%d, picked %3d/%d (%.1f%%; random pick %.1f%%), median candidates %d\n",
			gap_h, w, found, length(peer), correct, length(peer), 100correct / length(peer),
			100chance / length(peer), isempty(ncand) ? 0 : round(Int, median(ncand)))
	end

	println("\n== 3. SEIR from the logged index cases")
	intro = [(v, log.bin[v]) for v in inf if log.index_case[v]]
	observed = length(inf)
	best = nothing
	for p in P_GRID
		prm = SEIRParams(LATENT_H * HOUR_BINS, INFECTIOUS_H * HOUR_BINS, p)
		runs = simulate_ensemble(cs, prm, N_RUNS; seed=RNG_SEED, fixed_seeds=Int[], introductions=intro)
		sizes = attack_size.(runs)
		q = quantile(sizes, [0.1, 0.5, 0.9])
		@printf("p = %.3f: infected median %d (10%%-90%%: %d-%d); observed %d\n", p, q[2], q[1], q[3], observed)
		if best === nothing || abs(q[2] - observed) < abs(best[3] - observed)
			best = (p, runs, q[2])
		end
	end
	p, runs, _ = best
	@printf("closest: p = %.3f per contact pair-bin\n", p)

	# who gets infected: simulated risk against contact volume, excluding index cases
	risk = zeros(n)
	for r in runs
		risk .+= (r.exposed_at .>= 0) ./ length(runs)
	end
	volume = zeros(n)
	for k in eachindex(cs.src)
		volume[cs.src[k]] += 1; volume[cs.dst[k]] += 1
	end
	keep = .!log.index_case
	y = (log.bin .>= 0)[keep]
	@printf("predicting who was infected (AUC, %d infected of %d): SEIR risk %.3f, contact volume %.3f, degree %.3f\n",
		count(y), length(y), auc(risk[keep], y), auc(volume[keep], y), auc(Float64.(degree(g))[keep], y))

	# epidemic curve: observed cumulative infections against the simulated band
	days = (0:cs.n_bins) ./ (24HOUR_BINS)
	cum = [count(b -> 0 <= b < t, log.bin) for t in 0:cs.n_bins]
	sim = reduce(hcat, [vec(sum(r.counts[:, 2:4], dims=2)) for r in runs])
	lo = [quantile(row, 0.1) for row in eachrow(sim)]
	hi = [quantile(row, 0.9) for row in eachrow(sim)]
	md = [median(row) for row in eachrow(sim)]
	plt = plot(days, md, ribbon=(md .- lo, hi .- md), fillalpha=0.25, label=@sprintf("SEIR, p = %.3f (10-90%%)", p),
		xlabel="Day", ylabel="People ever infected", title="Operation Outbreak, Wenzhou-Kean 2023", legend=:topleft)
	plot!(plt, days, cum, label="logged", color=:black, linewidth=2)
	savefig(plt, joinpath(OUT_DIR, "epidemic_curve.png"))
	println("plot: ", joinpath(OUT_DIR, "epidemic_curve.png"))
end

main()
