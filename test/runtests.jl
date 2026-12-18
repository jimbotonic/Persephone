#
# Persephone tests. Run from the repository root:
#     julia --project=. test/runtests.jl
#
# The SEIR tests use small made-up contact streams. The dataset tests check the
# Copenhagen files in copenhagen/data and are skipped if they are missing.
#

using Test, Random, LightGraphs, SparseArrays, LinearAlgebra

include(joinpath(@__DIR__, "..", "copenhagen", "data.jl"))
include(joinpath(@__DIR__, "..", "copenhagen", "seir.jl"))

"Contact stream from (bin, a, b) triples over `n_bins` bins, people 1..n."
function toy_stream(n, n_bins, contacts)
	contacts = sort(contacts, by=first)
	counts = zeros(Int, n_bins)
	for c in contacts
		counts[c[1]+1] += 1
	end
	ContactStream(collect(1:n), Int32[c[2] for c in contacts], Int32[c[3] for c in contacts],
		zeros(Int16, length(contacts)), vcat(1, 1 .+ cumsum(counts)), n_bins)
end

@testset "SEIR timing on a path" begin
	# 1 - 2 - 3, both pairs in contact in every bin, certain transmission,
	# latent 2 bins, infectious 3 bins.
	#   seed 1: infectious on bins 0-2, recovered from bin 3
	#   2: exposed in bin 0, latent 1-2, infectious 3-5, recovered from 6
	#   3: exposed in bin 3, latent 4-5, infectious 6-8, recovered from 9
	cs = toy_stream(3, 12, [(b, x, y) for b in 0:11 for (x, y) in ((2, 1), (3, 2))])
	r = simulate(cs, SEIRParams(2, 3, 1.0), [1]; rng=Xoshiro(1))
	@test r.exposed_at == [-1, 0, 3]
	@test r.infector == Int32[0, 1, 2]
	@test size(r.counts) == (13, 4)
	@test r.counts[1, :] == [2, 0, 1, 0]      # before bin 0
	@test r.counts[1+1, :] == [1, 1, 1, 0]    # end of bin 0
	@test r.counts[1+3, :] == [1, 1, 1, 0]    # end of bin 2
	@test r.counts[1+4, :] == [0, 1, 1, 1]    # end of bin 3
	@test r.counts[1+7, :] == [0, 0, 1, 2]    # end of bin 6
	@test r.counts[1+9, :] == [0, 0, 1, 2]    # end of bin 8
	@test r.counts[1+10, :] == [0, 0, 0, 3]   # end of bin 9
	@test all(sum(r.counts, dims=2) .== 3)
	@test attack_size(r) == 3
end

@testset "SEIR: no transmission without contact or with p = 0" begin
	cs = toy_stream(3, 10, [(b, 2, 1) for b in 0:9])
	r = simulate(cs, SEIRParams(1, 2, 1.0), [3]; rng=Xoshiro(1))
	@test attack_size(r) == 1
	r = simulate(cs, SEIRParams(1, 2, 0.0), [1]; rng=Xoshiro(1))
	@test attack_size(r) == 1
	@test r.counts[end, :] == [2, 0, 0, 1]
end

@testset "SEIR: a person exposed in a bin does not transmit in it" begin
	# 1 meets 2 and 2 meets 3 in bin 0 only: 3 must stay susceptible.
	cs = toy_stream(3, 5, [(0, 2, 1), (0, 3, 2)])
	r = simulate(cs, SEIRParams(0, 3, 1.0), [1]; rng=Xoshiro(1))
	@test r.exposed_at == [-1, 0, -1]
end

@testset "SEIR: exposure probability is 1-(1-p)^k" begin
	# person 1 susceptible, k = 3 infectious contacts in bin 0
	cs = toy_stream(4, 1, [(0, 2, 1), (0, 3, 1), (0, 4, 1)])
	p, n = 0.2, 40_000
	rng = Xoshiro(7)
	hits = count(_ -> simulate(cs, SEIRParams(0, 1, p), [2, 3, 4]; rng=rng).exposed_at[1] == 0, 1:n)
	expected = 1 - (1 - p)^3
	@test abs(hits / n - expected) < 4 * sqrt(expected * (1 - expected) / n)
end

@testset "SEIR: runs replay from their seed" begin
	cs = toy_stream(5, 30, [(b, x, y) for b in 0:29 for (x, y) in ((2, 1), (3, 2), (4, 3), (5, 4), (5, 1))])
	prm = SEIRParams(1, 4, 0.3)
	a = simulate_ensemble(cs, prm, 5; seed=11)
	b = simulate_ensemble(cs, prm, 5; seed=11)
	@test all(x.counts == y.counts && x.seeds == y.seeds for (x, y) in zip(a, b))
	@test_throws ErrorException simulate(cs, prm, [1, 1]; rng=Xoshiro(1))
	@test_throws ErrorException SEIRParams(1, 0, 0.5)
end

@testset "PageRank seed through Adjacently" begin
	star = SimpleGraph{UInt32}(5)
	for v in 2:5
		add_edge!(star, UInt32(1), UInt32(v))
	end
	pr = pagerank_scores(star)
	@test argmax(pr) == 1
	@test isapprox(sum(pr), 1.0; atol=1e-6)
	@test all(pr[2:5] .≈ pr[2])
end

if isfile(RAW_BT_CSV) && isfile(FILTERED_BT_CSV)
	@testset "Copenhagen dataset" begin
		cs = load_contacts()
		@test n_people(cs) == 692
		@test n_contacts(cs) == 2_426_279
		@test cs.n_bins == 8064                       # 28 days of 5-minute bins
		@test cs.bin_start[end] == n_contacts(cs) + 1
		@test all(cs.src .!= cs.dst)

		# the 2020 export holds the same detections, in the same order
		old = load_contacts(path=FILTERED_BT_CSV)
		@test old.raw_ids == cs.raw_ids
		@test old.src == cs.src && old.dst == cs.dst
		@test old.bin_start == cs.bin_start

		g = static_graph(cs)
		@test nv(g) == 692
		@test ne(g) == 79_530
		@test count(==(0), degree(g)) == 0
		W = contact_matrix(cs)
		@test issymmetric(W)
		@test Int(sum(W)) == 2 * n_contacts(cs)      # no pair detected twice in one bin

		# the 2020 analysis seeded with study ID 13, the highest PageRank
		@test cs.raw_ids[argmax(pagerank_scores(g))] == 13

		# a signal-strength cutoff keeps the cohort and the window
		strong = load_contacts(rssi_min=-75)
		@test strong.raw_ids == cs.raw_ids
		@test strong.n_bins == cs.n_bins
		@test all(strong.rssi .>= -75)
		@test 0.15 < n_contacts(strong) / n_contacts(cs) < 0.20

		all_ids = load_contacts(cohort=:all)
		@test n_people(all_ids) == 706
		@test all_ids.raw_ids[1:692] == cs.raw_ids
	end
else
	@info "Copenhagen data files not found: dataset tests skipped"
end
