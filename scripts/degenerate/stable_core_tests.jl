# Focused tests for the stable-core suite.
#   julia --project=scripts scripts/degenerate/stable_core_tests.jl

using Test, SHA, LinearAlgebra, NLPModels

# hash existing outputs BEFORE loading anything (no-modification check, t8)
const PRIOR = ["results/degenerate/pilot/runs.csv",
               "results/degenerate/breadth/runs.csv",
               "results/degenerate/sweep/runs_chunk1.csv"]
prior_sha = Dict(p => bytes2hex(sha256(read(joinpath(@__DIR__, "..", "..", p))))
                 for p in PRIOR if isfile(joinpath(@__DIR__, "..", "..", p)))

include(joinpath(@__DIR__, "stable_core_certifier.jl"))   # pulls families too
include(joinpath(@__DIR__, "stable_core_manifest.jl"))

@testset "stable-core suite" begin
    insts = Dict(t.id => t for t in ALL_STABLE_CORE())

    @testset "t1: one instance per template certifies" begin
        for id in ["P1_1", "P2_1", "P3_1", "P4_1", "P5_1", "P6_1", "P7_1",
                   "P8_1", "ctrl_I_1", "ctrl_trap_1", "ctrl_III_1"]
            r = certify(insts[id])
            @test r.ok
            @test r.tier == insts[id].expected_tier
        end
    end

    @testset "t2: certifier catches corrupted data" begin
        t = insts["P2_1"]
        bad = merge(t, (branch_y = t.branch_y .+ 0.5,))       # break stationarity
        @test !certify(bad).ok
        bad2 = merge(t, (ray_y = zero(t.ray_y),))             # kill the ray
        @test !certify(bad2).ok
    end

    @testset "t3: sign conventions" begin
        # inequality: min (x-1)^2 s.t. x <= 0 has y = +2 in L = f + y'c
        nlp = ADNLPModel(x -> (x[1] - 1.0)^2, [-0.5], [-5.0], [5.0],
                         x -> [x[1]], [-Inf], [0.0])
        g = grad(nlp, [0.0]) .+ Matrix(jac(nlp, [0.0]))' * [2.0]
        @test norm(g) <= 1e-12
        # active lower bound: grad f - z = 0 with z = b > 0
        t = insts["ctrl_I_2"]
        r = certify(t)
        @test r.ok && r.zmargin > 0
    end

    @testset "t4: rank / singular values" begin
        M = [1.0 0.0; 0.0 2.0; 0.0 0.0]
        sv = svdvals(M)
        @test isapprox(sort(sv), [1.0, 2.0]; atol = 1e-12)
        @test sum(sv .> 1e-10 * maximum(sv)) == 2
        r = certify(insts["P5_1"])                 # rank-deficient bundle
        @test r.corerank == r.coredims[2]          # core full column rank
        @test r.sigma_min >= 1e-6
    end

    @testset "t5: recession-ray verification at t in {0,1,1e3}" begin
        r = certify(insts["P4_1"])
        @test r.ok && r.c5 <= 1e-6
    end

    @testset "t6: deterministic manifest" begin
        e1 = repr(manifest_entry.(ALL_STABLE_CORE()))
        e2 = repr(manifest_entry.(ALL_STABLE_CORE()))
        @test e1 == e2
    end

    @testset "t7: manifest serialization round-trip" begin
        tmp = tempname() * ".jl"
        entries = manifest_entry.(ALL_STABLE_CORE())
        open(tmp, "w") do io
            println(io, "SC_TEST_MANIFEST = [")
            for e in entries; println(io, repr(e), ","); end
            println(io, "]")
        end
        include(tmp)
        @test length(SC_TEST_MANIFEST) == length(entries)
        @test SC_TEST_MANIFEST[1].id == entries[1].id
        @test SC_TEST_MANIFEST[end].branch_zL == entries[end].branch_zL
        rm(tmp)
    end

    @testset "t8: existing outputs untouched" begin
        for (p, h) in prior_sha
            @test bytes2hex(sha256(read(joinpath(@__DIR__, "..", "..", p)))) == h
        end
    end
end
println("STABLE-CORE-TESTS-DONE")
