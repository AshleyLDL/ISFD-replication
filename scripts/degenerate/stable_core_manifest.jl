# Deterministic manifest generation + freeze for the stable-core suite.
#   julia --project=scripts scripts/degenerate/stable_core_manifest.jl
# Writes results/degenerate/stable_core/{manifest.jl, manifest.md, FROZEN}.
# No solver is called here (Phase A pre-registration).

using SHA, Printf

include(joinpath(@__DIR__, "stable_core_families.jl"))

const SC_OUT = joinpath(@__DIR__, "..", "..", "results", "degenerate", "stable_core")
mkpath(SC_OUT)

"Data-only view of an instance (no closures) as an include-able literal."
function manifest_entry(t)
    (id = t.id, template = t.template, params = t.params, seed = t.seed,
     n = t.n, nu = t.nu, nv = t.nv, nw = t.nw, ncon = t.ncon,
     row_kind = Symbol.(t.row_kind), xstar = t.xstar, starts = t.starts,
     lvar = t.lvar, uvar = t.uvar,
     branch_y = t.branch_y, branch_zL = t.branch_zL, branch_zU = t.branch_zU,
     ray_y = t.ray_y, ray_zL = t.ray_zL, ray_zU = t.ray_zU,
     core_rows = t.core_rows, core_bounds = t.core_bounds,
     expected_tier = t.expected_tier, mechanism = t.mechanism,
     notes = t.notes)
end

function write_manifest()
    insts = ALL_STABLE_CORE()
    entries = manifest_entry.(insts)
    mpath = joinpath(SC_OUT, "manifest.jl")
    open(mpath, "w") do io
        println(io, "# FROZEN pre-registration manifest -- stable-core suite.")
        println(io, "# Generated deterministically by stable_core_manifest.jl;")
        println(io, "# instance functions live in stable_core_families.jl whose")
        println(io, "# SHA-256 is recorded in the FROZEN stamp.")
        println(io, "SC_MANIFEST = [")
        for e in entries
            println(io, repr(e), ",")
        end
        println(io, "]")
    end
    open(joinpath(SC_OUT, "manifest.md"), "w") do io
        println(io, "# Stable-core suite -- frozen manifest ($(length(entries)) instances)\n")
        println(io, "| id | template | params | n | ncon | tier | mechanism |")
        println(io, "|---|---|---|---|---|---|---|")
        for e in entries
            @printf(io, "| %s | %s | %s | %d | %d | %d | %s |\n",
                    e.id, e.template, replace(e.params, "|" => ";"),
                    e.n, e.ncon, e.expected_tier, e.mechanism)
        end
        npos = count(e -> e.expected_tier == 2 &&
                          !startswith(e.id, "ctrl"), entries)
        println(io, "\nCounts: total $(length(entries)); positive Tier-II $(npos); ",
                "Tier-I controls $(count(e -> e.expected_tier == 1, entries)); ",
                "Tier-II negative controls $(count(e -> e.expected_tier == 2 && startswith(e.id, "ctrl"), entries)); ",
                "Tier-III controls $(count(e -> e.expected_tier == 3, entries)).")
    end
    fam_sha = bytes2hex(sha256(read(joinpath(@__DIR__, "stable_core_families.jl"))))
    man_sha = bytes2hex(sha256(read(mpath)))
    open(joinpath(SC_OUT, "FROZEN"), "w") do io
        println(io, "manifest.jl sha256 = ", man_sha)
        println(io, "stable_core_families.jl sha256 = ", fam_sha)
        println(io, "instances = ", length(entries))
        println(io, "frozen before any solver run (Phase A).")
    end
    return length(entries), man_sha
end

if abspath(PROGRAM_FILE) == @__FILE__
    n, sha = write_manifest()
    println("MANIFEST-FROZEN n=$n sha=$(sha[1:16])...")
end
