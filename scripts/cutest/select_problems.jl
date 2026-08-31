# Reproduces the CUTEst problem selection behind data/tasks_cutest_344.txt.
#
# Selection (as described in the paper's CUTEst benchmark section): all twice
# continuously differentiable CUTEst problems with an objective, at least one
# general constraint, and 1 <= n <= 200 variables; excluding problems with
# more equality constraints than non-fixed variables, and problems whose
# objective, gradient, constraint values, or constraint Jacobian are nonfinite
# at the CUTEst initial point.
#
# Concretely, in SIF-classification terms the smoothness/objective screen is:
# `regular == true` (no SIF "I"-irregular problems), `derivative_order >= 2`
# (twice continuously differentiable), and objective-type code != 'N'
# (problems without an objective are excluded).
#
# Requires a working CUTEst installation with the mastsif collection.
#
# Run:   julia --project=scripts scripts/cutest/select_problems.jl
# Diff:  diff <(julia ... select_problems.jl | tail -n +2) data/tasks_cutest_344.txt
using CUTEst, NLPModels, LinearAlgebra, Printf

const MIN_N = 1
const MAX_N = 200
const MAX_M = typemax(Int)
const CONSTRAINT_EQ_ATOL = 0.0
const FIXED_VAR_ATOL = 0.0

function info_get(info, keys::Vector{String}, default)
    for key in keys
        try
            haskey(info, key) && return get(info, key, default)
        catch
        end
        try
            sym = Symbol(key)
            haskey(info, sym) && return get(info, sym, default)
        catch
        end
        try
            sym = Symbol(key)
            hasproperty(info, sym) && return getproperty(info, sym)
        catch
        end
    end
    return default
end

function objective_type_code(info)
    objtype = info_get(info, ["objective_type", "objtype", "obj_type", "objective"], nothing)
    if objtype !== nothing
        s = uppercase(String(objtype))
        !isempty(s) && return s[1]
    end
    classification = info_get(info, ["classification", "class"], nothing)
    if classification !== nothing
        s = uppercase(String(classification))
        !isempty(s) && return s[1]
    end
    return nothing
end

has_general_constraints(nlp) =
    nlp.meta.ncon > 0 && any(isfinite.(nlp.meta.lcon) .| isfinite.(nlp.meta.ucon))

is_equality_bound(li, ui) =
    isfinite(li) && isfinite(ui) && isapprox(li, ui; atol=CONSTRAINT_EQ_ATOL, rtol=0.0)

is_fixed_variable(li, ui) =
    isfinite(li) && isfinite(ui) && isapprox(li, ui; atol=FIXED_VAR_ATOL, rtol=0.0)

n_equalities(nlp) =
    count(i -> is_equality_bound(nlp.meta.lcon[i], nlp.meta.ucon[i]),
          eachindex(nlp.meta.lcon))

n_nonfixed_variables(nlp) =
    count(i -> !is_fixed_variable(nlp.meta.lvar[i], nlp.meta.uvar[i]),
          eachindex(nlp.meta.lvar))

function finite_sanity_ok(nlp)
    x0 = nlp.meta.x0
    try
        fx = obj(nlp, x0)
        gx = grad(nlp, x0)
        cx = cons(nlp, x0)
        Jx = jac(nlp, x0)
        return isfinite(fx) && all(isfinite, gx) && all(isfinite, cx) && all(isfinite, Jx)
    catch
        return false
    end
end

function main()
    smooth_filter = info -> begin
        regular = info_get(info, ["regular"], true) == true
        derivative_order = info_get(info, ["derivative_order", "derivatives"], 2)
        objcode = objective_type_code(info)
        return regular && derivative_order >= 2 && objcode != 'N'
    end
    names = sort(String.(CUTEst.select_sif_problems(;
        min_var=MIN_N, max_var=MAX_N, min_con=1, max_con=MAX_M,
        only_ineq_con=false, only_nonlinear_con=false,
        custom_filter=smooth_filter)))

    selected = String[]
    for (idx, name) in enumerate(names)
        @printf(stderr, "[%d/%d] %s\n", idx, length(names), name)
        nlp = nothing
        try
            nlp = CUTEstModel{Float64}(name)
            nlp.meta.nvar > MAX_N && continue
            has_general_constraints(nlp) || continue
            n_equalities(nlp) > n_nonfixed_variables(nlp) && continue
            finite_sanity_ok(nlp) || continue
            push!(selected, name)
        catch
        finally
            nlp !== nothing && finalize(nlp)
        end
    end

    println("# $(length(selected)) problems")
    foreach(println, selected)
end

main()
