# OPTIONAL OnePhase (Hinder-Ye) recorder. OnePhase.jl is an older package with
# its own compat constraints and is NOT part of this repository's pinned
# Manifest; install it in a separate environment to reproduce the OnePhase row
# (the paper's row is archived in results/waternet/onephase.csv).
# -------------------------------------------------------------- OnePhase ---------
using OnePhase

"Run OnePhase (Hinder-Ye) on the same ADNLPModel; pull :y_norm from its history."
function record_onephase()
    nlp = waternet_nlp()
    iter, status, hist, t, err, timer = one_phase_solve(nlp)
    ynorm = Float64.(OnePhase.get_col(hist, :y_norm))
    return collect(1:length(ynorm)), ynorm, (status = status, iter = iter)
end
