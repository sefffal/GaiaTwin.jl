# The white-dwarf envelopes of a truth build against GaiaTempest's prior P(DA | mass, cooling age)
# (`GT.wd_atm_probs`, truth.jl `wd_envelope`): per white dwarf (hosts and companions) the DA probability at its mass
# and cooling age, the realised DA count against the expected one (binomial z), in cooling-age bins; and the host pool's
# (`host_prior_wd`) DA fraction against its mean P(DA). Also checks that the envelope rule is the prior itself:
# wd_envelope(u, m, ltc) == "H" exactly when u < P(DA | m, ltc), on a grid.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/check_wd_envelope.jl <inputs dir with truth_hosts.arrow, truth_companions.arrow>
include(joinpath(@__DIR__, "truth.jl"))
using Printf

indir = ARGS[1]
grid = load_isochrone_grid(PATHS.mist)
pda(m, ltc) = GT.wd_atm_probs(GT.WD_GRID, Float64(m), max(Float64(ltc), WD_LOG_TCOOL_MIN))[1]

# 1. the rule is the prior
nbad = 0
for m in 0.45:0.05:1.25, ltc in 6.0:0.25:10.0, u in 0.0:0.05:1.0
    p = pda(m, ltc)
    (wd_envelope(u, m, ltc) == "H") == (u < p) || (global nbad += 1)
end
println("wd_envelope == (u < P(DA | m, t_cool)) on the grid: ", nbad == 0 ? "yes" : "NO ($nbad mismatches)")

# 2. the truth
H = Arrow.Table(joinpath(indir, "truth_hosts.arrow")); C = Arrow.Table(joinpath(indir, "truth_companions.arrow"))
hrow = Dict(Int(H.star_id[i]) => i for i in eachindex(H.star_id))
rows = NamedTuple[]
for i in eachindex(H.star_id)
    H.host_class[i] == "WD" || continue
    push!(rows, (; who = "host", m = H.mass[i], ltc = H.log_tcool[i], da = H.wd_atm[i] == "H"))
end
for r in eachindex(C.star_id)
    C.kind[r] == "WD" || continue
    j = hrow[Int(C.star_id[r])]
    la, fe = H.log_age[j], H.feh[j]
    mi, _ = GT._ifmr_inv(C.mass[r])
    ltc = log10(10^la - 10^min(GT._lifetime_logage(grid, fe, mi), la - 1e-6))
    push!(rows, (; who = "companion", m = C.mass[r], ltc, da = C.wd_atm[r] == "H"))
end
function report(sel, label)
    isempty(sel) && return println("$label: none")
    p = [pda(r.m, r.ltc) for r in sel]; k = count(r -> r.da, sel)
    e = sum(p); v = sum(p .* (1 .- p))
    @printf("%-34s n %4d  DA %4d  expected %7.1f ± %4.1f  z %+5.2f\n", label, length(sel), k, e, sqrt(v), (k - e) / sqrt(max(v, 1e-9)))
end
println("\nrealised DA against GaiaTempest's P(DA | m, t_cool), truth of $indir")
report(rows, "all white dwarfs")
report([r for r in rows if r.who == "host"], "hosts")
report([r for r in rows if r.who == "companion"], "companions")
for (lo, hi) in ((0.0, 8.5), (8.5, 9.0), (9.0, 9.5), (9.5, 11.0))
    report([r for r in rows if lo <= r.ltc < hi], @sprintf("log t_cool [%.1f, %.1f)", lo, hi))
end

# 3. the host pool
atmo = load_atmo()
P = load_physics(grid, atmo)
W = P.wdHP
p = [pda(W.mf[k], W.ltc[k]) for k in eachindex(W.mf)]
@printf("\nhost WD pool (%d draws): DA fraction %.4f, mean P(DA) %.4f (binomial sd %.4f)\n", length(p),
        count(==("H"), W.atm) / length(p), sum(p) / length(p), sqrt(sum(p .* (1 .- p))) / length(p))
