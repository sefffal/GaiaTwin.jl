# Full DR3 scorecard of one model variant: R1, R2 (regime, twins), R4, R3 (regime, large dG), R5 and H1.
#   GT_ROOT=<repo> GAIATWIN_DATA=... MODEL=<name> julia --project=scripts scripts/rung2/scorecard.jl <out.csv>
# MODEL: default | allon (every dormant effect at its literature / best-estimate size) | field | time | bfcti | gvpu
#        | "key=value,..." passed to rung2_wfe.
using GaiaTwin, Test, Arrow, Random, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
include(joinpath(R, "harmonic_scores.jl"))
const MODEL = get(ENV, "MODEL", "default")
# sizes: ccd/row coma fractions and 15 nm time defocus from the field map and width-reset history (memory notes of
# 2026-11-15); template lag 0.1 = the largest single stars allow; BF 3e-7 / 1e-7 per e-, 30 traps (detector literature);
# on-board magnitude noise 0.05 mag (0.3 mag saturated). Charge spill stays off (wrong for saturated twins).
const FXALL = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3)
m = MODEL == "default" ? rung2_wfe() :
    MODEL == "allon" ? rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0, template = DPACTemplate(lag = 0.1), effects = FXALL) :
    MODEL == "field" ? rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3) :
    MODEL == "time" ? rung2_wfe(time_defocus = 15.0, template = DPACTemplate(lag = 0.1)) :
    MODEL == "bfcti" ? rung2_wfe(effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0)) :
    MODEL == "wide" ? rung2_wfe(table_half = (4500.0, 6000.0)) :          # image tables to 4.5 arcsec AL, 6 arcsec AC
    MODEL == "wide_halo10" ? rung2_wfe(table_half = (4500.0, 6000.0), halo = 0.10) :
    MODEL == "gvpu" ? rung2_wfe(effects = CCDEffects(gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3)) :
    rung2_wfe(; (Symbol(strip(a)) => (x = tryparse(Int, strip(b)); x === nothing ? parse(Float64, strip(b)) : x) for (a, b) in (split(kv, '=') for kv in split(MODEL, ',')))...)
# GAIATWIN_PSF2D_MAX: image-table cache size (default 2500, about 5.5 GB; "allon" needs about 12000 and 32 GB).
# STAGE: 0 = everything (default), 1 = R1/R2/R4, 2 = R3, 3 = R5, 4 = H1 (so a heavy variant can run as an array).
GTr.PSF2D_MAX[] = parse(Int, get(ENV, "GAIATWIN_PSF2D_MAX", "2500"))
const STAGE = parse(Int, get(ENV, "STAGE", "0"))
println("model ", MODEL, ", colours ", GTr.sed_source(), ", cache ", GTr.PSF2D_MAX[], ", stage ", STAGE); flush(stdout)
io = open(ARGS[1], "w"); println(io, "model,key,model_value,dr3,n,d,tol")
function report(name, rows, pre)
    sel = [r for r in rows if startswith(r.key, pre)]; isempty(sel) && return
    println("  ", name, ": ", count(r -> r.d <= r.tol, sel), "/", length(sel), "  sum d/tol ", round(sum(min(r.d / r.tol, 5.0) for r in sel); digits = 1)); flush(stdout)
    for r in sel; println(io, join((MODEL, r.key, r.model, r.dr3, r.n, r.d, r.tol), ',')); end; flush(io)
end
t0 = time()
if STAGE in (0, 1)
    rows = score_r1r2(per_star(m))
    for (n, p) in (("R1 multi-peak", "R1|"), ("R2 regime", "R2|regime"), ("R2 twins", "R2|twins"), ("R4 rejection", "R4|")); report(n, rows, p); end
    println("  (", round((time() - t0) / 60; digits = 1), " min)")
end
if STAGE in (0, 2)
    r3 = score_r3(m); report("R3 regime", r3, "R3|regime"); report("R3 large dG", r3, "R3|largedG")
end
STAGE in (0, 3) && report("R5 survival", score_r5(m), "R5|")
STAGE in (0, 4) && report("H1 flux harmonic", score_h1(m), "H1|")
close(io); println("done in ", round((time() - t0) / 60; digits = 1), " min")
