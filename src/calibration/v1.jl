# The DR3 calibration of rung 1 (thread B, 2026-11-01), shipped as the JSON
# files written by GaiaTempest fwdmodel/calib/{fit_ipd,fit_sm}.py.

const CALIB_DIR = joinpath(dirname(dirname(@__DIR__)), "data", "calib", "v1")

"""
    rung1_v1(; onboard = :heldout, release = DR3)

Rung 1 with the v1 DR3-calibrated parameters:
- IPD (`ipd_fit.json`): blur σ_AL = 47 mas, σ_AC = 290 mas, window 14 × 12,
  κ = 0.61, η = 0.0025;
- on-board (`sm_fit.json`, ORB6 only; Paper II held out): κ_SM, η_SM = 0.60,
  n_min = 6.8, conflict box 1.45″ × 0.73″.
`onboard = :with_cs` loads the joint contrast-curve fit (`sm_fit_with_cs.json`),
which ran to its bounds and is descriptive only. The IPD and centroid always
use halo = 0, as in `export_tables.py`.
"""
function rung1_v1(; onboard::Symbol = :heldout, release = DR3)
    ipd = JSON.parsefile(joinpath(CALIB_DIR, "ipd_fit.json"))["params"]
    smfile = onboard === :heldout ? "sm_fit.json" :
             onboard === :with_cs ? "sm_fit_with_cs.json" : throw(ArgumentError("onboard = $onboard"))
    sm = JSON.parsefile(joinpath(CALIB_DIR, smfile))
    x = Float64.(sm["x"])
    # fit_sm.params(x): the same clipping as the Python fit
    on = SMResolution(kappa_sm = exp(clamp(x[1], -3, 5)), eta_sm = exp(clamp(x[2], -8, 3)),
                      n_min = clamp(x[3], 1, 40), conflict_al = clamp(x[4], 0, 1500),
                      conflict_ac = clamp(x[5], 0, 3000),
                      halo = length(x) > 5 ? exp(clamp(x[6], -12, -0.5)) : 0.0)
    return rung1(optics = SeparablePSF(sigma_al = ipd["sigma_al"], sigma_ac = ipd["sigma_ac"]),
                 windows = AFWindows(hw_al = ipd["window_hw_al"], hw_ac = ipd["window_hw_ac"]),
                 onboard = on,
                 multipeak = ProminenceMultipeak(kappa = ipd["kappa"], eta = ipd["eta"]),
                 release = release)
end

const CALIB_E1_DIR = joinpath(dirname(dirname(@__DIR__)), "data", "calib", "e1")

"""
    rung1p5_e1(; release = DR3)

[`rung1p5`](@ref) with the E1 refit (`data/calib/e1/`, written by
`scripts/fit_e1.jl`): IPD blur and multi-peak thresholds refitted under the
flight window table, the gate table, MIST ΔG labels and the DR3 astrometric
span; the on-board parameters refitted on ORB6 resolved flags, Paper II held out.
"""
function rung1p5_e1(; release = DR3)
    ipd = JSON.parsefile(joinpath(CALIB_E1_DIR, "ipd_fit.json"))["params"]
    sm = JSON.parsefile(joinpath(CALIB_E1_DIR, "sm_fit.json"))
    on = SMResolution(kappa_sm = sm["kappa_sm"], eta_sm = sm["eta_sm"], n_min = sm["n_min"],
                      conflict_al = sm["conflict_al"], conflict_ac = sm["conflict_ac"], field = :full, exact = true)
    return rung1p5(optics = SeparablePSF(sigma_al = ipd["sigma_al"], sigma_ac = ipd["sigma_ac"]),
                   multipeak = ProminenceMultipeak(kappa = ipd["kappa"], eta = ipd["eta"]),
                   onboard = on, release = release)
end

"""
    rung1p5_e2(; binary = false, release = DR3)

E2: [`rung1p5_e1`](@ref) with the rung-1.5 AGIS source update
([`AGISRobust`](@ref): Eq. 66 weights, hard exclusion at w < 0.2, ε_i).
`binary = true` gives the DR4 0/1 weights.
"""
rung1p5_e2(; binary = false, release = DR3) = with(rung1p5_e1(; release); agis = AGISRobust(; binary))

const CALIB_E3_DIR = joinpath(dirname(dirname(@__DIR__)), "data", "calib", "e3")

"""
    rung2_e3(; kappa, eta, mask = true, release = DR3)

E3: [`rung1p5_e2`](@ref) with the rung-2 IPD
([`WatershedIPD`](@ref)): per-CCD noisy windows, watershed masking of
secondary peaks, and a weighted single-PSF fit. The multi-peak flag comes from
the same segmentation. The AGIS layer then receives per-CCD centroids.
`kappa`, `eta` default to the E3 fit (`data/calib/e3/ipd_fit.json`,
`scripts/fit_e3.jl`) when it exists.
"""
function rung2_e3(; kappa = nothing, eta = nothing, mask = true, weights = :model, release = DR3)
    fit = joinpath(CALIB_E3_DIR, "ipd_fit.json")
    p = isfile(fit) ? JSON.parsefile(fit) : Dict("kappa" => 3.0, "eta" => 0.0)
    kappa = kappa === nothing ? p["kappa"] : kappa
    eta = eta === nothing ? p["eta"] : eta
    m = rung1p5_e2(; release)
    with(m; ipd = WatershedIPD(; kappa, eta, mask, weights), agis = AGISRobust(n_draws = 2))
end

const CALIB_E4_DIR = joinpath(dirname(dirname(@__DIR__)), "data", "calib", "e4")

"""
    rung1p5_e4(; release = DR3)

E4: [`rung1p5_e2`](@ref) with the N14 contrast veto
([`VetoOnboard`](@ref), `data/calib/e4/veto_fit.json`) around the on-board model.
When `data/calib/e4/sm_fit.json` exists (the on-board parameters refitted on ORB6
with the veto in place, `scripts/fit_e1.jl sm` with `GAIATWIN_VETO=1`), it
replaces the E1 on-board fit. Paper II is held out of both fits.
"""
function rung1p5_e4(; release = DR3)
    m = rung1p5_e2(; release)
    v = JSON.parsefile(joinpath(CALIB_E4_DIR, "veto_fit.json"))
    inner = m.onboard
    smf = joinpath(CALIB_E4_DIR, "sm_fit.json")
    if isfile(smf)
        sm = JSON.parsefile(smf)
        inner = SMResolution(kappa_sm = sm["kappa_sm"], eta_sm = sm["eta_sm"], n_min = sm["n_min"],
                             conflict_al = sm["conflict_al"], conflict_ac = sm["conflict_ac"], field = :full, exact = true)
    end
    with(m; onboard = VetoOnboard(inner = inner, c = v["c"], a = v["a"], w = v["w"], floor = v["floor"]))
end

"""
    rung2_e3b(; release = DR3)

E3b: [`rung2_e3`](@ref) with data-variance weights in the IPD fit
(`WatershedIPD(weights = :data)`). This is the current reference IPD: R1 37/39,
R2 12/16 (see `test/regression/README.md`).
"""
rung2_e3b(; release = DR3) = rung2_e3(; weights = :data, release)

"""
    rung2_ref(; release = DR3)

The current reference configuration: the E3b IPD ([`rung2_e3b`](@ref): per-CCD
noisy windows, watershed masking, data-variance weights) with the E4 on-board
model and N14 contrast veto ([`rung1p5_e4`](@ref)), and the E2 AGIS update.
"""
rung2_ref(; release = DR3) = with(rung2_e3b(; release); onboard = rung1p5_e4(; release).onboard)

"""
    rung2_wc(; centring = OnboardCentring(), release = DR3)

[`rung2_ref`](@ref) with every window (AF, XP, RVS) placed at the simulated
on-board detection rather than on the primary (`OnboardCentring`).
"""
function rung2_wc(; centring = OnboardCentring(), release = DR3)
    m = rung2_ref(; release)
    i = m.ipd
    with(m; ipd = WatershedIPD(kappa = i.kappa, eta = i.eta, n_iter = i.n_iter, mask = i.mask, n_ccd = i.n_ccd,
                               weights = i.weights, centring = centring))
end


"""
    rung2_wfe(; coma = 10.0, sigma_al = 22.5, sigma_ac = 100.0, ac_wing_frac = 0.3, ac_wing_sigma = 400.0,
              kappa = 30.0, eta = nothing, weights = :model, sm_mode = :wfe, …)

[`rung2_ref`](@ref) on the rung-2 optics:
- a 2-D wavefront PSF with an AL asymmetry (`coma`, nm) of opposite sign in the two fields of view, AL FWHM 1.80 px
  at ν_eff = 1.43, and an AC profile with a sharp core (`sigma_ac`) and 30 % of the light in a 400 mas wing;
- a separate single-star template and a maximum-likelihood fit (`weights = :model`; `:data` restores E3b's);
- watershed noise threshold `kappa = 30` (refitted with the AC profile; `rung2_ref` has 14.46), `eta` as `rung2_ref`;
- the sky mapper on the same 2-D PSF at 1.26 × the wavefront error (`sm_mode = :wfe`).
- for a fainter target beside a brighter neighbour, the transit is lost only when the neighbour is inside the
  target's window (`conflict = (1, 2, true)`: within 1 × the AL and 2 × the AC half-width, as DR3's kept-transit
  fractions show); other overlapping windows are truncated. The windows are placed at the on-board detection
  (`centring = OnboardCentring()`; `nothing` centres them on the primary).
- the on-board veto reaches further out for primaries brighter than G 8 (`veto_g_slope = 1.5` mag of effective
  contrast per magnitude): R3 large dG 6/20 to 9/20 with R3 regime 13/13 and R5 27/30 kept.
- a scattered halo holding 5 % of the light (`halo`): with image tables out to 10″ (`table_half = (10000, 10000)`)
  it brings the fainter-star-beside-a-neighbour target W1 from 4/11 to 8/11 and leaves the core targets unchanged.
DR3 scores: see scripts/rung2 and the commit log; twins below 0.1″ over ten seeds with the field of view from the
transit times (coma 10 nm): −0.52 ± 0.06, −0.55 ± 0.05, −0.32 ± 0.02, +0.30 ± 0.02, +0.60 ± 0.02 at 27, 36, 48, 65,
87 mas against DR3's −0.34, −0.34, −0.21, +0.22, +0.54 (rms 0.13 dex; 12 nm gives 0.14, 8 nm 0.20).
The AC profile and `kappa` were chosen
from a 32-setting fit whose optimum is broad (scripts/rung2/fir_acfit). The earlier default is
`rung2_wfe(sigma_ac = 322.0, ac_wing_frac = 0.0, kappa = 14.46)`. BP/RP and RVS still use the separable stand-in.
Reference-SBC runs pinned to commit 5231fe3 use that commit's defaults, not these.
"""
function rung2_wfe(; coma = 10.0, sigma_al = 22.5, wfe = WFE(coma_al = coma), weights::Symbol = :model, release = DR3,
                   sigma_ac = 100.0, ac_rate = 0.0, kappa = 30.0, eta = nothing, sm_mode::Symbol = :wfe,
                   ccd_defocus = 0.0, ccd_coma = 0.0, row_defocus = 0.0, row_coma = 0.0, n_rows = 1,
                   ac_wing_frac = 0.3, ac_wing_sigma = 400.0, time_defocus = 0.0, template = nothing, halo = 0.05, effects = nothing,
                   table_half = (1800.0, 3600.0), conflict = (1.0, 2.0, true), centring = OnboardCentring(),
                   veto_g_slope = 1.5, veto_g_ref = 8.0, sm_conflict_ac = 515.0)
    m = rung2_ref(; release)
    i = m.ipd
    ipd = WatershedIPD(; Dict{Symbol,Any}(f => getfield(i, f) for f in fieldnames(typeof(i)))..., weights,
                       kappa = kappa === nothing ? i.kappa : kappa, eta = eta === nothing ? i.eta : eta,
                       conflict_al = conflict[1], conflict_ac = conflict[2], truncate = conflict[3],
                       centring = centring)
    v = m.onboard
    # Across-scan conflict distance of the on-board detection: a companion closer than this across scan (and closer
    # than conflict_al along scan) gets no window of its own. rung2_ref has 736 mas. 515 mas (x 0.7) is the fit of
    # 2026-11-18 to R3 (Paper II 50 % separation) and R5 together: equal pairs split at 0.598" against DR3 0.600"
    # (was 0.794"), R3 regime sum d/tol 8.4 -> 2.4, R5 27/30 -> 29/30; the large-contrast bins move 40.8 -> 41.9.
    # `sm_conflict_ac = nothing` keeps rung2_ref's value. (scripts/rung2/sm_conflict_scan.jl)
    inner = v isa VetoOnboard ? v.inner : nothing
    if inner isa SMResolution && sm_conflict_ac !== nothing
        inner = SMResolution(; Dict{Symbol,Any}(f => getfield(inner, f) for f in fieldnames(SMResolution))..., conflict_ac = sm_conflict_ac)
    end
    onboard = v isa VetoOnboard ? VetoOnboard(inner = inner, c = v.c, a = v.a, w = v.w, floor = v.floor,
                                              g_slope = veto_g_slope, g_ref = veto_g_ref) : v
    with(m; onboard, optics = WFEOptics(; wfe, sigma_al, sigma_ac = sigma_ac === nothing ? m.optics.sigma_ac : sigma_ac, ac_rate, sm = m.optics, sm_mode,
                              ccd_defocus, ccd_coma, row_defocus, row_coma, n_rows, ac_wing_frac, ac_wing_sigma,
                              time_defocus, template, halo, effects, table_half), ipd)
end
