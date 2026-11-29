# Empirical per-transit centroid-response model error (GaiaTempest principle 0:
# best physics where reliable, calibrate the rest). Calibrated on the DR3 UEVA
# residuals of rung2_ref by scripts/sigma_c_calib.jl, scripts/sigma_c_fit.jl and
# scripts/sigma_c_floor_test.jl. Per-transit AL error, shared by
# the transit's CCDs:
#     δ_t ~ N(0, (σ_c ρ_AL,t)² + f²),   σ_c = (a0 + a1 min(ΔG, 2.5)) c_frac,
# with c_frac the E1 centroid response (offset from the primary / ρ_AL) and f a
# CONSTANT floor in mas. v1 had the floor inside σ_c (b ρ_AL, ≈ 0.9 mas at
# 0.5″); the residuals do not support that: with the bins where the model
# already exceeds DR3 included, the ρ_AL ≥ 150 mas data need no floor
# (Δχ² < 1), and b ≤ 0.001 / f ≤ 0.35 mas at 95 %. Valid for G < 13 (WC0
# windows), ρ ≲ 0.65″, ΔG ≤ 4. Bootstrap 16–84 %: a0 0.035–0.055, a1 0.018–0.043.

const SIGMA_C_V2 = (; a0 = 0.0475, a1 = 0.0275, f_mas = 0.075, f_mas_95 = 0.35)

"""
    sigma_c(c_frac, dG; p = SIGMA_C_V2)

Calibrated fractional centroid-response error: the response part of the
per-transit AL model error is `sigma_c * |ρ_AL|` (mas). `c_frac` is the E1
response at that transit's (ρ_AL, ΔG). It vanishes with c_frac, i.e. once the
IPD is locked on the primary.
"""
sigma_c(c_frac, dG; p = SIGMA_C_V2) = (p.a0 + p.a1 * min(dG, 2.5)) * c_frac

"""
    sigma_transit(c_frac, dG, rho_al; p = SIGMA_C_V2)

Total per-transit AL model error (mas): √((σ_c ρ_AL)² + f²), with the constant
floor `p.f_mas` (best fit 0.075 mas, 95 % upper limit `p.f_mas_95` = 0.35 mas).
"""
sigma_transit(c_frac, dG, rho_al; p = SIGMA_C_V2) = hypot(sigma_c(c_frac, dG; p) * rho_al, p.f_mas)
