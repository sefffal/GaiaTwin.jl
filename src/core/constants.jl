# Instrument constants shared by every rung.

const PIX_AL = 58.933            # mas, AF pixel along scan (10 µm)
const PIX_AC = 176.8             # mas, AF pixel across scan (30 µm)
const T_CCD = 4.4167             # s, ungated TDI integration of one AF CCD (4494 lines × 0.9828 ms)
const ZP_G = 25.6874             # G-band zero point, e⁻ s⁻¹ (Riello+2021 Table 3)
const D_AL, D_AC = 1.45, 0.50    # m, rectangular pupil
const MAS_PER_RAD = 180 / π * 3600e3
const HALO_X0_AL, HALO_X0_AC = 300.0, 870.0   # mas, rung-1 Lorentzian halo scales
const N_AF = 9                   # AF CCDs per FoV transit (row 4 has 8; ignored)

# Rung-1 G-band throughput: Gaussian weights over 0.40–1.00 µm (13 points).
# Only shapes the PSF wings; the core width is set by the blur. Rung 2 replaces
# this with the EDR3 passband × the component SED.
const RUNG1_LAM = collect(range(0.40, 1.00; length = 13))   # µm
const RUNG1_WLAM = let w = exp.(-0.5 .* ((RUNG1_LAM .- 0.66) ./ 0.17) .^ 2)
    w ./ sum(w)
end
