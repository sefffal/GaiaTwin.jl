"""
    GaiaTwin

Reference forward model ("digital twin") of Gaia: a transit-level generative
simulator of how Gaia observed a source and how DPAC reduced it.

The model is a chain of layers (scene → optics → detector → on-board → IPD →
AGIS → release). Each layer has one abstract type, and each fidelity rung is a
concrete subtype, so a [`TwinModel`](@ref) is fully described by its type
parameters plus a [`Release`](@ref). This version implements

- rung 0: photocentre + Gaussian noise (epochalypse), and
- rung 1: the port of GaiaTempest `fwdmodel/gaiawin.py` (DR3-calibrated close-pair
  simulator), kept as a frozen parity fixture.
"""
module GaiaTwin

using LinearAlgebra
using Random
using SpecialFunctions: erfc, gamma_inc
import JSON

include("core/constants.jl")
include("core/util.jl")
include("core/release.jl")
include("core/transits.jl")
include("core/layers.jl")
include("core/rng.jl")
include("attitude/scanlaw.jl")

include("scene/pair.jl")
include("scene/mist.jl")
include("scene/universe.jl")
include("optics/separable_psf.jl")
include("optics/wfe_psf.jl")
include("detector/gatecap.jl")
include("detector/ccd_effects.jl")
include("onboard/windows.jl")
include("onboard/prominence.jl")
include("onboard/sm_resolution.jl")
include("onboard/veto.jl")
include("onboard/centring.jl")
include("ipd/photocentre.jl")
include("ipd/single_psf.jl")
include("ipd/multipeak.jl")
include("ipd/watershed.jl")
include("ipd/watershed2d.jl")
include("agis/source_update.jl")
include("agis/robust.jl")
include("release/dr3.jl")
include("release/dr4.jl")
include("photometry/xp.jl")
include("photometry/epoch.jl")
include("rvs/library.jl")
include("rvs/epoch.jl")
include("rvs/fates.jl")
include("rvs/blend.jl")
include("release/epoch_image.jl")

include("scene/window_sources.jl")
include("attitude/clanks.jl")
include("ladder.jl")
include("calibration/v1.jl")
include("calibration/sigma_c.jl")

export CommandedScanLaw, Attitude, attitude, TransitGeometry, transit_geometry, scan_transits, column_offsets, focal_offset, other_fov_direction, ccd_row, field_angles, scan_angle, aberrate, unaberrate, radec_vec, mjd_to_scanlaw
export SkyUniverse, gaia_universe, synthetic_universe, GaiaCounts, count_density, synthetic_sky, cone_query, source_direction, WindowScene, window_scene, strip_scene, ccd_sources
export MicroClanks, AttitudeNoise, attitude_residual, ccd_attitude_residuals, attitude_monitor, clank_block
export Release, DR3, Transits, design5, t_yr, project_al, fov_from_times
export TwinModel, rung0, rung1, simulate, aggregate, observe
export PairScene, relative_position, mlr_q
export SeparablePSF, PointSourceOptics, GateCapDetector, AFWindows
export IdealOnboard, SMResolution, Photocentre, SinglePSFBlend
export VPUThreshold, vpu_detect_prob, onboard_detect_prob, sm_local_resolve_prob
export NoMultipeak, ProminenceMultipeak, PlainWLS, MinRatioDownweight
export ueva_single, ueva_observed, ndtr, rung1_v1, with
export rung1p5, rung1p5_e1, GateTableDetector, FlightAFWindows
export AGISRobust, agis_weight, transit_fates, rung1p5_e2
export WatershedIPD, ccd_observations, rung2_e3, rung2_e3b, rung2_ref
export VetoOnboard, veto_survival, rung1p5_e4, OnboardCentring, window_centres, rung2_wc
export rvs_fates, rvs_transit_fates, RVS_FATE_CAUSES, rv_published_prob, broaden, composite_pixels, dr4_epoch_spectrum, sb2_fit, sb2_detected, blend_rv_offset, vbroad_fit
export RVSLibrary, RVSInstrument, rvs_source, rvs_ac_cum, rvs_epochs, rv_statistics, orbit_rv, grvs_from_g_rp, ccf_rv
export sigma_c, sigma_transit, SIGMA_C_V2
export epoch_photometry, phot_floor, epoch_images, centroid_scatter
export DPACTemplate, OpticsVariation, CCDEffects, rung2_wfe
export WFE, WFEOptics, PSF2D, psf2d, lsf_moments, sed_weights, sed_source, extinction_curve, chromatic_coeff, nu_eff, blend_nu_eff, teff_of_nu, mirror_al
export decode_transit_id, transit_id_range, dr4_epoch_astrometry, fov_transits, transit_quality, dr4_windows, dr4_rvs_epochs, dr4_rvs_spectra, rvs_usable
export pair_photometry, ms_colour_mags, XPWindows, xp_fraction, release_photometry, cstar_baseline, sigma_cstar

end
