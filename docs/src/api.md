# API reference

```@meta
CurrentModule = GaiaTwin
```

```@docs
GaiaTwin
```

## Models and simulation

```@docs
TwinModel
with
simulate
aggregate
observe
transit_fates
rung0
rung1
rung1_v1
rung1p5
rung1p5_e1
rung1p5_e2
rung1p5_e4
rung2_e3
rung2_e3b
rung2_ref
rung2_wc
rung2_wfe
```

## Sources and the universe

```@docs
PairScene
relative_position
mlr_q
pair_photometry
ms_colour_mags
SkyUniverse
gaia_universe
synthetic_universe
synthetic_sky
GaiaCounts
count_density
cone_query
source_direction
```

## Scanning law and attitude

```@docs
Transits
Release
design5
project_al
fov_from_times
CommandedScanLaw
Attitude
attitude
TransitGeometry
transit_geometry
scan_transits
column_offsets
focal_offset
other_fov_direction
ccd_row
field_angles
scan_angle
aberrate
unaberrate
radec_vec
MicroClanks
AttitudeNoise
attitude_residual
ccd_attitude_residuals
attitude_monitor
```

## Other sources in the windows

```@docs
WindowScene
window_scene
strip_scene
ccd_sources
```

## Optics

```@docs
SeparablePSF
PointSourceOptics
WFE
WFEOptics
DPACTemplate
OpticsVariation
PSF2D
psf2d
lsf_moments
sed_weights
sed_source
extinction_curve
chromatic_coeff
nu_eff
blend_nu_eff
teff_of_nu
mirror_al
```

## Detector, windows and on-board processing

```@docs
GateCapDetector
GateTableDetector
CCDEffects
AFWindows
FlightAFWindows
IdealOnboard
SMResolution
VPUThreshold
vpu_detect_prob
onboard_detect_prob
sm_local_resolve_prob
VetoOnboard
veto_survival
OnboardCentring
```

## Image parameter determination and AGIS

```@docs
Photocentre
SinglePSFBlend
WatershedIPD
ccd_observations
NoMultipeak
ProminenceMultipeak
PlainWLS
MinRatioDownweight
AGISRobust
agis_weight
ueva_single
ueva_observed
ndtr
sigma_c
sigma_transit
```

## Photometry

```@docs
XPWindows
xp_fraction
release_photometry
cstar_baseline
sigma_cstar
epoch_photometry
phot_floor
epoch_images
centroid_scatter
```

## RVS

```@docs
RVSLibrary
RVSInstrument
rvs_source
rvs_ac_cum
rvs_epochs
rv_statistics
orbit_rv
grvs_from_g_rp
ccf_rv
rvs_fates
rvs_transit_fates
RVS_FATE_CAUSES
rv_published_prob
broaden
composite_pixels
dr4_epoch_spectrum
sb2_fit
sb2_detected
blend_rv_offset
vbroad_fit
```

## Gaia DR4 data model

```@docs
decode_transit_id
transit_id_range
dr4_epoch_astrometry
fov_transits
transit_quality
dr4_windows
dr4_rvs_epochs
dr4_rvs_spectra
rvs_usable
```
