# 6. Other sources in the window

A window contains light from more than the target and its companions. Gaia's two telescopes image two patches of
sky, 106.5° apart, onto the same CCDs, so a source in the other field of view can fall into the target's window; and a
bright star anywhere on the same CCD lines changes how the target is read out. GaiaTwin computes both from the
attitude and a [source universe](sources.md#The-source-universe).

## Mapping the other field of view

For each transit, the direction in the other field of view that lands on the target's position is the target's
direction rotated by ∓Γ about the spin axis, with ζ shifted by ±0.12278° ([`other_fov_direction`](@ref)). A
universe source near that direction lands near the target's window. [`column_offsets`](@ref) gives its focal-plane
offset from the target at the moment the target crosses each CCD column.

The two fields of view drift across scan at different rates (each up to ±0.18″ s⁻¹; their difference is 0.20, 0.27
and 0.29″ s⁻¹ at the 50th, 90th and 99th percentiles), so an other-field-of-view source moves about 1″ (5–8 AC pixels)
across scan per AF CCD relative to the window, 8–11″ over the astrometric field. A given source therefore touches a
2.1″-wide window in only two or three of the nine CCDs. Along scan the relative drift is below 10 mas per CCD.

[`window_scene`](@ref) collects, for every transit of a target, the universe sources whose light can reach its windows
at some AF CCD, with their per-CCD offsets, their own across-scan smear, and whether they have an on-board window of
their own (drawn with their detection probability). [`ccd_sources`](@ref) passes them to [`simulate`](@ref).

![Real other-FoV sources crossing a G = 14.8 star's windows; a controlled source drifting across one transit's nine CCDs; the effect on each transit centroid](../assets/figures/crowding_windows.png)

## What a source in the window does

- **Light.** Each source is imaged through its own telescope (its wavefront, with the mirrored chromatic asymmetry),
  with its own spectrum and smear, and added to the window. It is not part of the system's photocentre, so whatever it
  does to the centroid is a bias.
- **Window conflicts.** A brighter source with its own window takes priority. If it overlaps the target's window
  fully (within the conflict distance along and across scan), the target loses its window on that CCD: DR4
  `ccd_acq_flags` bit 7, "window missing". A partial overlap truncates a 1-D window (bit 4, "samples eliminated"); AF1
  and 2-D windows are never truncated. A transit's centroid averages the CCDs that kept their windows.
- **Gates.** A star bright enough to activate a gate gates every window on the same TDI lines of that CCD, from either
  field of view: the target's integration on that CCD drops to the gate's lines, with the loss of signal that implies
  (flagged here with bit 2).
- **XP and RVS.** [`strip_scene`](@ref) applies the same mapping to the BP/RP columns and to the RVS columns. The RVS
  window takes a neighbour's dispersed spectrum from up to about 66″ along scan, an area some hundred times the AF
  window's, so for targets with G_RVS ≲ 14 the other field of view is the most common RVS contaminant (see
  [photometry and spectra](spectra.md)).

Panel b isolates the mechanisms on one transit. A source 1.5 mag fainter than the target, 250 mas along scan, drifts
from −4.4″ to +4.4″ across scan over the nine CCDs. At the edges of the window (CCDs 4 and 6) little of its light is
inside, too little to be segmented as a second peak, and it pulls the fitted centroid by 2–4 mas; centred (CCD 5), it
is recognised as a second peak and masked, and the pull is smaller. A brighter source without a window of its own acts
in the same way; with its own window it takes the target's window on the three CCDs it overlaps.

Panel c shows how rare this is for an ordinary star at moderate latitude: 8 of the star's 103 transits have an
other-field-of-view source within reach, one centroid moves by 0.1 mas, and no window is lost. Rough rates for a
sky-average density of 44 000 sources per square degree: about 4 % of a G = 16 star's transits meet some
other-field-of-view source, and about 0.2 % of a G = 10 star's meet one with ΔG < 5; both are some twenty times higher
towards the bulge. Gates from other stars affect about 1 % of a faint star's CCD observations.

!!! note "Simplification"
    Parallax displacements of universe sources are left out (a few mas against a 1″-per-CCD drift). A source's own
    on-board window is drawn from its detection probability without simulating the on-board resource limits that
    decide conflicts in crowded fields.
