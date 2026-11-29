# Simulated test sets

GaiaTwin's main application so far is a held-out test set for orbit-fitting pipelines working on Gaia DR4: real Gaia
DR3 stars within 100 pc, given companion systems drawn from a population model, simulated with the image-level model to
DR4-like products, with the truth kept separately. The generator is in `scripts/testset/`.

For each of about 2000 hosts:

1. **Truth.** Companions (stars, brown dwarfs, planets, white dwarfs) drawn from the population model for the host's
   mass, with orbits; masses, temperatures and photometry from stellar and substellar evolution grids.
2. **Transits.** The host's transits over the DR4 period, each with its time, field of view, scan angle and parallax
   factor.
3. **Windows.** The host's windows with every luminous source whose light reaches them (its companions and every real
   DR3 source of the field), each imaged with its own spectrum.
4. **Source creation.** For every luminous source, per transit, whether the on-board and on-ground processing would
   detect it as a separate source; those detected often enough become catalogue sources, simulated in turn as targets
   with their own windows, AGIS solution and photometry.
5. **Released products.** Epoch astrometry (per-CCD centroids and errors, flags, DR4 multi-peak flag), the AGIS
   solution and its statistics, epoch and mean photometry, and, for G_RVS ≤ 14, RVS epochs with per-transit fates and
   radial velocities.

The versions:

- **v1**: the first complete set, with field sources treated as light in the host's windows.
- **v2**: every field source simulated as a target of its own; no limit on the number of sources imaged per window;
  the DR4 per-transit multi-peak flag; the RVS window model with per-neighbour fates; cones sized from observables
  only; evolution grids for ultracool dwarfs and white dwarfs.
- **v3** (in preparation for DR4's scanning law): host transits from the commanded attitude and the release's gap
  list; sources from the other field of view in the AF, XP and RVS windows; window conflicts, truncation and gates from
  the full-sky G < 13 catalogue; micro-clanks in the centroids, shared between co-temporal sources. Every new column
  (time at Gaia, CCD row, `ccd_acq_flags`, other-field-of-view detections) has its truth counterpart.

Each test set's own README documents its population model, host selection, seeds, realised mix and how to read it.
