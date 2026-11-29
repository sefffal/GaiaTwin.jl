# fir bundle: across-scan profile fit of GaiaTwin `rung2_wfe`

**What.** 32 settings of five numbers (AC core width, wing fraction, wing width, and the two watershed
thresholds kappa and eta) scored against four DR3 targets on the full regression samples: R1 (multi-peak
fraction), R2 (astrometric excess: regime bins and twins below 0.1 arcsec), R4 (fraction of observations AGIS
rejects) and P1 (per-CCD G scatter). Design: `design.csv` (rows 1-2 are hand-picked reference points, 3-32 a
Latin hypercube: core 60-160 mas, wing fraction 0.1-0.5, wing width 250-600 mas, kappa 15-45, eta 0.004-0.03).

**Why.** DR3 needs an across-scan image with a sharp core and extended wings (scripts/rung2/just_resolved.jl);
one hand-picked setting already improves the brightness scatter at 0.4-0.7 arcsec by 0.4-0.7 dex without
hurting the astrometry targets. This fit sets the default.

**Cost.** One core, 20 min and under 2 GB per point (measured on ARC): 32 points = about 11 core-hours.
`submit.sh` asks for 1 core, 8 GB, 1 h per array task.

**Code.** sefffal/GaiaTwin.jl, branch `rung2-optics`, the commit that adds this file (see `git log -1`).
Julia 1.12.1 with `scripts/Project.toml`; `scripts/Manifest.toml` is gitignored, so instantiate on fir
(`julia +1.12.1 --project=scripts -e 'using Pkg; Pkg.instantiate()'`; the GaiaTwin source is `path = ".."`).

**Data.** The regression-data directory, 438 MB, all of it:
`$GAIATWIN_PROJECT/gaia/GaiaTwin-regression-data/` (rsync to fir; includes `component_parallax.csv`).
The runs use equal spectra (`GAIATWIN_EQUAL_SED=1`, set by `submit.sh`), so the PHOENIX table and passbands are
not needed.

**Run.**
```
export GT_ROOT=<checkout> GAIATWIN_DATA=<regression data> OUT=<output dir> JULIA_CHANNEL=+1.12.6
sbatch --account=<account> --array=1 scripts/rung2/fir_acfit/submit.sh      # trial: compare with the reference below
sbatch --account=<account> --array=2-32 scripts/rung2/fir_acfit/submit.sh   # then the rest
```

**Trial reference.** Point 2 on ARC (2026-11-15): R1 35/39, R2 regime 13/16, twins 5/5 with median -0.227,
P1 9/31, 20.0 min. Point 1 (kappa 14.46) gave R1 28/39, R2 regime 13/16, twins 5/5 (-0.227), P1 8/31. Seeds are
fixed by the source ids.

**Trial pass criterion.** The reference was made with Julia 1.12.1 on ARC; fir runs 1.12.6 on different CPUs.
- Identical counts, or any count off by one bin with the twins median within 0.02 of the reference: pass.
  (The PSF tables come from a BLAS matrix product, so last-bit differences between CPUs can move a bin that
  sits on its tolerance.)
- Larger differences that stay within the seed scatter (R1 and P1 within 3 bins, R2 regime within 2, twins
  5/5 or 4/5 with the median within 0.15): the random streams differ between the Julia versions. The run is
  still valid, because all 32 points are compared with each other on the same version. Go ahead and tell the
  GaiaTwin thread.
- Anything beyond that, or an error: stop.

**Output.** `$OUT/point_NNN.csv` (one summary row) and `$OUT/rows_NNN.csv` (every bin). Please rsync `$OUT` back to
`$GAIATWIN_PROJECT/gaia/GaiaTwin-faint-twins-20261114/rung2/acfit_fir/`.
