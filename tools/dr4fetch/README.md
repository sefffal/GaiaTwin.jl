# dr4fetch: day-one retrieval of Gaia epoch products

`gaia_fetch.py` pulls the per-source epoch products of a target list from the
Gaia archive: DataLink products (epoch astrometry, epoch images, RVS epoch
spectra and parameters, CCD photometry, NSS epoch flags, …) and the per-source
TAP-only tables (`rvs_transit_description`, `spurious_signal`, …). It is built
for the first weeks after DR4 (2026-12-02), when the archive will be loaded:
it is resumable, throttled and strictly targeted.

The Julia side, `src/release/dr4.jl`, reads the resulting Arrow files into
GaiaTwin's per-transit structures (`dr4_epoch_astrometry`, `fov_transits`,
`transit_quality`, `dr4_windows`, `dr4_rvs_epochs`, `dr4_rvs_spectra`).

Requirements: Python ≥ 3.9 with `astropy` and `pyarrow` (both on ARC).
Everything else is the standard library.

## Usage

```bash
F=tools/dr4fetch/gaia_fetch.py
# 1. targets: any CSV with a source_id column (ids are read as text, never float)
# 2. plan: look up the has_* availability flags, create the manifest, print a budget
python3 $F plan  --root $STORE --release DR4 --targets targets.csv \
    --products EPOCH_ASTROMETRY,EPOCH_PARAMETERS_RVS_SINGLE,EPOCH_PARAMETERS_RVS_DOUBLE,EPOCH_SPECTRUM_RVS
# 3. fetch (re-run as often as needed; it resumes)
python3 $F fetch --root $STORE --release DR4 --batch 100 --min-interval 2
# 4. TAP-only per-source tables
python3 $F tap   --root $STORE --release DR4 --targets targets.csv --table rvs_transit_description
# 5. progress
python3 $F status --root $STORE
```

On release day check two guesses and override them if wrong:
`--tap-schema` (assumed `gaiadr4`) and `--release-string` (assumed `Gaia DR4`).
`--datalink-url`/`--tap-url` point the tool at a partner data centre (CDS,
ARI, AIP, ASDC, Flatiron) if ESA is saturated.

`EPOCH_IMAGE` is refused unless `--allow-epoch-image` is given, and should
always run with `--byte-budget`. Use it for flagged subsets only.

### What "resumable" means here

`$STORE/manifest.sqlite` has one row per (release, product, source):
`pending → done | empty | absent | failed`. `absent` means the availability
flag says the product does not exist for that source (no request is made);
`empty` means it was requested and nothing came back. A batch interrupted by a
kill stays `pending` and is retried; `failed` is retried up to
`--max-attempts`. Files are written to `*.part` and renamed, so a partial file
never looks complete. Raw responses are kept gzipped under `raw/` with their
sha256 in the manifest (drop them with `--no-raw` once the Arrow files are
trusted); parsed tables are Arrow IPC (zstd) under `arrow/<release>/<product>/`,
one file per batch of ~100 sources, which keeps file counts low on
inode-capped filesystems (tri `/scratch`).

### Throttling

One request at a time; `--min-interval` seconds between requests (default 2);
exponential back-off with jitter on 408/429/5xx and network errors, honouring
`Retry-After`; the batch size halves after a failure and doubles back after
three successes. A 400/404 halves the batch to isolate a bad id. The tool has
already met the archive's `503 Server overloaded: … maximum number of
synchronous queued jobs (150) reached` on DR3 and rode it out.

### Co-temporal queries

`cotemporal` takes transit ids (e.g. from a fetched epoch-astrometry file) and
returns every on-board detection within ±`--window` seconds from
`onboard_detection_af_xp`, both fields of view. `transit_id` carries the AF1
OBMT in its high bits, so a time window is a single `BETWEEN` on the key. The
default ±0.05 s covers an AF or XP window crossing, which is what the
other-FoV coincidence test needs (same row, |ΔAC| ≲ 20 px, |Δt| ≲ 20 ms).
The same-FoV anomaly rate wants ±0.5 s and should be run only for flagged
transits: the table holds ~900 detections per second of mission.

## DR3 test (2026-11-05)

Run against the live DR3 archive with seven targets (three RVS stars, Gaia
BH3, HD 114762, RR Lyr, Proxima) plus a bogus id:
- `plan` read the has_* flags by TAP (after a 503 retry) and marked 3/7
  `absent` for EPOCH_PHOTOMETRY and 4/7 for RVS.
- `fetch` downloaded EPOCH_PHOTOMETRY, RVS, XP_SAMPLED and XP_CONTINUOUS in
  batches of 3; the bogus id came back `empty`.
- A `fetch` killed after 6 s resumed with no duplicate and no loss
  (`done 4, empty 2`).
- `tap --table vari_epoch_radial_velocity` found RR Lyr's epoch RVs.
- DATAMODEL_GAIA is the only working structure: the archive now rejects
  `INDIVIDUAL`/`RAW` ("deprecated - use DATAMODEL_GAIA").
- `convert` of the DR4 prerelease VOTable gave 1,008 transits × 37 columns
  with list columns at their native widths (float32 errors, int16 flags).

## Storage plan

Per-source sizes, from the DR4 volumes and row counts
(cosmos.esa.int/web/gaia/dr4, 2026-09-14) and the prerelease (84 transits per
source on average, 1.2 kB per transit as VOTable, 0.6 kB as Arrow):

| product | per source (raw VOTable) | 130k targets | default |
|---|---|---|---|
| EPOCH_ASTROMETRY | ~100 kB | ~13 GB | yes |
| EPOCH_PARAMETERS_RVS_SINGLE + DOUBLE | ~3 kB | ~0.4 GB | yes |
| rvs_transit_description (TAP) | ~2 kB | ~0.3 GB | yes |
| EPOCH_SPECTRUM_RVS | ~10 kB per RVS transit, ~0.6 MB per bright star | ~80 GB | yes (`--no-raw` halves it) |
| EPOCH_PHOTOMETRY_CCD | ~20 kB | ~2.6 GB | yes |
| EPOCH_FLAGS_NSS, XP crowding | ~1–2 kB | < 0.5 GB | yes |
| EPOCH_IMAGE | ~1.1 MB at G < 13 (2-D windows), ~0.1 MB fainter | ~140 GB | **no**, flagged subsets |
| EPOCH_SPECTRUM_XP | ~60 kB | ~8 GB | no |

130k ≈ the union of the G23H, NEARBY, TOI and YOUNG samples. Without epoch
images the whole union fits in ~100 GB of Arrow plus raw. Suggested root:
`$GAIATWIN_PROJECT/gaia/dr4-epoch/` (one store per release,
products as subdirectories), with a single writer per store: SQLite in WAL
mode is fine on a POSIX mount with one process, not with several.
