#!/usr/bin/env python3
"""Fetch a PHOENIX-ACES HiRes subset (Husser et al. 2013, 2013A&A...553A...6H) cut
to the RVS window, for the RVS spectrum rung.

Grid: [Fe/H] = 0 (matches the MIST scene), alpha = 0, log g in {4.0, 4.5, 5.0},
Teff 2800-7000 K in 100 K steps and 7200-10000 K in 200 K steps. Each 6 MB
spectrum is downloaded to a temporary file, cut to 840-880 nm (vacuum
wavelengths as distributed), stored as float32 .npy, and the full file deleted.

Usage: python3 fetch_phoenix.py <out dir> [manifest.tsv] [--giants]
--giants adds log g 2.0, 2.5, 3.0, 3.5 for Teff 3500-6000 K (100 K steps), for
the K/G giants common among bright Hipparcos stars.
Writes <out>/wave_840_880nm.npy, <out>/lte<T>-<g>-0.0_840_880nm.npy, <out>/README.md,
and a sha256 manifest (default <out>/MANIFEST.tsv) that is copied into the repo.
"""
import hashlib, io, os, sys, time, urllib.request
import numpy as np
from astropy.io import fits

GIANTS = "--giants" in sys.argv
args = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = args[0]
MAN = args[1] if len(args) > 1 else os.path.join(OUT, "MANIFEST.tsv")
BASE = "https://ftp.gwdg.de/pub/misc/phoenix/HiResFITS"
LO, HI = 8400.0, 8800.0                                    # Angstrom
os.makedirs(OUT, exist_ok=True)


def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(5 * (k + 1))
    raise err


wave = fits.getdata(io.BytesIO(get(f"{BASE}/WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")))
sel = (wave >= LO) & (wave <= HI)
np.save(os.path.join(OUT, "wave_840_880nm.npy"), wave[sel].astype(np.float64))
teffs = list(range(2800, 7001, 100)) + list(range(7200, 10001, 200))
grid = [(T, g) for T in teffs for g in ("4.00", "4.50", "5.00")]
if GIANTS:
    grid += [(T, g) for T in range(3500, 6001, 100) for g in ("2.00", "2.50", "3.00", "3.50")]
done = 0
for T, g in grid:
    if True:
        name = f"lte{T:05d}-{g}-0.0"
        path = os.path.join(OUT, f"{name}_840_880nm.npy")
        if os.path.exists(path):
            done += 1; continue
        url = f"{BASE}/PHOENIX-ACES-AGSS-COND-2011/Z-0.0/{name}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"
        try:
            flux = fits.getdata(io.BytesIO(get(url)))
        except Exception as e:  # noqa: BLE001
            print("missing", name, e, flush=True); continue
        np.save(path, flux[sel].astype(np.float32))
        done += 1
        if done % 20 == 0:
            print(done, "spectra", flush=True)
with open(MAN, "w") as m:
    for f in sorted(os.listdir(OUT)):
        if f.endswith(".npy"):
            m.write(f"{f}\t{hashlib.sha256(open(os.path.join(OUT, f), 'rb').read()).hexdigest()}\n")
open(os.path.join(OUT, "README.md"), "w").write(f"""# PHOENIX-ACES HiRes, RVS window subset

Source: Husser et al. 2013, A&A 553, A6 (2013A&A...553A...6H); {BASE}
(PHOENIX-ACES-AGSS-COND-2011, Z-0.0, alpha 0). Fetched by GaiaTwin
scripts/spectral/fetch_phoenix.py. Wavelengths {LO}-{HI} A (vacuum, as
distributed); flux in erg/s/cm^2/cm, float32. Grid: Teff 2800-7000 K (100 K),
7200-10000 K (200 K); log g 4.0, 4.5, 5.0; plus (giants) Teff 3500-6000 K
(100 K) at log g 2.0, 2.5, 3.0, 3.5. Checksums: MANIFEST.tsv.
""")
print("done:", done, "spectra")
