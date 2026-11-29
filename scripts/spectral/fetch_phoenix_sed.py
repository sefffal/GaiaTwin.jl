#!/usr/bin/env python3
"""Fetch PHOENIX-ACES HiRes spectra (Husser et al. 2013) and store them as coarse full-range
SEDs for the optics layer (passband x component SED).

Each 6 MB spectrum is downloaded, averaged into 5 nm bins over 300-1100 nm (flux density
per unit wavelength, erg/s/cm^2/cm, vacuum wavelengths) and the full file is dropped.
Grid: [Fe/H] = 0; dwarfs log g 4.5, Teff 2800-7000 K (200 K) and 7400-10000 K (400 K, then
9000, 10000); giants log g 2.5, Teff 3500-6000 K (500 K).

Usage: python3 fetch_phoenix_sed.py <out dir>
Writes <out>/phoenix_sed_5nm.npz (lam_nm, teff, logg, flux[n_spec, n_bin]) and README_sed.md.
"""
import io, os, sys, time, urllib.request
import numpy as np
from astropy.io import fits

OUT = sys.argv[1]
BASE = "https://ftp.gwdg.de/pub/misc/phoenix/HiResFITS"
os.makedirs(OUT, exist_ok=True)


def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(5 * (k + 1))
    raise err


wave = fits.getdata(io.BytesIO(get(f"{BASE}/WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")))   # Angstrom
edges = np.arange(3000.0, 11000.1, 50.0)
idx = np.digitize(wave, edges) - 1
ok = (idx >= 0) & (idx < len(edges) - 1)
dw = np.gradient(wave)
grid = [(T, "4.50") for T in list(range(2800, 7001, 200)) + [7400, 7800, 8200, 8600, 9000, 10000]]
grid += [(T, "2.50") for T in range(3500, 6001, 500)]
rows = []
for T, g in grid:
    name = f"lte{T:05d}-{g}-0.0"
    url = f"{BASE}/PHOENIX-ACES-AGSS-COND-2011/Z-0.0/{name}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"
    try:
        flux = fits.getdata(io.BytesIO(get(url))).astype(np.float64)
    except Exception as e:  # noqa: BLE001
        print("missing", name, e, flush=True); continue
    num = np.bincount(idx[ok], weights=(flux * dw)[ok], minlength=len(edges) - 1)
    den = np.bincount(idx[ok], weights=dw[ok], minlength=len(edges) - 1)
    rows.append((T, float(g), num / den))
    print(name, flush=True)
np.savez(os.path.join(OUT, "phoenix_sed_5nm.npz"), lam_nm=(edges[:-1] + edges[1:]) / 20.0,
         teff=np.array([r[0] for r in rows], float), logg=np.array([r[1] for r in rows]), flux=np.array([r[2] for r in rows]))
open(os.path.join(OUT, "README_sed.md"), "w").write(f"""# PHOENIX-ACES HiRes, coarse full-range SEDs

Source: Husser et al. 2013, A&A 553, A6; {BASE} (PHOENIX-ACES-AGSS-COND-2011, Z-0.0).
Fetched by GaiaTwin scripts/spectral/fetch_phoenix_sed.py. 5 nm bins, 300-1100 nm, vacuum;
mean flux density per unit wavelength (erg/s/cm^2/cm). {len(rows)} spectra.
""")
print("done:", len(rows), "spectra")
