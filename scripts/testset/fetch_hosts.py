#!/usr/bin/env python3
"""Host candidates for the DR4 test set: every Gaia DR3 source within 100 pc in a seeded random set of HEALPix
level-6 pixels (an unbiased sample of the 100 pc population; the 100 pc stars are isotropic to a good approximation).

    python3 -I fetch_hosts.py <out.csv> [n_pixels=420] [seed=20261126]

Selection (DR3): parallax > 10 mas, parallax_over_error > 5, G < 20.5 (the GCNS-like quality cut; the ESA archive and
CDS were offline on 2026-11-26, so GCNS itself could not be used). Queries the Heidelberg ARI TAP mirror with
source-id ranges (the level-6 pixel of a source is source_id >> 47), which use the primary-key index.
"""
import sys, csv, io, time, urllib.parse, urllib.request
import numpy as np

out = sys.argv[1]
npix = int(sys.argv[2]) if len(sys.argv) > 2 else 420
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261126
TAP = "https://gaia.ari.uni-heidelberg.de/tap/sync"
COLS = ("source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        "ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr, dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr, "
        "parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr, ra_error, dec_error, "
        "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, radial_velocity, radial_velocity_error, "
        "ruwe, astrometric_params_solved, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, non_single_star, "
        "teff_gspphot, logg_gspphot, mh_gspphot")
rng = np.random.default_rng(seed)
pix = np.sort(rng.choice(12 * 4**6, size=npix, replace=False))
SH = 35 + 2 * (12 - 6)          # level-6 pixel = source_id >> 47
rows, header = [], None
for k in range(0, npix, 20):
    sel = pix[k:k + 20]
    cond = " OR ".join(f"(source_id BETWEEN {int(p) << SH} AND {((int(p) + 1) << SH) - 1})" for p in sel)
    q = f"SELECT {COLS} FROM gaiadr3.gaia_source WHERE ({cond}) AND parallax > 10 AND parallax_over_error > 5 AND phot_g_mean_mag < 20.5"
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "100000", "QUERY": q}).encode()
    for attempt in range(5):
        try:
            txt = urllib.request.urlopen(TAP, data=data, timeout=300).read().decode()
            break
        except Exception as e:
            print("retry", k, e, flush=True); time.sleep(10)
    else:
        sys.exit(f"TAP failed for pixel block {k}")
    r = list(csv.reader(io.StringIO(txt)))
    if header is None:
        header = r[0] + ["hpx6"]
    for row in r[1:]:
        rows.append(row + [str(int(row[0]) >> SH)])
    print(f"block {k // 20 + 1}/{(npix + 19) // 20}: {len(r) - 1} rows (total {len(rows)})", flush=True)
with open(out, "w", newline="") as f:
    w = csv.writer(f); w.writerow(header); w.writerows(rows)
print("wrote", len(rows), "rows to", out, "from", npix, "level-6 pixels, seed", seed)
