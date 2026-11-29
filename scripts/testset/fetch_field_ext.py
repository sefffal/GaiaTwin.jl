#!/usr/bin/env python3
"""v2: wider DR3 field cones for the hosts whose cone, sized from observables (the simulated catalogue solution, see
merge_products.jl `cone_radius`), can exceed the v1 cone. Same query as fetch_field.py, radius from a CSV
(star_id, radius_arcsec, ra, dec) made from the v1 products' catalogue solutions with a 30 % margin.

    python -I fetch_field_ext.py <ext_hosts.csv> <out dir> [workers=4] [per_host]

With `per_host` (the very wide cones: up to ~2.6 M sources each) every host is written to its own gzip CSV as soon as
it arrives (resumable per host) and a request may take an hour.

Writes <out>/field_<star_id>.csv.gz per host is avoided (inode budget): one gzip CSV per block of 100 hosts with a
host column. Resumable: blocks already written are skipped.
"""
import sys, os, io, csv, gzip, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

h = pd.read_csv(sys.argv[1]); out = sys.argv[2]; nw = int(sys.argv[3]) if len(sys.argv) > 3 else 4
PER_HOST = len(sys.argv) > 4 and sys.argv[4] == "per_host"
os.makedirs(out, exist_ok=True)
TAP = "https://gaia.ari.uni-heidelberg.de/tap/sync"
COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, ra_error, dec_error, "
        "ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr, dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr, "
        "parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr, phot_g_mean_mag, phot_g_mean_flux_over_error, "
        "phot_bp_mean_mag, phot_rp_mean_mag, astrometric_params_solved, ruwe, astrometric_excess_noise, "
        "radial_velocity, radial_velocity_error, ipd_frac_multi_peak")
# GaiaTempest required_search_range: (1 + e_max) (P_max² M_max)^(1/3) ϖ_max with M_max = 5.13 + 5.13 Msun (host-prior
# top + isochrone-grid top) = 10.25″ per mas of ϖ_max = plx0 (1 + 5 × 0.02) for the test set's interim plx0 ~
# ϖ (1 + 0.02 z): the cone is 11″ × (1.08 ϖ + 5 σ_ϖ,DR3), ≥ 60″, which covers |z| < 4.
RHO_PER_MAS = 11.0

def radius_deg(r):
    return float(r.radius_arcsec) / 3600

def query(r):
    q = (f"SELECT {COLS}, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {float(r.ra)!r}, {float(r.dec)!r})) AS dist_deg "
         f"FROM gaiadr3.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r.ra)!r}, {float(r.dec)!r}, {float(radius_deg(r))!r}))")
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "3000000", "QUERY": q}).encode()
    for attempt in range(6):
        try:
            txt = urllib.request.urlopen(TAP, data=data, timeout=3600 if PER_HOST else 900).read().decode()
            rows = list(csv.reader(io.StringIO(txt)))
            if not rows or rows[0][0] != "source_id":
                raise RuntimeError(txt[:200])
            return int(r.star_id), radius_deg(r), rows
        except Exception as e:
            print("retry", int(r.star_id), attempt, str(e)[:120], flush=True); time.sleep(15 * (attempt + 1))
    raise RuntimeError(f"star {int(r.star_id)}: TAP failed")

if PER_HOST:
    def one(r):
        path = os.path.join(out, f"field_host_{int(r.star_id):04d}.csv.gz")
        if os.path.exists(path):
            return
        sid, rad, rows = query(r)
        with gzip.open(path + ".tmp", "wt", newline="") as f:
            w = csv.writer(f); w.writerow(["star_id", "cone_radius_deg"] + rows[0])
            for row in rows[1:]:
                w.writerow([sid, rad] + row)
        os.rename(path + ".tmp", path)
        print(f"host {sid}: {len(rows) - 1} sources, cone {rad * 3600:.0f}\"", flush=True)
    with ThreadPoolExecutor(nw) as ex:
        list(ex.map(one, [r for _, r in h.iterrows()]))
    print("done"); sys.exit(0)

for b0 in range(0, len(h), 100):
    path = os.path.join(out, f"field_{b0 // 100:03d}.csv.gz")
    if os.path.exists(path):
        continue
    blk = h.iloc[b0:b0 + 100]
    with ThreadPoolExecutor(nw) as ex:
        res = list(ex.map(query, [r for _, r in blk.iterrows()]))
    with gzip.open(path + ".tmp", "wt", newline="") as f:
        w = csv.writer(f); hdr = None; n = 0
        for sid, rad, rows in res:
            if hdr is None:
                hdr = ["star_id", "cone_radius_deg"] + rows[0]; w.writerow(hdr)
            for row in rows[1:]:
                w.writerow([sid, rad] + row); n += 1
    os.rename(path + ".tmp", path)
    print(f"block {b0 // 100}: {n} sources, max cone {max(r for _, r, _ in res) * 3600:.0f}\"", flush=True)
print("done")
