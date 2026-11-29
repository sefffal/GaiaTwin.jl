#!/usr/bin/env python3
"""Solar-metallicity MIST main-sequence table for the scene layer.

Usage: python3 build_mist_ms.py <MIST_v1.2_feh_p0.00_..._UBVRIplus.iso.cmd> > data/scene/mist_ms_feh0.csv

MIST v1.2, v/vcrit = 0.4, [Fe/H] = 0, UBVRIplus (Bessell V, Hipparcos Hp, Gaia
EDR3 G/BP/RP). For each log_mass on a 0.01-dex grid, the mean absolute magnitude
over main-sequence (phase 0) entries with log_age 7.0-10.14, i.e. the same age
window as the project's MLR grids (hip-jun26/job-prep/mist_data). Used to turn
catalogue ΔV into ΔG and q for the calibration pairs.
"""
import sys
import numpy as np, pandas as pd

cols = None
rows = []
for line in open(sys.argv[1]):
    if line.startswith("# EEP") or line.startswith("#  EEP") or (line.startswith("#") and "EEP" in line and "log10_isochrone_age_yr" in line):
        cols = line[1:].split()
        continue
    if line.startswith("#") or not line.strip():
        continue
    rows.append(line.split())
d = pd.DataFrame(np.array(rows, float), columns=cols)
d = d[(d.phase == 0) & (d.log10_isochrone_age_yr >= 7.0) & (d.log10_isochrone_age_yr <= 10.14)]
d["log_mass"] = np.log10(d.initial_mass)
d["Teff"] = 10 ** d.log_Teff
bands = dict(MV="Bessell_V", MHp="Hipparcos_Hp", MG="Gaia_G_EDR3", MBP="Gaia_BP_EDR3", MRP="Gaia_RP_EDR3",
             Teff="Teff", logg="log_g")
grid = np.round(np.arange(-1.10, 0.7001, 0.01), 2)
out = []
for lm in grid:
    vals = {k: [] for k in bands}
    for age, iso in d.groupby("log10_isochrone_age_yr"):
        x = iso.log_mass.values
        if lm < x.min() or lm > x.max():
            continue
        o = np.argsort(x)
        for k, c in bands.items():
            vals[k].append(np.interp(lm, x[o], iso[c].values[o]))
    if vals["MG"]:
        out.append(dict(log_mass=lm, n_ages=len(vals["MG"]), **{k: np.mean(v) for k, v in vals.items()}))
pd.DataFrame(out).to_csv(sys.stdout, index=False, float_format="%.5f")
