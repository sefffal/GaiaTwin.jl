#!/usr/bin/env python3
"""Empirical extra per-observation AL variance of a FAINTER star beside a brighter
neighbour, from DR3 UEVA: per (ρ, ΔG) bin, the median of
UEVA_faint − r_ctrl(G)·μ_single, where r_ctrl(G) is the median UEVA/μ_single of
isolated controls at the same G. This is the term (σ_nb², mas² per CCD observation)
a fit adds for such a star while GaiaTwin does not reproduce it (rung2_ref predicts
≈ 0, §14.9). Bootstrap 16–84 %.

Usage: python3 faint_excess_table.py <GAIATWIN_DATA dir> <out.csv>
"""
import sys, os
import numpy as np, pandas as pd, pyarrow.feather as feather

D, out = sys.argv[1], sys.argv[2]
F = feather.read_table(os.path.join(D, "faint_sample.arrow")).to_pandas()
C = feather.read_table(os.path.join(D, "faint_controls.arrow")).to_pandas()
C["r"] = C.ueva_obs / C.mu_single
rc = C.groupby(np.floor(C.phot_g_mean_mag_dr3)).r.median()
F["rc"] = np.floor(F.G).map(rc)
F["extra"] = F.ueva_obs - F.rc * F.mu_single
F["lr"] = np.log10(F.ueva_obs / F.mu_single) - np.log10(F.rc)
F = F[np.isfinite(F.extra) & np.isfinite(F.lr)]
rng = np.random.default_rng(1)
rows = []
for d0, d1 in ((-3, 0), (-6, -3), (-10.5, -6)):
    for r0, r1 in ((0.6, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 10.0)):
        s = F[(F.dG > d0) & (F.dG <= d1) & (F.rho >= r0) & (F.rho < r1)]
        if len(s) < 15:
            continue
        b = [np.median(rng.choice(s.extra.values, len(s))) for _ in range(300)]
        rows.append(dict(dG_lo=d0, dG_hi=d1, rho_lo=r0, rho_hi=r1, n=len(s), G_med=s.G.median(),
                         log_ratio=s.lr.median(), sigma_nb2_mas2=s.extra.median(),
                         sigma_nb2_lo=np.percentile(b, 16), sigma_nb2_hi=np.percentile(b, 84),
                         mu_single_med=s.mu_single.median()))
T = pd.DataFrame(rows)
T.to_csv(out, index=False, float_format="%.4g")
print(T.to_string())
