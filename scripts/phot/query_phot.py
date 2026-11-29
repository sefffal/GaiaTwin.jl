#!/usr/bin/env python3
"""DR3 photometry, quality and RV-deblending columns for the regression samples
(epoch-photometry and RVS-blend targets).

Usage: python3 query_phot.py <GAIATWIN_DATA dir>
Reads the gaia_source_ids of ipd_sample / ueva_sample / iso_sample / pairs_n14 and
queries the Gaia archive in one asynchronous TAP job with the ids uploaded as a
table (seconds, where 500-id IN-list sync requests take minutes each), then writes
<dir>/phot_dr3.arrow.
"""
import os, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.feather as feather, pyvo
from astropy.table import Table

D = sys.argv[1]
ids = set()
for f in ("ipd_sample.arrow", "ueva_sample.arrow", "iso_sample.arrow", "pairs_n14.arrow"):
    ids |= set(feather.read_table(os.path.join(D, f), columns=["gaia_source_id"]).column(0).to_pylist())
ids = sorted(int(i) for i in ids)
cols = """source_id, phot_g_mean_mag, phot_g_mean_flux, phot_g_mean_flux_error, phot_g_n_obs,
 phot_bp_mean_flux, phot_bp_mean_flux_error, phot_bp_n_obs, phot_bp_n_blended_transits, phot_bp_n_contaminated_transits,
 phot_rp_mean_flux, phot_rp_mean_flux_error, phot_rp_n_obs, phot_rp_n_blended_transits, phot_rp_n_contaminated_transits,
 phot_bp_rp_excess_factor, phot_variable_flag, has_epoch_photometry,
 ipd_frac_odd_win, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, duplicated_source, astrometric_params_solved,
 rv_nb_transits, rv_nb_deblended_transits, rv_method_used, rv_chisq_pvalue, rv_renormalised_gof,
 rv_amplitude_robust, grvs_mag, radial_velocity, has_rvs"""

svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
up = Table({"sid": np.array(ids, dtype=np.int64)})
sel = ", ".join("g." + c.strip() for c in cols.replace("\n", " ").split(","))
job = svc.submit_job(f"SELECT {sel} FROM gaiadr3.gaia_source AS g JOIN TAP_UPLOAD.ids AS u ON g.source_id = u.sid",
                     uploads={"ids": up}, maxrec=200000)
job.run(); job.wait(timeout=3600)
q = job.fetch_result().to_table().to_pandas()
print(len(ids), "ids;", len(q), "rows")
q = q.rename(columns={"source_id": "gaia_source_id"})
q["gaia_source_id"] = q.gaia_source_id.astype("int64")      # int64 from the VOTable: never via float
for c in ("phot_variable_flag",):
    q[c] = q[c].astype(str)
for c in ("has_epoch_photometry", "duplicated_source", "has_rvs"):
    q[c] = q[c].astype(str).str.lower().eq("true")
feather.write_feather(pa.Table.from_pandas(q.reset_index(drop=True), preserve_index=False),
                      os.path.join(D, "phot_dr3.arrow"), compression="uncompressed")
print(q.describe().T[["count", "50%"]].to_string())
print(q.phot_variable_flag.value_counts())
