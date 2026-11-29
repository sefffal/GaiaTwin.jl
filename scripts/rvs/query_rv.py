#!/usr/bin/env python3
"""DR3 RV columns for the regression-sample primaries (RVS rung, target R7).

Usage: python3 query_rv.py <GAIATWIN_DATA dir>
Reads the gaia_source_ids of ipd_sample / ueva_sample / pairs_n14, queries the Gaia
archive (500 ids per sequential sync request) and writes <dir>/rv_dr3.arrow.
"""
import io, os, sys, time
import pandas as pd, requests, pyarrow as pa, pyarrow.feather as feather

D = sys.argv[1]
ids = set()
for f in ("ipd_sample.arrow", "ueva_sample.arrow", "pairs_n14.arrow"):
    ids |= set(feather.read_table(os.path.join(D, f), columns=["gaia_source_id"]).column(0).to_pylist())
ids = sorted(str(int(i)) for i in ids)
cols = """source_id, grvs_mag, radial_velocity, radial_velocity_error, rv_nb_transits, rv_method_used,
 rv_chisq_pvalue, rv_renormalised_gof, rv_amplitude_robust, rv_template_teff, rv_template_logg,
 rv_template_fe_h, rv_expected_sig_to_noise, rv_atm_param_origin, has_rvs, rv_visibility_periods_used"""


def run(chunk):
    q = f"SELECT {cols} FROM gaiadr3.gaia_source WHERE source_id IN ({','.join(chunk)})"
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except Exception:  # noqa: BLE001
            time.sleep(10 * (k + 1))
    return None


res = [run(ids[i:i + 500]) for i in range(0, len(ids), 500)]
q = pd.concat([r for r in res if r is not None])
print(len(ids), "ids;", len(q), "rows;", sum(r is None for r in res), "failed chunks")
q = q.rename(columns={"source_id": "gaia_source_id"})
q["gaia_source_id"] = q.gaia_source_id.astype("int64")
q["has_rvs"] = q.has_rvs.astype(str).str.lower().eq("true")
feather.write_feather(pa.Table.from_pandas(q.reset_index(drop=True), preserve_index=False),
                      os.path.join(D, "rv_dr3.arrow"), compression="uncompressed")
print(q.describe().T[["count", "50%"]].to_string())
