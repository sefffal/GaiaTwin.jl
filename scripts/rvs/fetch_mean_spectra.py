#!/usr/bin/env python3
"""DR3 mean RVS spectra (rvs_mean_spectrum) for the sample sources with has_rvs.

Usage: python3 fetch_mean_spectra.py <GAIATWIN_DATA dir>
DataLink (gea.esac.esa.int/data-server, RETRIEVAL_TYPE=RVS, DATA_STRUCTURE=DATAMODEL_GAIA,
FORMAT=CSV), 100 ids per request. The flux is continuum-normalised, in the
stellar rest frame, on 846-870 nm at 0.01 nm (2401 samples). Writes
<dir>/rvs_mean_spectra.arrow (source_id, flux[2401], flux_error[2401],
combined_transits, combined_ccds, deblended_ccds).
"""
import io, os, sys, time
import numpy as np, pandas as pd, requests, pyarrow as pa, pyarrow.feather as feather

D = sys.argv[1]
rv = feather.read_table(os.path.join(D, "rv_dr3.arrow")).to_pandas()
ids = [str(int(i)) for i in rv.loc[rv.has_rvs, "gaia_source_id"]]
URL = "https://gea.esac.esa.int/data-server/data"


def tup(s):
    return np.array([float(x) if x.strip() not in ("", "null", "NaN") else np.nan for x in s.strip("()").split(",")],
                    dtype=np.float32)


rows = []
for i in range(0, len(ids), 100):
    q = dict(RETRIEVAL_TYPE="RVS", ID=",".join("Gaia DR3 " + x for x in ids[i:i + 100]),
             DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="CSV", RELEASE="Gaia DR3")
    for k in range(5):
        try:
            r = requests.post(URL, data=q, timeout=600); r.raise_for_status(); break
        except Exception:  # noqa: BLE001
            time.sleep(10 * (k + 1)); r = None
    if r is None:
        print("failed chunk", i, flush=True); continue
    txt = "\n".join(l for l in r.text.splitlines() if not l.startswith("#"))
    df = pd.read_csv(io.StringIO(txt), dtype={"source_id": str})
    for _, row in df.iterrows():
        rows.append(dict(source_id=int(row.source_id), flux=tup(row.flux), flux_error=tup(row.flux_error),
                         combined_transits=int(row.combined_transits), combined_ccds=int(row.combined_ccds),
                         deblended_ccds=int(row.deblended_ccds)))
    print(len(rows), "spectra", flush=True)
t = pa.table({k: [r[k] for r in rows] for k in rows[0]})
feather.write_feather(t, os.path.join(D, "rvs_mean_spectra.arrow"), compression="zstd")
print("wrote", len(rows))
