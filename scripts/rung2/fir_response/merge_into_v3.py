#!/usr/bin/env python3
"""Merge the per-field-of-view sub-table into response_rung2_ref_v3: cells of the sub-grid are replaced, the rest
is unchanged. The per-FoV columns exist for every row (outside the sub-grid they repeat the pooled value) and a
boolean column `wfe` marks the replaced cells. Usage: merge_into_v3.py <v3.arrow> <sub.arrow> <out.arrow>"""
import sys, json, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
v3 = ipc.open_file(sys.argv[1]).read_all(); sub = ipc.open_file(sys.argv[2]).read_all()
d = {n: v3[n].to_numpy().copy() for n in v3.schema.names}
key = lambda t: np.round(np.c_[t["G"], t["dG"], t["rho_al"], t["rho_ac"]].astype(float), 4)
s = {n: sub[n].to_numpy() for n in sub.schema.names}
idx = {tuple(k): i for i, k in enumerate(key(d))}
rows = np.array([idx.get(tuple(k), -1) for k in key(s)])
if (rows < 0).any():
    sys.exit(f"{(rows < 0).sum()} sub-table cells are not nodes of the v3 grid")
n = len(d["G"])
for a, b in (("c_frac_fov1", "c_frac"), ("c_frac_fov2", "c_frac"), ("c_var_fov1", "c_var"), ("c_var_fov2", "c_var"),
             ("sigma_c_twin_fov1", "sigma_c_twin"), ("sigma_c_twin_fov2", "sigma_c_twin")):
    d[a] = d[b].copy()
d["wfe"] = np.zeros(n, bool)
for c in s:
    if c in ("G", "dG", "rho_al", "rho_ac"):
        continue
    d[c][rows] = s[c]
d["wfe"][rows] = True
meta = dict(v3.schema.metadata or {})
meta[b"wfe_subtable"] = json.dumps({k.decode(): v.decode() for k, v in (sub.schema.metadata or {}).items()}).encode()
with ipc.new_file(sys.argv[3], pa.schema([(k, pa.array(v).type) for k, v in d.items()], metadata=meta),
                  options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(pa.table(d).replace_schema_metadata(meta))
print(f"replaced {len(rows)} of {n} cells")
