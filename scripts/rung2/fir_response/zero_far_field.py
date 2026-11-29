#!/usr/bin/env python3
"""Documented post-process of the full per-field-of-view table: set c_frac, c_frac_fov1 and c_frac_fov2 to exactly
0 at the rho_al >= 2900 mas nodes, where no light of the secondary can reach the primary's window in the model
of 5231fe3 (window half-length 1.06 arcsec + image table 1.8 arcsec) and the stored values are single-star Monte
Carlo noise. Nothing else is changed. Usage: zero_far_field.py <in.arrow> <out.arrow>"""
import sys, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
t = ipc.open_file(sys.argv[1]).read_all()
meta = {k.decode(): v.decode() for k, v in t.schema.metadata.items()}
far = t["rho_al"].to_numpy() >= 2900.0
d = {n: t[n].to_numpy().copy() for n in t.schema.names}
for c in ("c_frac", "c_frac_fov1", "c_frac_fov2"):
    d[c][far] = 0.0
meta["parent_table_version"] = meta["table_version"]
meta["table_version"] = meta["table_version"] + "/far0"
meta["post_process"] = f"c_frac, c_frac_fov1, c_frac_fov2 set to exactly 0 at rho_al >= 2900 mas ({int(far.sum())} cells): no secondary light reaches the window there, stored values were single-star Monte Carlo noise (about sigma_AL/4 per cell). c_var and sigma_c_twin untouched."
out = pa.table(d).replace_schema_metadata(meta)
with ipc.new_file(sys.argv[2], out.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(out)
print(f"zeroed {int(far.sum())} cells; version {meta['table_version']}")
