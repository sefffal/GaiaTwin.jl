#!/usr/bin/env python3
"""Join the per-transit multi-peak columns (merge_mp_transit.py's keyed file) onto a response table of the same grid
and bump its version: table_version <v> -> <v>/mp2.

Usage: join_mp_transit.py <table.arrow> <keyed mp_transit.arrow> <out.arrow>

Works on any det version of the v3gridG22 table (det1, det2, ...): the join is by the keys G, dG, rho_al, rho_ac,
which must match the table's row for row. Refuses unless
  - the keys match exactly, and the table's p_mp equals the keyed file's p_mp_check bit for bit (same simulations),
  - the table has no per-transit column yet (a version already ending in /mp2 is refused).
Every existing column and metadata entry is carried over unchanged (verified bit for bit after writing); added are
p_mp_transit, p_mp_transit_fov1, p_mp_transit_fov2, p_mp_transit_se and the mp_transit_* metadata."""
import sys, os, subprocess, numpy as np, pyarrow as pa, pyarrow.ipc as ipc

KEYS = ["G", "dG", "rho_al", "rho_ac"]
ADD = ["p_mp_transit", "p_mp_transit_fov1", "p_mp_transit_fov2", "p_mp_transit_se"]
SUFFIX = "/mp2"
tab_path, key_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
if os.path.abspath(out) in (os.path.abspath(tab_path), os.path.abspath(key_path)):
    sys.exit("refusing to overwrite an input")
T = ipc.open_file(tab_path).read_all()
K = ipc.open_file(key_path).read_all()
md = {k.decode(): v.decode() for k, v in (T.schema.metadata or {}).items()}
kmd = {k.decode(): v.decode() for k, v in (K.schema.metadata or {}).items()}
v = md.get("table_version", "")
if not v:
    sys.exit("table has no table_version")
if v.endswith(SUFFIX) or any(c in T.schema.names for c in ADD):
    sys.exit(f"table {v} already carries the per-transit multi-peak columns")
if T.num_rows != K.num_rows:
    sys.exit(f"row counts differ: table {T.num_rows}, keyed file {K.num_rows}")
for k in KEYS:
    a = T[k].to_numpy().astype(np.float64); b = K[k].to_numpy().astype(np.float64)
    if not np.array_equal(a, b):
        sys.exit(f"key {k} differs at row {int(np.argmax(a != b))}: not the same grid / order")
a = T["p_mp"].to_numpy(); b = K["p_mp_check"].to_numpy()
nbad = int((a.view(np.uint32) != b.view(np.uint32)).sum())
if nbad:
    sys.exit(f"table p_mp differs from the keyed file's p_mp_check on {nbad} cells: not the same simulations")
new = T
for c in ADD:
    new = new.append_column(pa.field(c, K.schema.field(c).type), K[c])
here = os.path.dirname(os.path.abspath(__file__))
md2 = dict(md)
md2["table_version"] = v + SUFFIX
md2["mp_transit_parent_table_version"] = v
md2["mp_transit_column"] = "p_mp_transit"
md2["mp_transit_definition"] = kmd["definition"]
md2["mp_transit_simulation"] = kmd["simulation"]
md2["mp_transit_export_commit"] = kmd.get("mp_export_commit", "unknown")
md2["mp_transit_join_commit"] = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "unknown"
md2["mp_transit_note"] = ("Read p_mp_transit (or the per-field-of-view columns) for the per-transit DR4 multipeak flag. "
                          "p_mp stays the per-WINDOW fraction (the analogue of ipd_frac_multi_peak); a transit is NOT flagged "
                          "with probability p_mp. All other columns are unchanged from the parent.")
new = new.replace_schema_metadata(md2)
with ipc.new_file(out, new.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(new)
# verify: every parent column bit for bit, the parent metadata unchanged except table_version
R = ipc.open_file(out).read_all()
for c in T.schema.names:
    x, y = T[c].to_numpy(), R[c].to_numpy()
    if x.dtype != y.dtype or not np.array_equal(x.view(np.uint8), y.view(np.uint8)):
        os.remove(out); sys.exit(f"column {c} changed in the output; removed it")
rmd = {k.decode(): vv.decode() for k, vv in R.schema.metadata.items()}
for k, vv in md.items():
    if k != "table_version" and rmd.get(k) != vv:
        os.remove(out); sys.exit(f"metadata {k} changed in the output; removed it")
print(f"wrote {out}: {R.num_rows} rows, table_version {rmd['table_version']} (parent {v}); "
      f"{len(T.schema.names)} parent columns identical, added {ADD}")
