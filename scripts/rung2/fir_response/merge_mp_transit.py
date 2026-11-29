#!/usr/bin/env python3
"""Merge the per-(G node, dG chunk) pieces of export_mp_transit.jl into ONE keyed file on the v3gridG22 grid, in the
response table's row order (G, dG, rho_al, rho_ac; rho_ac fastest), and check that the pieces reproduce the
response table's per-window p_mp exactly (p_mp_check == p_mp, bit for bit, every cell).

Usage: merge_mp_transit.py <piece dir> <out keyed.arrow> <response table.arrow (any version with p_mp)>

The keyed file holds the keys G, dG, rho_al, rho_ac and the per-transit columns; join_mp_transit.py adds them to a
response table. Exits non-zero (and writes nothing) unless the grid is complete and p_mp matches everywhere."""
import sys, glob, json, os, subprocess, numpy as np, pyarrow as pa, pyarrow.ipc as ipc

G_AX = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75, 6.0, 6.3, 6.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0,
        20.0, 20.5, 21.0, 21.5, 22.0]
KEYS = ["G", "dG", "rho_al", "rho_ac"]
piece_dir, out, ref_path = sys.argv[1], sys.argv[2], sys.argv[3]
files = sorted(glob.glob(piece_dir + "/mp_transit_G??_c*.arrow"))
ts = [ipc.open_file(f).read_all() for f in files]
meta0 = {k.decode(): v.decode() for k, v in ts[0].schema.metadata.items()}
t = pa.concat_tables([x.replace_schema_metadata(None) for x in ts])
ref = ipc.open_file(ref_path).read_all()
if t.num_rows != ref.num_rows:
    sys.exit(f"pieces have {t.num_rows} rows ({len(files)} files), the table {ref.num_rows}")
# sort into the table's order: G, dG, rho_al, rho_ac with rho_ac fastest
order = np.lexsort([t[k].to_numpy().astype(np.float64) for k in reversed(KEYS)])
t = t.take(pa.array(order))
for k in KEYS:
    a = t[k].to_numpy().astype(np.float64); b = ref[k].to_numpy().astype(np.float64)
    if not np.array_equal(a, b):
        sys.exit(f"key {k} differs from the table's after sorting (first row {int(np.argmax(a != b))}): incomplete or duplicated pieces")
if sorted(set(t["G"].to_numpy().tolist())) != G_AX:
    sys.exit("G nodes differ from the grid's")
a = t["p_mp_check"].to_numpy(); b = ref["p_mp"].to_numpy()
nbad = int((a.view(np.uint32) != b.view(np.uint32)).sum())
print(f"p_mp check: {len(a)} cells, {nbad} differ from the table's p_mp (bitwise)")
if nbad:
    sys.exit(1)
for c in t.schema.names:
    if c not in KEYS and not np.all(np.isfinite(t[c].to_numpy())):
        sys.exit(f"column {c} has non-finite cells")
here = os.path.dirname(os.path.abspath(__file__))
meta = {
    "content": "per-transit IPD multi-peak probability, keyed on the response grid (join with join_mp_transit.py)",
    "definition": ("p_mp_transit = P(at least one of the transit's 9 AF windows has a second peak) = DR4 epoch_astrometry `multipeak` "
                   "as GaiaTwin's test set defines it; mean over the two fields of view (p_mp_transit_fov1/2: per field of view, "
                   "rho_al >= 0; rho_al < 0 is the other field of view's column at |rho_al|); p_mp_transit_se = sqrt(p (1 - p) / (2 NT))"),
    "simulation": ("GaiaTwin rung2_wfe ccd_observations with the response table's own seeds (export_response_wfe_full.jl), "
                   f"NT = {meta0['ntransit_per_fov']} transits per cell and field of view; transits 1-{meta0['nseed_per_fov']} are the table's "
                   "own (p_mp_check reproduces its p_mp bit for bit, verified at merge); the correlation of a transit's windows "
                   "(one separation and smear level per transit; per-CCD noise, sub-pixel phase and wavefront) is simulated"),
    "model": meta0["model"], "params": meta0["params"], "sed_source": meta0["sed_source"],
    "gaiatwin_model_commit": "5231fe3",
    "mp_export_commit": subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "unknown",
    "ntransit_per_fov": meta0["ntransit_per_fov"], "nseed_per_fov": meta0["nseed_per_fov"],
    "grid": "v3gridG22: 25 G x 24 dG x 73 rho_al x 45 rho_ac",
    "order": "G, dG, rho_al, rho_ac (rho_ac fastest)",
    "checked_against": f"{os.path.basename(ref_path)} (table_version {ref.schema.metadata.get(b'table_version', b'?').decode()})",
}
t = t.replace_schema_metadata(meta)
with ipc.new_file(out, t.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(t)
print(f"wrote {out}: {t.num_rows} rows, columns {t.schema.names}")
