#!/usr/bin/env python3
"""Turn the merged output of the noise-cancelling export into the table the fit reads.
  c_frac, c_frac_fov1, c_frac_fov2   <- the noise-cancelled columns (c_frac_cv*)
  c_frac_raw, c_frac_raw_fov1/2      <- the plain Monte Carlo means (identical to the previous table version)
  c_frac_se, c_frac_se_fov1/2        Monte Carlo standard error of the noise-cancelled response
Checks: every column shared with the previous full table is identical to it on every row of the previous table's grid
(the previous table may have fewer G nodes: v3grid inside v3gridG22); the noise-cancelled response is exactly 0 at
rho_al >= 2900 mas (no secondary light reaches the window; the same-seed subtraction cancels exactly).
Usage: finalize_cv.py <merged cv.arrow> <previous full.arrow> <out.arrow>"""
import sys, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
t = ipc.open_file(sys.argv[1]).read_all(); p = ipc.open_file(sys.argv[2]).read_all()
meta = {k.decode(): v.decode() for k, v in t.schema.metadata.items()}
d = {n: t[n].to_numpy().copy() for n in t.schema.names}
# rows of the previous table's grid: both tables are G-major with the same inner (dG, rho_al, rho_ac) axes
pg = np.unique(p["G"].to_numpy())
sel = np.isin(d["G"], pg)
if int(sel.sum()) != p.num_rows:
    sys.exit(f"the previous table's G nodes cover {int(sel.sum())} rows here, it has {p.num_rows}")
bad = 0
for c in p.schema.names:
    a, b = d[c][sel], p[c].to_numpy(); bad += int((~((a == b) | (np.isnan(a) & np.isnan(b)))).sum())
print(f"raw columns against the previous table ({p.num_rows} rows, G {pg.tolist()}): {bad} differing values")
far = d["rho_al"] >= 2900.0
nz = sum(int((d[c][far] != 0).sum()) for c in ("c_frac_cv", "c_frac_cv_fov1", "c_frac_cv_fov2"))
print(f"far field (rho_al >= 2900): {int(far.sum())} cells, {nz} non-zero noise-cancelled values")
if bad or nz:
    sys.exit("checks failed; nothing written")
for sfx in ("", "_fov1", "_fov2"):
    d["c_frac_raw" + sfx] = d["c_frac" + sfx]; d["c_frac" + sfx] = d.pop("c_frac_cv" + sfx)
s = np.sqrt(d["c_var_iso"]); pos = d["rho_al"] > 0
for g in np.unique(d["G"]):
    m = (d["G"] == g) & pos; e = d["c_frac_se_fov1"][m] * d["rho_al"][m]; r = np.abs(d["c_frac_fov1"][m] * d["rho_al"][m])
    print(f"G {g:5.2f}: sigma_AL {s[m][0]:.4f} mas; SE > sigma/10 in {np.mean(e > s[m] / 10):.3f} of cells; of those, response < 3 SE in {np.mean((e > s[m] / 10) & (r < 3 * e)):.4f} of all cells")
if "table_version" not in meta:
    sys.exit("the merged table has no table_version")
meta["parent_table_version"] = meta["table_version"]
meta["table_version"] = meta["table_version"] + "/cv1"
meta["post_process"] = ("c_frac* are noise-cancelled: per-transit centroid minus the single-star centroid simulated with the same seed "
                        "(same sub-pixel phases and noise draws); exactly 0 where no secondary light reaches the window. "
                        "c_frac_raw* are the plain means of the parent version. c_frac_se* is the Monte Carlo standard error of c_frac*. "
                        "c_var, sigma_c_twin, p_mp, p_sm unchanged.")
out = pa.table(d).replace_schema_metadata(meta)
with ipc.new_file(sys.argv[3], out.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(out)
print(f"wrote {sys.argv[3]}, version {meta['table_version']}")
