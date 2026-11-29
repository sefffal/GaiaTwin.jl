#!/usr/bin/env python3
"""Concatenate the 25 per-G pieces of the full per-field-of-view table (in G order) and, if the sub-table is
given, check that the full table is identical to it on its cells.
Grid "v3gridG22": the response_rung2_ref_v3 axes with five faint G nodes (20-22) added after G 19.
Usage: merge_full.py <piece dir> <out.arrow> [sub.arrow]"""
import sys, glob, json, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
G_AX = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75, 6.0, 6.3, 6.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0,
        20.0, 20.5, 21.0, 21.5, 22.0]          # export_response_wfe_full.jl G_AX
files = sorted(glob.glob(sys.argv[1] + "/resp_wfe_full_G??.arrow"))
if len(files) != len(G_AX):
    sys.exit(f"expected {len(G_AX)} pieces, found {len(files)}")
ts = [ipc.open_file(f).read_all() for f in files]
for f, t in zip(files, ts):
    if t.num_rows != 24 * 73 * 45:
        sys.exit(f"{f}: {t.num_rows} rows, expected {24 * 73 * 45}")
meta = {k.decode(): v.decode() for k, v in ts[0].schema.metadata.items()}
ax = json.loads(meta["axes"]); ax["G"] = [float(t["G"][0].as_py()) for t in ts]
if ax["G"] != G_AX:
    sys.exit(f"pieces have G {ax['G']}, not the grid's {G_AX}")
meta["axes"] = json.dumps(ax)
# versioned input: a table and the simulator it is tested against must agree on all of these
import subprocess, os
here = os.path.dirname(os.path.abspath(__file__))
meta["table_version"] = "wfe_fov_full/5231fe3/phoenix/v3gridG22"
meta["gaiatwin_model_commit"] = "5231fe3"
meta["gaiatwin_export_commit"] = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "unknown"
meta["grid"] = "response_rung2_ref_v3 axes with G extended to 22 (v3gridG22): 25 G x 24 dG x 73 rho_al x 45 rho_ac"
meta["validated_G_range"] = ("G 6-19 (DR3 regression targets); G 2-5.75 is EXTRAPOLATION of the saturation/gate treatment, not checked against DR3; "
                             "G 20-22 (added 2026-11-27) is the same model in the photon/background/read-noise regime, not checked against DR3")
meta["faint_end"] = ("Conditional on the primary being windowed: no on-board detection limit is applied to the primary or the blend (at G > 20.7 "
                     "the real primary is detected on only some transits). The sky-mapper test behind p_sm (and behind any detection column built "
                     "on its d_sm) has no absolute flux threshold: the flight G_VPU = 20.7 limit is not modelled, and with kappa_sm = 0.05 a "
                     "companion of vanishing S/N is 'detected' with probability Phi(-0.05) = 0.48 before the box and veto (e.g. G 19, dG 4, "
                     "1.5 arcsec AL: p_sm 0.45 for a G 23 companion). This affects every node where G + dG > 20.7 (G >= 10.7 at dG 10), "
                     "not only the faint nodes. Window class (WC2, 12 AL samples, true G), no gating, photon + 3 e-/sample background + "
                     "read noise are the G > 16 treatment, unchanged at G 20-22")
meta["limits"] = "no light from a secondary beyond 1.8 arcsec along scan (single-star value there); exact twins beyond ~125 mas lock onto either star (large c_var)"
if meta.get("sed_source") != "phoenix":
    sys.exit("pieces were not built on the PHOENIX colours")
t = pa.concat_tables([x.replace_schema_metadata(None) for x in ts]).replace_schema_metadata(meta)
with ipc.new_file(sys.argv[2], t.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(t)
print(f"wrote {sys.argv[2]}: {t.num_rows} rows")
if len(sys.argv) > 3:
    s = ipc.open_file(sys.argv[3]).read_all()
    key = lambda x: [tuple(r) for r in np.round(np.c_[x["G"], x["dG"], x["rho_al"], x["rho_ac"]].astype(float), 4)]
    idx = {k: i for i, k in enumerate(key(t))}
    rows = np.array([idx[k] for k in key(s)])
    bad = 0
    for c in s.schema.names:
        a = t[c].to_numpy()[rows]; b = s[c].to_numpy()
        bad += int((~((a == b) | (np.isnan(a) & np.isnan(b)))).sum())
    print(f"sub-table check: {len(rows)} cells, {bad} differing values")
    sys.exit(1 if bad else 0)
