#!/usr/bin/env python3
"""Merge the pieces of export_response_colour.jl (per G node and dG chunk) into one base table (5800 K / 5800 K) in the
documented row order (G, dG, rho_al, rho_ac with rho_ac fastest) and write its versioned metadata. The colour
parameters are added afterwards by colour/merge_colour.py, the detection columns by export_detection.jl.
Checks: every (G, dG) node present exactly once with the full (rho_al, rho_ac) grid; all values finite; probabilities in
[0, 1]; every piece from the same export commit and model parameters; the far-field noise-cancelled shift reported.
Usage: merge_colour_base.py <piece dir> <out.arrow>"""
import sys, glob, json, subprocess, os, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
files = sorted(glob.glob(sys.argv[1] + "/resp_colour_G??_c??.arrow"))
ts = [ipc.open_file(f).read_all() for f in files]
if not ts:
    sys.exit("no pieces")
m0 = {k.decode(): v.decode() for k, v in ts[0].schema.metadata.items()}
ax = json.loads(m0["axes"]); G_AX, DG_AX, RAL, RAC = ax["G"], ax["dG"], ax["rho_al"], ax["rho_ac"]
ncell = len(RAL) * len(RAC)
for f, t in zip(files, ts):
    m = {k.decode(): v.decode() for k, v in t.schema.metadata.items()}
    for k in ("params", "export_commit", "axes", "ntransit_per_fov", "sed_source"):
        if m[k] != m0[k]:
            sys.exit(f"{f}: metadata {k} differs from {files[0]}")
    if t.num_rows % ncell:
        sys.exit(f"{f}: {t.num_rows} rows is not a multiple of the {ncell}-cell rho grid")
# blocks of one (G, dG) node, each the full rho grid in rho_al-major order
blocks = {}
for t in ts:
    G = t["G"].to_numpy(); dG = t["dG"].to_numpy()
    for s in range(0, t.num_rows, ncell):
        key = (float(G[s]), float(dG[s]))
        if key in blocks:
            sys.exit(f"node {key} appears twice")
        if not (np.all(G[s:s + ncell] == key[0]) and np.all(dG[s:s + ncell] == key[1])):
            sys.exit(f"node {key}: block is not one node")
        blocks[key] = t.slice(s, ncell)
missing = [(g, d) for g in G_AX for d in DG_AX if (g, d) not in blocks]
if missing:
    sys.exit(f"{len(missing)} nodes missing, e.g. {missing[:5]}")
ral = np.repeat(RAL, len(RAC)); rac = np.tile(RAC, len(RAL))
for b in blocks.values():
    if not (np.array_equal(b["rho_al"].to_numpy().astype(float), ral) and np.array_equal(b["rho_ac"].to_numpy().astype(float), rac)):
        sys.exit("a block's rho grid is not in rho_al-major, rho_ac-fastest order")
t = pa.concat_tables([blocks[(g, d)].replace_schema_metadata(None) for g in G_AX for d in DG_AX])
bad = [c for c in t.schema.names if not np.all(np.isfinite(t[c].to_numpy()))]
if bad:
    sys.exit(f"non-finite values in {bad}")
for c in [c for c in t.schema.names if c.startswith("p_")]:
    x = t[c].to_numpy()
    if x.min() < 0 or x.max() > 1:
        sys.exit(f"{c} outside [0, 1]")
# far field (rho_al >= 2900 mas: no secondary light reaches the window). With the response-colour rules the gate, the
# calibration flux and the template colour see none of such a secondary, so pair and same-seed single star are the
# same transit: the noise-cancelled shift must be 0 there (reported per G, and required below 1e-6 mas).
far = t["rho_al"].to_numpy() >= 2900
G = t["G"].to_numpy(); ff = []
for g in G_AX:
    k = far & (G == g)
    sh = np.abs(t["c_frac"].to_numpy()[k] * t["rho_al"].to_numpy()[k]); s0 = np.sqrt(t["c_var_iso"].to_numpy()[k][0])
    ff.append(f"G {g}: max {sh.max():.4f} mas = {sh.max() / s0:.3f} sigma_iso")
print("far field |noise-cancelled shift|: " + "; ".join(ff))
farmax = np.max(np.abs(t["c_frac"].to_numpy()[far] * t["rho_al"].to_numpy()[far]))
if farmax > 1e-6:
    sys.exit(f"far-field noise-cancelled shift {farmax} mas is not 0: the response-colour far-field rules are not in effect")
here = os.path.dirname(os.path.abspath(__file__))
grid = "v3gridG22dG15ac30"
meta = {"model": "GaiaTwin rung2_wfe 'allon' (the test set v2 model, scripts/testset/simulate.jl twin_model: ccd_coma 0.6, row_coma 0.4, "
                 "n_rows 3, time_defocus 15 nm, DPACTemplate(lag 0.1), CCDEffects(bf_al 3e-7, bf_ac 1e-7, cti_traps 30, gvpu 0.05/0.3); "
                 "every transit through GaiaTwin.simulate, on-board window centring included) with the response-colour far-field rules: "
                 "the gate (G_VPU), the AC smear and the calibration unit's flux see the secondary only on transits where the VPU "
                 "saw one object (the centring's rule), the template colour only the secondary's light in the BP/RP windows",
        "params": m0["params"], "sed_source": m0["sed_source"],
        "colour_convention": "base: both components 5800 K, log g 4.5, no extinction; template colour from the blend's catalogue colour (nu_eff); "
                             "other colours through the colour parameters (colour/merge_colour.py)",
        "gaiatwin_model_commit": m0["export_commit"],
        "gaiatwin_model_note": "the allon model of sim-testset 63c57f1 plus the response-colour far-field rules (src/ipd/watershed2d.jl, src/ladder.jl, src/onboard/centring.jl at this commit)",
        "gaiatwin_export_commit": m0["export_commit"],
        "ntransit_per_fov": m0["ntransit_per_fov"], "ntransit_rev_per_fov": m0["ntransit_rev_per_fov"],
        "transit_dates": "uniform over the DR4 astrometric span (JD 2456863.5-2458868.5), per transit from the cell seed",
        "axes": json.dumps(ax), "order": "G, dG, rho_al, rho_ac (rho_ac fastest)",
        "G_convention": "G is the PRIMARY's magnitude; the secondary is dG fainter",
        "grid": f"{grid}: G {len(G_AX)} nodes 2-22, dG {len(DG_AX)} nodes 0-15, rho_al {len(RAL)} nodes 0-3000, rho_ac {len(RAC)} nodes (30 mas to 1500, 100 mas to 3000)",
        "validated_G_range": "the allon model's scorecard (DR3) range G 6-19; G 2-5.75 saturated-star extrapolation; G 20-22 photon-noise regime, not checked against DR3",
        "limits": "no light from a secondary beyond the image table (1.8 arcsec AL, 3.6 arcsec AC): single-star value there; exact twins beyond ~125 mas lock onto either star",
        "far_field": "noise-cancelled shift at rho_al >= 2900 mas (no secondary light in the window): " + "; ".join(ff),
        "table_version": f"wfe_fov_full/{m0['export_commit']}-colour/phoenix/{grid}/cv1/mp2/g1",
        "note": "c_frac* noise-cancelled (pair minus same-seed single star), c_frac_raw* plain means, c_frac_se* their Monte Carlo errors; "
                "p_mp per-window and p_mp_transit* per-transit (any AF window, DR4 multipeak) multi-peak probabilities and p_sm from the same "
                "simulated transits; g_frac the fraction of the secondary's G flux in the primary's IPD amplitude, g_frac_rev the "
                "fraction of the primary's in the secondary's own window's amplitude; for rho_al < 0 use the other field of view's column at |rho_al|"}
out = t.replace_schema_metadata(meta)
with ipc.new_file(sys.argv[2], out.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(out)
print(f"wrote {sys.argv[2]}: {out.num_rows} rows, version {meta['table_version']}")
