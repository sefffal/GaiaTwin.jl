#!/usr/bin/env python3
"""Per-window p_mp vs per-transit p_mp_transit: on the grid, and against the GaiaTwin test set's simulated flags.
Usage: effect.py <table with p_mp> <keyed mp_transit.arrow> <outdir> <geo_v1.arrow> <geo_v2p.arrow>"""
import sys, json, numpy as np, pandas as pd, pyarrow.ipc as ipc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator as RGI

tab, key, outd, gv1, gv2 = sys.argv[1:6]
T = ipc.open_file(tab).read_all(); K = ipc.open_file(key).read_all()
ax = {k: np.unique(T[k].to_numpy().astype(float)) for k in ["G", "dG", "rho_al", "rho_ac"]}
shp = tuple(len(ax[k]) for k in ["G", "dG", "rho_al", "rho_ac"])
A = lambda t, c: t[c].to_numpy().astype(float).reshape(shp)
pw = A(T, "p_mp"); pt = A(K, "p_mp_transit"); pt1 = A(K, "p_mp_transit_fov1"); pt2 = A(K, "p_mp_transit_fov2")
pall = A(K, "p_mp_window_all"); se = A(K, "p_mp_transit_se")
ind = 1 - (1 - pall) ** 9
out = {}
lines = []
P = lambda *a: lines.append(" ".join(str(x) for x in a))

# ---- 1. grid
d = pt - pw
P(f"cells {pw.size}; p_mp_transit - p_mp: mean {d.mean():.4f}, max {d.max():.3f}; cells with diff > 0.1: {(d > 0.1).mean():.3%}, > 0.3: {(d > 0.3).mean():.3%}")
P(f"p_mp_transit < p_mp anywhere (beyond 64-vs-16 transit MC noise)? min diff {d.min():.3f}")
m = (pall > 0.02) & (pall < 0.98)
P(f"cells with 0.02 < p_window < 0.98: {m.mean():.3%}; there the transit rate relative to independence: "
  f"median (p_tr - p_w)/(1-(1-p_w)^9 - p_w) = {np.median(((pt - pall) / np.maximum(ind - pall, 1e-9))[m]):.2f} (0 = fully correlated windows, 1 = independent)")
# by G: fraction of the transition region that is noise-like
for gi, G in enumerate(ax["G"]):
    mm = m[gi]
    if mm.sum() == 0: continue
    r = ((pt[gi] - pall[gi]) / np.maximum(ind[gi] - pall[gi], 1e-9))[mm]
    P(f"  G {G:5.2f}: transition cells {mm.sum():6d}, median independence index {np.median(r):.2f}, mean p_tr - p_w {np.mean((pt[gi]-pw[gi])[mm]):.3f}")
# per-field-of-view asymmetry
fa = np.abs(pt1 - pt2)
P(f"|p_tr fov1 - fov2|: mean {fa.mean():.4f}; cells > 0.3: {(fa > 0.3).mean():.3%}; max {fa.max():.2f}")
P(f"p_mp_transit standard error: max {se.max():.3f}")
# far field (rho_al = 3000, rho_ac = 3000): single-star noise peaks
P("far field (3000, 3000) p_mp / p_mp_transit by G at dG 10:",
  [(G, round(float(pw[gi, -1, -1, -1]), 4), round(float(pt[gi, -1, -1, -1]), 4)) for gi, G in enumerate(ax["G"])])
P("zero-separation (0,0) p_mp_transit max over G, dG:", float(pt[:, :, 0, 0].max()))

# figure 1: along-scan profiles at rho_ac = 0 (and 300)
Gs = [6.0, 10.0, 13.0, 16.0, 19.0, 21.0]; dGs = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
for rac_v in (0.0, 300.0):
    ja = int(np.argmin(np.abs(ax["rho_ac"] - rac_v)))
    fig, axs = plt.subplots(2, 3, figsize=(15, 8.5), sharex=True, sharey=True)
    cmap = plt.get_cmap("viridis")
    for k, G in enumerate(Gs):
        a_ = axs.flat[k]; gi = int(np.argmin(np.abs(ax["G"] - G)))
        for j, dg in enumerate(dGs):
            di = int(np.argmin(np.abs(ax["dG"] - dg))); col = cmap(j / (len(dGs) - 1))
            a_.plot(ax["rho_al"], pt[gi, di, :, ja], "-", color=col, lw=1.8, label=f"ΔG {dg:g}")
            a_.plot(ax["rho_al"], pw[gi, di, :, ja], "--", color=col, lw=1.0)
            a_.plot(ax["rho_al"], ind[gi, di, :, ja], ":", color=col, lw=0.8)
        a_.set_xscale("symlog", linthresh=100); a_.set_title(f"G = {ax['G'][gi]:g}, ρ_AC = {ax['rho_ac'][ja]:g} mas")
        a_.grid(alpha=0.3)
    axs.flat[0].legend(fontsize=8, loc="upper left")
    for a_ in axs[1]: a_.set_xlabel("ρ_AL [mas]")
    for a_ in axs[:, 0]: a_.set_ylabel("P(flag)")
    fig.suptitle("Multi-peak: per-transit any-AF-window (solid, simulated) vs per-window p_mp (dashed) vs independent windows 1-(1-p)^9 (dotted)")
    fig.tight_layout(); fig.savefig(f"{outd}/mp_profiles_rac{int(rac_v)}.png", dpi=110); plt.close(fig)
# figure 2: maps of the difference over (rho_al, dG) at rho_ac = 0
fig, axs = plt.subplots(2, 3, figsize=(15, 8), sharex=True, sharey=True)
for k, G in enumerate(Gs):
    a_ = axs.flat[k]; gi = int(np.argmin(np.abs(ax["G"] - G)))
    im = a_.pcolormesh(ax["rho_al"], ax["dG"], d[gi, :, :, 0], vmin=0, vmax=1, cmap="magma", shading="nearest")
    a_.set_xscale("symlog", linthresh=100); a_.set_title(f"G = {ax['G'][gi]:g}: p_mp_transit − p_mp (ρ_AC 0)")
for a_ in axs[1]: a_.set_xlabel("ρ_AL [mas]")
for a_ in axs[:, 0]: a_.set_ylabel("ΔG")
fig.colorbar(im, ax=axs, shrink=0.8); fig.savefig(f"{outd}/mp_diff_maps.png", dpi=110); plt.close(fig)

# ---- 2. test set
grid = (ax["G"], ax["dG"], ax["rho_al"], ax["rho_ac"])
I = {n: RGI(grid, v, bounds_error=False, fill_value=None) for n, v in
     (("pw", pw), ("pt", pt), ("pt1", pt1), ("pt2", pt2))}
def look(n, G, dG, ral, rac):
    x = np.c_[np.clip(G, grid[0][0], grid[0][-1]), np.clip(dG, 0, grid[1][-1]),
              np.clip(np.abs(ral), 0, grid[2][-1]), np.clip(np.abs(rac), 0, grid[3][-1])]
    return I[n](x)
P0 = 0.01
flagp = lambda p: P0 + (1 - P0) * np.clip(p, 0, 0.99)
for name, path in (("v1", gv1), ("v2-pilot", gv2)):
    g = ipc.open_file(path).read_all().to_pandas()
    dG = g.Gc - g.Gh; neg = dG < 0
    Gp = np.where(neg, g.Gc, g.Gh); ral = np.where(neg, -g.ral, g.ral); adG = np.abs(dG)
    inside = (np.abs(g.ral) <= 3000) & (np.abs(g.rac) <= 3000)
    g["p_win"] = np.where(inside, look("pw", Gp, adG, ral, g.rac), 0.0)
    g["p_tr_pool"] = np.where(inside, look("pt", Gp, adG, ral, g.rac), 0.0)
    col = np.where(ral >= 0, g.fov, 3 - g.fov)
    p1 = look("pt1", Gp, adG, ral, g.rac); p2 = look("pt2", Gp, adG, ral, g.rac)
    g["p_tr"] = np.where(inside, np.where(col == 1, p1, p2), 0.0)
    g["flag_dr4"] = (g.n_ccd_mp > 0).astype(int)              # the DR4 definition on the simulation
    g["win_frac"] = g.n_ccd_mp / g.n_ccd
    obs = g.flag_dr4.to_numpy()
    def ll(p):
        q = flagp(p); return float(np.sum(np.where(obs == 1, np.log(q), np.log1p(-q))))
    P(f"\n[{name}] {g.star_id.nunique()} stars with a companion as the image secondary, {len(g)} transits")
    P(f"  simulated DR4 flags (any window): {obs.sum()}; mean simulated window fraction x transits: {g.win_frac.sum():.1f}")
    for c in ("p_win", "p_tr_pool", "p_tr"):
        P(f"  predicted sum {c:10s}: {g[c].sum():8.1f}   (with p0 {P0}: {flagp(g[c]).sum():8.1f}); flag log-lik {ll(g[c]):10.1f}")
    # calibration by predicted p_tr
    bins = [-0.001, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98, 1.001]
    g["bin"] = pd.cut(g.p_tr, bins)
    cal = g.groupby("bin", observed=True).agg(n=("flag_dr4", "size"), obs=("flag_dr4", "mean"), p_tr=("p_tr", "mean"),
                                              p_win=("p_win", "mean"), win_frac=("win_frac", "mean"))
    P("  calibration in bins of predicted p_tr (per-FoV):\n" + cal.round(3).to_string())
    g["binw"] = pd.cut(g.p_win, bins)
    calw = g.groupby("binw", observed=True).agg(n=("flag_dr4", "size"), obs=("flag_dr4", "mean"), p_win=("p_win", "mean"),
                                                p_tr=("p_tr", "mean"), win_frac=("win_frac", "mean"))
    P("  calibration in bins of predicted p_win (the old model):\n" + calw.round(3).to_string())
    st = g.groupby("star_id").agg(Gh=("Gh", "first"), dG=("Gc", "first"), rho_med=("ral", lambda x: 0), n=("t", "size"),
                                  obs=("flag_dr4", "sum"), old_ipd=("ipd", lambda x: int((x == 1).sum())),
                                  pred_win=("p_win", "sum"), pred_tr=("p_tr", "sum"))
    st["dG"] = st.dG - st.Gh
    st["rho_med"] = g.assign(r=np.hypot(g.ral, g.rac)).groupby("star_id").r.median()
    sel = st[(st.obs > 0) | (st.pred_tr > 0.5) | (st.pred_win > 0.5)].sort_values("pred_tr", ascending=False)
    P(f"  stars with a flag or a predicted flag ({len(sel)}):\n" + sel.round(2).to_string())
    g.drop(columns=["bin", "binw"]).to_csv(f"{outd}/testset_{name}_pred.csv", index=False)
open(f"{outd}/effect_summary.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
