#!/usr/bin/env python3
"""How much the response-colour far-field rules move the near field: the new base table against the allon table,
cell by cell. Both use the same seeds, transits and grid, so a difference is the rule change alone (the gate, the
smear and the calibration flux without a separately seen secondary; the template colour equal for equal colours).
Usage: nearfield_diff.py <allon table> <new base table>"""
import sys, numpy as np, pyarrow.ipc as ipc
a = ipc.open_file(sys.argv[1]).read_all(); b = ipc.open_file(sys.argv[2]).read_all()
for c in ("G", "dG", "rho_al", "rho_ac"):
    if not np.array_equal(a[c].to_numpy(), b[c].to_numpy()): sys.exit(f"grids differ in {c}")
G = a["G"].to_numpy(); ral = a["rho_al"].to_numpy().astype(float); rac = a["rho_ac"].to_numpy().astype(float)
siso = np.sqrt(a["c_var_iso"].to_numpy())
dsh = (b["c_frac"].to_numpy() - a["c_frac"].to_numpy()) * ral / siso          # shift change in sigma_iso
dmp = b["p_mp_transit"].to_numpy() - a["p_mp_transit"].to_numpy()
dsm = b["p_sm"].to_numpy() - a["p_sm"].to_numpy()
near = ral < 2900
print(f"cells {len(G)}; near field (rho_al < 2900) {near.sum()}")
print(f"identical cells (all of c_frac, p_mp_transit, p_sm): {np.mean((dsh == 0) & (dmp == 0) & (dsm == 0)):.3f}")
print(" G      frac|dshift|>0.1sig  >0.5sig   max|dshift|/sig  frac|dp_mp|>0.02  max|dp_mp|  max|dp_sm|")
for g in np.unique(G):
    k = (G == g) & near
    print(f"{g:5.2f}  {np.mean(np.abs(dsh[k]) > 0.1):10.4f}  {np.mean(np.abs(dsh[k]) > 0.5):10.4f}  {np.max(np.abs(dsh[k])):12.3f}  "
          f"{np.mean(np.abs(dmp[k]) > 0.02):12.4f}  {np.max(np.abs(dmp[k])):9.3f}  {np.max(np.abs(dsm[k])):9.3f}")
