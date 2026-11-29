#!/usr/bin/env python3
"""Which stars' truth changed between two truth builds (inputs/truth_hosts.arrow, truth_companions.arrow), and why.
    python3 -I truth_compare.py <old inputs dir> <new inputs dir> <out csv>
Per star: host fields that differ (mass, log_age, feh, class, WD envelope, photometry), companion set changes
(count, kinds, masses, periods, photometry, WD envelopes)."""
import sys, csv
import numpy as np, pyarrow.feather as f

old, new, out = sys.argv[1:4]
h2 = f.read_table(f"{old}/truth_hosts.arrow").to_pydict(); h3 = f.read_table(f"{new}/truth_hosts.arrow").to_pydict()
c2 = f.read_table(f"{old}/truth_companions.arrow").to_pydict(); c3 = f.read_table(f"{new}/truth_companions.arrow").to_pydict()
def rows(h):
    return {h["star_id"][i]: {k: h[k][i] for k in h} for i in range(len(h["star_id"]))}
def comps(c):
    d = {}
    for i in range(len(c["star_id"])):
        d.setdefault(c["star_id"][i], []).append({k: c[k][i] for k in c})
    return d
H2, H3, C2, C3 = rows(h2), rows(h3), comps(c2), comps(c3)
def eq(a, b):
    if isinstance(a, float) or isinstance(b, float):
        return (np.isnan(a) and np.isnan(b)) or a == b
    return a == b
HOST = ["host_class", "mass", "mass_init", "log_age", "feh", "wd_atm", "log_tcool", "MG", "MBP", "MRP", "Teff", "logg"]
COMP = ["kind", "mass", "P_days", "e", "inc", "omega", "Omega", "tp_mjd", "MG", "wd_atm"]
stats = {}
with open(out, "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["star_id", "host_class_old", "host_class_new", "changed", "host_fields", "n_comp_old", "n_comp_new", "comp_fields",
                "mass_old", "mass_new", "log_age_old", "log_age_new"])
    for s in sorted(H3):
        a, b = H2[s], H3[s]
        hf = [k for k in HOST if not eq(a[k], b[k])]
        ca, cb = C2.get(s, []), C3.get(s, [])
        cf = set()
        if len(ca) != len(cb):
            cf.add("n")
        for x, y in zip(ca, cb):
            cf |= {k for k in COMP if not eq(x[k], y[k])}
        ch = bool(hf or cf)
        w.writerow([s, a["host_class"], b["host_class"], int(ch), ";".join(hf), len(ca), len(cb), ";".join(sorted(cf)),
                    a["mass"], b["mass"], a["log_age"], b["log_age"]])
        key = ("host " + ",".join(x for x in ["mass", "log_age", "feh", "wd_atm"] if x in hf) if hf else "host same") + \
              (" | comps " + ("n" if "n" in cf else "orbits/phys") if cf else " | comps same")
        stats[key] = stats.get(key, 0) + 1
n = len(H3); nch = sum(v for k, v in stats.items() if k != "host same | comps same")
print(f"{nch} of {n} stars' truth changed")
for k, v in sorted(stats.items(), key=lambda kv: -kv[1]):
    print(f"  {v:5d}  {k}")
