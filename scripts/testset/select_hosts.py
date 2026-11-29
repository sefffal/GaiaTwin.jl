#!/usr/bin/env python3
"""Select the test-set hosts from the candidates of fetch_hosts.py.

    python -I select_hosts.py <host_candidates.csv> <G23H joint catalogue .arrow> <out hosts_dr3.parquet> (also writes hosts_dr3.arrow) [n=2000] [seed=20261126]

Cleaning (spurious faint parallaxes towards the Galactic plane): parallax_over_error > 20 and (ruwe < 2 or G < 18).
With it the surface density of the sample at |b| < 10 deg is within 7 % of that at |b| > 30 deg (it is 3.6x without),
at the cost of ~2 % of the real high-latitude stars, all at G > 18. The hosts' DR3 binarity does not matter: every
companion of the test set is simulated. Then `n` hosts at random (seeded), star_id 1..n in source-id order.
The G23H per-source noise terms (sig_AL per CCD, sig_att_radec, sig_cal) are attached where the source is in the
joint catalogue (G <= 16).
"""
import sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.ipc as ipc, pyarrow.compute as pc, pyarrow.parquet as pq

cand, cat, out = sys.argv[1], sys.argv[2], sys.argv[3]
n = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 20261126
d = pd.read_csv(cand)
keep = (d.parallax / d.parallax_error > 20) & ((d.ruwe < 2) | (d.phot_g_mean_mag < 18))
d = d[keep].reset_index(drop=True)
print(len(d), "candidates pass the cleaning")
rng = np.random.default_rng(seed)
d = d.iloc[np.sort(rng.choice(len(d), size=n, replace=False))].sort_values("source_id").reset_index(drop=True)
d.insert(0, "star_id", np.arange(1, n + 1, dtype=np.int64))
t = ipc.open_file(pa.memory_map(cat, "r")).read_all().select(
    ["gaia_source_id", "sig_AL", "sig_att_radec", "sig_cal", "astrometric_matched_transits_dr3", "astrometric_n_good_obs_al_dr3"])
t = t.filter(pc.is_in(t["gaia_source_id"], value_set=pa.array(d.source_id.to_numpy(np.int64))))
g = t.to_pandas().rename(columns={"gaia_source_id": "source_id"}).drop_duplicates("source_id")   # the catalogue repeats a few ids
d = d.merge(g, on="source_id", how="left")
print(d.sig_AL.notna().sum(), "hosts have G23H noise terms")
tb = pa.Table.from_pandas(d, preserve_index=False)
pq.write_table(tb, out)
import pyarrow.feather as feather
feather.write_feather(tb, out.rsplit(".", 1)[0] + ".arrow", compression="uncompressed")
print("wrote", len(d), "hosts to", out)
