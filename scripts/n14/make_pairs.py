#!/usr/bin/env python3
"""Pair table for scripts/n14/model.jl: one row per Hipparcos primary
(dr3pair_sample.parquet repeats 1,147 primaries across its magnitude bins).
Usage: python3 make_pairs.py <GaiaTempest fwdmodel dir> <GAIATWIN_DATA dir>"""
import os, sys
import pandas as pd, pyarrow as pa, pyarrow.feather as feather
FW, OUT = sys.argv[1:3]
d = pd.read_parquet(os.path.join(FW, "data", "dr3pair_sample.parquet"))
d = d[d.kind == "pair"].drop_duplicates("hip")
o = pd.DataFrame(dict(hip=d.hip.astype("int64"), gaia_source_id=d.gaia_source_id.astype("int64"),
                      G=d.phot_g_mean_mag_dr3.astype(float), dG=d.dG.astype(float),
                      dE_mas=d.dE_mas.astype(float), dN_mas=d.dN_mas.astype(float)))
feather.write_feather(pa.Table.from_pandas(o.reset_index(drop=True), preserve_index=False),
                      os.path.join(OUT, "pairs_n14.arrow"), compression="uncompressed")
print(len(o), "pairs")
