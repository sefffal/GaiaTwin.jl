#!/usr/bin/env python3
"""v2 field cones: the v2 base cones with every re-fetched host's rows replaced by its wider cone.

    python -I build_field_v2.py <base field.arrow> <out field.arrow> <dir or file of fetch_field_ext.py outputs> ...
"""
import sys, glob, os
import pandas as pd, pyarrow as pa, pyarrow.feather as feather
base = feather.read_table(sys.argv[1]).to_pandas()
fs = []
for a in sys.argv[3:]:
    fs += sorted(glob.glob(os.path.join(a, "field_*.csv.gz"))) if os.path.isdir(a) else [a]
ext = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in fs], ignore_index=True)
ids = set(ext.star_id.unique())
# a re-fetched cone contains the old one (radius ≥ the old radius): check
old = base[base.star_id.isin(ids)].groupby("star_id").source_id.apply(set)
new = ext.groupby("star_id").source_id.apply(set)
miss = sum(len(old[s] - new[s]) for s in old.index)
print(f"{len(fs)} files, {len(ids)} hosts re-fetched, {len(ext)} rows; old sources missing from the new cones: {miss}")
out = pd.concat([base[~base.star_id.isin(ids)], ext[base.columns]], ignore_index=True)
feather.write_feather(pa.Table.from_pandas(out, preserve_index=False), sys.argv[2], compression="uncompressed")
print(len(out), "rows,", out.star_id.nunique(), "hosts")
