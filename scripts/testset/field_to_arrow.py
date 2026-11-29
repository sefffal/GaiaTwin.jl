#!/usr/bin/env python3
"""Concatenate the field blocks of fetch_field.py into one Arrow file (one inode).
    python -I field_to_arrow.py <field dir> <out field.arrow>"""
import sys, glob
import pandas as pd, pyarrow as pa, pyarrow.feather as feather
fs = sorted(glob.glob(sys.argv[1] + "/field_*.csv.gz"))
d = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in fs], ignore_index=True)
feather.write_feather(pa.Table.from_pandas(d, preserve_index=False), sys.argv[2], compression="uncompressed")
print(len(fs), "blocks,", len(d), "sources,", d.star_id.nunique(), "hosts")
