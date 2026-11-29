#!/usr/bin/env python3
"""Products-v2.1 of the test set: the stage-A stars recomputed without re-simulation (reinterim.jl, in
<dir>/products-v2.1) and the stars re-simulated with the new cone rule (stage B, merged by merge_products.jl into
<stage-B dir>), one table each; a re-simulated star replaces its stage-A rows. truth-v2.1 is truth/ (stage A) with
the re-simulated stars' rows replaced by stage B's.
    python -I combine_v21.py <test-set dir> <stage-B merged dir>"""
import sys, os
import pyarrow as pa, pyarrow.feather as feather, pyarrow.compute as pc

d, b = sys.argv[1], sys.argv[2]
def combine(a_path, b_path, out_path):
    A = feather.read_table(a_path); B = feather.read_table(b_path)
    if A.schema.names != B.schema.names:
        raise SystemExit(f"{out_path}: columns differ: {set(A.schema.names) ^ set(B.schema.names)}")
    B = B.cast(A.schema)
    keep = pc.invert(pc.is_in(A["star_id"], value_set=pc.unique(B["star_id"])))
    T = pa.concat_tables([A.filter(keep), B]).sort_by("star_id")
    feather.write_feather(T, out_path + ".tmp", compression="uncompressed"); os.replace(out_path + ".tmp", out_path)
    print(f"{out_path}: {A.filter(keep).num_rows} + {B.num_rows} rows, {len(pc.unique(T['star_id']))} stars")
p = f"{d}/products-v2.1"
combine(f"{p}/stars.arrow", f"{b}/products/stars.arrow", f"{p}/stars.arrow")
combine(f"{p}/catalogue.arrow", f"{b}/products/catalogue.arrow", f"{p}/catalogue.arrow")
os.makedirs(f"{d}/truth-v2.1", exist_ok=True)
for t in ("hosts", "companions", "catalogue", "field"):
    combine(f"{d}/truth/{t}.arrow", f"{b}/truth/{t}.arrow", f"{d}/truth-v2.1/{t}.arrow")
