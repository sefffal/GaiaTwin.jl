"""Merge parquet files (the universe fetches) into one Arrow IPC file with float64 / int64 columns.
    python3 to_arrow.py OUT.arrow IN1.parquet [IN2.parquet ...]"""
import sys, pyarrow as pa, pyarrow.parquet as pq, pyarrow.ipc as ipc
t = pa.concat_tables([pq.read_table(f) for f in sys.argv[2:]])
ints = {"pid", "source_id", "hp6", "n"}
t = t.cast(pa.schema([(f.name, pa.int64() if f.name in ints else pa.float64()) for f in t.schema]))
with ipc.new_file(sys.argv[1], t.schema) as w:
    w.write(t)
print(sys.argv[1], t.num_rows)
