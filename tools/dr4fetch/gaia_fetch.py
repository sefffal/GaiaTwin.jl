#!/usr/bin/env python3
"""
gaia_fetch.py -- resumable, throttled retrieval of Gaia epoch products for a
target list (DataLink products and TAP-only tables), for DR3 now and DR4 on
release day.

Design rules:
  * Targeted pulls only.  Every request names explicit source_ids; nothing ever
    scans a whole table.  EPOCH_IMAGE (113 TB in DR4) needs --allow-epoch-image
    and a byte budget.
  * Resumable.  A SQLite manifest records the state of every (product, source)
    pair: pending -> done | empty | absent | failed.  Killing the process at any
    point loses at most the batch in flight; re-running picks up where it
    stopped.  Output files are written to a temporary name and renamed.
  * Throttled.  One request at a time, a minimum interval between requests,
    exponential back-off with jitter on errors, Retry-After honoured, and the
    batch size halves after a failure and creeps back after successes.
  * Exact ids.  source_ids are read and carried as text / int64, never float
    (19-digit ids do not survive a float64 round trip).
  * Provenance.  The raw server response is kept (gzip) unless --no-raw, with
    its sha256 in the manifest.  The parsed table is written as Arrow IPC
    (Feather v2, zstd) so Julia can read it with Arrow.jl.

Subcommands
  plan      read the target list, look up the has_* availability flags by TAP,
            create manifest rows and print a byte budget.
  fetch     download pending DataLink products in throttled batches.
  tap       fetch TAP-only per-source tables (e.g. rvs_transit_description).
  cotemporal  query onboard_detection_af_xp around each transit of a target
            (what else was on the focal plane at that moment, both FoVs).
  convert   parse a local VOTable / zip (e.g. the DR4 prerelease) to Arrow.
  status    summarise the manifest.

Data: (c) ESA/Gaia/DPAC, https://www.cosmos.esa.int/web/gaia-users/license
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import random
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass, field

# ---------------------------------------------------------------------------
# Release configuration.  DR4 names come from the draft data model of
# 2026-06-26 (gaia-dr4-prerelease-draft-data-model.pdf); the TAP schema name
# and the RELEASE string are guesses until release day and can be overridden
# on the command line (--tap-schema, --release-string).
# ---------------------------------------------------------------------------

DATALINK_URL = "https://gea.esac.esa.int/data-server/data"
TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"


@dataclass
class Product:
    retrieval_type: str
    flag: str | None          # availability predicate on the flags table, or None
    bytes_per_source: float   # rough budget per source (table volume / rows)
    allowed_by_default: bool = True


@dataclass
class ReleaseCfg:
    release_string: str
    tap_schema: str
    flags_table: str          # table carrying the has_* flags, keyed by source_id
    products: dict = field(default_factory=dict)
    tap_tables: tuple = ()


RELEASES = {
    "DR3": ReleaseCfg(
        release_string="Gaia DR3",
        tap_schema="gaiadr3",
        flags_table="gaia_source",
        products={
            "EPOCH_PHOTOMETRY": Product("EPOCH_PHOTOMETRY", "has_epoch_photometry = 'true'", 12e3),
            "RVS": Product("RVS", "has_rvs = 'true'", 27e3),
            "XP_SAMPLED": Product("XP_SAMPLED", "has_xp_sampled = 'true'", 11e3),
            "XP_CONTINUOUS": Product("XP_CONTINUOUS", "has_xp_continuous = 'true'", 6e3),
        },
        tap_tables=("vari_epoch_radial_velocity", "nss_two_body_orbit", "vari_summary"),
    ),
    "DR4": ReleaseCfg(
        release_string="Gaia DR4",
        tap_schema="gaiadr4",
        flags_table="all_source_flags",
        products={
            # volume / rows from https://www.cosmos.esa.int/web/gaia/dr4 (2026-09-14)
            "EPOCH_ASTROMETRY": Product("EPOCH_ASTROMETRY", "has_epoch_astrometry = 'true'", 2.2e4 * 1.5),
            "EPOCH_PHOTOMETRY": Product("EPOCH_PHOTOMETRY", "has_epoch_photometry = 'true'", 2.6e3 * 1.5),
            "EPOCH_PHOTOMETRY_CCD": Product("EPOCH_PHOTOMETRY_CCD", "has_epoch_photometry = 'true'", 8.2e3 * 1.5),
            "EPOCH_PARAMETERS_RVS_SINGLE": Product("EPOCH_PARAMETERS_RVS_SINGLE", "has_epoch_rv = 'true'", 1.1e3 * 1.5),
            "EPOCH_PARAMETERS_RVS_DOUBLE": Product("EPOCH_PARAMETERS_RVS_DOUBLE", "has_epoch_rv = 'true'", 1e2),
            "EPOCH_SPECTRUM_RVS": Product("EPOCH_SPECTRUM_RVS", "has_epoch_rvs > 0", 1.6e5 * 1.5),
            "EPOCH_FLAGS_NSS": Product("EPOCH_FLAGS_NSS", None, 1e3),
            "EPOCH_SPECTRUM_XP_CROWDING": Product("EPOCH_SPECTRUM_XP_CROWDING", "has_epoch_xp = 'true'", 2e3),
            "EPOCH_SPECTRUM_XP": Product("EPOCH_SPECTRUM_XP", "has_epoch_xp = 'true'", 4.3e4 * 1.5, False),
            "RESIDUAL_IMAGE": Product("RESIDUAL_IMAGE", None, 5e4),
            "MEAN_SPECTRUM_RVS": Product("MEAN_SPECTRUM_RVS", None, 7.5e3),
            # magnitude dependent: ~8 kB per transit for 2-D windows (G<13),
            # <1 kB fainter; budget computed per star in plan_bytes()
            "EPOCH_IMAGE": Product("EPOCH_IMAGE", "has_epoch_image = 'true'", 4e4 * 1.5, False),
        },
        tap_tables=("rvs_transit_description", "spurious_signal", "nss_two_body_orbit",
                    "nss_vim_fl", "gaia_source_environment", "all_source_rvs"),
    ),
}


def epoch_image_bytes(g_mag: float | None, n_transits: int = 120) -> float:
    """Per-source EPOCH_IMAGE budget from the window sizes in the data model."""
    if g_mag is None or g_mag != g_mag:
        g_mag = 15.0
    if g_mag < 13:      # SM 240 + AF1 18x6 + AF2-9 8 x 18x12 float32 samples
        n = 240 + 108 + 8 * 216
    elif g_mag < 16:    # SM 60 + AF1 12 + AF2-9 8 x 18
        n = 60 + 12 + 8 * 18
    else:               # SM 60 + AF1 6 + AF2-9 8 x 12
        n = 60 + 6 + 8 * 12
    return n_transits * (4 * n + 400) * 1.5   # + per-window metadata, VOTable overhead


# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------

SCHEMA = """
CREATE TABLE IF NOT EXISTS items (
  release TEXT, product TEXT, source_id INTEGER, status TEXT,
  attempts INTEGER DEFAULT 0, batch TEXT, g_mag REAL, updated REAL,
  PRIMARY KEY (release, product, source_id));
CREATE TABLE IF NOT EXISTS batches (
  batch TEXT PRIMARY KEY, release TEXT, product TEXT, n_ids INTEGER,
  status TEXT, http INTEGER, nbytes INTEGER, sha256 TEXT, raw_path TEXT,
  arrow_path TEXT, started REAL, finished REAL, error TEXT);
CREATE INDEX IF NOT EXISTS items_status ON items (release, product, status);
"""


def open_manifest(root: str) -> sqlite3.Connection:
    os.makedirs(root, exist_ok=True)
    con = sqlite3.connect(os.path.join(root, "manifest.sqlite"), timeout=60)
    con.executescript(SCHEMA)
    con.execute("PRAGMA journal_mode=WAL")
    return con


def read_targets(path: str, column: str = "source_id") -> list[int]:
    """Read source_ids as text and convert to int exactly (no float)."""
    ids = []
    with open(path, newline="") as f:
        sample = f.read(4096)
        f.seek(0)
        has_header = not sample.strip().split("\n")[0].strip().isdigit()
        if has_header:
            rd = csv.DictReader(f)
            if column not in rd.fieldnames:
                sys.exit(f"column '{column}' not in {path}: {rd.fieldnames}")
            for row in rd:
                s = row[column].strip()
                if s:
                    ids.append(parse_id(s))
        else:
            for line in f:
                s = line.strip().split(",")[0]
                if s:
                    ids.append(parse_id(s))
    seen, out = set(), []
    for i in ids:
        if i not in seen:
            seen.add(i)
            out.append(i)
    return out


def parse_id(s: str) -> int:
    s = s.strip().replace("Gaia DR3 ", "").replace("Gaia DR4 ", "")
    if any(c in s for c in ".eE"):
        raise ValueError(f"source_id '{s}' looks like a float; 19-digit ids must be read as text")
    return int(s)


# ---------------------------------------------------------------------------
# HTTP with throttling and back-off
# ---------------------------------------------------------------------------

class Throttle:
    def __init__(self, min_interval: float, max_retries: int = 8, base_backoff: float = 5.0):
        self.min_interval = min_interval
        self.max_retries = max_retries
        self.base_backoff = base_backoff
        self._last = 0.0

    def wait(self):
        dt = time.monotonic() - self._last
        if dt < self.min_interval:
            time.sleep(self.min_interval - dt)
        self._last = time.monotonic()

    def request(self, url: str, data: dict | None, timeout: float = 600.0,
                user_agent: str = "GaiaTwin-dr4fetch/0.1") -> tuple[int, bytes, dict]:
        """POST (or GET) with retries.  Returns (http_code, body, headers).
        4xx other than 408/429 is returned immediately (a request error, not a
        transient one)."""
        body = urllib.parse.urlencode(data).encode() if data is not None else None
        last_err = None
        for attempt in range(self.max_retries + 1):
            self.wait()
            req = urllib.request.Request(url, data=body, headers={"User-Agent": user_agent})
            try:
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    return r.status, r.read(), dict(r.headers)
            except urllib.error.HTTPError as e:
                payload = e.read() if hasattr(e, "read") else b""
                if e.code not in (408, 429, 500, 502, 503, 504):
                    return e.code, payload, dict(e.headers or {})
                last_err = f"HTTP {e.code}: {service_message(payload)}"
                retry_after = (e.headers or {}).get("Retry-After")
            except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
                last_err = f"{type(e).__name__}: {e}"
                retry_after = None
            if attempt == self.max_retries:
                break
            delay = self.base_backoff * 2 ** attempt * (0.75 + 0.5 * random.random())
            if retry_after and str(retry_after).isdigit():
                delay = max(delay, float(retry_after))
            log(f"  transient error ({last_err}); retry {attempt + 1}/{self.max_retries} in {delay:.0f}s")
            time.sleep(min(delay, 900))
        raise RuntimeError(last_err or "request failed")


def service_message(payload: bytes) -> str:
    """Extract 'Message: ...' from the archive's HTML error page."""
    try:
        txt = payload.decode("utf-8", "replace")
    except Exception:
        return ""
    import re
    txt = re.sub(r"<[^>]+>", " ", txt)
    txt = re.sub(r"\s+", " ", txt)
    i = txt.find("Message:")
    return txt[i:i + 300] if i >= 0 else txt[:200]


def log(msg: str):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ---------------------------------------------------------------------------
# TAP
# ---------------------------------------------------------------------------

def tap_query(thr: Throttle, adql: str, tap_url: str = TAP_URL, fmt: str = "votable") -> bytes:
    code, body, _ = thr.request(tap_url, {"REQUEST": "doQuery", "LANG": "ADQL",
                                          "FORMAT": fmt, "QUERY": adql})
    if code != 200:
        raise RuntimeError(f"TAP HTTP {code}: {service_message(body)}\n{adql[:300]}")
    if b"QUERY_STATUS" in body[:20000] and b'value="ERROR"' in body[:20000]:
        raise RuntimeError(f"TAP error: {body[:2000]!r}")
    return body


def chunks(xs, n):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


# ---------------------------------------------------------------------------
# VOTable -> Arrow
# ---------------------------------------------------------------------------

def iter_votables(payload: bytes):
    """Yield astropy Tables from a VOTable, a gzip of one, or a zip of several."""
    from astropy.io.votable import parse
    if payload[:2] == b"\x1f\x8b":
        payload = gzip.decompress(payload)
    if payload[:2] == b"PK":
        with zipfile.ZipFile(io.BytesIO(payload)) as z:
            for name in z.namelist():
                if name.endswith("/"):
                    continue
                yield from iter_votables(z.read(name))
        return
    if not payload.strip():
        return
    vot = parse(io.BytesIO(payload), verify="ignore")
    for t in vot.iter_tables():
        yield t.to_table(use_names_over_ids=True)


def table_to_arrow(tab):
    """astropy Table -> pyarrow Table, keeping int64 ids exact and
    variable-length array columns as list columns."""
    import numpy as np
    import pyarrow as pa
    cols, names = [], []
    for name in tab.colnames:
        col = tab[name]
        data = col.data if hasattr(col, "data") else col
        mask = getattr(col, "mask", None)
        if data.dtype == object:
            # variable-length arrays: keep the element dtype (float32 spectra
            # and samples must not double in size on the way through)
            vals, edt = [], None
            for k, v in enumerate(data):
                if v is None or (mask is not None and np.ndim(mask) == 1 and mask[k]):
                    vals.append(None)
                else:
                    a = np.ma.asarray(v)
                    edt = edt or a.dtype
                    vals.append(np.ma.filled(a, fill_value=_fill(a.dtype)).ravel())
            typ = pa.list_(pa.from_numpy_dtype(edt)) if edt is not None and edt != object else None
            arr = pa.array(vals, type=typ)
        elif data.ndim > 1:     # fixed-size array column -> list column
            filled = np.ma.filled(np.ma.asarray(data), fill_value=_fill(data.dtype))
            arr = pa.array([r.ravel() for r in filled], type=pa.list_(pa.from_numpy_dtype(data.dtype)))
        else:
            if mask is not None and np.any(mask):
                arr = pa.array(np.ma.filled(data, _fill(data.dtype)),
                               mask=np.asarray(mask, dtype=bool))
            else:
                arr = pa.array(np.asarray(data))
        cols.append(arr)
        names.append(name)
    return pa.table(cols, names=names)


def _fill(dtype):
    import numpy as np
    if np.issubdtype(dtype, np.floating):
        return np.nan
    if np.issubdtype(dtype, np.bool_):
        return False
    if np.issubdtype(dtype, np.integer):
        return np.iinfo(dtype).min if np.issubdtype(dtype, np.signedinteger) else 0
    return None


def write_arrow(table, path: str):
    import pyarrow.feather as feather
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    feather.write_feather(table, tmp, compression="zstd")
    os.replace(tmp, path)


def write_bytes(data: bytes, path: str, compress: bool = True):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    with (gzip.open(tmp, "wb", compresslevel=6) if compress else open(tmp, "wb")) as f:
        f.write(data)
    os.replace(tmp, path)


def parse_payload_to_arrow(payload: bytes):
    import pyarrow as pa
    tabs = [table_to_arrow(t) for t in iter_votables(payload)]
    tabs = [t for t in tabs if t.num_rows > 0]
    if not tabs:
        return None
    if len(tabs) == 1:
        return tabs[0]
    try:
        return pa.concat_tables(tabs, promote_options="default")
    except TypeError:
        return pa.concat_tables(tabs, promote=True)


# ---------------------------------------------------------------------------
# plan
# ---------------------------------------------------------------------------

def cmd_plan(a):
    cfg = release_cfg(a)
    con = open_manifest(a.root)
    ids = read_targets(a.targets, a.id_column)
    products = selected_products(cfg, a)
    log(f"{len(ids)} targets, products {products}")
    thr = Throttle(a.min_interval)
    flags = {}
    if not a.no_flags:
        cols = sorted({p.flag.split()[0] for k, p in cfg.products.items()
                       if k in products and p.flag})
        mag = "phot_g_mean_mag" if a.release == "DR3" else None
        sel = ", ".join(["source_id"] + cols + ([mag] if mag else []))
        for ch in chunks(ids, a.tap_chunk):
            q = (f"SELECT {sel} FROM {cfg.tap_schema}.{cfg.flags_table} "
                 f"WHERE source_id IN ({','.join(map(str, ch))})")
            body = tap_query(thr, q, a.tap_url)
            for t in iter_votables(body):
                for row in t:
                    flags[int(row["source_id"])] = {c: _py(row[c]) for c in t.colnames}
            log(f"  flags: {len(flags)}/{len(ids)}")
    now = time.time()
    budget = {}
    for p in products:
        prod = cfg.products[p]
        n_new = 0
        for sid in ids:
            f = flags.get(sid)
            status = "pending"
            if prod.flag and not a.no_flags:
                status = "pending" if (f is not None and eval_flag(prod.flag, f)) else "absent"
            g = f.get("phot_g_mean_mag") if f else None
            cur = con.execute("INSERT OR IGNORE INTO items (release, product, source_id, status, g_mag, updated)"
                              " VALUES (?,?,?,?,?,?)", (a.release, p, sid, status, g, now))
            n_new += cur.rowcount
            if status == "pending":
                budget[p] = budget.get(p, 0.0) + (
                    epoch_image_bytes(g) if p == "EPOCH_IMAGE" else prod.bytes_per_source)
        con.commit()
        n_pend = con.execute("SELECT COUNT(*) FROM items WHERE release=? AND product=? AND status='pending'",
                             (a.release, p)).fetchone()[0]
        log(f"  {p:28s} new rows {n_new:7d}  pending {n_pend:7d}  ~{budget.get(p, 0) / 1e6:10.1f} MB")
    log(f"total budget ~{sum(budget.values()) / 1e6:.1f} MB (rough; VOTable overhead included)")


def eval_flag(expr: str, row: dict) -> bool:
    col, op, val = expr.split(None, 2)
    v = row.get(col)
    if v is None:
        return False
    val = val.strip("'")
    if op == "=":
        return str(v).lower() in ("true", "1") if val == "true" else str(v) == val
    if op == ">":
        return float(v) > float(val)
    raise ValueError(expr)


def _py(v):
    try:
        import numpy as np
        if isinstance(v, np.ma.core.MaskedConstant):
            return None
        if isinstance(v, (np.bool_,)):
            return bool(v)
        if isinstance(v, np.integer):
            return int(v)
        if isinstance(v, np.floating):
            return float(v)
        if isinstance(v, bytes):
            return v.decode()
    except Exception:
        pass
    return v


# ---------------------------------------------------------------------------
# fetch
# ---------------------------------------------------------------------------

def cmd_fetch(a):
    cfg = release_cfg(a)
    con = open_manifest(a.root)
    products = selected_products(cfg, a)
    thr = Throttle(a.min_interval, max_retries=a.max_retries)
    # a batch still 'running' was interrupted; its sources are still 'pending'
    con.execute("UPDATE batches SET status='abandoned' WHERE status='running'")
    con.commit()
    spent = 0
    for p in products:
        prod = cfg.products[p]
        batch_n = a.batch
        streak_ok = 0
        while True:
            rows = con.execute(
                "SELECT source_id FROM items WHERE release=? AND product=? AND status IN ('pending','failed')"
                " AND attempts < ? ORDER BY source_id LIMIT ?",
                (a.release, p, a.max_attempts, batch_n)).fetchall()
            if not rows:
                break
            ids = [r[0] for r in rows]
            if a.byte_budget and spent >= a.byte_budget:
                log(f"byte budget {a.byte_budget / 1e9:.2f} GB reached; stopping (re-run to continue)")
                return
            batch = hashlib.sha1(f"{a.release}|{p}|{ids[0]}|{ids[-1]}|{len(ids)}|{time.time()}".encode()).hexdigest()[:16]
            con.execute("INSERT INTO batches (batch, release, product, n_ids, status, started) VALUES (?,?,?,?,?,?)",
                        (batch, a.release, p, len(ids), "running", time.time()))
            con.execute(f"UPDATE items SET attempts = attempts + 1, batch=? WHERE release=? AND product=? "
                        f"AND source_id IN ({','.join('?' * len(ids))})", [batch, a.release, p] + ids)
            con.commit()
            params = {"RETRIEVAL_TYPE": prod.retrieval_type, "ID": ",".join(map(str, ids)),
                      "FORMAT": a.format, "DATA_STRUCTURE": a.data_structure,
                      "RELEASE": cfg.release_string, "VALID_DATA": "false"}
            t0 = time.time()
            try:
                code, body, hdr = thr.request(a.datalink_url, params, timeout=a.timeout)
            except RuntimeError as e:
                code, body, hdr = -1, b"", {}
                err = str(e)
            else:
                err = None if code == 200 else f"HTTP {code}: {service_message(body)}"
            if err:
                fail_batch(con, batch, a.release, p, ids, code, err)
                log(f"{p}: batch of {len(ids)} FAILED ({err[:160]})")
                if code in (400, 404) and len(ids) > 1:
                    batch_n = max(1, len(ids) // 2)   # isolate a bad id
                elif code not in (400, 404):
                    batch_n = max(1, batch_n // 2)
                streak_ok = 0
                continue
            sha = hashlib.sha256(body).hexdigest()
            raw_path = None
            if not a.no_raw:
                raw_path = os.path.join(a.root, "raw", a.release, p, f"{batch}.vot.gz")
                write_bytes(body, raw_path)
            try:
                tab = parse_payload_to_arrow(body)
            except Exception as e:
                fail_batch(con, batch, a.release, p, ids, code, f"parse: {e}")
                log(f"{p}: parse failure {e}")
                continue
            arrow_path, got = None, set()
            if tab is not None and tab.num_rows:
                arrow_path = os.path.join(a.root, "arrow", a.release, p, f"part-{batch}.arrow")
                write_arrow(tab, arrow_path)
                sid_col = "source_id" if "source_id" in tab.column_names else tab.column_names[0]
                got = {int(x) for x in tab.column(sid_col).to_pylist() if x is not None}
            now = time.time()
            con.execute("UPDATE batches SET status='done', http=?, nbytes=?, sha256=?, raw_path=?, arrow_path=?,"
                        " finished=? WHERE batch=?", (code, len(body), sha, raw_path, arrow_path, now, batch))
            for sid in ids:
                con.execute("UPDATE items SET status=?, updated=? WHERE release=? AND product=? AND source_id=?",
                            ("done" if sid in got else "empty", now, a.release, p, sid))
            con.commit()
            spent += len(body)
            streak_ok += 1
            if streak_ok >= 3 and batch_n < a.batch:
                batch_n = min(a.batch, batch_n * 2)
                streak_ok = 0
            log(f"{p}: {len(got)}/{len(ids)} sources, {len(body) / 1e6:.2f} MB in {time.time() - t0:.1f}s"
                f" (total {spent / 1e6:.1f} MB)")


def fail_batch(con, batch, release, product, ids, code, err):
    con.execute("UPDATE batches SET status='failed', http=?, error=?, finished=? WHERE batch=?",
                (code, err[:2000], time.time(), batch))
    con.execute(f"UPDATE items SET status='failed', updated=? WHERE release=? AND product=? "
                f"AND source_id IN ({','.join('?' * len(ids))})", [time.time(), release, product] + ids)
    con.commit()


# ---------------------------------------------------------------------------
# tap: per-source TAP-only tables
# ---------------------------------------------------------------------------

def cmd_tap(a):
    cfg = release_cfg(a)
    con = open_manifest(a.root)
    ids = read_targets(a.targets, a.id_column)
    thr = Throttle(a.min_interval, max_retries=a.max_retries)
    tables = a.table or list(cfg.tap_tables)
    for tname in tables:
        p = "TAP:" + tname
        now = time.time()
        for sid in ids:
            con.execute("INSERT OR IGNORE INTO items (release, product, source_id, status, updated)"
                        " VALUES (?,?,?,?,?)", (a.release, p, sid, "pending", now))
        con.commit()
        while True:
            rows = con.execute("SELECT source_id FROM items WHERE release=? AND product=? AND status IN "
                               "('pending','failed') AND attempts < ? ORDER BY source_id LIMIT ?",
                               (a.release, p, a.max_attempts, a.tap_chunk)).fetchall()
            if not rows:
                break
            ch = [r[0] for r in rows]
            con.execute(f"UPDATE items SET attempts = attempts + 1 WHERE release=? AND product=? "
                        f"AND source_id IN ({','.join('?' * len(ch))})", [a.release, p] + ch)
            con.commit()
            q = f"SELECT * FROM {cfg.tap_schema}.{tname} WHERE source_id IN ({','.join(map(str, ch))})"
            try:
                body = tap_query(thr, q, a.tap_url)
                tab = parse_payload_to_arrow(body)
            except Exception as e:
                fail_batch(con, "tap", a.release, p, ch, -1, str(e))
                log(f"{p}: chunk of {len(ch)} failed: {str(e)[:200]}")
                continue
            got = set()
            if tab is not None and tab.num_rows:
                tag = hashlib.sha1(f"{ch[0]}|{ch[-1]}|{len(ch)}".encode()).hexdigest()[:16]
                write_arrow(tab, os.path.join(a.root, "arrow", a.release, p.replace(":", "_"), f"part-{tag}.arrow"))
                got = {int(x) for x in tab.column("source_id").to_pylist()}
            now = time.time()
            for sid in ch:
                con.execute("UPDATE items SET status=?, updated=? WHERE release=? AND product=? AND source_id=?",
                            ("done" if sid in got else "empty", now, a.release, p, sid))
            con.commit()
            log(f"{p}: {len(got)}/{len(ch)} sources with rows")


# ---------------------------------------------------------------------------
# cotemporal: what else was on the focal plane at each transit
# ---------------------------------------------------------------------------

OBMT_TICK_NS = 204800      # transit_id stores OBMT in units of 204.8 us (bits 17..58)


def decode_transit_id(tid: int) -> dict:
    """transit_id bit layout (DR4 data model, epoch_image.transit_id)."""
    return {"obmt_ns": OBMT_TICK_NS * ((tid >> 17) & 0x000003FFFFFFFFFF),
            "fov": 1 + ((tid >> 15) & 0x03),
            "ccd_row": (tid >> 12) & 0x07,
            "ac_pix": tid & 0x0FFF}


def transit_id_range(obmt_lo_ns: int, obmt_hi_ns: int) -> tuple[int, int]:
    """Inclusive transit_id range covering every FoV, row and AC pixel for
    AF1 reference times in [obmt_lo_ns, obmt_hi_ns].  Because OBMT sits in the
    high bits, a time window is one contiguous transit_id interval, so a
    co-temporal query is a BETWEEN on an indexed key."""
    lo = (obmt_lo_ns // OBMT_TICK_NS) << 17
    hi = ((obmt_hi_ns // OBMT_TICK_NS) << 17) | 0x1FFFF
    return lo, hi


def cmd_cotemporal(a):
    """For each transit_id in --transits (CSV with a transit_id column, e.g.
    exported from a fetched EPOCH_ASTROMETRY file), query
    onboard_detection_af_xp for all detections within +-window seconds.  The
    other-FoV coincidence test and the co-temporal anomaly rates of the design
    note (part B) are computed from this table downstream."""
    cfg = release_cfg(a)
    thr = Throttle(a.min_interval, max_retries=a.max_retries)
    tids = sorted({parse_id(x) for x in read_column(a.transits, "transit_id")})
    w = int(a.window * 1e9)
    # merge overlapping windows to keep the query count down
    spans = []
    for t in tids:
        o = decode_transit_id(t)["obmt_ns"]
        lo, hi = o - w, o + w
        if spans and lo <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], hi)
        else:
            spans.append([lo, hi])
    log(f"{len(tids)} transits -> {len(spans)} time windows of +-{a.window}s")
    out = []
    for grp in chunks(spans, a.ranges_per_query):
        conds = " OR ".join("transit_id BETWEEN %d AND %d" % transit_id_range(lo, hi) for lo, hi in grp)
        q = f"SELECT * FROM {cfg.tap_schema}.onboard_detection_af_xp WHERE {conds}"
        tab = parse_payload_to_arrow(tap_query(thr, q, a.tap_url))
        if tab is not None:
            out.append(tab)
            log(f"  {tab.num_rows} detections")
    if out:
        import pyarrow as pa
        write_arrow(pa.concat_tables(out), a.out)
        log(f"wrote {a.out}")


def read_column(path: str, col: str) -> list[str]:
    with open(path, newline="") as f:
        return [r[col] for r in csv.DictReader(f) if r.get(col)]


# ---------------------------------------------------------------------------
# convert, status
# ---------------------------------------------------------------------------

def cmd_convert(a):
    with open(a.input, "rb") as f:
        payload = f.read()
    tab = parse_payload_to_arrow(payload)
    if tab is None:
        sys.exit("no rows")
    if a.source_ids:
        import pyarrow as pa
        import pyarrow.compute as pc
        keep = pa.array([parse_id(s) for s in a.source_ids.split(",")], type=pa.int64())
        tab = tab.filter(pc.is_in(tab.column("source_id"), value_set=keep))
    write_arrow(tab, a.output)
    log(f"wrote {tab.num_rows} rows x {tab.num_columns} columns to {a.output}")


def cmd_status(a):
    con = open_manifest(a.root)
    rows = con.execute("SELECT release, product, status, COUNT(*) FROM items GROUP BY 1,2,3 ORDER BY 1,2,3").fetchall()
    cur = None
    for rel, prod, st, n in rows:
        if (rel, prod) != cur:
            cur = (rel, prod)
            print(f"{rel} {prod}")
        print(f"    {st:8s} {n}")
    nb = con.execute("SELECT COALESCE(SUM(nbytes),0), COUNT(*) FROM batches WHERE status='done'").fetchone()
    print(f"downloaded {nb[0] / 1e6:.1f} MB in {nb[1]} batches")


# ---------------------------------------------------------------------------

def release_cfg(a) -> ReleaseCfg:
    cfg = RELEASES[a.release]
    if getattr(a, "tap_schema", None):
        cfg.tap_schema = a.tap_schema
    if getattr(a, "release_string", None):
        cfg.release_string = a.release_string
    return cfg


def selected_products(cfg: ReleaseCfg, a) -> list[str]:
    if a.products:
        ps = [p.strip().upper() for p in a.products.split(",")]
    else:
        ps = [k for k, p in cfg.products.items() if p.allowed_by_default]
    for p in ps:
        if p not in cfg.products:
            sys.exit(f"unknown product {p} for {a.release}; known: {list(cfg.products)}")
    if "EPOCH_IMAGE" in ps and not getattr(a, "allow_epoch_image", False):
        sys.exit("EPOCH_IMAGE is ~113 TB in DR4: pass --allow-epoch-image and set --byte-budget")
    return ps


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, targets=True):
        p.add_argument("--root", default="gaia_epoch_store", help="store directory (manifest, raw/, arrow/)")
        p.add_argument("--release", default="DR3", choices=list(RELEASES))
        p.add_argument("--release-string", help="override the RELEASE parameter (e.g. 'Gaia DR4')")
        p.add_argument("--tap-schema", help="override the TAP schema (e.g. gaiadr4)")
        p.add_argument("--tap-url", default=TAP_URL)
        p.add_argument("--datalink-url", default=DATALINK_URL)
        p.add_argument("--min-interval", type=float, default=2.0, help="seconds between requests")
        p.add_argument("--max-retries", type=int, default=8)
        p.add_argument("--max-attempts", type=int, default=4, help="per-source attempts before giving up")
        p.add_argument("--tap-chunk", type=int, default=500)
        if targets:
            p.add_argument("--targets", required=True, help="CSV with a source_id column (read as text)")
            p.add_argument("--id-column", default="source_id")

    p = sub.add_parser("plan")
    common(p)
    p.add_argument("--products")
    p.add_argument("--no-flags", action="store_true", help="skip the has_* lookup; mark all pending")
    p.add_argument("--allow-epoch-image", action="store_true")
    p.set_defaults(func=cmd_plan)

    p = sub.add_parser("fetch")
    common(p, targets=False)
    p.add_argument("--products")
    p.add_argument("--batch", type=int, default=100, help="max source_ids per DataLink request")
    p.add_argument("--format", default="votable")
    p.add_argument("--data-structure", default="DATAMODEL_GAIA", choices=["DATAMODEL_GAIA", "DATAMODEL_STANDARD"])
    p.add_argument("--timeout", type=float, default=900.0)
    p.add_argument("--no-raw", action="store_true", help="do not keep the raw responses")
    p.add_argument("--byte-budget", type=float, default=0.0, help="stop after this many bytes (0 = no limit)")
    p.add_argument("--allow-epoch-image", action="store_true")
    p.set_defaults(func=cmd_fetch)

    p = sub.add_parser("tap")
    common(p)
    p.add_argument("--table", action="append", help="TAP table (repeatable); default: the release's list")
    p.set_defaults(func=cmd_tap)

    p = sub.add_parser("cotemporal")
    common(p, targets=False)
    p.add_argument("--transits", required=True, help="CSV with a transit_id column")
    p.add_argument("--window", type=float, default=0.05, help="+- seconds around each AF1 reference time (0.05 s covers an AF/XP window crossing; ~1.3 s for RVS)")
    p.add_argument("--ranges-per-query", type=int, default=50)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_cotemporal)

    p = sub.add_parser("convert")
    p.add_argument("input")
    p.add_argument("output")
    p.add_argument("--source-ids", help="comma-separated subset to keep")
    p.set_defaults(func=cmd_convert)

    p = sub.add_parser("status")
    p.add_argument("--root", default="gaia_epoch_store")
    p.set_defaults(func=cmd_status)

    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
