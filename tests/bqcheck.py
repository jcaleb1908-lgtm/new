"""Checks a query and its parameters the way BigQuery would, before a mock answers it.

Why this exists. The first real run (2026-12-24) failed on three queries that every offline suite had passed, because
the mocks looked only at the query's label. One sent a STRUCT as a scalar array type; another sent 288,493 concept IDs
in one request. Neither needs BigQuery to be caught. Every suite now sends each query through check() first.
"""
import re

SCALAR = {"INT64", "FLOAT64", "STRING", "DATE", "BOOL", "TIMESTAMP", "DATETIME", "NUMERIC"}
MAX_REQUEST_BYTES = 8_000_000      # BigQuery refuses a request near 10 MB; stay clear of it
SEEN = []


def check(sql, params, label):
    SEEN.append(label)
    left = re.findall(r"\{[A-Za-z_]+\}", sql)
    assert not left, f"{label}: unfilled template {left}"
    code = re.sub(r"--[^\n]*", "", sql)
    used = set(re.findall(r"@([A-Za-z_]\w*)", re.sub(r"'[^']*'|`[^`]*`", "", code)))
    names = [p.name for p in params]
    assert len(names) == len(set(names)), f"{label}: a parameter is passed twice: {names}"
    assert used == set(names), f"{label}: the SQL uses {sorted(used)} but was given {sorted(names)}"
    size = len(sql)
    for p in params:
        assert p.typ in SCALAR, f"{label}: @{p.name} has type {p.typ}, which aou_core cannot send"
        for v in (p.value if p.array else [p.value]):
            size += len(str(v)) + 60           # each value travels as its own JSON object
            assert not hasattr(v, "dtype"), f"{label}: @{p.name} holds a numpy value ({type(v).__name__})"
            assert v is not None, f"{label}: @{p.name} holds a null"
            if p.typ == "INT64":
                assert isinstance(v, int), f"{label}: @{p.name} is INT64 but holds {type(v).__name__}"
            if p.typ == "STRING":
                assert isinstance(v, str), f"{label}: @{p.name} is STRING but holds {type(v).__name__}"
    pairs = {p.name: len(p.value) for p in params if p.name in ("key_ids", "key_sets")}
    assert len(set(pairs.values())) <= 1, f"{label}: key_ids and key_sets differ in length: {pairs}"
    assert size < MAX_REQUEST_BYTES, f"{label}: the request would be about {size:,} bytes"
    try:
        import sqlglot
    except ImportError:
        return
    sqlglot.parse_one(sql, read="bigquery")


def checked(fake):
    """Wrap a suite's mock so that no query reaches it unchecked."""
    def run(sql, params, label):
        check(sql, params, label)
        return fake(sql, params, label)
    return run


COUNTS_RX = (r"(persons?|people|patients|cases|events|exposed|population|answered|eligible|cohort|carriers|"
             r"^n$|^n_|^rows$|^stage_|with_|treated|_dates?$)")


def assert_masked(table_dir):
    """No printed table may hold a count of 1 to 20. Reads the CSV files show() wrote, which is what leaves."""
    import glob
    import os
    import pandas as pd
    bad = []
    for f in sorted(glob.glob(os.path.join(table_dir, "*.csv"))):
        if os.path.basename(f).startswith("_"):
            continue
        d = pd.read_csv(f, dtype=str, keep_default_na=False)
        for c in d.columns:
            if not re.search(COUNTS_RX, str(c), re.I) or re.search(r"pct|days|years|p25|ratio|per_", str(c), re.I):
                continue
            hit = [v for v in d[c] if re.fullmatch(r"([1-9]|1[0-9]|20)(\.0)?", str(v).strip())]
            if hit:
                bad.append(f"{os.path.basename(f)}:{c}={hit[:3]}")
    assert not bad, f"counts of 1 to 20 were printed: {bad}"
