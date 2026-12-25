"""release34.py - build the release candidate, then one joint gate over tables, figures and prose (protocol section 14).

The candidate is written to a private staging folder. The gate reads the files back as they would leave and compares them
with the register of exact values, with each other, and with what the feasibility read already made public. Only a
candidate with no finding is moved to release/. A finding never quotes a number.
"""
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

import config34 as K
import disclose34 as D

# Single spaces only: two or more separate the columns of a printed table, whose counts are checked cell by cell.
PEOPLE = r"people|persons?|participants?|patients?|members|individuals|cases|specimens?|men|women"
PROSE = {"a small count of people in words": re.compile(rf"(?<![\w.,-])([1-9]|1\d|20) (?:\w+ ){{0,2}}(?:{PEOPLE})\b", re.I),
         "a small n": re.compile(r"\bn\s*(?:=|of|about)?\s*([1-9]|1\d|20)\b(?![\d,.%])", re.I),
         "a calendar date": re.compile(r"\b(?:19|20)\d\d-\d\d-\d\d\b"),
         "a long number that could be an identifier": re.compile(r"(?<![\w.])\d{7,}(?!\w)"),
         "a path, project or address": re.compile(r"/home/|/root/|gs://|\bwb-[a-z]|@\w", re.I),
         "a p-value": re.compile(r"\bp\s*[<=]\s*0?\.\d", re.I)}
COUNT_TABLES = ("3", "3b", "4", "8")


def text_table(tid, title, d, note):
    d = d.astype(str)
    w = {c: max(len(c), int(d[c].str.len().max()) if len(d) else 0) for c in d.columns}
    num = {c: d[c].str.fullmatch(r"[+-]?[\d.]*%?").all() for c in d.columns}
    line = lambda r: "  ".join(str(x).rjust(w[c]) if num[c] else str(x).ljust(w[c]) for c, x in zip(d.columns, r)).rstrip()  # noqa: E731
    return "\n".join([f"\n--- Table {tid}. {title}", line(d.columns), *map(line, d.itertuples(index=False)), *([note] if note else [])])


def order(tables):
    return sorted(tables, key=lambda k: (int(re.match(r"\d+", k)[0]), k))


def body(head, status, tables, extra=()):
    return "\n".join([*head, f"STATUS: {status}", *extra] + [text_table(k, *tables[k]) for k in order(tables)]) + "\n"


def stage(folder, head, status, tables, extra, figures):
    """Write the candidate. figures: [(function, args)]. Returns the text drawn in each figure."""
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    for k in order(tables):
        tables[k][1].to_csv(folder / f"table_{k}.csv", index=False)
    drawn = {}
    for fn, src, args in figures:
        try:
            drawn[src] = fn(folder, *args)
        except Exception as exc:
            extra = [*extra, f"A figure was not drawn ({fn.__name__}: {type(exc).__name__}). The tables are complete."]
    (folder / "ALL_TABLES.txt").write_text(body(head, status, tables, extra))
    return drawn


def prose_findings(text, where):
    return [f"{where}: {what}" for what, rx in PROSE.items() if rx.search(text)]


def _numbers(text):
    return {float(x.replace(",", "")) for x in re.findall(r"\d[\d,]*\.?\d*", text) if x.strip(",.")}


def bound_counts(k, d, register):
    """Bind each displayed count to its exact registered cell, not to any number in the table."""
    rows = {(co, st, va, le): n for t, co, st, va, le, n in register if t == k}
    stages = {label: key for key, label in K.STAGES.items()}
    variables = {label: key for key, label in {**K.JUDGED, **K.CLINICAL, **K.CAPTURE}.items()}
    base = K.ROUND_REFERENCE if k == "3b" else K.ROUND
    bad = False
    for r in d.to_dict("records"):
        for c, value in r.items():
            if not D.COUNT_COL.search(c) or not re.fullmatch(r"\d+", value):
                continue
            if k == "3":
                key = (r["cohort"], stages.get(r["stage"]), "total", "all")
            elif k == "3b":
                key = ("Everyone with EHR", stages.get(r["stage"], "S0"), "total", "all")
            elif k == "4":
                key = (K.POOLED, c.split()[-1], variables.get(r["variable"]), D.POOL if r["level"].startswith("Combined:") else r["level"])
            elif k == "8":
                key = (r["cohort"], "L4", "timing", r["specimen_relative_to_index"])
            else:
                return False
            n = rows.get(key)
            if n is None or D.small(n) or D.shown(n, base) != int(value):
                bad = True
    return not bad


def joint_gate(folder, drawn, a, head):
    """Every reason not to release the staged files. An empty list is the only pass."""
    bad = a.R.audit(K.NESTED, a.who, K.POOLED)
    bad += [f"too close to a count that is already public: {what}" for what, public, new, base in a.priors() if D.near_prior(public, new, base)]
    files = {p.name: p for p in folder.iterdir()}
    want = {f"table_{k}.csv" for k in a.T} | {"ALL_TABLES.txt"} | {"figure1_cascade.png", "figure2_representation.png"}
    bad += [f"unexpected file {n}" for n in files if n not in want]
    text = files["ALL_TABLES.txt"].read_text()
    # Tables, as written.
    for k in a.T:
        d = pd.read_csv(files[f"table_{k}.csv"], dtype=str, keep_default_na=False)
        bad += D.scan_released(d, f"table {k}")
        cols = [c for c in d.columns if D.COUNT_COL.search(str(c))]
        if cols and k not in COUNT_TABLES:
            bad.append(f"table {k}: a count column in a table that should have none")
        base = K.ROUND_REFERENCE if k == "3b" else K.ROUND
        known = {D.shown(n, base) for t, *_, n in a.R.rows if t == k and not D.small(n)} | {0}
        for c in cols:
            v = pd.to_numeric(d[c], errors="coerce").dropna()
            if not set(v.astype(int)) <= known:
                bad.append(f"table {k}: a count that was never registered")
        if k in COUNT_TABLES and not bound_counts(k, d, a.R.rows):
            bad.append(f"table {k}: count does not match its registered cell")
        # What is printed in the text file must be the same table.
        if text_table(k, a.T[k][0], d, a.T[k][2]).strip() not in text:
            bad.append(f"table {k}: the text file and the CSV differ")
    # Prose: everything in the file, including titles, notes, status lines and cells.
    bad += prose_findings(text, "text")
    # Figures: each number drawn must be in the table the figure is made from, or be part of its axis or its limits.
    for src, items in drawn.items():
        d = pd.read_csv(files[f"table_{src}.csv"], dtype=str, keep_default_na=False)
        cells = _numbers(" ".join(d.astype(str).to_numpy().ravel())) | _numbers(" ".join(d.columns))
        cells |= {float(f"{x:.0f}") for x in cells} | {90.0, K.PP_LIMIT, *K.RATIO_LIMIT}
        for t, tick in items:
            bad += prose_findings(t, f"figure of table {src}")
            if not tick and not _numbers(t) <= cells:
                bad.append(f"figure of table {src}: a number that is not in the table")
    return sorted(set(bad))
