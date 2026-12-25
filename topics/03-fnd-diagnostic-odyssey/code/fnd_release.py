"""fnd_release.py - topic 03. The one place where anything becomes eligible to leave the Workbench.

release() freezes the complete internal tables, then looks at every masked table, title, caption, the summary paragraph,
both figures and the groups behind every released count TOGETHER. It writes <run>/release/ only if nothing is wrong;
otherwise it raises and writes nothing. Jonathan still reads and approves the file: passing here is necessary, not
sufficient. Figures are drawn from the masked tables alone, so a figure cannot hold a number the tables do not."""
import hashlib
import io
import json
import re

import numpy as np
import pandas as pd

import aou_core as C
import fnd_config as F
import fnd_core as K

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
SERIES = {"FND": "#257de0", "comparator": "#f47230"}


def freeze(run):
    """A hash of every complete table, so that the released numbers can later be shown to come from this run."""
    d = run / "INTERNAL"
    if d.exists():
        h = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.glob("*.csv"))}
        (d / "FROZEN_INTERNAL.json").write_text(json.dumps({"version": F.VERSION, "files": h}, indent=1))


def joint_problems(shown):
    """shown: {arm: {group: who is in it}}, everything released with a count or a share, from every table. Looks for a
    small group, a small remainder, a small difference between nested groups, and any combination that isolates one."""
    bad = []
    for arm, M in shown.items():
        if not M:
            continue
        n = len(next(iter(M.values())))
        for k, v in M.items():
            if K.small(np.sum(v)) or K.small(n - np.sum(v)):
                bad.append(f"arm {arm}: '{k}' or its remainder is a small group")
        bad += [f"arm {arm}: '{a}' minus '{b}' is a small group" for a, b in K.unsafe_pairs(M)]
        hid, _ = C.leak_hidden({("all",): np.ones(n, bool), **M}, np.ones(n), known=(("all",),))
        bad += [f"arm {arm}: '{k}' helps to isolate a small group" for k in hid]
    return bad


def summary(T, status):
    """Plain sentences built only from the masked tables."""
    if "FND03_7.csv" not in T:
        return f"No outcome was analysed. Status: {status}"
    t = T["FND03_7.csv"].set_index("outcome")
    p = t.loc[F.OUTCOMES["visits_365"][4]]
    if p["status"] != "estimated":
        return f"The primary ratio was not estimated ({p['status']})."
    s = (f"In the 365 days before the index date, people with a repeated F44.4-F44.7 code had a mean of {p['mean_FND']} recorded "
         f"encounter-days and their matched symptom comparators {p['mean_comparator']}: adjusted ratio {p['ratio']} "
         f"(95% CI {p['lo']} to {p['hi']}).")
    q = t.loc[F.OUTCOMES["visits_730"][4]]
    if q["status"] == "estimated":
        s += f" Over 730 days the ratio was {q['ratio']} (95% CI {q['lo']} to {q['hi']})."
    return s + (" The index date is the first recorded code. It is not symptom onset, the ratio is not a diagnostic delay, "
                "and it does not show that any care was avoidable or that anything caused FND.")


def figures(T):
    """{file name: (matplotlib figure)}, drawn from the masked tables. Empty when the analysis did not get that far."""
    if not {"FND03_9.csv", "FND03_12.csv"} <= set(T):
        return {}
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.figure import Figure
    num = lambda s: pd.to_numeric(s, errors="coerce").to_numpy(float)

    def tidy(ax):
        for k in ("top", "right", "left"):
            ax.spines[k].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(colors=MUTED, length=0, labelsize=9)
        ax.set_axisbelow(True)
    t = T["FND03_9.csv"]
    x = -np.arange(1, len(t) + 1)                                    # earliest period on the left, index on the right
    f1 = Figure(figsize=(7.2, 6.4), facecolor="white", layout="constrained")
    a, b = f1.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 2]})
    for col, nm, lab in (("rate_FND", "FND", "Repeated FND code"), ("rate_comparator", "comparator", "Matched symptom comparator")):
        a.plot(x, num(t[col]), color=SERIES[nm], lw=2, marker="o", ms=8, mec="white", mew=2, label=lab)
    top = np.nanmax(np.r_[num(t["rate_FND"]), num(t["rate_comparator"]), 0.1])
    a.set_ylim(0, top * 1.3)                                         # room for the legend above the lines
    a.set_title("Recorded encounter-days per 91 days", loc="left", fontsize=11, color=INK)
    a.legend(frameon=False, fontsize=9, labelcolor=INK, loc="upper left")
    b.axhline(1, color=MUTED, lw=1)
    b.vlines(x, num(t["lo"]), num(t["hi"]), color=SERIES["FND"], lw=2)
    b.plot(x, num(t["ratio"]), "o", color=SERIES["FND"], ms=8, mec="white", mew=2)
    b.set_title("Adjusted ratio, FND over comparator (pointwise 95% CI)", loc="left", fontsize=11, color=INK)
    b.set_xticks(x, t["days_before"])
    b.set_xlabel("Days before the first recorded code (not symptom onset)", fontsize=9, color=MUTED)
    for ax in (a, b):
        tidy(ax); ax.grid(axis="y", color=GRID, lw=.8)
    s = T["FND03_12.csv"].iloc[::-1].reset_index(drop=True)
    y = np.arange(len(s))
    f2 = Figure(figsize=(8.6, 7.2), facecolor="white", layout="constrained")
    ax = f2.subplots()
    main = s["id"].eq("main").to_numpy()
    ax.axvline(1, color=MUTED, lw=1)
    ax.hlines(y, num(s["lo"]), num(s["hi"]), color=SERIES["FND"], lw=2)
    ax.plot(num(s["ratio"]), y, "o", color=SERIES["FND"], ms=8, mec="white", mew=2)
    ax.plot(num(s["ratio"])[main], y[main], "D", color=SERIES["FND"], ms=10, mec="white", mew=2)
    ax.set_yticks(y, [("" if m else i + "  ") + lab for i, lab, m in zip(s["id"], s["analysis"], main)])
    ax.set_xscale("log")
    lo, hi = np.nanmin(np.r_[num(s["lo"]), 1]), np.nanmax(np.r_[num(s["hi"]), 1])
    if np.isfinite([lo, hi]).all():
        ticks = [v for v in (.25, .5, .67, .8, 1, 1.25, 1.5, 2, 3, 4, 6) if lo * .85 <= v <= hi * 1.15]
        ax.set_xticks(ticks, [f"{v:g}" for v in ticks]); ax.set_xlim(lo * .9, hi * 1.1)
    ax.minorticks_off()
    for i, st in enumerate(s["status"]):
        if st != "estimated":
            ax.annotate("not estimated", (1, i), xytext=(6, 0), textcoords="offset points", va="center", fontsize=8, color=MUTED)
    f2.suptitle("Adjusted ratio of recorded encounter-days, FND over comparator (95% CI, log scale)", x=.01, ha="left", fontsize=11, color=INK)
    tidy(ax); ax.grid(axis="x", color=GRID, lw=.8)
    return {"FND03_fig2_trajectory.png": f1, "FND03_fig3_sensitivity.png": f2}


def figure_text(fig):
    from matplotlib.text import Text
    return [x.get_text() for x in fig.findobj(Text) if x.get_text()]


def release(run, status, code, shown):
    """Everything together, then one folder or nothing."""
    freeze(run)
    td = run / "tables"
    if (td / "ALL_TABLES.txt").exists():                              # aou_core's running copy has not been through this gate
        (td / "ALL_TABLES.txt").replace(td / "PRE_GATE_INTERNAL.txt")
    idx = pd.read_csv(td / "_index.csv", dtype=str, keep_default_na=False) if (td / "_index.csv").exists() else \
        pd.DataFrame(columns=["file", "title", "footnote"])
    T = {f: pd.read_csv(td / f, dtype=str, keep_default_na=False) for f in idx["file"]}
    said = summary(T, status)
    try:
        figs, fig_note = figures(T), ""
    except ImportError:
        figs, fig_note = {}, "Figures were not drawn: matplotlib is not installed. The tables hold every value."
    L = [f"FND03 ALL TABLES | {F.VERSION} | code h{code} | CDR {F.CDR_DATASET}", f"STATUS: {status}", "", said, fig_note, ""]
    for r in idx.itertuples():
        L += [f"### {r.file[:-4]} | {r.title}", (td / r.file).read_text().rstrip(), f"# {r.footnote}", ""]
    bad = K.release_problems(T) + joint_problems(shown)
    bad += K.text_problems("\n".join([status, said, *idx["title"], *idx["footnote"]]))
    for nm, f in figs.items():
        bad += [f"{nm}: {p}" for p in K.text_problems("\n".join(figure_text(f)))]
    if bad:
        # the reasons name groups, so they stay inside; the message carries only their number and kind
        (run / "INTERNAL").mkdir(exist_ok=True)
        (run / "INTERNAL" / "RELEASE_PROBLEMS_INTERNAL.txt").write_text("\n".join(sorted(set(bad))))
        kinds = sorted({re.sub(r"'[^']*'", "a group", b.split(": ", 1)[-1]) for b in bad})
        raise K.GateStop("; ".join(kinds) + ". The list is in INTERNAL/RELEASE_PROBLEMS_INTERNAL.txt")
    png = {}
    for nm, f in figs.items():
        buf = io.BytesIO(); f.savefig(buf, format="png", dpi=200); png[nm] = buf.getvalue()
    out = run / "release"
    out.mkdir(parents=True, exist_ok=True)
    for nm, b in png.items():
        (out / nm).write_bytes(b)
    (out / "ALL_TABLES.txt").write_text("\n".join(L))
    return out / "ALL_TABLES.txt"
