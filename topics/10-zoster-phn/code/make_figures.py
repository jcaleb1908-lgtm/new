"""make_figures.py - the three planned figures, drawn only from the masked ALL_TABLES.txt that the run releases.

  python topics/10-zoster-phn/code/make_figures.py ALL_TABLES.txt figures/

It never sees participant data, so it can run anywhere. A masked bar is labelled "not shown", never drawn.
"""
import io
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

INK, BLUE, ORANGE, GREY = "#222222", "#1f5fa8", "#c2570c", "#9a9a9a"


def read(path):
    txt = Path(path).read_text()
    if "RELEASE CHECK: PASS" not in txt.split("\n=== ")[0]:
        raise SystemExit("this file did not come from a passed release check")
    out = {}
    for b in txt.split("\n=== ")[1:]:
        head, rest = b.split("\n", 1)
        out[head.split(" | ")[0]] = pd.read_csv(io.StringIO(rest.split("\nNote: ")[0]), dtype=str, keep_default_na=False)
    return out


def save(fig, out, name):
    p = Path(out) / name
    fig.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return str(p)


def flow(t, out):
    d = t["6"]
    fig, ax = plt.subplots(figsize=(7.2, .85 * len(d) + .4))
    ax.set_xlim(0, 10); ax.set_ylim(-len(d) + .4, .6); ax.axis("off")
    for i, r in d.iterrows():
        n = f"n = {int(float(r['people'])):,}" if r["people"] not in ("", "<=20", "hidden", "withheld") else "count not shown"
        step = r["step"][0].upper() + r["step"][1:]
        ax.text(3.6, -i, f"{step}\n{n}", ha="center", va="center", fontsize=8, color=INK, wrap=True,
                bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=INK, lw=.8))
        if i:
            ax.annotate("", (3.6, -i + .28), (3.6, -i + .72), arrowprops=dict(arrowstyle="->", color=INK, lw=.8))
            ex = r["excluded"]
            if ex not in ("", "0"):
                ax.text(8.2, -i + .5, f"Excluded: {ex if not ex[0].isdigit() else format(int(float(ex)), ',')}", fontsize=8, va="center", color=INK)
    return save(fig, out, "figure1_flow.png")


def timing(t, out):
    d = t["9"]
    v = pd.to_numeric(d["pct"], errors="coerce")
    fig, ax = plt.subplots(figsize=(7.2, 4))
    col = [BLUE if s.startswith("Day ") else GREY for s in d["first_start_nearest_index"]]
    ax.barh(range(len(d)), v.fillna(0), color=col, height=.7)
    for i, x in enumerate(v):
        ax.text((x if x == x else 0) + .5, i, f"{x:.1f}%" if x == x else "not shown", va="center", fontsize=8, color=INK)
    ax.set_yticks(range(len(d)), d["first_start_nearest_index"], fontsize=8)
    ax.invert_yaxis(); ax.set_xlabel("Share of the cohort (%)"); ax.set_xlim(0, max(v.max() * 1.15, 10))
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Nearest recorded systemic antiviral start to the first zoster code\n(blue: counted as treated)", fontsize=9, loc="left")
    return save(fig, out, "figure2_timing.png")


def forest(t, out):
    a = t["12"].loc[lambda d: d["role"].eq("co-primary")]
    rows = [("Primary", r["contrast"].split(" vs ")[0], r) for _, r in a.iterrows()]
    rows += [(r["analysis"], r["contrast"], r) for _, r in t["14"].iterrows()]
    labs = list(dict.fromkeys(r[0] for r in rows))
    groups = list(dict.fromkeys(r[1] for r in rows))
    fig, axs = plt.subplots(1, len(groups), figsize=(9.5, .3 * len(labs) + 1.4), sharey=True, sharex=True, squeeze=False)
    for ax, g in zip(axs[0], groups):
        for lab, gg, r in rows:
            if gg != g:
                continue
            i = labs.index(lab)
            if r["status"] != "estimated":
                ax.text(.02, i, "not estimated", fontsize=7, va="center", transform=ax.get_yaxis_transform(), color=INK)
                continue
            c = ORANGE if lab == "Primary" else BLUE
            ax.plot([float(r["ci_low"]), float(r["ci_high"])], [i, i], color=c, lw=1.4)
            ax.plot(float(r["difference_points"]), i, "s" if lab == "Primary" else "o", color=c, ms=6 if lab == "Primary" else 4.5)
        ax.axvline(0, color=INK, lw=.8)
        ax.set_title(f"{g}\nvs Non-Hispanic White", fontsize=9)
        ax.set_xlabel("Adjusted difference, percentage points", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0][0].set_yticks(range(len(labs)), [s[0].upper() + s[1:] for s in labs], fontsize=8)
    axs[0][0].invert_yaxis()
    return save(fig, out, "figure3_forest.png")


def main(src, out):
    t = read(src)
    if "12" not in t:
        raise SystemExit("the run stopped at its gates, so there is nothing to draw; table 7 has the reason")
    Path(out).mkdir(parents=True, exist_ok=True)
    return [flow(t, out), timing(t, out), forest(t, out)]


if __name__ == "__main__":
    print("\n".join(main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "figures")))
