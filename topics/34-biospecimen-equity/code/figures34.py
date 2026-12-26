"""figures34.py - the two figures of protocol 34, drawn only from the released CSV files, so a figure can show nothing
that the tables do not. Static PNG, light background."""
import re
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import config34 as K  # noqa: E402

plt.rcParams["text.parse_math"] = False      # "$25,000 to $75,000" is money, not a formula

INK, MUTED, GRID, SURFACE, BLUE, BAND = "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb", "#2a78d6", "#f0efec"
SHORT = {K.STAGES["S0"]: "Disease cohort", K.STAGES["S1"]: "Upstream data present", K.STAGES["S2"]: "Listed in table",
         K.STAGES["S3"]: "Plasma or serum available", K.STAGES["S4"]: "Available and dated", K.STAGES["L4"]: "+ 1 year of EHR before index",
         K.STAGES["P1"]: "Window possible",
         K.STAGES["P2"]: "+ listed", K.STAGES["P3"]: "+ available and dated", K.STAGES["P4"]: "Window ready"}


def _drawn(fig):
    """Every text the figure shows, for the release gate: (text, is it an axis tick?)."""
    fig.canvas.draw()
    ticks = {id(t) for ax in fig.axes for t in [*ax.get_xticklabels(), *ax.get_yticklabels()]}
    return [(t.get_text(), id(t) in ticks) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]


def _axes(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, colors=MUTED, labelsize=8)
    ax.set_axisbelow(True)


def cascade(folder):
    d = pd.read_csv(Path(folder) / "table_3.csv", dtype=str, keep_default_na=False)
    # A cohort whose size is withheld has no percentages to draw; its rows stay in the table.
    cohorts = [c for c in dict.fromkeys(d["cohort"]) if pd.to_numeric(d.loc[d["cohort"].eq(c), "pct_of_cohort"], errors="coerce").notna().any()]
    across = min(len(cohorts), 2)
    rows = -(-len(cohorts) // 2)
    fig, axs = plt.subplots(rows, across, figsize=(9 if across == 2 else 6.5, 2.5 * rows + 0.8), sharex=True, sharey=True, squeeze=False, facecolor=SURFACE)
    for ax, co in zip(axs.ravel(), cohorts):
        g = d[d["cohort"].eq(co)].reset_index(drop=True)
        v = pd.to_numeric(g["pct_of_cohort"], errors="coerce")
        _axes(ax)
        ax.barh(range(len(g)), v.fillna(0), height=0.62, color=BLUE)
        for i, x in enumerate(v):
            ax.text((0 if pd.isna(x) else x) + 1.5, i, "not shown apart" if pd.isna(x) else f"{x:.0f}%", va="center", fontsize=8,
                    color=MUTED if pd.isna(x) else INK)
        ax.set_yticks(range(len(g)), [SHORT.get(s, s) for s in g["stage"]], color=INK)
        ax.set_xlim(0, 112); ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis="x", color=GRID, lw=0.7)
        n = g["people"].iloc[0]
        ax.set_title(f"{co} (n about {int(n):,})" if n.isdigit() else co, loc="left", fontsize=9.5, color=INK, fontweight="bold")
    axs[0, 0].invert_yaxis()
    for ax in axs.ravel()[len(cohorts):]:
        ax.set_visible(False)
    for ax in axs[-1]:
        ax.set_xlabel("% of the disease cohort", fontsize=8.5, color=MUTED)
    fig.suptitle("From disease cohort to window-ready specimen", x=0.01, ha="left", fontsize=12, color=INK, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    out = Path(folder) / "figure1_cascade.png"
    text = _drawn(fig)
    fig.savefig(out, dpi=200, facecolor=SURFACE); plt.close(fig)
    return text


def _ci(s):
    m = re.fullmatch(r"([+-]?[\d.]+) to ([+-]?[\d.]+)", s)
    return (float(m[1]), float(m[2])) if m else None


def representation(folder, verdict):
    d = pd.read_csv(Path(folder) / "table_5a.csv", dtype=str, keep_default_na=False)
    y, pos, labels, heads = 0, [], [], []
    for v in dict.fromkeys(d["variable"]):
        heads.append((y, v)); y += 1
        for _ in range((d["variable"] == v).sum()):
            pos.append(y); y += 1
        y += 0.4
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 0.27 * y + 1.5), sharey=True, facecolor=SURFACE)
    for ax in (a, b):
        _axes(ax); ax.grid(axis="x", color=GRID, lw=0.7)
    a.axvspan(-K.PP_LIMIT, K.PP_LIMIT, color=BAND, zorder=0); a.axvline(0, color=MUTED, lw=0.8)
    b.axvspan(*K.RATIO_LIMIT, color=BAND, zorder=0); b.axvline(1, color=MUTED, lw=0.8)
    xa, xb = [-6.0, 6.0], [0.75, 1.33]
    for p, r in zip(pos, d.itertuples()):
        labels.append("\n".join(textwrap.wrap(r.level, 48)))
        ci, rc = _ci(r.ci90), _ci(r.ratio_ci90)
        if ci is None:
            a.text(0, p, "estimate and verdict not shown", va="center", ha="center", fontsize=7.5, color=MUTED,
                   bbox={"fc": BAND, "ec": "none", "pad": 1.5}); continue
        # Hollow = a level the protocol does not judge.
        face = SURFACE if r.verdict == "not judged" else BLUE
        for ax, c, x, w in ((a, ci, float(r.difference_points), xa), (b, rc, float(r.ratio), xb)):
            if c is None or (ax is b and c[0] <= 0):
                continue
            ax.plot(c, [p, p], color=BLUE, lw=2, solid_capstyle="round"); ax.plot(x, p, "o", ms=7, mfc=face, mec=BLUE, mew=1.5)
            w[0], w[1] = min(w[0], c[0]), max(w[1], c[1])
    a.set_xlim(xa[0] - 0.5, xa[1] + 0.5)
    b.set_xscale("log"); b.set_xlim(xb[0] / 1.03, xb[1] * 1.03)
    t = [x for x in (0.25, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 3) if xb[0] / 1.03 <= x <= xb[1] * 1.03]
    b.set_xticks(t, [f"{x:g}" for x in t]); b.minorticks_off()
    a.set_yticks(pos, labels, color=INK); a.set_ylim(y, -0.7)
    for p, v in heads:
        a.text(-0.01, p, v, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=8.5, color=INK, fontweight="bold")
    a.set_xlabel("Difference in share, percentage points (90% CI)", fontsize=8.5, color=MUTED)
    b.set_xlabel("Representation ratio (90% CI, log scale)", fontsize=8.5, color=MUTED)
    h = fig.get_figheight()
    fig.suptitle(f"Window-ready people compared with people for whom a window was possible. Overall: {verdict}",
                 x=0.01, y=1 - 0.12 / h, va="top", ha="left", fontsize=11, color=INK, fontweight="bold")
    fig.text(0.01, 0.12 / h, "Shaded: practical equivalence limits. Hollow marker: not judged.", fontsize=8, color=MUTED)
    fig.subplots_adjust(left=0.3, right=0.985, top=1 - 0.45 / h, bottom=0.85 / h, wspace=0.06)
    out = Path(folder) / "figure2_representation.png"
    text = _drawn(fig)
    fig.savefig(out, dpi=200, facecolor=SURFACE); plt.close(fig)
    return text
