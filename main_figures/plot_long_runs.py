"""Replot Figure 4 from the published counts for two single 100-round searches."""
import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


H, T, BOTH = "#15658A", "#C15B20", "#168075"
INK, GREY = "#1D2C39", "#526573"


def _table(ax, headings, rows, widths, tints, note):
    ax.set_axis_off()
    grid = ax.table(cellText=rows, colLabels=headings, colWidths=widths,
                    cellLoc="center", bbox=[0, 0, 1, 0.86])
    ax.text(0, 0.945, note, transform=ax.transAxes, fontsize=10, va="center")
    grid.auto_set_font_size(False)
    grid.set_fontsize(10)
    for (i, j), cell in grid.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_linewidth(1.6)
        cell.set_facecolor(INK if i == 0 else tints[j])
        cell.set_text_props(color="white" if i == 0 else INK,
                            weight="bold" if i == 0 or j == 0 else "normal")


def _draw(data, axes):
    def read(filename):
        with (data / filename).open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))

    a, b, c, d, e, f, g, h = axes.flat
    titles = [
        "Discovery over 100 rounds", "Heavy-atom distributions",
        "Recovery of reference scaffolds", "First appearances outside the reference",
        "Cyclic scaffolds in the final sets", "Selection from scaffolds seen in both runs",
        "Qualified molecules on shared scaffolds", "Predicted density differences",
    ]
    for ax, letter, title in zip(axes.flat, "abcdefgh", titles):
        ax.set_title(f"{letter}    {title}", loc="left", fontsize=12, pad=10,
                     color=INK, fontweight="bold")
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E3EAED", linewidth=0.7)
        ax.tick_params(length=3, color="#728792")

    # Each task has 10,000 returns per round. The two runs are not replicates.
    trajectory = read("by_round.csv")
    for task, color, marker in [("H", H, "o"), ("T", T, "s")]:
        rows = [r for r in trajectory if r["set"] == task]
        rounds = [int(r["round"]) for r in rows]
        for key, noun, style in [("unique", "molecules", "-"), ("scaffolds", "scaffolds", "--")]:
            counts = np.array([int(r["cumulative_" + key]) for r in rows])
            a.plot(rounds, counts / 1000, style, color=color, marker=marker,
                   markevery=(4 if task == "H" else 9, 10), ms=3.3, lw=1.6,
                   label=f"{task} {noun}  {counts[-1]:,}")
    a.set(xlabel="Round", ylabel="Distinct count (thousands)", xlim=(0, 101),
          ylim=(0, 610), xticks=[0, 25, 50, 75, 100])
    a.legend(loc="upper left", fontsize=8.2, ncols=2, columnspacing=1, handlelength=2.3)

    hist = read("histograms.csv")
    summary = {r["set"]: r for r in read("summary.csv")}
    ref_n = int(summary["H"]["reference_unique"])
    for task, color, marker in [("ref", GREY, "D"), ("H", H, "o"), ("T", T, "s")]:
        rows = [r for r in hist if r["set"] == task and r["feature"] == "size_dist"]
        label = (f"Reference (n = {ref_n:,})" if task == "ref" else
                 f"{task}   {float(summary[task]['heavy_atom_overlap_pct']):.1f}% overlap")
        b.plot([int(r["value"]) for r in rows], [float(r["percent_of_set"]) for r in rows],
               color=color, marker=marker, ms=3.1, lw=1.1, label=label,
               markerfacecolor=color if task == "H" else "white", markeredgewidth=0.9)
    b.set(xlabel="Heavy atoms per molecule", ylabel="Molecules (%)",
          xlim=(-0.5, 75), ylim=(-0.25, 10.5), xticks=range(0, 76, 15))
    b.legend(loc="upper right")

    coverage = read("reference_intersections.csv")
    labels = [r["size"].replace("_to_", "–").replace("_plus", "+") for r in coverage]
    bars = c.bar(labels, [float(r["recovery_pct"]) for r in coverage], color=BOTH, width=0.69)
    c.bar_label(bars, fmt="%.1f%%", padding=3)
    c.bar_label(bars, labels=[f"{r['each_total']} / {r['total']}" for r in coverage],
                label_type="center", color="white", fontweight="bold")
    union = summary["HT"]
    recovery = (f"{union['matched_scaffolds']} of {union['reference_scaffolds']} recovered "
                f"({float(union['scaffold_recovery_pct']):.1f}%)")
    c.text(0.01, 0.94, recovery, transform=c.transAxes, va="top")
    c.set(xlabel="Reference molecules per scaffold", ylabel="Reference scaffolds found (%)",
          ylim=(0, 107), yticks=range(0, 101, 25))

    # HT is a deduplicated union, with each scaffold assigned to its first block.
    blocks = read("by_25_rounds.csv")
    counts = {(r["set"], r["first_round"]): int(r["added_absent"]) for r in blocks}
    rows = []
    for r in blocks:
        if r["set"] == "HT":
            start = r["first_round"]
            rows.append([f"{start}–{r['last_round']}",
                         *[f"{counts[k, start]:,}" for k in ("H", "T", "HT")],
                         f"{float(r['added_absent_per_1000_added_unique']):.0f}"])
    _table(d, ["Rounds", "H", "T", "Union", "Union per 1,000\nnew molecules"],
           rows, [0.16, 0.15, 0.15, 0.21, 0.33],
           ["#F0F3F5", "#DAEAF2", "#F7E5DA", "#DCEFEA", "#DCEFEA"],
           f"{int(union['absent_scaffolds']):,} scaffolds among "
           f"{int(union['valid_unique']):,} distinct molecules")

    shared = json.loads((data / "shared_summary.json").read_text(encoding="utf-8-sig"))["shared"]
    retained = {r["task"]: int(r["retained_cyclic"]) for r in read("retention.csv")}
    both = shared["pair"]
    totals = [retained["H"] - both, both, retained["T"] - both]
    e.grid(False)
    bars = e.barh(["H only", "Both", "T only"], totals, height=0.56, color=[H, BOTH, T])
    e.bar_label(bars, labels=[f"{v:,}" for v in totals], padding=4)
    e.invert_yaxis()
    e.set(xlim=(0, max(totals) * 1.16), xlabel=f"Retained scaffolds (union = {sum(totals):,})")

    # The denominator here is restricted to scaffolds observed by both tasks.
    single = shared["union"] - both
    _table(f, [f"Shared pool\nn = {shared['rings']:,}", "Retained in T", "Excluded in T"],
           [["Retained in H", f"{both:,}", f"{shared['only_h']:,}"],
            ["Excluded in H", f"{shared['only_t']:,}", f"{shared['neither']:,}"]],
           [0.34, 0.33, 0.33], ["#DAEAF2", "#F7E5DA", "#F0F3F5"],
           f"{single:,} of {shared['union']:,} retained by one task only "
           f"({single / shared['union']:.1%})")

    ranked = read("shared_counts.csv")
    ranks = [int(r["rank"]) for r in ranked]
    for task, color, sign in [("H", H, 1), ("T", T, -1)]:
        vals = np.array([int(r[task + "_records"]) for r in ranked])
        g.bar(ranks, sign * vals, width=0.82, color=color, label=f"{task} (n = {vals.sum()})")
    g.axhline(0, color=INK, lw=0.8)
    g.set(xlim=(0, len(ranks) + 1), xlabel="Scaffold rank by combined count",
          ylabel="Qualified molecules", xticks=[1, 10, 20, 30, 40, 50, len(ranks)])
    g.set_yticks(range(-10, 21, 5), labels=[str(abs(i)) for i in range(-10, 21, 5)])
    g.legend(ncols=2, loc="upper right")

    # One dot per scaffold, stacked at the archived precision of 0.01 g/cm³.
    deltas = [float(r["H_minus_T_g_cm3"]) for r in read("representative_pairs.csv")]
    for value, count in sorted(Counter(deltas).items()):
        h.scatter([value] * count, range(1, count + 1), s=27, color=BOTH, linewidths=0)
    q1, median, q3 = np.percentile(deltas, [25, 50, 75])
    h.text(0.96, 0.93, f"{sum(v > 0 for v in deltas)} of {len(deltas)} higher in H\n"
           f"Median  {median:+.2f} g cm⁻³\nMiddle 50%  {q1:+.2f} to {q3:+.2f}",
           transform=h.transAxes, ha="right", va="top", linespacing=1.5,
           bbox={"facecolor": "white", "edgecolor": "none"})
    h.set(xlim=(0, max(deltas) + 0.02), ylim=(0, max(Counter(deltas).values()) + 1),
          xlabel="Predicted density difference, H − T (g cm⁻³)", ylabel="Scaffold pairs")


def render(root, out):
    """Write Fig4.pdf and Fig4.png to the provided output directory."""
    style = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
             "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GREY,
             "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
             "legend.frameon": False, "legend.fontsize": 9, "pdf.fonttype": 42}
    with plt.rc_context(style):
        fig, axes = plt.subplots(4, 2, figsize=(12, 13.5), facecolor="white")
        try:
            fig.suptitle("Figure 4    Scaffold discovery and task-specific selection",
                         x=.02, y=.99, ha="left", fontsize=15, weight="bold")
            fig.subplots_adjust(left=0.09, right=0.98, bottom=0.055, top=0.938,
                                wspace=0.25, hspace=0.58)
            _draw(Path(root) / "long_runs", axes)
            for ext in ("pdf", "png"):
                fig.savefig(Path(out) / f"Fig4.{ext}", dpi=160, facecolor="white")
        finally:
            plt.close(fig)
