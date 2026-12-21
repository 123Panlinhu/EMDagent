"""Numerical redraws of Figures 2 and 3 using the archived matched runs.

Each of the 40 matched seeds contributes a row to every task and policy.
All pointwise intervals use the same 10,000 draws as benchmark/reanalyse.py.
Display offsets separate overlapping points and never change a measured value.
"""

import csv
from decimal import Decimal, ROUND_HALF_UP

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np


BLUE, ORANGE, GREEN = "#15658A", "#C15B20", "#168075"
INK, GREY, GRID = "#203342", "#536470", "#DCE4E9"
TASKS = (("H", BLUE, "o"), ("T", ORANGE, "s"))
BASE = ("htvs", "deterministic", "full")
BASE_LABELS = ("HTVS", "Fixed rules", "EMDagent")
DECISIONS = ("deterministic", "allocation_only", "parent_only", "full")
DECISION_LABELS = ("Fixed rules", "Allocation only", "Parent only", "EMDagent")
FEEDBACK = ("full", "no_source_feedback", "permuted_source_feedback")
BOOT = np.random.default_rng(20261213).integers(0, 40, (10000, 40))


def read_counts(root):
    with (root / "benchmark/counts.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    values = {(r["arm"], r["task"], int(r["seed_index"])):
              [int(r[k]) for k in ("qualified", "grouped", "returns")] for r in rows}
    if len(rows) != 960 or len(values) != 960:
        raise ValueError("Expected 960 distinct policy, task and seed combinations.")

    def get(arm, task, column=0):
        # For HT, add H and T at the same seed before taking differences or means.
        return np.array([sum(values[arm, t, i][column] for t in task) for i in range(40)])

    return get


def interval(x):
    lower, upper = np.quantile(x[BOOT].mean(axis=1), [.025, .975])
    return x.mean(), lower, upper


def number(value):
    return str(Decimal(str(value)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def panel(ax, label, title, grid="y"):
    ax.set_title(f"{label}    {title}", loc="left", pad=10, weight="bold", color=INK)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=.65)


def forest(ax, samples, labels, series, xlabel, zero=True):
    if zero:
        ax.axvline(0, color=GREY, lw=1, ls="--")
    y = np.arange(len(labels))
    for j, (name, color, marker) in enumerate(series):
        mean, lo, hi = np.array([interval(x) for x in samples[j]]).T
        ax.errorbar(mean, y + (j - .5) * .32, xerr=[mean-lo, hi-mean], fmt=marker,
                    color=color, capsize=3, ms=5, lw=1.5, label=name)
    ax.set_yticks(y, labels)
    ax.set_ylim(len(labels) - .55, -1.12)
    ax.set_xlabel(xlabel)
    ax.legend(loc="upper center", ncol=2)


def figure2(get):
    fig, axes = plt.subplots(4, 2, figsize=(10.8, 11.8), layout="constrained")
    fig.suptitle("Figure 2    Yield and structural coverage", x=.02,
                 ha="left", fontsize=15, weight="bold")
    a, b, c, d, e, f, g, h = axes.flat
    panel(a, "a", "Combined totals for H and T")
    pos = np.arange(3)
    for j, (key, color) in enumerate([("Qualified records", GREY), ("Structural groups", BLUE)]):
        totals = [get(arm, "HT", j).sum() for arm in BASE]
        bars = a.bar(pos + (j - .5) * .39, totals, .39, color=color, label=key)
        a.bar_label(bars, labels=[f"{v:,}" for v in totals], padding=2, fontsize=8)
    a.set_xticks(pos, BASE_LABELS)
    a.set(ylabel="Count across 80 runs", ylim=(0, 3900))
    a.legend(ncol=2, loc="upper center")

    panel(b, "b", "Composition of qualified records")
    x = np.array([0, 1, 2, 3.6, 4.6, 5.6])
    records, groups = [np.array([get(arm, task, j).sum() for task in "HT" for arm in BASE])
                       for j in [0, 1]]
    b.bar(x, groups, color=BLUE, label="One per group")
    top = b.bar(x, records - groups, bottom=groups, color=ORANGE, label="Additional members")
    b.bar_label(top, labels=[f"{v:,}" for v in records], padding=2, fontsize=8)
    grouped_labels = ["HTVS", "Fixed\nTask H", "Agent", "HTVS", "Fixed\nTask T", "Agent"]
    b.set_xticks(x, grouped_labels)
    b.set(ylabel="Records across 40 runs", ylim=(0, 2350))
    b.legend(ncol=2, loc="upper center")

    panel(c, "c", "Seeds reaching each yield threshold")
    thresholds = np.arange(0, 131, 5)
    for arm, name, color, mark in zip(BASE, BASE_LABELS, (GREY, BLUE, GREEN), ("D", "s", "o")):
        counts = (get(arm, "HT")[:, None] >= thresholds).sum(axis=0)
        c.plot(thresholds, counts, marker=mark, ms=3.5, label=name, color=color)
    c.set(xlabel="Minimum records per seed (H + T)", ylabel="Seeds", ylim=(-2, 51))
    c.set_yticks(range(0, 41, 10))
    c.legend(ncol=3, loc="upper center")

    panel(d, "d", "Returns and yields per 1,000 returns", grid=None)
    d.axis("off")
    rows = []
    for task in "HT":
        for arm, label in zip(BASE, BASE_LABELS):
            n = get(arm, task, 2).sum()
            rows.append([task, label, f"{n:,}"] + [number(1000 * get(arm, task, j).sum()/n)
                                                  for j in (0, 1)])
    table = d.table(cellText=rows, colLabels=["Task", "Workflow", "Returns", "Records", "Groups"],
                    bbox=[0, 0, 1, 1], colWidths=[.12, .28, .22, .20, .18], cellLoc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    for (i, j), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor(BLUE if i == 0 else "#E4EFF4" if i < 4 else "#F8EDE7")
        cell.set_text_props(color="white" if i == 0 else INK, weight="bold" if not i else "normal")

    panel(e, "e", "Qualified records per run")
    offsets = np.random.default_rng(42).uniform(-.27, .27, 40)
    for j, (arm, color, mark) in enumerate(zip(BASE, (GREY, BLUE, GREEN), ("D", "s", "o"))):
        for k, task in enumerate("HT"):
            ix = x[j + 3*k]
            scores = get(arm, task)
            m, lo, hi = interval(scores)
            e.bar(ix, m, color=color, alpha=.24)
            e.scatter(ix+offsets, scores, s=9, color=color, marker=mark, alpha=.72)
            e.errorbar(ix, m, yerr=[[m-lo], [hi-m]], color=INK, fmt="_", capsize=4, lw=1.5)
    e.set_xticks(x, grouped_labels)
    e.set(ylabel="Records", ylim=(0, None))

    panel(f, "f", "EMDagent minus HTVS")
    diff = get("full", "HT") - get("htvs", "HT")
    m, lo, hi = interval(diff)
    f.bar(np.arange(1, 41), np.sort(diff), width=.88, color=np.where(np.sort(diff)<0, ORANGE, BLUE))
    f.axhline(0, color=INK, lw=.8)
    f.text(.02, .96, f"Mean {number(m)}  (95% CI {number(lo)} to {number(hi)})\n"
           f"{sum(diff>0)} higher, {sum(diff<0)} lower", va="top", transform=f.transAxes)
    f.set(xlabel="Seed rank by difference (H + T)", ylabel="Difference in records",
          xlim=(0, 41), ylim=(-10, 108), xticks=[1, 10, 20, 30, 40])

    for j, (ax, letter, metric) in enumerate([(g, "g", "records"), (h, "h", "groups")]):
        panel(ax, letter, "Paired differences in " + metric, "x")
        data = [[get("full", t, j) - get(arm, t, j) for t in ("H", "T", "HT")] for arm in BASE[:2]]
        forest(ax, data, ["H", "T", "H + T"],
               [("EMDagent − HTVS", BLUE, "o"), ("EMDagent − fixed", ORANGE, "s")],
               f"Mean difference in {metric} per seed")
    return fig


def figure3(get):
    fig, axes = plt.subplots(5, 2, figsize=(11.1, 14.1), layout="constrained")
    fig.suptitle("Figure 3    Parent selection and request allocation", x=.02, ha="left",
                 fontsize=15, weight="bold")
    a, b, c, d, e, f, g, h, i, j = axes.flat
    for col, (ax, letter, label) in enumerate([(a, "a", "Qualified records"), (b, "b", "Groups")]):
        panel(ax, letter, label + " per run", "x")
        for k, (task, color, _) in enumerate(TASKS):
            means = [get(arm, task, col).mean() for arm in DECISIONS]
            bars = ax.barh(np.arange(4)+(k-.5)*.37, means, .37, color=color, label=task)
            ax.bar_label(bars, labels=list(map(number, means)), padding=3, fontsize=8)
        ax.set_yticks(np.arange(4), DECISION_LABELS)
        ax.set_ylim(3.6, -1.06)
        ax.set_xlim(0, 56 if col == 0 else 20)
        ax.set_xlabel("Mean per run")
        ax.legend(ncol=2, loc="upper right")

    for ax, letter, task in ((c, "c", "H"), (d, "d", "T")):
        panel(ax, letter, f"Allocation and parent selection in task {task}")
        fixed, allocation, parent, full = [get(arm, task) for arm in DECISIONS]
        for x, y, color, fmt, label in [(fixed, allocation, BLUE, "s--", "Fixed parent rule"),
                                        (parent, full, ORANGE, "o-", "Agent selects parents")]:
            ax.plot([0, 1], [x.mean(), y.mean()], fmt, color=color, label=label)
        m, lo, hi = interval((full - parent) - (allocation - fixed))
        ax.text(.5, .055, f"Interaction {number(m)}  (95% CI {number(lo)} to {number(hi)})",
                ha="center", transform=ax.transAxes, fontsize=9)
        ax.set_xticks([0, 1], ["Fixed allocation", "Agent allocation"])
        ax.set(xlim=(-.25, 1.25), ylim=(0, 60), ylabel="Mean records per run")
        ax.legend(ncol=2, loc="upper center")

    panel(e, "e", "Paired differences in yield", "x")
    rng = np.random.default_rng(54)
    e.axvline(0, color=GREY, ls="--", lw=1)
    for k, (task, color, _) in enumerate(TASKS):
        for idx, arm in enumerate(DECISIONS[:3]):
            delta = get("full", task) - get(arm, task)
            y = idx + (k-.5)*.38
            e.scatter(delta, y+rng.uniform(-.10, .10, 40), marker="|" if k else "x",
                      s=17, color=color, lw=.85, alpha=.68, label=task if not idx else None)
            e.scatter(np.median(delta), y, s=32, marker="o", ec="white", lw=.6, color=INK,
                      zorder=4, label="Median" if k == 1 and idx == 0 else None)
    e.set_yticks(range(3), DECISION_LABELS[:3])
    e.set_ylim(2.55, -1.1)
    e.set_xlabel("EMDagent − comparator (records per run)")
    e.legend(ncol=3, loc="upper center")

    panel(f, "f", "Generator feedback and yield")
    for k, (task, color, marker) in enumerate(TASKS):
        for idx, arm in enumerate(FEEDBACK):
            x = idx + (k-.5)*.37
            values = get(arm, task)
            f.scatter(x+rng.uniform(-.14, .14, 40), values, marker=marker, color=color,
                      s=11, alpha=.64, label=task if idx == 0 else None)
            f.scatter(x, values.mean(), s=72, color=color, marker=marker, ec=INK, lw=1.4)
    f.set_xticks(range(3), ["Intact", "Withheld", "Exchanged"])
    f.set(ylabel="Records per run", ylim=(0, 116))
    f.legend(title="Large markers show means", title_fontsize=8, ncol=2, loc="upper center")

    panel(g, "g", "Intact minus altered feedback by seed", grid=None)
    deltas = [get("full", t) - get(arm, t) for arm in FEEDBACK[1:] for t in "HT"]
    cmap = ListedColormap([BLUE, "#ADD0DF", "#F1F2F3", "#F2C4AE", ORANGE])
    norm = BoundaryNorm([-np.inf, -9.5, -.5, .5, 9.5, np.inf], cmap.N)
    g.imshow(deltas, cmap=cmap, norm=norm, interpolation="nearest", aspect="auto")
    g.set_yticks(range(4), ["Withheld H", "Withheld T", "Exchanged H", "Exchanged T"])
    g.set_xticks([0, 4, 9, 14, 19, 24, 29, 34, 39], [1, 5, 10, 15, 20, 25, 30, 35, 40])
    g.set_xlabel("Matched seed number")
    labels = ["≤−10", "−9 to −1", "0", "1 to 9", "≥10"]
    g.legend(handles=[Patch(color=color, label=label) for color, label in zip(cmap.colors, labels)],
             title="Difference in records", title_fontsize=8, loc="upper center",
             bbox_to_anchor=(.5, -.26), ncol=5, columnspacing=1.0, handlelength=1.2)

    panel(h, "h", "Mean yield under alternative policies", "x")
    arms = ("random_random", "exp3_ucb", "ts_ei", "ts_llm_parent", "full")
    forest(h, [[get(arm, task) for arm in arms] for task in "HT"],
           ["Random", "EXP3/UCB", "TS/EI", "TS/LLM", "EMDagent"], TASKS,
           "Mean records per run", zero=False)
    for col, (ax, letter, metric) in enumerate([(i, "i", "records"), (j, "j", "groups")]):
        panel(ax, letter, "Paired differences in " + metric, "x")
        arms = DECISIONS[:3] + FEEDBACK[1:]
        samples = [[get("full", t, col) - get(arm, t, col) for arm in arms] for t in "HT"]
        forest(ax, samples, DECISION_LABELS[:3] + ("Withheld", "Exchanged"), TASKS,
               f"EMDagent − comparator ({metric} per run)")
    return fig


def render(root, out):
    """Write one PDF and one PNG per figure to an existing output directory."""
    get = read_counts(root)
    style = {"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 11,
             "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GREY,
             "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
             "legend.frameon": False, "legend.fontsize": 8.5, "pdf.fonttype": 42,
             "figure.facecolor": "white", "axes.facecolor": "white"}
    with plt.rc_context(style):
        for name, draw in [("Fig2", figure2), ("Fig3", figure3)]:
            fig = draw(get)
            try:
                for fmt in ("png", "pdf"):
                    fig.savefig(out / f"{name}.{fmt}", dpi=160, facecolor="white")
            finally:
                plt.close(fig)
