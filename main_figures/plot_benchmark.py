"""Numerical redraws of the revised Figures 2 and 3 from checked CSVs."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

INK, PALE, BLUE, RED, GREY = "#18232a", "#e8f0f5", "#307e9d", "#cf5948", "#a7b6bf"
H, T, GOLD, DARK = "#1b7287", "#b15867", "#d38e21", "#4b7381"
BASE = ["htvs", "deterministic", "full"]
TASKS = ["H", "T"]
STYLE = {"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 11,
         "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False,
         "axes.edgecolor": "#849aa4", "text.color": INK, "axes.labelcolor": INK,
         "xtick.color": INK, "ytick.color": INK, "legend.frameon": False,
         "legend.fontsize": 8, "pdf.fonttype": 42}


def printed(x):
    """Use the two-decimal, half-up convention of the source panels."""
    return str(Decimal(str(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def read(root, file):
    with (root / file).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(fig, folder, number):
    for ext in ["pdf", "png"]:
        fig.savefig(Path(folder) / f"Fig{number}.{ext}", dpi=175, facecolor="white")
    plt.close(fig)


def panels(titles, height):
    fig, axes = plt.subplots(len(titles)//2, 2, figsize=(11.6, height))
    fig.subplots_adjust(left=.116, right=.966, bottom=.05, top=.958, wspace=.46, hspace=.69)
    for i, (ax, title) in enumerate(zip(axes.flat, titles)):
        ax.set_title(f"({chr(97+i)})   {title}", loc="left", pad=10)
        ax.set_axisbelow(True)
        ax.tick_params(length=2.6)
    return fig, axes.flat


def table(ax, header, rows, widths, colour=None, height=.86):
    ax.axis("off")
    cells = ax.table(cellText=rows, colLabels=header, colWidths=widths, cellLoc="center",
                     bbox=(0, (1-height)/2, 1, height))
    cells.auto_set_font_size(False)
    cells.set_fontsize(8.4)
    for (i, j), item in cells.get_celld().items():
        item.set_edgecolor("white")
        if i == 0:
            item.set(facecolor=DARK)
            item.set_text_props(color="white", weight="bold")
        else:
            item.set_facecolor(PALE if i % 2 else "#f5f8fa")
            if colour and j > 0:
                item.set_text_props(color=colour[j-1])


def labels(ax, bars, fmt=",.0f"):
    ax.bar_label(bars, labels=[format(b.get_height(), fmt) for b in bars], padding=2, fontsize=8)


def key(ax, n):
    ax.legend(ncol=n, loc="upper left", borderaxespad=0, columnspacing=1.1, handlelength=1.4)


def limits(ax, x, y, row, colour, horizontal=False):
    lo, hi = float(row["lower95"]), float(row["upper95"])
    if horizontal:
        ax.plot([lo, hi], [y, y], color=colour, lw=1.6)
    else:
        ax.plot([x, x], [lo, hi], color=colour, lw=1.3)
    ax.plot(x, y, "o", color=colour, ms=4.4)


def figure2(root, means, ci, names):
    panels2 = ["Combined totals for H and T", "Composition of qualified records",
               "Breadth of scaffold exploration", "Depth within scaffold families",
               "Paired differences in breadth", "Paired differences in depth",
               "Matched runs favouring EMDagent", "Scaffold coverage at increasing depth"]
    fig, (a, b, c, d, e, f, g, h) = panels(panels2, 12.9)
    runs = read(root, "analysis/run_statistics.csv")
    names3 = [names[p] for p in BASE]
    for j, (field, name, col) in enumerate([("records", "Qualified records", GREY),
                                           ("groups", "Structural groups", BLUE)]):
        vals = [round(float(means[p, "HT"][field])*80) for p in BASE]
        labels(a, a.bar(np.arange(3)+.33*(j-.5), vals, .33, color=col, label=name))
    a.set(xticks=range(3), xticklabels=names3, ylim=(0, 3950))
    key(a, 2)
    xx = [0, 1, 2, 3.6, 4.6, 5.6]
    groups, totals = [np.array([round(float(means[p, t][m])*40) for t in TASKS for p in BASE])
                      for m in ("groups", "records")]
    b.bar(xx, groups, .8, color=BLUE, label="One per group")
    b.bar(xx, totals-groups, .8, bottom=groups, color="#e2a477", label="Additional members")
    for x, n in zip(xx, totals):
        b.text(x, n+38, f"{n:,}", ha="center", fontsize=8)
    b.set(xticks=xx, xticklabels=["HTVS", "Fixed", "Agent"]*2, ylim=(0, 2330))
    b.set_xlabel("Task H                         Task T")
    key(b, 2)
    jitter = np.random.default_rng(15)
    for ax, metric, label in [(c, "breadth", "Scaffolds per run"), (d, "depth", "Molecules per scaffold")]:
        for j, (p, col) in enumerate(zip(BASE, [GREY, BLUE, RED])):
            for i, task in enumerate(TASKS):
                x = i*4.2+j
                vals = [float(r[metric]) for r in runs if r["arm"] == p and r["task"] == task]
                row = ci[p, task, metric]
                mu = float(row["mean"])
                ax.bar(x, mu, width=.86, color=col, alpha=.34, label=names[p] if not i else None)
                ax.scatter(x+jitter.uniform(-.37, .37, len(vals)), vals, c=col, s=8, alpha=.74)
                limits(ax, x, mu, row, INK)
        ax.set(xticks=[1, 5.2], xticklabels=["Task H", "Task T"], ylabel=label,
               ylim=(0, ax.get_ylim()[1]*1.18))
        key(ax, 3)
    paired = {(r["comparator"], r["task"], r["metric"]): r
              for r in read(root, "analysis/paired_changes.csv")}
    for ax, metric, title in [(e, "breadth", "Difference in scaffolds per run"),
                              (f, "depth", "Difference in molecules per scaffold")]:
        for j, (p, col) in enumerate(zip(BASE[:2], [BLUE, RED])):
            for i, task in enumerate(["H", "T", "HT"]):
                row = paired[p, task, metric]
                x, y = float(row["mean_difference"]), 2-i+.14-.28*j
                limits(ax, x, y, row, col, horizontal=True)
            ax.plot([], [], "o-", color=col, label="Agent − "+names[p])
        ax.axvline(0, color=GREY, lw=.8)
        ax.set(yticks=[2, 1, 0], yticklabels=["H", "T", "Mean"], ylim=(-.52, 2.92), xlabel=title)
        key(ax, 2)
    wins = {(r["comparator"], r["task"]): r for r in read(root, "analysis/matched_wins.csv")}
    vals = []
    for t in ("H", "T", "HT"):
        for p in BASE[:2]:
            u = wins[p, t]
            vals.append(["H + T" if t == "HT" else t, names[p]] +
                        [u[k]+"/"+u["runs"] for k in ["broader", "deeper", "both"]])
    table(g, ["Task", "Comparator", "Broader", "Deeper", "Both"], vals, [.15,.26,.2,.2,.19], height=1)
    for p, col, marker in zip(BASE, [GREY, BLUE, RED], ["D", "s", "o"]):
        v = [float(means[p, "HT"][f"families_ge_{k}"]) for k in range(2, 9)]
        h.plot(range(2, 9), v, marker=marker, color=col, ms=4.3, label=names[p])
    h.set(xlabel="Minimum qualifying molecules per scaffold", ylabel="Scaffolds per run",
          xticks=range(2, 9), ylim=(-.2, 8.6))
    key(h, 3)
    return fig


def figure3(root, means, ci, names):
    titles = ["Qualified records per run", "Scaffolds with at least three members",
              "Decision effects on breadth", "Decision effects on depth",
              "Effects on yield by seed", "Scaffolds with ≥3 members by seed",
              "Yield under altered feedback", "Yield under alternative policies",
              "Breadth and depth across policies", "Yield beyond three records per group"]
    fig, (a,b,c,d,e,f,g,h,i,j) = panels(titles, 15.9)
    primary = ["deterministic", "allocation_only", "parent_only", "full"]
    for ax, var in [(a, "records"), (b, "families_ge_3")]:
        for k, (task, col) in enumerate(zip(TASKS, [H, T])):
            v = [float(means[p, task][var]) for p in primary]
            bars = ax.barh(np.arange(4)+.16-.32*k, v, .32, color=col, label=task)
            ax.bar_label(bars, labels=[printed(x) for x in v], fontsize=8, padding=3)
        delta = [round((float(means[p, "HT"][var])-float(means[primary[0], "HT"][var]))*80)
                 for p in primary]
        ax.set(yticks=range(4), yticklabels=[names[p] for p in primary], ylim=(-.5, 4.38),
               xlim=(0, ax.get_xlim()[1]*1.35))
        for k in range(1, 4):
            ax.text(.98, k, f"{delta[k]:+,}", transform=ax.get_yaxis_transform(),
                    ha="right", va="center", fontsize=8, color=DARK)
        ax.text(.98, .95, "Δ in 80 runs", transform=ax.transAxes, ha="right", va="top", fontsize=8)
        key(ax, 2)
    decisions = read(root, "analysis/decisions.csv")
    for ax, metric, unit in [(c, "breadth", "Scaffolds per run"), (d, "depth", "Molecules per scaffold")]:
        rows = [r for r in decisions if r["metric"] == metric]
        ylabels = []
        for pos, r in enumerate(rows):
            lbl = r["decision"]
            ylabels.append(lbl+" · "+r["other"] if pos < 4 else lbl)
            limits(ax, float(r["mean_difference"]), 4-pos, r, [RED, RED, BLUE, BLUE, INK][pos], True)
        ax.axvline(0, color=GREY, lw=.9)
        ax.set(yticks=range(4,-1,-1), yticklabels=ylabels, ylim=(-.5,4.5), xlabel="Change in "+unit.lower())
    effects = {(r["metric"], r["effect"]): r for r in read(root, "analysis/effect_summary.csv")}
    data = read(root, "analysis/seed_effects.csv")
    rng = np.random.default_rng(11)
    for ax, metric, unit in [(e, "records", "records"), (f, "families_ge_3", "scaffolds")]:
        eff = ["Parents", "Allocation", "Difference"]
        for k, (name, col) in enumerate(zip(eff, [RED, DARK, INK])):
            vals = [float(r["H_plus_T"]) for r in data if r["metric"] == metric and r["effect"] == name]
            ax.scatter(vals, 2-k+rng.uniform(-.19,.19,len(vals)), color=col, s=12, alpha=.33)
            r = effects[metric, name]
            limits(ax, float(r["mean"]), 2-k, r, col, True)
        ax.axvline(0, color=GREY, lw=.8)
        lo, hi = ax.get_xlim()
        xticks = [v for v in ax.get_xticks() if lo <= v <= hi]
        ax.set_xlim(lo, hi+.47*(hi-lo))
        ax.set_xticks(xticks)
        for k, name in enumerate(eff):
            r = effects[metric, name]
            ax.text(.99, 2-k, printed(r["mean"])+"   "+r["positive"]+"/40", fontsize=8,
                    va="center", ha="right", transform=ax.get_yaxis_transform())
        ax.text(.99, 2.38, "Mean   Positive", fontsize=8, va="center", ha="right",
                transform=ax.get_yaxis_transform())
        ax.set(yticks=[2,1,0], yticklabels=eff, ylim=(-.5, 2.5), xlabel=f"Change in {unit} per seed (H + T)")
    feedback = []
    for label, p in [("Intact", "full"), ("Removed", "no_source_feedback"),
                     ("Swapped", "permuted_source_feedback")]:
        vals = [printed(means[p, t]["records"]) for t in TASKS]
        if label == "Intact":
            more = ["—", "—"]
        else:
            r = effects["records", label]
            more = [printed(r["mean"]), printed(r["lower95"])+" to "+printed(r["upper95"])]
        feedback.append([label]+vals+more)
    table(g, ["Feedback","H","T","Δ (H + T)","95% CI"], feedback, [.21,.14,.14,.19,.32], height=.74)
    g.text(.5, 0, "Δ = intact minus altered feedback, in records per seed", ha="center", fontsize=8,
           transform=g.transAxes)
    options = ["random_random", "exp3_ucb", "ts_ei", "ts_llm_parent", "full"]
    for k, (task,col) in enumerate(zip(TASKS,[H,T])):
        for pos, p in enumerate(options):
            r = ci[p, task, "records"]
            limits(h, float(r["mean"]), 4-pos+.13-.26*k, r, col, True)
        h.plot([], [], "o-", color=col, label="Task "+task)
    h.set(yticks=range(4,-1,-1), yticklabels=[names[p] for p in options], ylim=(-.5,5.5),
          xlabel="Mean qualified records per run")
    key(h, 2)
    for p in options+["deterministic","htvs","ucb1_diversity"]:
        r = means[p, "HT"]
        x, y = float(r["breadth"]), float(r["depth"])
        col = {"full":RED, "htvs":GREY, "deterministic":BLUE}.get(p,DARK)
        i.plot(x, y, "o", color=col)
        offset = {"exp3_ucb": (-15, -12), "random_random": (9, 7)}.get(p, (0, 6))
        i.annotate(names[p], (x,y), xytext=offset, textcoords="offset points",
                   ha="center", color=INK, fontsize=8)
    i.set(xlim=(8.9,15.45), ylim=(1.43,3.3), xlabel="Scaffolds per run", ylabel="Molecules per scaffold")
    for k, (arm, col) in enumerate([("full",RED),("exp3_ucb",DARK)]):
        r = means[arm, "HT"]
        capped, total = [round(float(r[v])*80) for v in ["capped_at_3", "records"]]
        labels(j, j.bar(np.arange(3)+.35*(k-.5), [capped,total-capped,total], .35,
                        color=col, label=names[arm]))
    key(j, 2)
    j.set(xticks=range(3), xticklabels=["Up to three","Beyond three","All records"], ylim=(0,3800))
    return fig


def render(root, out):
    means = {(r["arm"],r["task"]): r for r in read(root, "analysis/policy_means.csv")}
    ci = {(r["arm"],r["task"],r["metric"]): r for r in read(root, "analysis/run_means_ci.csv")}
    names = {p:r["label"] for (p,t),r in means.items() if t == "HT"}
    with plt.rc_context(STYLE):
        for number, func in [(2,figure2),(3,figure3)]:
            save(func(root,means,ci,names), out, number)
