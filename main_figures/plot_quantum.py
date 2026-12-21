"""Redraw Fig. 5c–h. The spatial fields in panels a and b are outside this release."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

BLUE, ORANGE, TEAL = "#15658A", "#C15B20", "#168075"
INK, GREY, GRID = "#203342", "#536470", "#DFE7EC"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def panel(ax, label, title, grid=True):
    ax.set_title(f"{label}    {title}", loc="left", pad=12, weight="bold", color=INK)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color=GRID, lw=.65)


def contrasts(ax, rows):
    panel(ax, "c", "Electronic differences across six pairs", False)
    keys = ["d_ESP_min_kcal_mol", "d_ESP_max_kcal_mol", "d_NICS_ppm",
            "d_HOMO_eV", "d_LUMO_eV", "d_mid_eV", "d_gap_eV"]
    labels = ["ESP min", "ESP max", "NICS(1)zz", "HOMO", "LUMO", "Midpoint", "Gap"]
    x = np.array([[float(r[k]) for r in rows] for k in keys])
    relative = x / np.abs(x).max(axis=1, keepdims=True)
    cmap = LinearSegmentedColormap.from_list("signed", ["#075477", "#F7F9FB", "#A82D3C"])
    ax.imshow(relative, vmin=-1, vmax=1, cmap=cmap, aspect="auto")
    for (i, j), v in np.ndenumerate(x):
        ink = "white" if abs(relative[i, j]) >= .70 else "#101923"
        ax.text(j, i, f"{v:+.{1 if i < 3 else 2}f}".replace("-", "−"),
                ha="center", va="center", color=ink, weight="bold", fontsize=9)
    ax.set_yticks(range(7), labels)
    ax.set_xticks(range(6), [f"Pair {r['pair']}" for r in rows])
    ax.tick_params(length=0)
    ax.set_xlabel("H − T   ·   ESP in kcal/mol, NICS in ppm, energies in eV\nColour is scaled separately for each row.", fontsize=9)
    for s in ax.spines.values():
        s.set_visible(False)


def levels(ax, rows):
    panel(ax, "d", "Frontier orbital energies")
    for task, colour, shift in [("H", BLUE, -.115), ("T", ORANGE, .115)]:
        group = [r for r in rows if r["task"] == task]
        pos = np.array([int(r["pair"]) for r in group]) + shift
        y0 = [float(r["homo_eV"]) for r in group]
        y1 = [float(r["lumo_eV"]) for r in group]
        ax.vlines(pos, y0, y1, color=colour, lw=1.6, label=f"Task {task}")
        ax.scatter(pos, y0, color=colour, s=32)
        ax.scatter(pos, y1, marker="s", edgecolor=colour, facecolor="white", lw=1.5, s=30)
    ax.set(ylim=(-10, .7), xlim=(.5, 6.5), xticks=range(1, 7), ylabel="Energy (eV)",
           xlabel="Pair number\nFilled circles show HOMO and open squares show LUMO.")
    ax.legend(ncol=2, loc="upper center")


def scatter(ax, rows):
    panel(ax, "e", "Reference library of 1,551 molecules")
    for population, name, colour, mark in [
        ("other", "Other (489)", "#85919C", "x"),
        ("recurring", "Recurring scaffolds (1,062)", BLUE, "o"),
    ]:
        xy = [(float(r["homo_eV"]), float(r["lumo_eV"])) for r in rows
              if r["population"] == population]
        ax.scatter(*zip(*xy), c=colour, marker=mark, s=9, alpha=.76,
                   linewidths=.75 if mark == "x" else 0, label=name)
    ax.set(xlabel="HOMO energy (eV)", ylabel="LUMO energy (eV)",
           xlim=(-10.1, -5), ylim=(-6, .8))
    ax.legend(loc="upper left", markerscale=1.6, fontsize=8.5)


def intervals(ax, data, groups, metrics, label):
    pos = np.arange(len(groups))
    for j, (key, name, colour, mark) in enumerate(metrics):
        rows = [data[group, key] for group in groups]
        mid, low, high = 100 * np.array([[float(r[k]) for r in rows]
                                         for k in ("estimate", "lower_95", "upper_95")])
        y = pos + (j - .5) * .36
        ax.errorbar(mid, y, xerr=[mid - low, high - mid], fmt=mark, c=colour,
                    lw=1.6, capsize=3, ms=5, label=name)
        for v, bound, height in zip(mid, high, y):
            ax.annotate(f"{v:.1f}%", (bound, height), (7, 0), textcoords="offset points",
                        va="center", color=INK, fontsize=8.5)
    ax.set_yticks(pos, list(groups.values()))
    ax.set_ylim(len(groups) - .52, -1.1)
    ax.legend(loc="upper center", ncol=2)
    ax.set_xlabel(label + "\nBars show 95% scaffold bootstrap intervals.")


def distribution(ax, rows, data, key, metric, title):
    panel(ax, "g" if key == "gap" else "", title)
    for i, (side, colour, style) in enumerate([("within", BLUE, "-"), ("between", ORANGE, "--")]):
        mean = float(data["All recurring", metric + str(i)]["estimate"])
        view = [r for r in rows if float(r["absolute_difference_eV"]) <= 3]
        ax.plot([float(r["absolute_difference_eV"]) for r in view],
                [float(r[f"{key}_{side}_pct"]) for r in view],
                c=colour, ls=style, lw=2, label=f"{side.title()}  {mean:.3f}")
    ax.set(xlim=(0, 3), ylim=(0, 102), yticks=[0, 25, 50, 75, 100],
           xlabel="Absolute difference (eV)")
    if key == "gap":
        ax.set_ylabel("Cumulative share (%)")
    ax.legend(loc="lower right", title="Full mean (eV)", title_fontsize=8.5, fontsize=8)


def render(root, out):
    q = root / "quantum"
    charts = root / "main_figures"
    data = {(r["subset"], r["metric"]): r for r in read(q / "comparisons.csv")}
    curves = read(charts / "fig5g_distributions.csv")
    plt.rcParams.update({"font.size": 9.4, "axes.titlesize": 11, "axes.labelcolor": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": GREY, "legend.frameon": False,
                         "xtick.color": INK, "ytick.color": INK})
    fig = plt.figure(figsize=(12, 10.4), layout="constrained")
    fig.get_layout_engine().set(w_pad=.12, h_pad=.14)
    fig.suptitle("Figure 5    Electronic differences on shared scaffolds", x=.02,
                 ha="left", fontsize=15, weight="bold", color=INK)
    layout = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.04])
    contrasts(fig.add_subplot(layout[0, 0]), read(q / "pair_differences.csv"))
    levels(fig.add_subplot(layout[0, 1]), read(q / "pair_values.csv"))
    scatter(fig.add_subplot(layout[1, 0]), read(charts / "fig5e_orbitals.csv"))
    f = fig.add_subplot(layout[1, 1])
    panel(f, "f", "HOMO and LUMO shifts in the same direction")
    groups = {"All recurring": "All (224)", "Size and rings matched": "Matched (85)"}
    intervals(f, data, groups, [("same", "Within scaffolds", BLUE, "o"),
                                ("cross", "Between scaffolds", ORANGE, "s")],
              "Same-direction shifts (%)")
    f.set_xlim(50, 101)
    g = layout[2, 0].subgridspec(1, 2)
    distribution(fig.add_subplot(g[0]), curves, data, "gap", "gap", "Gap")
    distribution(fig.add_subplot(g[1]), curves, data, "midpoint", "mid", "Midpoint")
    h = fig.add_subplot(layout[2, 1])
    panel(h, "h", "Reduction in mean absolute difference")
    groups = {"All recurring": "All (224)", "Largest omitted": "Largest omitted (223)",
              "Three or more": "≥3 members (122)", "Size and rings matched": "Matched (85)"}
    intervals(h, data, groups, [("gap", "Gap", TEAL, "o"), ("mid", "Midpoint", ORANGE, "s")],
              "Reduction relative to between-scaffold comparisons (%)")
    h.set_xlim(0, 80)
    for ext in ("pdf", "png"):
        fig.savefig(out / ("Fig5." + ext), facecolor="white", dpi=160)
    plt.close(fig)
