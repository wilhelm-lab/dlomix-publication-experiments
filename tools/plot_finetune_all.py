"""Figures of experiment 2 across its datasets, as vector PDFs.

    python tools/plot_finetune_all.py [--tag NAME] [--format pdf|svg|png] [--within 0.01] [--no-embeddings]

Reads every runs/02_finetune_<data>-<tag>/ folder (stored outputs only, as tools/plot_finetune.py, whose
loader and style it uses) and writes to reports/figures/02_finetune_all-<tag>/:

1. before_after: per dataset, each strategy's median test SA before fine-tuning (its starting model) and
   after fine-tuning on all the labelled data at learning rate 1e-4, and the base model (unmodified amino acid) (grey)
2. sa_by_size: median test SA of the selected run by labelled spectra, one panel per dataset (no dataset is
   averaged into another), all on one y-range (--ylim, 0.5-1); a value below it is a marker on the bottom
   edge, the base model's with its value; log x-axis, size 0 (the shared starting model) at the left
3. gap_to_best_fit: mean's and random's median SA minus best-fit's at the same size, one thin line per dataset
   and their median across datasets in the strategy's colour
4. spectra_needed: per dataset and strategy, the smallest size whose median SA is within --within of the
   strategy's own all-data result (the dataset's full training split: grey tick)
5. embeddings: the base model's tokens on the first two principal components of their rows, and each new token
   after fine-tuning on all the data at 1e-4 (filled), one panel per strategy (1 x 3): best-fit with its copied
   token (hollow, a line to the final place), mean with its one shared start, random without its start (noise);
   models loaded on the CPU; --no-embeddings skips it
6. strategies_converge: per new token, the mean distance between the three strategies' embeddings at the start
   and after fine-tuning on all the data at 1e-4 (needs 5)
7. after_table: figure 1's after values as a table: per dataset, the median test SA after fine-tuning on all the
   labelled data at 1e-4 for each strategy (the highest of the row highlighted; ties at three decimals all), and
   the labelled spectra
8. sa_by_size_all: figure 2 in one panel: colour = dataset, line style = strategy (best-fit solid, mean
   dashed, random dotted), so each dataset is a bundle of three lines; trained sizes only, the y-range fitted
   to them
9. epochs_table: the epoch of the selected run's best checkpoint (tools/plot_finetune.py's figure 5, one epoch
   = one pass under the pass schedule) per dataset, strategy and size, shaded by its value (log scale); the
   fewest of each dataset and size in bold; 0: no epoch beat the starting model; a size beyond the dataset (the
   same run as "all") is left blank
plus the numbers behind them as CSV. A dataset or strategy with runs missing is left out of the figures that
need them, and the tool says so.
"""

import argparse
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from plot_finetune import (  # noqa: E402  (its style too)
    CLASSES,
    COLORS,
    STRATEGIES,
    load,
    plt,
    run_path,
)

DATASETS = {  # --data -> label; fixed order: a dataset keeps its row and panel
    "cit-noq": "Citrullination", "phospho": "Phosphorylation", "pyroglu": "Pyro-glu (E and Q)",
    "pyroglu-e": "Pyro-glu from E", "pyroglu-q": "Pyro-glu from Q", "ogalnac": "O-GalNAc", "oglcnac": "O-GlcNAc",
}
TAGS = {"cit-noq": "Cit", "phospho": "Phos", "pyroglu": "pyro E+Q", "pyroglu-e": "pyro E", "pyroglu-q": "pyro Q",
        "ogalnac": "GalNAc", "oglcnac": "GlcNAc"}  # figure 5: a token found in several datasets
AFTER = "lr1e-04"  # figures 1, 5, 6: the run trained on all the data at this rate
INK, MUTED, BASE_COLOR = "#0b0b0b", "#7a7975", "#9a9993"


def color(s):
    return COLORS[STRATEGIES.index(s)]


def plain(v, _=None):
    return f"{v / 1e6:g}M" if v >= 1e6 else f"{v / 1e3:g}k" if v >= 1e3 else f"{v:g}"


def count(n):
    """A dataset's size for a label: 874k, 12.6k, 940."""
    return f"{n / 1e3:.0f}k" if n >= 1e4 else f"{n / 1e3:.1f}k" if n >= 1e3 else f"{n:,}"


def collect(tag):
    """Per dataset: its folder, selection summary, rate grid and new tokens."""
    out = {}
    for data in DATASETS:
        root = Path(f"runs/02_finetune_{data}" + (f"-{tag}" if tag else ""))
        if not root.is_dir() or not any(root.glob("*/n*/metrics.json")):
            print(f"{data}: no finished runs in {root}")
            continue
        summary, grid, _ = load(root)
        cfg = json.loads(next(root.glob("*/n*/config.json")).read_text())
        out[data] = {"root": root, "summary": summary, "grid": grid, "new_tokens": cfg.get("new_tokens") or [],
                     # the training split with an unseen token, as the run counted it (all: its last size)
                     "n_all": int(((cfg["data"].get("rows") or {}).get("train") or {}).get("with_unseen_token")
                                  or summary["n_train"].max()),
                     "base": (cfg.get("base") or {}).get("model_sha256")}
        missing = [s for s in STRATEGIES if "nall" not in set(summary.loc[summary["strategy"] == s, "folder"])]
        if missing:
            print(f"{data}: no all-data run yet for {', '.join(missing)}")
    if len({d["base"] for d in out.values()}) > 1:
        print("WARNING: the datasets' runs come from different base models")
    return out


def before_after(runs):
    """Per dataset and strategy: the starting model's median SA, the all-data run's at AFTER, the base model's."""
    rows = []
    for data, d in runs.items():
        s_, g = d["summary"], d["grid"]
        base = s_["sa_median_base"].dropna()
        for s in STRATEGIES:
            mine = s_[s_["strategy"] == s]
            after = g[(g["strategy"] == s) & (g["folder"] == "nall") & (g["candidate"] == AFTER)]["sa_median"] \
                if not g.empty else pd.Series(dtype=float)
            if mine.empty or after.empty:
                continue
            shared = mine[mine["n_train"] == 0]["sa_median"]  # one starting model for every size
            own = mine[mine["folder"] == "nall"]["initial_sa_median"]  # --proportional best-fit: the size's own
            before = shared.iloc[0] if not shared.empty else own.iloc[0] if not own.empty else np.nan
            rows.append({"dataset": data, "strategy": s, "before": before, "after": after.iloc[0],
                         "base": base.iloc[0] if not base.empty else np.nan, "n_all": d["n_all"]})
    return pd.DataFrame(rows)


def fig_before_after(table):
    if table.empty:
        return None
    order = [d for d in DATASETS if d in set(table["dataset"])]
    fig, ax = plt.subplots(figsize=(6.4, 0.62 * len(order) + 1.2))
    offsets = dict(zip(STRATEGIES, (-0.22, 0, 0.22)))
    for yi, data in enumerate(order):
        rows = table[table["dataset"] == data]
        if yi % 2:
            ax.axhspan(yi - 0.5, yi + 0.5, color="#f3f2ee", zorder=0, lw=0)
        ax.scatter(rows["base"].iloc[0], yi, s=22, color=BASE_COLOR, zorder=2)
        for _, r in rows.iterrows():
            y = yi + offsets[r["strategy"]]
            c = color(r["strategy"])
            ax.annotate("", (r["after"], y), (r["before"], y), zorder=3,
                        arrowprops={"arrowstyle": "-|>", "color": c, "lw": 1.6, "shrinkA": 0, "shrinkB": 0,
                                    "mutation_scale": 9})
            ax.scatter(r["before"], y, s=12, facecolor="white", edgecolor=c, lw=1.1, zorder=4)
            ax.annotate(f"{r['after']:.3f}", (r["after"], y), xytext=(4, 0), textcoords="offset points",
                        fontsize=6.5, color=INK, va="center")
    values = table[["before", "after", "base"]].to_numpy().ravel()  # annotations do not widen the axis
    lo, hi = np.nanmin(values), np.nanmax(values)
    ax.set_xlim(lo - 0.03 * (hi - lo), hi + 0.09 * (hi - lo))  # room for the values at the arrow heads
    ax.set_yticks(range(len(order)), [f"{DATASETS[d]}\n{count(table.loc[table['dataset'] == d, 'n_all'].iloc[0])} "
                                      "spectra" for d in order])
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("median spectral angle (test)")
    for s in STRATEGIES:
        if s in set(table["strategy"]):
            ax.plot([], [], color=color(s), lw=1.6, label=s)
    ax.scatter([], [], s=22, color=BASE_COLOR, label="base model (unmodified amino acid)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, fontsize=8, handlelength=1.6, columnspacing=1.2)
    ax.set_title("Before (hollow) and after fine-tuning on all the labelled data (1e-4)", loc="left", pad=22)
    return fig


def fig_table(table):
    """Figure 1's after values as a table, the row's highest highlighted (ties at three decimals all)."""
    if table.empty:
        return None
    order = [d for d in DATASETS if d in set(table["dataset"])]
    cols = ["Dataset", *STRATEGIES, "Spectra"]
    x = [0.0, 0.40, 0.56, 0.72, 0.99]  # column anchors (axes fraction); the dataset left-aligned, the rest right
    fig, ax = plt.subplots(figsize=(5.4, 0.3 * len(order) + 0.75))
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(len(order) + 0.6, -0.9)
    for xi, name in zip(x, cols):
        ax.text(xi, -0.35, name, ha="left" if xi == 0 else "right", va="center", fontsize=8.5, fontweight="bold",
                color=INK)
        if name in STRATEGIES:  # the strategy's colour, as in every other figure
            ax.plot([xi - 0.1, xi], [0.05, 0.05], color=color(name), lw=2, solid_capstyle="butt")
    for yi, data in enumerate(order, 1):
        rows = table[table["dataset"] == data].set_index("strategy")
        after = {s: round(rows.loc[s, "after"], 3) for s in STRATEGIES if s in rows.index}
        best = max(after.values()) if after else None
        ax.text(x[0], yi, DATASETS[data], ha="left", va="center", fontsize=8.5, color=INK)
        for xi, s in zip(x[1:4], STRATEGIES):
            if s not in after:
                ax.text(xi, yi, "\u2013", ha="right", va="center", fontsize=8.5, color=MUTED)
                continue
            top = after[s] == best
            if top:  # the row's highest: bold, on a light tint of the strategy's colour
                ax.add_patch(matplotlib.patches.FancyBboxPatch(
                    (xi - 0.105, yi - 0.36), 0.115, 0.72, boxstyle="round,pad=0,rounding_size=0.02",
                    facecolor=color(s), alpha=0.18, lw=0, mutation_aspect=0.3))
            ax.text(xi, yi, f"{after[s]:.3f}", ha="right", va="center", fontsize=8.5, color=INK,
                    fontweight="bold" if top else "normal")
        n = rows["n_all"].iloc[0]
        ax.text(x[4], yi, f"{round(n / 1e3):,}k" if n >= 1e3 else f"{n:,}", ha="right", va="center", fontsize=8.5,
                color=INK)
    for y in (0.45, len(order) + 0.5):  # rules under the header and below the last row
        ax.axhline(y, color=MUTED, lw=0.8)
    ax.set_title("Median test SA after fine-tuning on all the labelled spectra (1e-4);\nthe highest of each "
                 "row highlighted", loc="left", fontsize=9, pad=4)
    return fig


def curves(runs):
    """Per dataset, strategy and size: the selected run's median SA (size 0: the shared starting model)."""
    rows = []
    for data, d in runs.items():
        s_ = d["summary"]
        for _, r in s_.iterrows():
            rows.append({"dataset": data, "strategy": r["strategy"], "n_train": r["n_train"], "folder": r["folder"],
                         "sa_median": r["sa_median"],
                         "base": s_["sa_median_base"].dropna().iloc[0]
                         if s_["sa_median_base"].notna().any() else np.nan})
    return pd.DataFrame(rows)


ZERO = 30  # where size 0 sits on the log axis, left of the smallest size


def size_axis(ax):
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "0" if v == ZERO else plain(v)))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.grid(axis="x", visible=False)


def below(ax, x, value, lo, c, text=None):
    """A value under the axis range: a marker on the bottom edge (and its value)."""
    ax.plot(x, lo, marker="v", ms=4.5, color=c, clip_on=False, zorder=5)
    if text:
        ax.annotate(text, (x, lo), xytext=(4, 2), textcoords="offset points", fontsize=6.5, color=MUTED,
                    va="bottom")


def fig_sa_by_size(table, ylim):
    if table.empty:
        return None
    order = [d for d in DATASETS if d in set(table["dataset"])]
    lo, hi = ylim
    cols = min(3, len(order))
    rows_n = -(-len(order) // cols)
    fig, axes = plt.subplots(rows_n, cols, figsize=(2.4 * cols + 0.6, 2.0 * rows_n + 0.8), sharex=True,
                             sharey=True, squeeze=False)
    most = table["n_train"].max()  # one x-range too: the datasets' sizes compare across panels
    for ax, data in zip(axes.flat, order):
        d = table[table["dataset"] == data]
        ax.set_ylim(lo, hi)
        if d["base"].notna().any():
            b = d["base"].iloc[0]
            if b >= lo:
                ax.axhline(b, color=BASE_COLOR, lw=1, ls=":")
            else:  # far below the curves (e.g. citrulline read as R): its value at the bottom edge
                below(ax, ZERO * 1.15, b, lo, BASE_COLOR, f"base model {b:.3f}")
        for s in STRATEGIES:
            c = d[d["strategy"] == s]
            for _, r in c[c["sa_median"] < lo].iterrows():
                below(ax, r["n_train"] or ZERO, r["sa_median"], lo, color(s))
        for s in STRATEGIES:
            c = d[d["strategy"] == s].sort_values("n_train")
            if c.empty:
                continue
            x = c["n_train"].replace(0, ZERO)
            trained = c["n_train"] > 0
            ax.plot(x[trained], c["sa_median"][trained], color=color(s), lw=1.6, alpha=0.8, marker="o", ms=3,
                    markeredgecolor="white", markeredgewidth=0.6)
            if (~trained).any() and trained.any():  # size 0 to the first size: not to scale, dashed
                first = c[trained].iloc[0]
                ax.plot([ZERO, first["n_train"]], [c[~trained]["sa_median"].iloc[0], first["sa_median"]],
                        color=color(s), lw=1, ls=(0, (2, 2)), alpha=0.8)
                ax.plot(ZERO, c[~trained]["sa_median"].iloc[0], "o", ms=3, color=color(s), alpha=0.8)
        size_axis(ax)
        ax.set_xlim(ZERO * 0.7, most * 1.6)
        ax.set_xticks([t for t in (ZERO, 100, 1e3, 1e4, 1e5, 1e6) if t <= most * 1.6])
        ax.set_title(DATASETS[data], loc="left", fontsize=9)
        ax.tick_params(labelsize=7.5)
    for ax in axes.flat[len(order):]:
        ax.set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel("median SA (test)")
    for ax in axes.flat[max(0, len(order) - cols):len(order)]:  # the lowest panel of each column
        ax.set_xlabel("labelled spectra")
        ax.xaxis.set_tick_params(labelbottom=True)
    handles = [matplotlib.lines.Line2D([], [], color=color(s), lw=1.6, label=s) for s in STRATEGIES
               if s in set(table["strategy"])]
    handles.append(matplotlib.lines.Line2D([], [], color=BASE_COLOR, lw=1, ls=":", label="base model (unmodified amino acid)"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1.0), ncol=len(handles), fontsize=8)
    fig.suptitle("Median SA by labelled spectra (selected run; \u25bc: below the axis)", x=0.01, y=1.06,
                 ha="left", fontsize=10)
    fig.tight_layout(h_pad=1.2, w_pad=0.8)
    return fig


DATASET_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]  # figure 8, in order
STYLES = {"best-fit": "-", "mean": (0, (4, 2)), "random": (0, (1, 1.5))}  # figure 8: a strategy's line style


def fig_sa_all(table):
    """Figure 2 in one panel: a dataset's colour (the categorical palette in its fixed order, validated for
    lines), a strategy's line style; the y-range fitted to the data (to 0.05), the keys outside on the right."""
    trained = table[table["n_train"] > 0]
    if trained.empty:
        return None
    order = [d for d in DATASETS if d in set(trained["dataset"])]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for data, c in zip(order, DATASET_COLORS):
        d = trained[trained["dataset"] == data]
        for s in STRATEGIES:
            line = d[d["strategy"] == s].sort_values("n_train")
            if not line.empty:
                ax.plot(line["n_train"], line["sa_median"], color=c, ls=STYLES[s], lw=1.5, alpha=0.9,
                        dash_capstyle="round")
    size_axis(ax)
    ax.set_xticks([t for t in (100, 1e3, 1e4, 1e5, 1e6) if t <= trained["n_train"].max() * 1.6])
    ax.set_xlim(80, trained["n_train"].max() * 1.3)
    ax.set_ylim(np.floor(trained["sa_median"].min() * 20) / 20, np.ceil(trained["sa_median"].max() * 20) / 20)
    ax.set_xlabel("labelled spectra")
    ax.set_ylabel("median SA (test)")
    fig.subplots_adjust(right=0.76)  # the keys: outside the plot, on the right (figure legends: kept by the crop)
    fig.legend(handles=[matplotlib.lines.Line2D([], [], color=c, lw=2.5, label=DATASETS[d])
                        for d, c in zip(order, DATASET_COLORS)],
               loc="upper left", bbox_to_anchor=(0.77, 0.88), fontsize=8, title="dataset (colour)",
               title_fontsize=7.5, alignment="left")
    fig.legend(handles=[matplotlib.lines.Line2D([], [], color=INK, ls=STYLES[s], lw=1.5, label=s) for s in STRATEGIES
                        if s in set(trained["strategy"])],
               loc="lower left", bbox_to_anchor=(0.77, 0.11), fontsize=8, handlelength=3,
               title="strategy (line style)", title_fontsize=7.5, alignment="left")
    ax.set_title("Median SA by labelled spectra, every dataset and strategy (selected run)", loc="left",
                 fontsize=9.5)
    return fig


SIZES = ["n100", "n500", "n1000", "n5000", "n10000", "n20000", "nall"]  # figure 9's columns


def epochs(runs):
    """Per dataset, strategy and size: the epoch of the selected run's best checkpoint (0: the starting model was
    kept), and the size's labelled spectra."""
    rows = []
    for data, d in runs.items():
        s_, g = d["summary"], d["grid"]
        for _, r in s_[s_["n_train"] > 0].iterrows():
            best = 0 if r["selected"] == "initial" else g[(g["strategy"] == r["strategy"]) & (g["folder"] == r["folder"])
                                                          & (g["candidate"] == r["selected"])]["best_epoch"].iloc[0]
            rows.append({"dataset": data, "strategy": r["strategy"], "folder": r["folder"], "n_train": r["n_train"],
                         "epochs": int(best), "n_all": d["n_all"]})
    return pd.DataFrame(rows)


def fig_epochs(table):
    """The best checkpoint's epoch as a table: rows grouped by dataset, one per strategy; columns the sizes;
    cells shaded by the epoch (log scale), the fewest of each dataset and size in bold."""
    if table.empty:
        return None
    order = [d for d in DATASETS if d in set(table["dataset"])]
    strategies = [s for s in STRATEGIES if s in set(table["strategy"])]
    cols = [c for c in SIZES if c in set(table["folder"])]
    shade = matplotlib.colors.LinearSegmentedColormap.from_list("grey", ["#f3f2ee", "#52514e"])
    norm = matplotlib.colors.LogNorm(1, max(table["epochs"].max(), 2))
    n_rows = len(order) * len(strategies)
    fig, ax = plt.subplots(figsize=(1.0 + 0.55 * len(cols) + 1.2, 0.21 * n_rows + 0.08 * len(order) + 0.5))
    ax.set_axis_off()
    left, w, h = 2.35, 0.62, 1.0  # where the cells start, column width and row height in table units
    ax.set_xlim(0, left + w * len(cols))
    y = -0.3
    for j, c in enumerate(cols):  # each column: a cell of width w - 0.04 from left + w * j
        label = "all" if c == "nall" else plain(int(c[1:]))
        ax.text(left + w * j + (w - 0.04) / 2, -0.6, label, ha="center", va="center", fontsize=8, fontweight="bold",
                color=INK)
    ax.text(left - 0.05, -0.6, "labelled spectra", ha="right", va="center", fontsize=7.5, color=MUTED)
    for data in order:
        d = table[table["dataset"] == data]
        y += 0.4  # a gap between datasets
        ax.text(0, y + h * len(strategies) / 2, f"{DATASETS[data]}\n{count(d['n_all'].iloc[0])} spectra", ha="left",
                va="center", fontsize=8, color=INK, linespacing=1.3)
        fewest = d.groupby("folder")["epochs"].min()
        for s in strategies:
            ax.plot([left - 0.78, left - 0.66], [y + h / 2] * 2, color=color(s), lw=2.5, solid_capstyle="butt")
            ax.text(left - 0.61, y + h / 2, s, ha="left", va="center", fontsize=7.5, color=INK)
            for j, c in enumerate(cols):
                cell = d[(d["strategy"] == s) & (d["folder"] == c)]
                x = left + w * j
                if cell.empty or (c != "nall" and cell["n_train"].iloc[0] >= d["n_all"].iloc[0]):
                    continue  # not run, or the same run as "all"
                e = cell["epochs"].iloc[0]
                v = norm(max(e, 1))
                ax.add_patch(matplotlib.patches.Rectangle((x, y + 0.06), w - 0.04, h - 0.12, facecolor=shade(v),
                                                          lw=0))
                ax.text(x + (w - 0.04) / 2, y + h / 2, f"{e}", ha="center", va="center", fontsize=7.5,
                        color="white" if v > 0.55 else INK, fontweight="bold" if e == fewest[c] else "normal")
            y += h
    ax.set_ylim(y + 0.1, -1.1)
    ax.set_title("Epochs until the best checkpoint (selected run)\nbold: the fewest at that size; 0: no epoch beat "
                 "the starting model", loc="left", fontsize=9, pad=2)
    return fig


def fig_gap(table):
    """Mean's and random's median SA minus best-fit's at the same size: one thin line per dataset, the median
    across datasets in the strategy's colour."""
    bf = table[table["strategy"] == "best-fit"].set_index(["dataset", "n_train"])["sa_median"]
    others = [s for s in ("mean", "random") if s in set(table["strategy"])]
    if bf.empty or not others:
        return None, pd.DataFrame()
    gaps = []
    for s in others:
        d = table[(table["strategy"] == s) & (table["n_train"] > 0)].set_index(["dataset", "n_train"])["sa_median"]
        g = (d - bf).dropna().rename("gap").reset_index().assign(strategy=s)
        gaps.append(g)
    gaps = pd.concat(gaps)
    if gaps.empty:
        return None, gaps
    fig, axes = plt.subplots(1, len(others), figsize=(3.4 * len(others) + 0.4, 3.2), sharey=True, squeeze=False)
    lo, hi = min(gaps["gap"].min(), 0), max(gaps["gap"].max(), 0)
    span = hi - lo or 0.01
    for ax, s in zip(axes[0], others):
        ax.set_ylim(lo - 0.12 * span, hi + 0.05 * span)  # room for the names below the lowest line
        ax.axhline(0, color=MUTED, lw=1)
        g = gaps[gaps["strategy"] == s]
        names = []
        for data in [d for d in DATASETS if d in set(g["dataset"])]:
            line = g[g["dataset"] == data].sort_values("n_train")
            ax.plot(line["n_train"], line["gap"], color=MUTED, lw=0.9, alpha=0.6)
            low = line.loc[line["gap"].idxmin()]  # named where it lies furthest from best-fit, if visibly apart
            if low["gap"] < -0.005:
                names.append([low["n_train"], low["gap"] - 0.02 * span, DATASETS[data]])
        names.sort(key=lambda n: n[1], reverse=True)
        for k in range(1, len(names)):  # nudged apart: one name per line height
            close = abs(np.log10(names[k][0] / names[k - 1][0])) < 0.6
            if close and names[k - 1][1] - names[k][1] < 0.06 * span:
                names[k][1] = names[k - 1][1] - 0.06 * span
        for x, y, text in names:
            ax.annotate(text, (x, y), fontsize=6, color=MUTED, ha="center", va="top")
        med = g.groupby("n_train")["gap"].median()
        ax.plot(med.index, med.values, color=color(s), lw=2.2, marker="o", ms=3.5, markeredgecolor="white",
                markeredgewidth=0.6, label=f"{s}: median across datasets")
        size_axis(ax)
        ax.set_title(f"{s} minus best-fit", loc="left", fontsize=9)
        ax.set_xlabel("labelled spectra")
    axes[0, 0].set_ylabel("median SA minus best-fit's (test)")
    handles = [matplotlib.lines.Line2D([], [], color=color(s), lw=2.2, label=f"{s}: median across datasets")
               for s in others] + [matplotlib.lines.Line2D([], [], color=MUTED, lw=0.9, label="one dataset")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1.0), ncol=len(handles), fontsize=8)
    fig.suptitle("The starting embedding's effect by labelled spectra (0: as good as best-fit)", x=0.01, y=1.07,
                 ha="left", fontsize=10)
    fig.tight_layout()
    return fig, gaps


def spectra_needed(table, within):
    """Per dataset and strategy: the smallest trained size whose median SA is within `within` of its own
    all-data result."""
    rows = []
    for (data, s), c in table[table["n_train"] > 0].groupby(["dataset", "strategy"]):
        if "nall" not in set(c["folder"]):
            continue
        final = c.loc[c["folder"] == "nall", "sa_median"].iloc[0]
        reached = c[c["sa_median"] >= final - within].sort_values("n_train")
        rows.append({"dataset": data, "strategy": s, "final": final, "n_needed": reached["n_train"].iloc[0],
                     "n_all": c["n_train"].max()})
    return pd.DataFrame(rows)


def fig_needed(table, within):
    if table.empty:
        return None
    order = [d for d in DATASETS if d in set(table["dataset"])]
    fig, ax = plt.subplots(figsize=(6.0, 0.45 * len(order) + 1.3))
    offsets = dict(zip(STRATEGIES, (-0.18, 0, 0.18)))
    for yi, data in enumerate(order):
        rows = table[table["dataset"] == data]
        ax.plot([rows["n_all"].iloc[0]] * 2, [yi - 0.3, yi + 0.3], color=BASE_COLOR, lw=1.4)
        for _, r in rows.iterrows():
            ax.scatter(r["n_needed"], yi + offsets[r["strategy"]], s=30, color=color(r["strategy"]),
                       edgecolor="white", lw=0.8, zorder=3)
    size_axis(ax)
    ax.set_yticks(range(len(order)), [DATASETS[d] for d in order])
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("labelled spectra")
    for s in STRATEGIES:
        if s in set(table["strategy"]):
            ax.scatter([], [], s=30, color=color(s), label=s)
    ax.plot([], [], color=BASE_COLOR, lw=1.4, label="all labelled spectra")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, fontsize=8)
    ax.set_title(f"Labelled spectra needed to come within {within} of the all-data median SA", loc="left", pad=22)
    return fig


def short(token):
    """S[UNIMOD:21] -> S[21]; [UNIMOD:1]- -> [1]- (a modified N-terminus, as the base model's []-)."""
    m = re.fullmatch(r"(\[UNIMOD:(\d+)\]-)|([A-Z])\[UNIMOD:(\d+)\]", token)
    return token if not m else f"[{m.group(2)}]-" if m.group(1) else f"{m.group(3)}[{m.group(4)}]"


NOT_SHOWN = ("-", "X", "-[]")  # figure 5: padding, the unknown token (never trained), the C-terminus (no new token on it)


def embeddings(runs):
    """Every new token's row in each strategy's starting model and in its model fine-tuned on all the data at
    AFTER, and the base model's tokens once; long rows: dataset, strategy, kind, token, then the row's values."""
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")  # loading only: on the CPU
    import dlomix  # noqa: F401  (registers dlomix's models with keras)
    import keras
    cache, out = {}, []

    def rows(path):
        if path not in cache:
            cache[path] = keras.models.load_model(path, compile=False).embedding.get_weights()[0]
        return cache[path]

    for data, d in runs.items():
        for s in STRATEGIES:
            sdir = d["root"] / s
            start = sdir / "initial.keras" if (sdir / "initial.keras").exists() else sdir / "nall" / "initial.keras"
            after = run_path(d["root"], s, "nall", AFTER) / "pipeline" / "model.keras"
            info = start.with_suffix(".json")
            if not (start.exists() and after.exists() and info.exists()):
                continue
            alphabet = json.loads(info.read_text())["alphabet"]
            for kind, path in (("start", start), ("after", after)):
                w = rows(path)
                if not out:  # the base model's tokens, once: the starting model keeps them unchanged
                    out += [{"dataset": "", "strategy": "known", "kind": "", "token": t, **dict(enumerate(w[i]))}
                            for t, i in alphabet.items() if t not in d["new_tokens"]]
                out += [{"dataset": data, "strategy": s, "kind": kind, "token": t, **dict(enumerate(w[alphabet[t]]))}
                        for t in d["new_tokens"]]
    table = pd.DataFrame(out)
    return table.rename(columns={c: f"e{c}" for c in table.columns if isinstance(c, int)})


def place_labels(ax, labels, obstacles, steps=1000):
    """Labels near their points without overlapping each other or the points (in points, on the final layout).
    Each starts up and to the right of its point, is pushed directly away from any label or marker it overlaps,
    pulled back towards its point, and kept inside the axes. `labels`: (x, y, text, fontsize, colour, leader
    colour); `obstacles`: (x, y) of every marker. A label with a leader colour moves freely and gets a line when
    moved off its point; one without (a base token's name) is held next to its point, never gets a line, and only
    other such names push it: the others move around it."""
    fig = ax.figure
    fig.canvas.draw()
    to_pt = 72 / fig.dpi
    box = ax.get_window_extent()
    x0, y0, x1, y1 = (v * to_pt for v in (box.x0, box.y0, box.x1, box.y1))
    anchor = np.array([ax.transData.transform((x, y)) for x, y, *_ in labels]) * to_pt
    points = np.array([ax.transData.transform(o) for o in obstacles]) * to_pt
    size = np.array([(0.6 * fs * len(text) + 3, 1.2 * fs + 2) for _, _, text, fs, *_ in labels])  # w, h, padded
    home = anchor + size / 2 + 3  # up and to the right of the point
    pos = home.copy()
    free = np.array([bool(leader) for *_, leader in labels])
    pull = np.where(free, 0.01, 0.15)  # a base token's name stays close to its point

    def away(d, over):  # a push of the overlap's size, straight away (so a label at an edge can slide along it)
        n = np.linalg.norm(d)
        return (over.min() + 0.3) * (d / n if n > 1e-6 else np.array([1.0, 0.0]))

    for _ in range(steps):
        move = np.zeros_like(pos)
        for i in range(len(pos)):
            for j in range(i + 1, len(pos)):
                d = pos[j] - pos[i]
                over = (size[i] + size[j]) / 2 - np.abs(d)
                if not (over > 0).all():
                    continue
                push = away(d, over)
                if free[i] == free[j]:  # two of a kind: each moves half
                    move[i] -= push / 2
                    move[j] += push / 2
                elif free[j]:  # a new token's label moves around a base token's name
                    move[j] += push
                else:
                    move[i] -= push
            d = pos[i] - points  # against every marker (3 pt around it)
            over = size[i] / 2 + 3 - np.abs(d)
            for k in np.where((over > 0).all(axis=1))[0]:
                move[i] += away(d[k], over[k]) / 2
        move += pull[:, None] * (home - pos)
        pos += move
        pos[:, 0] = np.clip(pos[:, 0], x0 + size[:, 0] / 2, x1 - size[:, 0] / 2)
        pos[:, 1] = np.clip(pos[:, 1], y0 + size[:, 1] / 2, y1 - size[:, 1] / 2)
    for (x, y, text, fs, c, leader), a, p_, sz in zip(labels, anchor, pos, size):
        far = np.linalg.norm(np.maximum(np.abs(p_ - a) - sz / 2, 0)) > 6  # off its point: a leader line
        ax.annotate(text, (x, y), xytext=tuple(p_ - a), textcoords="offset points", ha="center", va="center",
                    fontsize=fs, color=c, zorder=6,
                    arrowprops={"arrowstyle": "-", "lw": 0.5, "color": leader, "alpha": 0.6, "shrinkA": 1,
                                "shrinkB": 2} if far and leader else None)


def name_panels(known, table, strategies, lim):
    """The panels each base token is named in. The base tokens sit at the same place in every panel, so one in the
    crowd (another base token close by) is named once, in the panel with the most room around it (fewest new
    tokens and names already given nearby); an isolated one is named in every panel."""
    span = np.array([lim[0][1] - lim[0][0], lim[1][1] - lim[1][0]])
    at = {t: np.array([x, y]) / span for t, x, y in zip(known["token"], known["pc1"].clip(*lim[0]),
                                                      known["pc2"].clip(*lim[1]))}
    after = {s: table[(table["strategy"] == s) & (table["kind"] == "after")][["pc1", "pc2"]].to_numpy() / span
             for s in strategies}
    crowd = {t for t, a in at.items() if any(np.linalg.norm(a - b) < 0.07 for u, b in at.items() if u != t)}
    named = {t: set(strategies) for t in at if t not in crowd}
    given = {s: [] for s in strategies}
    for t in sorted(crowd, key=lambda t: tuple(at[t])):
        def busy(s):
            return (sum(np.linalg.norm(at[t] - a) < 0.1 for a in after[s])
                    + 2 * sum(np.linalg.norm(at[t] - at[u]) < 0.08 for u in given[s]))
        s = min(strategies, key=lambda s: (busy(s), len(given[s])))
        given[s].append(t)
        named[t] = {s}
    return named


def fig_embeddings(table):
    """The base model's amino acids, C[4], M[35] and N-terminus on the first two principal components of their rows
    (padding, X and the C-terminus are left out, NOT_SHOWN, unless best-fit copied one), and
    each new token after fine-tuning on all the data (filled), one panel per strategy. The start where it says
    something: best-fit's copied token (hollow, a line to the token's final place), mean's one shared point
    (hollow); random's start is noise and is not drawn. Labels are placed apart from each other and from the
    points, with a leader line when moved away."""
    if table.empty or not (table["strategy"] != "known").any():
        return None, table
    values = [c for c in table.columns if c.startswith("e")]
    copied = table[(table["strategy"] == "best-fit") & (table["kind"] == "start")][values].to_numpy()
    base = table[table["strategy"] == "known"]
    picked = {t for t, row in zip(base["token"], base[values].to_numpy())  # a token best-fit copied stays in
              if len(copied) and np.isclose(copied, row).all(axis=1).any()}
    table = table[~((table["strategy"] == "known") & table["token"].isin(set(NOT_SHOWN) - picked))]
    known = table[table["strategy"] == "known"]  # amino acids, C[4], M[35], the N-terminus []-
    center = known[values].to_numpy().mean(axis=0)
    _, sv, vt = np.linalg.svd(known[values].to_numpy() - center, full_matrices=False)
    explained = (sv[:2] ** 2).sum() / (sv ** 2).sum()
    xy = (table[values].to_numpy() - center) @ vt[:2].T
    table = table.assign(pc1=xy[:, 0], pc2=xy[:, 1])
    known = table[table["strategy"] == "known"]
    strategies = [s for s in STRATEGIES if s in set(table["strategy"])]
    repeated = table[table["kind"] == "after"].groupby("token")["dataset"].nunique()  # a token in several datasets
    drawn = table[(table["kind"] != "start") | table["strategy"].isin(["best-fit", "mean"])]  # random's start: not drawn
    pad_x, pad_y = np.ptp(drawn["pc1"]) * 0.06, np.ptp(drawn["pc2"]) * 0.06
    lim = ((drawn["pc1"].min() - pad_x, drawn["pc1"].max() + pad_x), (drawn["pc2"].min() - pad_y,
                                                                      drawn["pc2"].max() + pad_y))
    named = name_panels(known, table, strategies, lim)
    fig, axes = plt.subplots(1, len(strategies), figsize=(3.9 * len(strategies), 4.3), sharex=True, sharey=True,
                             squeeze=False)
    placements = []  # labels are placed once the layout is final
    for ax, s in zip(axes[0], strategies):
        ax.set_xlim(*lim[0])
        ax.set_ylim(*lim[1])
        ax.scatter(known["pc1"], known["pc2"], s=12, color=BASE_COLOR, alpha=0.6, lw=0, zorder=2)
        labels = [(k["pc1"], k["pc2"], short(k["token"]), 5.5, MUTED, None) for _, k in known.iterrows()
                  if s in named[k["token"]]]
        obstacles = list(zip(known["pc1"], known["pc2"]))
        mine = table[table["strategy"] == s]
        c = color(s)
        starts = mine[mine["kind"] == "start"]
        if s == "mean" and not starts.empty:  # one shared starting point
            m = starts.iloc[0]
            ax.scatter(m["pc1"], m["pc2"], s=40, facecolor="white", edgecolor=c, lw=1.4, zorder=5)
            labels.append((m["pc1"], m["pc2"], "start", 6.5, MUTED, None))
            obstacles.append((m["pc1"], m["pc2"]))
        for (data, token), pair in mine.groupby(["dataset", "token"]):
            after = pair[pair["kind"] == "after"].iloc[0]
            if s == "best-fit":  # the copied token's place, and where training took it
                start = pair[pair["kind"] == "start"].iloc[0]
                ax.annotate("", (after["pc1"], after["pc2"]), (start["pc1"], start["pc2"]), zorder=3,
                            arrowprops={"arrowstyle": "-", "color": c, "lw": 0.8, "alpha": 0.5, "shrinkA": 2,
                                        "shrinkB": 2})
                ax.scatter(start["pc1"], start["pc2"], s=18, facecolor="none", edgecolor=c, lw=0.9, alpha=0.7,
                           zorder=3)
                obstacles.append((start["pc1"], start["pc2"]))
            ax.scatter(after["pc1"], after["pc2"], s=28, color=c, edgecolor="white", lw=0.6, alpha=0.9, zorder=4)
            label = short(token) + (f" {TAGS[data]}" if repeated.get(token, 1) > 1 else "")
            labels.append((after["pc1"], after["pc2"], label, 7, INK, INK))
            obstacles.append((after["pc1"], after["pc2"]))
        ax.set_title(s, loc="left", fontsize=9)
        ax.set_xlabel("PC 1 of the base model's tokens")
        ax.tick_params(labelsize=7.5)
        placements.append((ax, labels, obstacles))
    axes[0, 0].set_ylabel("PC 2")
    handles = [matplotlib.lines.Line2D([], [], color=color(s), marker="o", lw=0, ms=5, label=s) for s in strategies]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=len(handles), fontsize=8)
    fig.suptitle(f"New tokens after fine-tuning on all the labelled data (1e-4), among the base model's tokens (grey:"
                 f" amino acids, C[4], M[35], N-terminus []-)\nHollow: best-fit's copied token, mean's shared start. "
                 f"[n]: UNIMOD id. PCA of the grey tokens' embeddings ({explained:.0%} of the variance)\nGrey tokens in "
                 f"the crowd are named in one panel only: they sit at the same place in all three",
                 x=0.01, ha="left", fontsize=9.5)
    fig.tight_layout(rect=(0, 0.06, 1, 0.91))
    for ax, labels, obstacles in placements:
        place_labels(ax, labels, obstacles)
    return fig, table


def fig_converge(table):
    """Per new token: the mean pairwise distance between the strategies' embeddings, at the start and after."""
    if table.empty or "strategy" not in table:
        return None, pd.DataFrame()
    values = [c for c in table.columns if re.fullmatch(r"e\d+", c)]
    rows = []
    for (data, token), d in table[table["strategy"] != "known"].groupby(["dataset", "token"]):
        if d["strategy"].nunique() < 3:
            continue
        for kind in ("start", "after"):
            w = d[d["kind"] == kind][values].to_numpy()
            dist = [np.linalg.norm(w[i] - w[j]) for i in range(len(w)) for j in range(i + 1, len(w))]
            rows.append({"dataset": data, "token": token, "kind": kind, "distance": float(np.mean(dist))})
    if not rows:
        return None, pd.DataFrame()
    rows = pd.DataFrame(rows)
    wide = rows.pivot_table(index=["dataset", "token"], columns="kind", values="distance").reset_index()
    wide["order"] = wide["dataset"].map(list(DATASETS).index)
    wide = wide.sort_values(["order", "token"]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(5.6, 0.32 * len(wide) + 1.3))
    for yi, r in wide.iterrows():
        ax.annotate("", (r["after"], yi), (r["start"], yi),
                    arrowprops={"arrowstyle": "-|>", "color": INK, "lw": 1.2, "shrinkA": 0, "shrinkB": 0,
                                "mutation_scale": 8})
        ax.scatter(r["start"], yi, s=14, facecolor="white", edgecolor=INK, lw=0.9, zorder=3)
    ax.set_yticks(range(len(wide)), [f"{short(t)}  {DATASETS[d]}" for d, t in zip(wide["dataset"], wide["token"])])
    ax.set_ylim(len(wide) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    known = table[table["strategy"] == "known"][values].to_numpy()  # the scale: two of the base model's tokens
    typical = np.median([np.linalg.norm(known[i] - known[j]) for i in range(len(known))
                         for j in range(i + 1, len(known))])
    ax.axvline(typical, color=BASE_COLOR, lw=1, ls=":")
    ax.annotate("median distance between\ntwo base-model tokens", (typical, 1.0), xycoords=("data", "axes fraction"),
                xytext=(3, -2), textcoords="offset points", fontsize=6.5, color=MUTED, va="top")
    ax.set_xlim(0, 1.05 * max(wide[["start", "after"]].to_numpy().max(), typical))
    ax.set_xlabel("mean distance between the three strategies' embeddings of the token")
    ax.set_title("Do the strategies' embeddings of a token converge?\nStart (hollow) to after all-data "
                 "fine-tuning (1e-4)", loc="left")
    return fig, rows


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--tag", help="a trial's runs, runs/02_finetune_<data>-<tag>/, instead of runs/02_finetune_<data>/")
    args.add_argument("--format", default="pdf", choices=["pdf", "svg", "png"])
    args.add_argument("--ylim", type=float, nargs=2, default=(0.5, 1.0), help="figure 2: the y-range of every panel")
    args.add_argument("--within", type=float, default=0.01, help="figure 4: distance to the all-data median SA")
    args.add_argument("--no-embeddings", action="store_true", help="skip figures 5 and 6 (they load the models)")
    args = args.parse_args()
    runs = collect(args.tag)
    if not runs:
        sys.exit("no runs/02_finetune_* folders with finished runs" + (f" and the tag {args.tag}" if args.tag else ""))
    out = Path("reports/figures") / ("02_finetune_all" + (f"-{args.tag}" if args.tag else ""))
    out.mkdir(parents=True, exist_ok=True)
    ba, sizes = before_after(runs), curves(runs)
    needed = spectra_needed(sizes, args.within)
    gap_fig, gaps = fig_gap(sizes)
    figures = {"1_before_after": fig_before_after(ba), "2_sa_by_size": fig_sa_by_size(sizes, args.ylim),
               "3_gap_to_best_fit": gap_fig, "4_spectra_needed": fig_needed(needed, args.within),
               "7_after_table": fig_table(ba), "8_sa_by_size_all": fig_sa_all(sizes),
               "9_epochs_table": fig_epochs(epochs(runs))}
    tables = {"before_after": ba, "sa_by_size": sizes, "gap_to_best_fit": gaps, "spectra_needed": needed,
              "epochs": epochs(runs)}
    if not args.no_embeddings:
        figures["5_embeddings"], emb = fig_embeddings(embeddings(runs))
        figures["6_strategies_converge"], tables["strategies_converge"] = fig_converge(emb)
        tables["embeddings"] = emb
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    for name, fig in figures.items():
        if fig is None:
            print(f"{out / name}: skipped (no data for it)")
            continue
        fig.savefig(out / f"{name}.{args.format}", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(out / f"{name}.{args.format}")


if __name__ == "__main__":
    main()
