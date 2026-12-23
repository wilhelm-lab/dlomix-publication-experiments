"""Figures of experiment 3 (fine-tuning per PTM group), as vector PDFs.

    python tools/plot_finetune_ptms.py runs/03_finetune_ptms [--format pdf|svg|png] [--exclude TEXT ...]

--exclude leaves out every group whose token contains TEXT, e.g. --exclude UNIMOD:21 (phospho on S, T and
Y) or --exclude "S[UNIMOD:21]" --exclude "T[UNIMOD:21]"; the figures then go to a folder named after it.

Reads the stored outputs only (metrics.json and predictions.parquet per strategy and group) and writes to
reports/figures/<run folder>/. Groups are in one order in figures 1, 3 and 4: by their mean gain over the
strategies (median test SA of the selected model minus the starting model's), largest first. Strategies
keep the colours of tools/plot_finetune.py.

1. sa_by_group: per group, one arrow per strategy from the starting model ("before") to the selected
   model ("after"), stacked in the group's row, and the unexpanded base model as a grey dot (median test SA);
   best-fit's pick in the row label (as figure 5); SA from 0 to 1;
   two panels side by side, the groups' mean gain split in half (same x range and row height)
2. before_after: per group, median SA after fine-tuning against before, one panel per strategy; above the
   diagonal is an improvement; dot area: the group's training spectra
3. strategies_per_spectrum: per test spectrum, each strategy's SA minus the mean of the strategies on that
   spectrum, per group (needs two strategies or more)
4. sa_by_method: per-spectrum SA of the selected models, each violin split by fragmentation, HCD left and
   CID right (hatched); one panel per strategy. 4b_sa_by_method_box: the same as half boxes.
   4c_sa_by_method_strategies: one panel per fragmentation (HCD, CID), the strategies' boxes side by side
5. best_fit_picks: per group, the token best-fit starts the PTM from, and the jump from the base model
   (the PTM read as its unmodified residue) to best-fit's starting model, on test; sorted by the jump
Inner boxes (figures 3, 4): the bar spans the quartiles, the white dot is the median. Boxes (4b, 4c): quartiles,
whiskers 5-95%, the white line the median.
6. steps: per group, one bar per strategy, read as steps: the base model (unmodified amino acid) (grey), + the transfer
   (the strategy's starting model, no training; light), + fine-tuning (the selected model; full colour, right
   half); losses hatched; sorted by the mean total gain
7. starting_points: before any fine-tuning, per group (one column) the base model as it is (grey line) and each
   strategy's starting model, on a stem from the base level; best-fit's pick in the label; sorted by
   best-fit's jump; SA from 0 to 1
plus summary.csv, the numbers behind them (also best-fit's score on the spectra it searched).
"""

import argparse
import json
import os
import re
from pathlib import Path

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # a guest on a shared server
    os.environ.setdefault(var, "4")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

STRATEGIES = ["best-fit", "mean", "random"]  # fixed order and colours, as tools/plot_finetune.py
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, MUTED, BASE_COLOR, BAND = "#0b0b0b", "#52514e", "#a3a29d", "#f4f3f0"
plt.rcParams.update({
    "pdf.fonttype": 42, "svg.fonttype": "none",  # text stays text in the vector files
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#ecebe7", "grid.linewidth": 0.8, "legend.frameon": False,
})
ROW = 0.34  # inches per group in figure 5: room for the markers
STACKED_ROW = 0.52  # inches per group in figure 1: three arrows to a row
MIN_PANEL = 4  # figure 1: two panels from 2 x 4 groups on
LABELLED = 3  # figure 2 names the groups that improved most, per strategy
KDE_SPECTRA = 20_000  # a violin's shape from at most this many spectra; medians and quartiles use all


def load(root, exclude=()):
    """One row per (strategy, group) from metrics.json; the strategies in their fixed order."""
    rows, kinds, sources = [], {}, {}
    for metrics in sorted(root.glob("*/*/metrics.json")):
        m = json.loads(metrics.read_text())
        if m.get("status") != "done":
            continue
        cfg = json.loads((metrics.parent / "config.json").read_text())
        kinds.setdefault(((cfg.get("base") or {}).get("model_sha256"), cfg["train"].get("trainable")),
                         []).append(f"{m['strategy']}/{metrics.parent.name}")
        sources.setdefault(", ".join(f"{repo}@{sha[:8]}" for repo, sha in cfg["data"]["source"].items()),
                           []).append(f"{m['strategy']}/{metrics.parent.name}")
        fit = (m.get("best_fit") or {}).get(m["ptm"])
        rows.append({"strategy": m["strategy"], "ptm": m["ptm"], "folder": str(metrics.parent),
                     "n_train": m["n_train"], "n_peptides_train": m["n_peptides_train"],
                     "selected": m["selected"], "sa_median_base": m["sa_median_base"],
                     "sa_median_before": m["sa_median_before"], "sa_median": m["sa_median"],
                     "gain": m["sa_median"] - m["sa_median_before"], "best_epoch": m["best_epoch"], "epochs": m["epochs"],
                     "initial_val_loss": m["initial_val_loss"], "val_loss": m["val_loss"],
                     "best_fit": fit, "best_fit_median_sa": (m.get("best_fit_median_sa") or {}).get(m["ptm"])})
    if len(kinds) > 1:  # one figure should show one kind of run
        print(f"WARNING: {root} mixes runs from different base models or training modes:")
        for (sha, trainable), where in kinds.items():
            print(f"  base {str(sha)[:12]}, trainable {trainable}: {', '.join(sorted(where))}")
    if len(sources) > 1:  # e.g. groups made in memory from the holdout, others read from the group dataset
        print(f"NOTE: {root} reads its groups from several data sources (same spectra, joined by holdout row):")
        for source, where in sources.items():
            print(f"  {source}: {len(where)} runs")
    summary = pd.DataFrame(rows)
    excluded = lambda g: any(re.search(re.escape(x) + r"(?!\d)", g) for x in exclude)  # UNIMOD:21, not :210
    summary = summary[~summary["ptm"].map(excluded)]
    strategies = [s for s in STRATEGIES if s in set(summary["strategy"])] + \
        sorted(set(summary["strategy"]) - set(STRATEGIES))
    order = list(summary.groupby("ptm")["gain"].mean().sort_values(ascending=False).index)
    return summary, strategies, order


def color(strategies, s):
    return COLORS[strategies.index(s) % len(COLORS)]


def spectra(summary):
    """Per-spectrum test SA of each selected model, and method_nbr, indexed by the spectrum's row in the holdout:
    `holdout_position`, or `position` in runs that grouped the holdout in memory (until 2026-10-10)."""
    data = {}
    for _, r in summary.iterrows():
        p = pd.read_parquet(Path(r["folder"]) / "predictions.parquet")
        p = p.set_index("holdout_position" if "holdout_position" in p else "position")
        sa = p["spectral_angle_before" if r["selected"] == "initial" else "spectral_angle"]
        data[(r["strategy"], r["ptm"])] = pd.DataFrame({"sa": sa, "method": p["method_nbr"]}).dropna()
    return data


def shape(values, seed=0):
    """At most KDE_SPECTRA values, a fixed random sample, for the density of a violin."""
    if len(values) <= KDE_SPECTRA:
        return values
    return np.random.default_rng(seed).choice(values, KDE_SPECTRA, replace=False)


def rows_axis(ax, order, labels=None):
    """The groups as rows, the first at the top, with light bands on every other row."""
    for i in range(1, len(order), 2):
        ax.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    ax.set_yticks(range(len(order)), labels or order)
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)


def columns_axis(ax, order):
    """The groups as columns, labels turned, with light bands on every other column."""
    for i in range(1, len(order), 2):
        ax.axvspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    ax.set_xticks(range(len(order)), order, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.5, len(order) - 0.5)
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)


def arrow(ax, x0, x1, y, c, lw=1.6):
    """An arrow from x0 to x1 on row y; a dot when the two are too close for an arrowhead."""
    if abs(x1 - x0) < 0.004:
        ax.scatter([x1], [y], s=22, color=c, zorder=3)
        return
    ax.annotate("", xy=(x1, y), xytext=(x0, y), zorder=3,
                arrowprops={"arrowstyle": "-|>", "color": c, "lw": lw, "mutation_scale": 9,
                            "shrinkA": 0, "shrinkB": 0})


def split_by_gain(summary, order):
    """Figure 1's two panels: the groups ordered by mean gain, cut in half (the larger gains first; a cut at the
    largest gap left one panel half empty), and the threshold, halfway between the two groups at the cut."""
    if len(order) < 2 * MIN_PANEL:
        return [order], None
    gain = summary.groupby("ptm")["gain"].mean().reindex(order).to_numpy()
    cut = (len(order) + 1) // 2
    return [order[:cut], order[cut:]], (gain[cut - 1] + gain[cut]) / 2


def fig_sa_by_group(summary, strategies, order):
    """One row per group holding every strategy's arrow, stacked in the row in the strategies' fixed order;
    the base model, the same for every strategy, once per row. Two panels side by side: the groups that gain
    more from fine-tuning, and those that gain less; the same x range and row height in both."""
    panels, threshold = split_by_gain(summary, order)
    rows = max(len(g) for g in panels)
    fig, axes = plt.subplots(1, len(panels), figsize=(4.6 * len(panels) + 1.2, STACKED_ROW * rows + 1.5),
                             sharex=True, squeeze=False)
    offsets = dict(zip(strategies, np.linspace(-0.27, 0.27, len(strategies)) if len(strategies) > 1 else [0]))
    base = summary.groupby("ptm")["sa_median_base"].first()
    picks = summary[summary["strategy"] == "best-fit"].dropna(subset=["best_fit"]).set_index("ptm")["best_fit"]
    for k, (ax, groups) in enumerate(zip(axes[0], panels)):
        ax.scatter(base.reindex(groups), range(len(groups)), s=20, color=BASE_COLOR, zorder=2)
        for s in strategies:
            d = summary[summary["strategy"] == s].set_index("ptm").reindex(groups)
            for yi, (x0, x1) in enumerate(zip(d["sa_median_before"], d["sa_median"])):
                if not np.isnan(x0):
                    arrow(ax, x0, x1, yi + offsets[s], color(strategies, s), lw=1.4)
        rows_axis(ax, groups, [f"{g}  \u2190 {picks[g]}" if g in picks else g for g in groups])  # best-fit's pick
        ax.set_ylim(rows - 0.5, -0.5)  # the same row height in both panels
        ax.set_xlim(0, 1)  # the full SA range (arrows do not widen the axis by themselves)
        ax.set_xlabel("median spectral angle (test)")
        if threshold is not None:
            side = "\u2265" if k == 0 else "<"
            ax.set_title(f"mean gain from fine-tuning {side} {threshold:.2f}", loc="left", fontsize=9)
    for s in strategies:
        axes[0, 0].plot([], [], color=color(strategies, s), lw=2, marker=">", ms=5, label=s)
    axes[0, 0].scatter([], [], s=20, color=BASE_COLOR, label="base model (unmodified amino acid)")
    height = fig.get_figheight()
    fig.suptitle("Median SA per PTM group: before \u2192 after fine-tuning (\u2190 best-fit's starting token)",
                 x=0.01, y=1 - 0.08 / height,
                 ha="left", va="top", fontsize=10)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.01, 1 - 0.36 / height),
               ncol=len(strategies) + 1, fontsize=8, handlelength=1.8, columnspacing=1.4)  # one line, under the title
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.5 / height))
    return fig


def fig_before_after(summary, strategies):
    """After against before: the improvement is the height above the diagonal, read without subtracting."""
    fig, axes = plt.subplots(1, len(strategies), figsize=(2.9 * len(strategies) + 0.6, 3.1), sharex=True,
                             sharey=True, squeeze=False)
    lo = summary[["sa_median_before", "sa_median"]].min().min()
    hi = summary[["sa_median_before", "sa_median"]].max().max()
    lim = (lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo))
    scale = 60 / summary["n_train"].max()  # dot area by training spectra
    for ax, s in zip(axes[0], strategies):
        d = summary[summary["strategy"] == s]
        ax.plot(lim, lim, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
        ax.scatter(d["sa_median_before"], d["sa_median"], s=d["n_train"] * scale + 6, color=color(strategies, s),
                   edgecolor="white", lw=0.8, alpha=0.6, zorder=3)  # groups crowd near the diagonal
        d = d.assign(up=d["sa_median"] - d["sa_median_before"])
        top = d.nlargest(LABELLED, "up")  # the groups that improved most: numbered, named in a corner
        for k, (_, r) in enumerate(top.iterrows(), 1):
            ax.annotate(str(k), (r["sa_median_before"], r["sa_median"]), xytext=(-5, 3), textcoords="offset points",
                        fontsize=7, color=INK, ha="right", va="bottom", fontweight="bold")
        ax.annotate("\n".join(f"{k}  {g}" for k, g in enumerate(top["ptm"], 1)), (0.97, 0.03),  # below the diagonal:
                    xycoords="axes fraction", ha="right", va="bottom", fontsize=7, color=INK, linespacing=1.4)  # no group lies there
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal")
        ax.set_title(s, loc="left")
        ax.set_xlabel("before fine-tuning")
    axes[0, 0].set_ylabel("after fine-tuning")
    corner = lim[0] + 0.8 * (lim[1] - lim[0])
    axes[0, 0].annotate("no change", (corner, corner), xytext=(4, -4), textcoords="offset points", ha="left",
                        va="top", fontsize=7, color=MUTED, rotation=45, rotation_mode="anchor")
    sizes = sorted({max(1_000, int(round(n, -3))) for n in (summary["n_train"].min(), summary["n_train"].median(),
                                                       summary["n_train"].max())})
    for n in sizes:
        axes[0, -1].scatter([], [], s=n * scale + 6, color=MUTED, edgecolor="white", label=f"{n:,}")
    axes[0, -1].legend(title="training spectra", loc="upper left", bbox_to_anchor=(1.02, 1), fontsize=8,
                       title_fontsize=8, labelspacing=1.1)
    fig.suptitle("Median SA per PTM group (test): after against before fine-tuning", x=0.01, ha="left",
                 fontsize=10)
    fig.tight_layout()
    return fig


def violin(ax, values, x, width, c, side=0, hatch=None):
    """A violin (or its left/right half) with an inner box: a bar over the quartiles, a white dot at the median,
    inside the violin."""
    body = ax.violinplot([shape(values)], positions=[x], widths=width, showextrema=False)["bodies"][0]
    if side:  # keep one half
        verts = body.get_paths()[0].vertices
        verts[:, 0] = np.clip(verts[:, 0], x, np.inf) if side > 0 else np.clip(verts[:, 0], -np.inf, x)
    body.set(facecolor=c, edgecolor=c, alpha=0.4 if hatch else 0.6, hatch=hatch, linewidth=0.6)
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    xi = x + side * width * 0.12  # inside the half, near its spine
    ax.vlines(xi, q1, q3, color=INK, lw=2.2 if not side else 1.8, zorder=3)
    ax.scatter([xi], [median], s=9 if side else 12, color="white", edgecolor=INK, lw=0.5, zorder=4)


def fig_strategies(data, strategies, order):
    """Per test spectrum, each strategy's SA minus the mean of the strategies on that spectrum: a symmetric
    comparison (above 0: better than the strategies' average on that spectrum)."""
    deviations = {}
    for g in order:
        present = [s for s in strategies if (s, g) in data]
        if len(present) < 2:
            continue
        table = pd.DataFrame({s: data[(s, g)]["sa"] for s in present}).dropna()
        for s in present:
            deviations[(s, g)] = (table[s] - table.mean(axis=1)).to_numpy()
    if not deviations:
        return None
    shown = [g for g in order if any((s, g) in deviations for s in strategies)]
    fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(shown) + 1.5), 4.0))
    ax.axhline(0, color=MUTED, lw=1, zorder=1)
    width = 0.8 / len(strategies)
    for k, s in enumerate(strategies):
        for i, g in enumerate(shown):
            if (s, g) in deviations:
                violin(ax, deviations[(s, g)], i - 0.4 + width * (k + 0.5), width * 0.95, color(strategies, s))
        ax.plot([], [], color=color(strategies, s), lw=6, label=s)
    every = np.concatenate(list(deviations.values()))
    ax.set_ylim(*np.percentile(every, [1, 99]))  # the bulk; the extreme 1% on either side is cut off
    columns_axis(ax, shown)
    ax.set_ylabel("SA minus the strategies' mean,\nsame spectrum")
    ax.set_title("Strategies compared spectrum by spectrum (above 0: better than their average)", loc="left")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1), fontsize=8, ncol=len(strategies))
    fig.tight_layout()
    return fig


def method_panels(strategies, order, title):
    fig, axes = plt.subplots(len(strategies), 1, figsize=(max(9, 0.5 * len(order) + 1.5), 2.4 * len(strategies) + 1.6),
                             sharex=True, sharey=True, squeeze=False)
    axes[0, 0].fill([], [], facecolor="#b5b4ae", edgecolor="#7a7975", label="HCD (left)")
    axes[0, 0].fill([], [], facecolor="#e4e3df", edgecolor="#7a7975", hatch="////", label="CID (right)")
    axes[0, 0].legend(loc="lower right", bbox_to_anchor=(1, 1), fontsize=8, ncol=2)  # beside the panel title
    fig.suptitle(title, x=0.01, ha="left", fontsize=10)
    return fig, axes[:, 0]


def per_method(data, s, g):
    for method, name, side, hatch in ((2, "HCD", -1, None), (1, "CID", 1, "////")):
        sa = data[(s, g)].loc[data[(s, g)]["method"] == method, "sa"].to_numpy()
        yield name, side, hatch, sa


def fig_methods(data, strategies, order):
    """Per-spectrum SA of the selected models, split by fragmentation: HCD left, CID right (hatched)."""
    fig, axes = method_panels(strategies, order, "Per-spectrum SA of the selected models by fragmentation")
    for ax, s in zip(axes, strategies):
        counts = {}
        for i, g in enumerate(order):
            if (s, g) not in data:
                continue
            for name, side, hatch, sa in per_method(data, s, g):
                counts[name] = counts.get(name, 0) + len(sa)
                if len(sa) > 1:
                    violin(ax, sa, i, 0.84, color(strategies, s), side, hatch)
        ax.set_title(f"{s}: HCD {counts.get('HCD', 0):,}, CID {counts.get('CID', 0):,} spectra", loc="left", fontsize=9)
        ax.set_ylabel("SA per spectrum")
        columns_axis(ax, order)
    fig.tight_layout()
    return fig


def fig_methods_box(data, strategies, order):
    """Figure 4 as boxes: HCD left of each group's centre, CID right (hatched); whiskers 5-95%."""
    fig, axes = method_panels(strategies, order, "Per-spectrum SA of the selected models by fragmentation (boxes)")
    for ax, s in zip(axes, strategies):
        for i, g in enumerate(order):
            if (s, g) not in data:
                continue
            for name, side, hatch, sa in per_method(data, s, g):
                if len(sa) < 2:
                    continue
                b = ax.boxplot([sa], positions=[i + side * 0.19], widths=0.34, patch_artist=True, showfliers=False,
                               whis=(5, 95), medianprops={"color": "white", "lw": 1.4},
                               whiskerprops={"color": color(strategies, s), "lw": 1},
                               capprops={"color": color(strategies, s), "lw": 1})
                b["boxes"][0].set(facecolor=color(strategies, s), edgecolor=color(strategies, s),
                                  alpha=0.55 if hatch else 0.9, hatch=hatch, linewidth=0.8)
        ax.set_title(s, loc="left", fontsize=9)
        ax.set_ylabel("SA per spectrum")
        columns_axis(ax, order)
    fig.tight_layout()
    return fig


def fig_methods_strategies(data, strategies, order):
    """Figure 4b turned around: one panel per fragmentation (HCD above, CID below), the strategies' boxes side
    by side for each group; whiskers 5-95%; the full SA range, 0 to 1."""
    fig, axes = plt.subplots(2, 1, figsize=(max(9, 0.55 * len(order) + 1.5), 6.6), sharex=True, sharey=True)
    width = 0.8 / len(strategies)
    for ax, (method, name) in zip(axes, ((2, "HCD"), (1, "CID"))):
        n = 0
        for k, s in enumerate(strategies):
            for i, g in enumerate(order):
                if (s, g) not in data:
                    continue
                sa = data[(s, g)].loc[data[(s, g)]["method"] == method, "sa"].to_numpy()
                n += len(sa) if k == 0 else 0  # the same spectra for every strategy: count them once
                if len(sa) < 2:
                    continue
                c = color(strategies, s)
                b = ax.boxplot([sa], positions=[i - 0.4 + width * (k + 0.5)], widths=width * 0.85,
                               patch_artist=True, showfliers=False, whis=(5, 95),
                               medianprops={"color": "white", "lw": 1.4}, whiskerprops={"color": c, "lw": 1},
                               capprops={"color": c, "lw": 1})
                b["boxes"][0].set(facecolor=c, edgecolor=c, alpha=0.9, linewidth=0.8)
        ax.set_title(f"{name}: {n:,} test spectra", loc="left", fontsize=9)
        ax.set_ylabel("SA per spectrum")
        ax.set_ylim(0, 1)
        columns_axis(ax, order)
    handles = [matplotlib.patches.Patch(color=color(strategies, s), label=s) for s in strategies]
    axes[0].legend(handles=handles, loc="lower right", bbox_to_anchor=(1, 1), ncol=len(strategies), fontsize=8)
    fig.suptitle("Per-spectrum SA of the selected models by fragmentation, strategies side by side", x=0.01,
                 ha="left", fontsize=10)
    fig.tight_layout()
    return fig


def fig_best_fit(summary):
    """Best-fit's pick per group (in the row label), and the jump it gives over the base model (unmodified amino acid),
    which reads the PTM as its unmodified residue: both on the same test spectra."""
    d = summary[summary["strategy"] == "best-fit"].dropna(subset=["best_fit"]).set_index("ptm")
    if d.empty:
        return None
    d = d.assign(jump=d["sa_median_before"] - d["sa_median_base"]).sort_values("jump", ascending=False)
    order = list(d.index)
    fig, ax = plt.subplots(figsize=(6.4, ROW * len(order) + 1.3))
    for yi, (x0, x1) in enumerate(zip(d["sa_median_base"], d["sa_median_before"])):
        ax.scatter([x0], [yi], s=16, color=BASE_COLOR, zorder=2)
        arrow(ax, x0, x1, yi, COLORS[0])
    rows_axis(ax, order, [f"{g}  \u2190 {pick}" for g, pick in zip(order, d["best_fit"])])
    for yi, jump in enumerate(d["jump"]):  # the jump as a column of values beside the plot
        ax.annotate(f"{jump:+.3f}" if round(jump, 3) else "0.000", (1.0, yi), xycoords=("axes fraction", "data"), xytext=(8, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=8, color=INK)
    ax.annotate("jump", (1.0, -0.5), xycoords=("axes fraction", "data"), xytext=(8, 2), textcoords="offset points",
                ha="left", va="bottom", fontsize=8, color=MUTED)
    ax.set_xlabel("median spectral angle (test)")
    ax.set_title("Best-fit's starting point (\u2190 the token it starts from):\n"
                 "chosen on up to 1,000 of the group's training spectra,\n"
                 "before any training; scored on test against the base model (grey)", loc="left", pad=14)
    fig.tight_layout()
    return fig


def fig_steps(summary, strategies):
    """Per group, one bar per strategy, read left to right as steps: grey up to the base model (unmodified amino acid); the
    transfer step (light, the bar's full width) to the strategy's starting model, before any training; the
    fine-tuning step (full colour, the bar's right half) to the fine-tuned model. A step that loses SA is
    hatched and runs down, so a drop never reads as a gain. The axis starts at a round value below the lowest
    SA; groups are sorted by their mean total gain over the base model."""
    d = summary.assign(total=summary["sa_median"] - summary["sa_median_base"])
    order = list(d.groupby("ptm")["total"].mean().sort_values(ascending=False).index)
    floor = np.floor(d[["sa_median_base", "sa_median_before", "sa_median"]].min().min() * 10) / 10
    width = 0.84 / len(strategies)
    fig, ax = plt.subplots(figsize=(max(9, 0.62 * len(order) + 1.6), 4.4))

    def step(x0, x1, lo, hi, c, up, z):
        """One step between two levels: filled when it gains, hatched when it loses; a later step on top."""
        if up:
            ax.fill_between([x0, x1], lo, hi, color=c, lw=0, zorder=z)
        else:
            ax.fill_between([x0, x1], lo, hi, facecolor="white", edgecolor=c, hatch="////", lw=0.6, zorder=z)

    for k, s in enumerate(strategies):
        c = color(strategies, s)
        light = matplotlib.colors.to_hex(0.45 * np.array(matplotlib.colors.to_rgb(c)) + 0.55)  # c on white
        rows = d[d["strategy"] == s].set_index("ptm")
        for i, g in enumerate(order):
            if g not in rows.index:
                continue
            base, start, after = rows.loc[g, ["sa_median_base", "sa_median_before", "sa_median"]]
            x = i - 0.42 + width * (k + 0.5)
            left, mid, right = x - width * 0.45, x, x + width * 0.45
            ax.fill_between([left, right], floor, base, color="#c9c8c3", lw=0, zorder=1)
            step(left, right, min(base, start), max(base, start), light, start >= base, 2)  # transfer
            step(mid, right, min(start, after), max(start, after), c, after >= start, 3)  # fine-tuning
    for i in range(1, len(order), 2):
        ax.axvspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    handles = [matplotlib.patches.Patch(color="#c9c8c3", label="base model (unmodified amino acid)")]
    handles += [matplotlib.patches.Patch(color=color(strategies, s), label=s) for s in strategies]
    handles += [matplotlib.patches.Patch(facecolor="white", edgecolor=MUTED, hatch="////", lw=0.6,
                                         label="a step that loses SA")]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=len(handles), fontsize=8,
              borderaxespad=0.3, handlelength=1.6, columnspacing=1.4)
    ax.set_xticks(range(len(order)), order, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.5, len(order) - 0.5)
    ax.set_ylim(floor, min(1, d["sa_median"].max() + 0.03))
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(f"median spectral angle (test)\naxis from {floor:.1f}")
    ax.set_title("From the base model to the fine-tuned model, step by step: light, the transfer (the starting "
                 "model);\nfull colour on the right half, fine-tuning", loc="left", pad=22)
    fig.tight_layout()
    return fig


def fig_starting_points(summary, strategies):
    """Before any fine-tuning: per group (one column), the base model as it is (a grey line across the
    column) and each strategy's starting model (a dot on a stem from the base level: up, the
    transfer helps; down, it hurts). Best-fit's pick in the label; SA from 0 to 1; sorted by best-fit's jump
    over the base model (as figure 5), else by the base model."""
    d = summary.set_index(["strategy", "ptm"])
    base = summary.groupby("ptm")["sa_median_base"].first()
    picks = summary[summary["strategy"] == "best-fit"].dropna(subset=["best_fit"]).set_index("ptm")["best_fit"]
    if "best-fit" in strategies:
        bf = summary[summary["strategy"] == "best-fit"].set_index("ptm")
        key = (bf["sa_median_before"] - bf["sa_median_base"]).reindex(base.index).fillna(-np.inf)
    else:
        key = base
    order = list(key.sort_values(ascending=False).index)
    fig, ax = plt.subplots(figsize=(max(10, 0.6 * len(order) + 1.6), 4.4))
    slot = 0.6 / len(strategies)
    for i, g in enumerate(order):
        b = base[g]
        ax.hlines(b, i - 0.42, i + 0.42, color=BASE_COLOR, lw=1.4, zorder=1)  # the base model: a line, no dot
        for k, s in enumerate(strategies):
            if (s, g) not in d.index:
                continue
            x, y = i - 0.3 + slot * (k + 0.5), d.loc[(s, g), "sa_median_before"]
            ax.vlines(x, min(b, y), max(b, y), color=color(strategies, s), lw=1.2, zorder=2)
            ax.scatter([x], [y], s=26, color=color(strategies, s), edgecolor="white", lw=0.6, zorder=4)
    columns_axis(ax, order)
    ax.set_xticks(range(len(order)), [f"{g}  \u2190 {picks[g]}" if g in picks else g for g in order],
                  rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 1)
    ax.set_ylabel("median spectral angle (test)")
    handles = [matplotlib.lines.Line2D([], [], color=BASE_COLOR, marker="o", ms=5, lw=0.8,
                                       label="base model (the unmodified residue)")]
    handles += [matplotlib.lines.Line2D([], [], color=color(strategies, s), marker="o", ms=5, lw=1.2, label=s)
                for s in strategies]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=len(handles), fontsize=8,
              borderaxespad=0.3, handlelength=1.8, columnspacing=1.4)
    ax.set_title("Starting points before any fine-tuning: the base model and each strategy's starting model "
                 "(\u2190 best-fit's starting token)", loc="left", pad=22)
    fig.tight_layout()
    return fig


def main():
    args = argparse.ArgumentParser()
    args.add_argument("root", help="an experiment-3 output folder, e.g. runs/03_finetune_ptms")
    args.add_argument("--format", default="pdf", choices=["pdf", "svg", "png"])
    args.add_argument("--exclude", action="append", default=[],
                      help='leave out groups whose token contains this, e.g. UNIMOD:21; repeatable')
    args = args.parse_args()
    root = Path(args.root)
    summary, strategies, order = load(root, args.exclude)
    out = Path("reports/figures") / (root.name + "".join(f"-without-{re.sub(r'[^A-Za-z0-9]+', '_', x).strip('_')}"
                                                        for x in args.exclude))
    out.mkdir(parents=True, exist_ok=True)
    summary.drop(columns="folder").to_csv(out / "summary.csv", index=False)
    data = spectra(summary)
    figures = {
        "1_sa_by_group": fig_sa_by_group(summary, strategies, order),
        "2_before_after": fig_before_after(summary, strategies),
        "3_strategies_per_spectrum": fig_strategies(data, strategies, order),
        "4_sa_by_method": fig_methods(data, strategies, order),
        "4b_sa_by_method_box": fig_methods_box(data, strategies, order),
        "4c_sa_by_method_strategies": fig_methods_strategies(data, strategies, order),
        "5_best_fit_picks": fig_best_fit(summary),
        "6_steps": fig_steps(summary, strategies),
        "7_starting_points": fig_starting_points(summary, strategies),
    }
    for name, fig in figures.items():
        if fig is None:
            print(f"{name}: skipped (no data for it)")
            continue
        fig.savefig(out / f"{name}.{args.format}", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(out / f"{name}.{args.format}")


if __name__ == "__main__":
    main()
