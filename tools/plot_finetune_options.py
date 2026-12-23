"""Experiment-3-format runs compared per PTM group (e.g. full fine-tuning at two rates, new token only), as PDFs.

    python tools/plot_finetune_options.py "full fine-tuning, 1e-4=runs/03_finetune_ptms" \\
        "full fine-tuning, 1e-3=runs/03_finetune_ptms-lr1e-3" \\
        "new token only, 1e-2=runs/03_finetune_ptms_train_new_tokens_only" \\
        [--focus "full fine-tuning, 1e-4" "new token only, 1e-2"] [--forgetting reports/forgetting] [--out NAME]
        [--format pdf]

Each option is LABEL=FOLDER (at most three: blue circle, green square, orange triangle in that order; two options: blue
and orange). Reads every finished group's
metrics.json in <folder>/<strategy>/ and checks that all options start from the same model (sa_median_before equal per
strategy and group). Writes to reports/figures/<--out, default finetune_options>/:

1. sa_by_group: per group (rows) and strategy (panels, one SA axis), the start and every option's median test SA
2. summary: every group's SA per option and strategy, the median as a bar
3. best_epoch: the epoch of the best val loss per group, option and strategy (log scale)
4. focus_with_forgetting (with --focus LABEL LABEL): best-fit start only, two panels with the same rows and SA axis, so a
   gain and a loss have the same length. Left: those two options per group. Right: each group's models on the unmodified
   Prosit-2020 test spectra, the base dashed, and the drop from the base per row (a column per option that changed; from
   tools/score_forgetting.py: <--forgetting>/<folder name>.csv)
plus comparison.csv (per group: the starts, every option's SA per strategy, the best of all) and, with --focus,
forgetting.csv (the Prosit-2020 SA of each group's model per focus option).
"""

import argparse
import json
import os
from pathlib import Path

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # a guest on a shared server
    os.environ.setdefault(var, "4")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

STYLES = [("#2a78d6", "o"), ("#1baf7a", "s"), ("#eb6834", "^")]  # tools/plot_finetune.py's colours; a marker each
STRATEGIES = ["best-fit", "mean", "random"]
INK, MUTED, LINE = "#0b0b0b", "#52514e", "#c9c7c0"
NAMES = {"R[UNIMOD:36]": "dimethyl-R", "K[UNIMOD:121]": "GG-K", "K[UNIMOD:34]": "methyl-K", "Y[UNIMOD:21]": "phospho-Y",
         "K[UNIMOD:58]": "propionyl-K", "K[UNIMOD:1363]": "crotonyl-K", "K[UNIMOD:36]": "dimethyl-K", "Y[UNIMOD:354]": "nitro-Y",
         "K[UNIMOD:122]": "formyl-K", "K[UNIMOD:1848]": "glutaryl-K", "K[UNIMOD:1849]": "hydroxyisobutyryl-K",
         "K[UNIMOD:64]": "succinyl-K", "K[UNIMOD:1289]": "butyryl-K", "K[UNIMOD:1]": "acetyl-K", "R[UNIMOD:34]": "methyl-R",
         "R[UNIMOD:7]": "citrulline", "K[UNIMOD:37]": "trimethyl-K", "K[UNIMOD:3]": "biotin-K", "P[UNIMOD:35]": "hydroxyproline",
         "K[UNIMOD:747]": "malonyl-K", "S[UNIMOD:21]": "phospho-S", "T[UNIMOD:21]": "phospho-T"}
plt.rcParams.update({
    "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#ecebe7", "grid.linewidth": 0.8, "legend.frameon": False,
})


def name(ptm):
    return f"{NAMES[ptm]}  {ptm}" if ptm in NAMES else ptm


def load(options):
    """One row per option, strategy and finished group."""
    rows = []
    for label, folder in options.items():
        for done in sorted(Path(folder).glob("*/*/metrics.json")):
            m = json.loads(done.read_text())
            if m.get("status") == "done":
                rows.append({"option": label, "strategy": done.parent.parent.name, "group": done.parent.name,
                             **{k: m[k] for k in ("ptm", "sa_median", "sa_median_before", "sa_median_base", "best_epoch",
                                                   "epochs", "selected", "n_train")}})
    d = pd.DataFrame(rows)
    if d.empty:
        raise SystemExit("no finished groups in the folders given")
    starts = d.pivot_table(index=["strategy", "ptm"], columns="option", values="sa_median_before")
    differ = starts[(starts.max(axis=1) - starts.min(axis=1)) > 1e-6]
    if len(differ):
        raise SystemExit(f"the options start from different models:\n{differ}")
    missing = starts[starts.isna().any(axis=1)]
    if len(missing):
        print(f"{len(missing)} strategy-group pairs not finished in every option, left out "
              f"(e.g. {', '.join(f'{s} {p}' for s, p in missing.index[:3])})")
        d = d[~d.set_index(["strategy", "ptm"]).index.isin(missing.index)]
    return d


def legend(fig, styles, with_start=None):
    handles = [plt.Line2D([], [], ls="", marker=m, color=c, markersize=6, label=l) for l, (c, m) in styles.items()]
    if with_start:
        handles.insert(0, plt.Line2D([], [], ls="", marker="o", mfc="white", mec=MUTED, markersize=6, label=with_start))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), bbox_to_anchor=(0.5, -0.005), fontsize=8)


def dots(ax, sa, before, order, y, styles, strategy):
    values = {l: sa[(strategy, l)].reindex(order).to_numpy() for l in styles}
    ax.hlines(y, before.reindex(order), np.max(np.vstack(list(values.values())), axis=0), color=LINE, lw=1, zorder=1)
    ax.scatter(before.reindex(order), y, facecolor="white", edgecolor=MUTED, s=28, zorder=2)
    for l, (c, m) in styles.items():
        ax.scatter(values[l], y, color=c, marker=m, s=34, edgecolor="white", linewidth=0.6, zorder=3)
    return values


def strip(ax, d, column, styles, strategies, log=False, label_medians=False):
    width, rng = 0.26, np.random.default_rng(0)
    for i, s in enumerate(strategies):
        for j, (l, (c, m)) in enumerate(styles.items()):
            x = i + (j - (len(styles) - 1) / 2) * width
            v = d[(d.strategy == s) & (d.option == l)][column].to_numpy()
            ax.scatter(x + rng.uniform(-0.07, 0.07, len(v)), v, color=c, marker=m, s=14, alpha=0.6, edgecolor="none")
            ax.hlines(np.median(v), x - 0.1, x + 0.1, color=INK, lw=2)
            if label_medians:
                ax.annotate(f"{np.median(v):.3f}", (x + 0.1, np.median(v)), xytext=(2, 0), textcoords="offset points",
                            ha="left", va="center", fontsize=7, color=INK,
                            bbox={"boxstyle": "square,pad=0.1", "facecolor": "white", "edgecolor": "none", "alpha": 0.85})
    if log:
        ax.set_yscale("log")
        ax.set_yticks([1, 2, 5, 10, 20, 50, 100, 300], ["1", "2", "5", "10", "20", "50", "100", "300"])
    ax.set_xticks(range(len(strategies)), [f"start: {s}" for s in strategies])
    ax.grid(axis="x", visible=False)


def main():
    args = argparse.ArgumentParser()
    args.add_argument("options", nargs="+", help="LABEL=FOLDER, at most three")
    args.add_argument("--focus", nargs=2, metavar="LABEL", help="figure 4: two of the options (best-fit start only)")
    args.add_argument("--forgetting", default="reports/forgetting", help="tools/score_forgetting.py's output folder")
    args.add_argument("--out", default="finetune_options")
    args.add_argument("--format", choices=["pdf", "svg", "png"], default="pdf")
    args = args.parse_args()
    options = dict(o.split("=", 1) for o in args.options)
    if len(options) > len(STYLES):
        raise SystemExit(f"at most {len(STYLES)} options (one colour and marker each)")
    picks = {1: [0], 2: [0, 2], 3: [0, 1, 2]}[len(options)]  # two options: blue and orange, as the earlier figures
    styles = {l: STYLES[i] for i, l in zip(picks, options)}
    d = load(options)
    strategies = [s for s in STRATEGIES if s in set(d.strategy)]
    sa = d.pivot_table(index="ptm", columns=["strategy", "option"], values="sa_median")
    before = d[d.option == next(iter(options))].pivot_table(index="ptm", columns="strategy", values="sa_median_before")
    first, last = next(iter(options)), list(options)[-1]
    s0 = strategies[0]
    order = (sa[(s0, last)] - sa[(s0, first)]).sort_values(ascending=False).index  # top: the last option leads most
    out = Path("reports/figures") / args.out
    out.mkdir(parents=True, exist_ok=True)

    # comparison.csv
    table = pd.DataFrame(index=order)
    for s in strategies:
        table[f"{s}: before"] = before[s]
        for l in options:
            table[f"{s}: {l}"] = sa[(s, l)]
    table["best"] = [f"{o} ({s})" for s, o in sa.loc[order].idxmax(axis=1)]
    table.to_csv(out / "comparison.csv")

    # 1. per group and strategy
    y = np.arange(len(order))
    fig, axes = plt.subplots(1, len(strategies), figsize=(3.4 * len(strategies) + 1.6, 6.2), sharey=True, sharex=True,
                             squeeze=False)
    for ax, s in zip(axes[0], strategies):
        values = dots(ax, sa, before[s], order, y, styles, s)
        ax.set_title(f"start: {s}\nmedian: " + ", ".join(f"{np.median(v):.3f}" for v in values.values()),
                     fontsize=8.5, color=INK)
        ax.set_xlabel("median test SA")
        ax.grid(axis="y", visible=False)
    axes[0][0].set_yticks(y, [name(p) for p in order], fontsize=7.5)
    axes[0][0].invert_yaxis()
    fig.suptitle(f"Per PTM group (rows: from where \"{last}\" leads \"{first}\" most, start {s0})", fontsize=10)
    legend(fig, styles, with_start="start (before)")
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(out / f"1_sa_by_group.{args.format}", bbox_inches="tight", dpi=200)

    # 2. summary
    fig, ax = plt.subplots(figsize=(7, 3.6))
    strip(ax, d, "sa_median", styles, strategies, label_medians=True)
    ax.set_ylabel("median test SA per group")
    ax.set_title(f"Over the {len(order)} groups (bar: median)", fontsize=10)
    legend(fig, styles)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(out / f"2_summary.{args.format}", bbox_inches="tight", dpi=200)

    # 3. best epoch
    fig, ax = plt.subplots(figsize=(7, 3.4))
    strip(ax, d, "best_epoch", styles, strategies, log=True)
    ax.set_ylabel("best epoch (val loss)")
    ax.set_title("Epoch of the best val loss per group (bar: median)", fontsize=10)
    legend(fig, styles)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(out / f"3_best_epoch.{args.format}", bbox_inches="tight", dpi=200)

    # 4. two options, best-fit start, with the unmodified Prosit-2020 test spectra
    if args.focus:
        focus = args.focus
        if not all(f in options for f in focus):
            raise SystemExit(f"--focus needs two of {list(options)}")
        fstyles = {l: styles[l] for l in focus}
        a, b = focus
        forder = (sa[("best-fit", b)] - sa[("best-fit", a)]).sort_values(ascending=False).index
        fy = np.arange(len(forder))
        fig, (ax, right) = plt.subplots(1, 2, figsize=(10, 6.8), sharey=True, sharex=True, gridspec_kw={"wspace": 0.06})
        dots(ax, sa, before["best-fit"], forder, fy, fstyles, "best-fit")
        ax.set_yticks(fy, [name(p) for p in forder], fontsize=7.5)
        ax.invert_yaxis()
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("median SA on the PTM's test spectra")
        ax.set_title("the PTM's own peptides\nmedian: " + ", ".join(
            f"{l} {sa[('best-fit', l)].median():.3f}" for l in focus), fontsize=9, color=INK)

        # the same groups' models on the unmodified Prosit-2020 test spectra, each on its PTM's row
        scored, base_prosit = {}, None
        for l in focus:
            path = Path(args.forgetting) / f"{Path(options[l]).name}.csv"
            if not path.exists():
                print(f"{l}: not scored (python tools/score_forgetting.py {options[l]})")
                continue
            f = pd.read_csv(path)
            base_prosit = float(f.loc[f.ptm == "base", "sa_median"].iloc[0])
            scored[l] = f[(f.strategy == "best-fit") & f.ptm.isin(forder)].assign(option=l)
        right.grid(axis="y", visible=False)
        right.set_xlabel("median SA on Prosit-2020 test spectra")
        right.set_title("unmodified peptides\n" + (f"base {base_prosit:.3f} (dashed)" if scored else "not scored"),
                        fontsize=9, color=INK)
        columns = []
        if scored:
            pd.concat(scored.values()).to_csv(out / "forgetting.csv", index=False)
            right.axvline(base_prosit, color=MUTED, lw=1, ls="--", zorder=1)
            at = {l: f.set_index("ptm")["sa_median"].reindex(forder).to_numpy() for l, f in scored.items()}
            right.hlines(fy, np.nanmin(np.vstack(list(at.values())), axis=0), base_prosit, color=LINE, lw=1, zorder=1)
            for l in sorted(at, key=lambda k: -np.ptp(np.append(at[k], base_prosit))):  # models at the base on top
                c, m = fstyles[l]
                right.scatter(at[l], fy, color=c, marker=m, s=34, edgecolor="white", linewidth=0.6, zorder=3)
            columns = [l for l in focus if l in at and np.nanmax(np.abs(at[l] - base_prosit)) > 1e-6]

        # the drop from the base, a column per option that changed: every row has its number, none on the marks
        for i, l in enumerate(columns):
            x = 1.12 + 0.14 * i
            for row, value in zip(fy, base_prosit - at[l]):
                right.text(x, row, f"{-value:+.3f}".replace("-", "\N{MINUS SIGN}"), va="center", ha="right", fontsize=7,
                           color=INK, transform=right.get_yaxis_transform())
            right.text(x, 1.012, "drop", ha="right", va="bottom", fontsize=7.5, color=MUTED, transform=right.transAxes)
            if len(columns) > 1:
                right.scatter(x - 0.085, 1.022, color=fstyles[l][0], marker=fstyles[l][1], s=16, clip_on=False,
                              transform=right.transAxes)
        legend(fig, fstyles, with_start="start (best-fit)")
        fig.tight_layout(rect=(0, 0.035, 0.93 - 0.06 * max(len(columns) - 1, 0), 1))
        fig.savefig(out / f"4_focus_with_forgetting.{args.format}", bbox_inches="tight", dpi=200)

    print(f"wrote {out}/")
    print(table.round(3).to_string())


if __name__ == "__main__":
    main()
