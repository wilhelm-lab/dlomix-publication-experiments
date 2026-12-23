"""Meta-analysis over all PTM x analyzer x model-strategy rescoring runs.

Collects every <root>/<OT|IT>/<PTM>/<strategy>/comparison{,_fdr0.001}/gain_loss.tsv into one table and relates the
rescoring gain to the spectral angle (SA):
  - SA on our data:  median 'spectral_angle' feature (rescore.tab) of target PSMs carrying the PTM that pass
                     1% PSM FDR in the Oktoberfest run
  - SA in training:  sa_median / sa_median_before / gain of the fine-tuning summary (dlomix-publication)
Gain = 100 * (rescored_n - baseline_n) / baseline_n.

usage: python meta_analysis.py <rescoring root> <out dir>
writes <out dir>/all_gain_loss.tsv, spectral_angle.tsv, meta.tsv, gain_heatmap_<fdr>.png, gain_vs_sa_<fdr>.png
"""
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_rescoring_config import PTMS, UNIMOD  # noqa: E402

# experiment 3's 0.4.0 summaries (tools/plot_finetune_ptms.py, step F of docs/reruns.md): all weights, and new token only
FIGURES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "reports", "figures")
SUMMARY = f"{FIGURES}/03_finetune_ptms-without-S_UNIMOD_21-without-T_UNIMOD_21/summary.csv"
SUMMARY_NEW_TOKENS = f"{FIGURES}/03_finetune_ptms_train_new_tokens_only/summary.csv"
STRATEGIES = ("best-fit", "mean", "random", "initial-best-fit", "initial-mean", "initial-random", "base",
              "new-tokens-best-fit")
STRAT_COLORS = {"best-fit": "#2a78d6", "mean": "#e8890c", "random": "#1baf7a",
                "initial-best-fit": "#2a78d6", "initial-mean": "#e8890c", "initial-random": "#1baf7a", "base": "#7a7974",
                "new-tokens-best-fit": "#8a4fd0"}
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e6e5e0", "#fcfcfb"
# (baseline, rescoring) pairs shown in the summary plots
PAIRS = [("MSFragger", "Oktoberfest"), ("MSFragger", "Oktoberfest + MSFragger features"),
         ("Oktoberfest original (no predictions)", "Oktoberfest")]
SHORT = {"MSFragger": "MSF", "Oktoberfest": "Okt", "Oktoberfest + MSFragger features": "Okt+MSF",
         "Oktoberfest original (no predictions)": "Okt orig"}
VIEWS = [("peptides", "expected"), ("psms", "expected"), ("peptides", "substrings only"), ("psms", "substrings only")]


def collect(root):
    frames = []
    for f in glob.glob(f"{root}/*/*/*/comparison*/gain_loss.tsv"):
        parts = f.split("/")
        analyzer, ptm, strategy, comp = parts[-5], parts[-4], parts[-3], parts[-2]
        df = pd.read_csv(f, sep="\t")
        df.insert(0, "fdr", 0.001 if comp.endswith("0.001") else 0.01)
        df.insert(0, "strategy", strategy)
        df.insert(0, "ptm", ptm)
        df.insert(0, "analyzer", analyzer)
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    df["gain_pct"] = 100 * (df["rescored_n"] - df["baseline_n"]) / df["baseline_n"].replace(0, np.nan)
    return df


def median_sa(run_dir, ptm, fdr=0.01):
    """Median spectral angle of PTM-carrying target PSMs passing <fdr> in the Oktoberfest original run (no
    predictions), i.e. on the same PSMs for every model of a PTM."""
    perc = f"{run_dir}/results/percolator"
    psms = pd.read_csv(f"{perc}/original.percolator.psms.txt", sep="\t", usecols=["PSMId", "q-value"])
    passing = set(psms.loc[psms["q-value"] <= fdr, "PSMId"])
    tag = f"{PTMS[ptm][1]}[UNIMOD:{UNIMOD[ptm]}]"
    sa = []
    with open(f"{perc}/rescore.tab") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i_id, i_sa, i_pep = h.index("SpecId"), h.index("spectral_angle"), h.index("Peptide")
        for line in fh:
            p = line.split("\t", i_pep + 1)
            if p[i_id] in passing and tag in p[i_pep]:
                sa.append(float(p[i_sa]))
    return np.median(sa) if sa else np.nan, len(sa)


def spectral_angles(root):
    rows = []
    for d in sorted(glob.glob(f"{root}/*/*/*/results/percolator/rescore.tab")):
        run = d.split("/results/")[0]
        analyzer, ptm, strategy = run.split("/")[-3:]
        if strategy not in STRATEGIES:
            continue
        sa, n = median_sa(run, ptm)
        rows.append({"analyzer": analyzer, "ptm": ptm, "strategy": strategy, "sa_median_data": sa, "n_sa_psms": n})
    return pd.DataFrame(rows)


def training_sa():
    s = pd.read_csv(SUMMARY)
    rows = []
    for ptm, (_, site) in PTMS.items():
        key = f"{site}[UNIMOD:{UNIMOD[ptm]}]"
        for _, r in s[s["ptm"] == key].iterrows():
            rows.append({"ptm": ptm, "strategy": f"initial-{r['strategy']}", "sa_median_train": r["sa_median_before"],
                         "sa_median_train_before": r["sa_median_before"], "sa_gain_train": 0.0, "n_train": r["n_train"]})
            rows.append({"ptm": ptm, "strategy": r["strategy"], "sa_median_train": r["sa_median"],
                         "sa_median_train_before": r["sa_median_before"], "sa_gain_train": r["gain"],
                         "n_train": r["n_train"]})
    s = pd.read_csv(SUMMARY_NEW_TOKENS)  # the eighth arm: new token only, best-fit (plan item 10)
    for ptm, (_, site) in PTMS.items():
        for _, r in s[(s["ptm"] == f"{site}[UNIMOD:{UNIMOD[ptm]}]") & (s["strategy"] == "best-fit")].iterrows():
            rows.append({"ptm": ptm, "strategy": "new-tokens-best-fit", "sa_median_train": r["sa_median"],
                         "sa_median_train_before": r["sa_median_before"], "sa_gain_train": r["gain"],
                         "n_train": r["n_train"]})
    return pd.DataFrame(rows)


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def heatmap(df, fdr, out):
    """Gain (%) per PTM (rows) x analyzer/strategy (columns), one panel per comparison x view."""
    sub = df[df["fdr"] == fdr]
    ptms = sorted(sub["ptm"].unique())
    cols = [(a, s) for a in ("OT", "IT") for s in STRATEGIES]
    fig, axes = plt.subplots(len(PAIRS), len(VIEWS), figsize=(4.0 * len(VIEWS), 0.28 * len(ptms) * len(PAIRS) + 2),
                             squeeze=False)
    lim = 30
    for i, (b, r) in enumerate(PAIRS):
        for j, (level, st) in enumerate(VIEWS):
            ax = axes[i, j]
            t = sub[(sub["baseline"] == b) & (sub["rescoring"] == r) & (sub["level"] == level) & (sub["set"] == st)]
            m = t.pivot_table(index="ptm", columns=["analyzer", "strategy"], values="gain_pct").reindex(
                index=ptms, columns=pd.MultiIndex.from_tuples(cols))
            ax.imshow(m.values, cmap="RdBu", vmin=-lim, vmax=lim, aspect="auto")
            for (y, x), v in np.ndenumerate(m.values):
                if np.isfinite(v):
                    ax.text(x, y, f"{v:+.0f}", ha="center", va="center", fontsize=6,
                            color="white" if abs(v) > 0.6 * lim else INK)
            ax.set_xticks(range(len(cols)), [f"{a}\n{s}" for a, s in cols], fontsize=6.5, color=MUTED)
            ax.set_yticks(range(len(ptms)), ptms if j == 0 else [""] * len(ptms), fontsize=7, color=INK)
            ax.axvline(2.5, color=SURFACE, linewidth=2)
            ax.set_title(f"{SHORT[r]} vs {SHORT[b]}\n{level}, {st}", fontsize=8.5, color=INK)
            ax.tick_params(length=0)
            for s in ax.spines.values():
                s.set_visible(False)
    fig.suptitle(f"Change in identifications (%) at {fdr:.1%} FDR (colour clipped at ±{lim}%)", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def scatter(meta, fdr, out):
    """Gain vs SA on our data and vs SA in training, for Okt vs MSF (peptides and PSMs, expected)."""
    sub = meta[(meta["fdr"] == fdr) & (meta["baseline"] == "MSFragger") & (meta["rescoring"] == "Oktoberfest")
               & (meta["set"] == "expected")]
    xs = [("sa_median_data", "median SA, our data (1% FDR PTM PSMs)"),
          ("sa_median_train", "median SA, fine-tuning test set"),
          ("sa_gain_train", "SA gain from fine-tuning (training)")]
    fig, axes = plt.subplots(4, len(xs), figsize=(4.2 * len(xs), 13), squeeze=False)
    lines = []
    for i, (analyzer, level) in enumerate([(a, l) for a in ("OT", "IT") for l in ("peptides", "psms")]):
        t = sub[(sub["analyzer"] == analyzer) & (sub["level"] == level)]
        for j, (x, xl) in enumerate(xs):
            ax = axes[i, j]
            style(ax)
            for st in STRATEGIES:
                u = t[t["strategy"] == st]
                ax.scatter(u[x], u["gain_pct"], s=26, color=STRAT_COLORS[st], edgecolor=SURFACE, linewidth=0.8,
                           label=st, zorder=3)
            ok = t[[x, "gain_pct"]].dropna()
            rho, p = spearmanr(ok[x], ok["gain_pct"]) if len(ok) > 2 else (np.nan, np.nan)
            lines.append(f"{fdr}\t{analyzer}\t{level}\t{x}\t{rho:.2f}\t{p:.2g}\t{len(ok)}")
            ax.set_title(f"{analyzer}, expected {level}   Spearman ρ = {rho:.2f} (p = {p:.2g})", fontsize=8.5,
                         color=INK)
            ax.axhline(0, color=MUTED, linewidth=0.8)
            ax.set_xlabel(xl, fontsize=8, color=MUTED)
            if j == 0:
                ax.set_ylabel("gain Okt vs MSF (%)", fontsize=8, color=MUTED)
            # label the 3 largest gains of the best-fit models
            for _, r in t[t["strategy"] == "best-fit"].nlargest(3, "gain_pct").iterrows():
                if np.isfinite(r[x]):
                    ax.annotate(r["ptm"], (r[x], r["gain_pct"]), fontsize=6.5, color=MUTED,
                                xytext=(4, 2), textcoords="offset points")
    axes[0, 0].legend(frameon=False, fontsize=8, title="model", title_fontsize=8)
    fig.suptitle(f"Rescoring gain vs spectral angle ({fdr:.1%} FDR)", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out, dpi=150, facecolor=SURFACE)
    plt.close(fig)
    return lines


def main(root, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    df = collect(root)
    df.to_csv(f"{out_dir}/all_gain_loss.tsv", sep="\t", index=False)
    sa = spectral_angles(root)
    sa.to_csv(f"{out_dir}/spectral_angle.tsv", sep="\t", index=False)
    meta = df.merge(sa, on=["analyzer", "ptm", "strategy"], how="left").merge(
        training_sa(), on=["ptm", "strategy"], how="left")
    meta.to_csv(f"{out_dir}/meta.tsv", sep="\t", index=False)

    corr = ["fdr\tanalyzer\tlevel\tx\tspearman_rho\tp\tn"]
    for fdr in (0.01, 0.001):
        heatmap(df, fdr, f"{out_dir}/gain_heatmap_fdr{fdr}.png")
        corr += scatter(meta, fdr, f"{out_dir}/gain_vs_sa_fdr{fdr}.png")
    open(f"{out_dir}/spearman.tsv", "w").write("\n".join(corr) + "\n")

    # compact overview: summed counts over PTMs, per analyzer/strategy/comparison/view
    agg = (df.groupby(["fdr", "analyzer", "strategy", "baseline", "rescoring", "level", "set"])
           [["baseline_n", "rescored_n", "gained", "lost"]].sum().reset_index())
    agg["gain_pct"] = (100 * (agg["rescored_n"] - agg["baseline_n"]) / agg["baseline_n"]).round(1)
    agg.to_csv(f"{out_dir}/overall.tsv", sep="\t", index=False)
    print(agg[agg["set"] == "expected"].to_string(index=False))
    print("\n".join(corr))


if __name__ == "__main__":
    main(*sys.argv[1:])
