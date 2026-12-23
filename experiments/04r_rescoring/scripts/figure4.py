"""Manuscript Figure 4 (rescoring) and its supplement; the same figures for the semi-tryptic searches go to the
supplement. Each row is split into OT | IT. Baseline everywhere: Oktoberfest original (no predictions).

Main figure (figure4_<compare>_<level>_fdr<fdr>.png):
  a  identifications vs FDR cutoff, pooled over PTMs (expected PTM PSMs / peptides): Oktoberfest original, before
     fine-tuning, fine-tuned (best-fit)
  d  why there is a cap: fraction of PTM PSMs passing the FDR vs the PSM's SA (fine-tuned runs pooled), with the SA
     distributions of the PTM PSMs before and after fine-tuning; their medians are marked on the pass-rate curve
  e  cost of fine-tuning: SA change on the PTM peptides vs on the unmodified RT/QC peptides, boxes per
     initialization, outlier PTMs labelled (rt_qc_sa_paired.tsv)
  f  above which SA does fine-tuning stop adding: every model before fine-tuning (all initializations + base), what
     the fine-tuned best-fit model adds on top of it vs its SA; threshold = lowest SA above which >= 90%
     of the models are within noise
Supplement (figure4S_<compare>_<level>_fdr<fdr>.png):
  b  gain over the baseline vs model SA, a PTM's model before -> after fine-tuning joined
  c  gain lost vs the PTM's best model, models binned by SA; share of models within noise
  e' per-PTM scatter of e: PTM vs RT/QC SA change, a PTM's 3 models joined, Spearman rho
noise (grey bands): per level and comparison, noise_level(): 95th percentile of gain drops between a PTM's models
where the model with the higher SA gains less.
--compare: 'okt' = Oktoberfest vs Oktoberfest original (default), 'fragger' = Oktoberfest + MSFragger features vs
MSFragger.

usage: python figure4.py <rescoring root> [--levels peptides,psms] [--fdr 0.01] [--strategy best-fit] [--compare okt]
needs <root>/meta/meta.tsv (meta_analysis.py), meta_min2psm.tsv (peptides_min_psms.py) and rt_qc_sa_paired.tsv
(rt_qc_sa.py)
"""
import argparse
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_levels as cl  # noqa: E402
from make_rescoring_config import PTMS, UNIMOD  # noqa: E402
from meta_analysis import GRID, INK, MUTED, SURFACE, style  # noqa: E402
from rt_qc_sa import read_run, rt_qc_peptides  # noqa: E402

NOISE = 1.0  # %-points; replaced per level and comparison by noise_level() (data-driven)
NOISE_Q = 95  # noise = this percentile of the 'inverted' gain differences (see noise_level)
# the q cutoffs of panels a, b; 0.001 and 0.01 exactly, so the curves meet meta.tsv / meta_min2psm.tsv there
QGRID = np.unique(np.concatenate([np.logspace(-4, np.log10(0.05), 40), [0.001, 0.01]]))
STAGES = [  # (label, run sub dir relative to <PTM dir>, percolator prefix, colour)
    ("Oktoberfest original (no predictions)", "{st}", "original", "#9b9a95"),
    ("before fine-tuning", "initial-{st}", "rescore", "#7fb2ea"),
    ("fine-tuned", "{st}", "rescore", "#2a78d6"),
    ("base (copy of AA, reference)", "base", "rescore", "#7a7974"),
    # temporarily left out: ("MSFragger", "msfragger_percolator", "msfragger", ...),
    # ("fine-tuned + MSFragger features", "{st}/with_msfragger_features", "rescore", "#0b3f7a")
]


def expected_set(ptm):
    exp = pd.read_csv(cl.EXPECTED)
    return set(exp.loc[exp["ident"] == cl.POOL.get(ptm, ptm), "base_peptide_sequence"])


def ids_vs_fdr(root, strategy):
    """Expected PTM PSMs / peptides per q cutoff t, per stage and PTM. psms: PSM-level q <= t. peptides: the unique
    peptidoforms of those PSMs; peptides (>=2 PSMs): those with at least two of them. Peptides are counted from the
    PSMs, not with Percolator's peptide-level q-value, because that cannot get below ~1/(peptides in a search)
    (0.11-0.95% in these 42 searches): a peptide-level curve is empty below that. At t = 1% the tables
    (meta_min2psm.tsv) use the peptide-level q-value, so they count fewer peptides than these curves."""
    rows = []
    for ptm_dir in sorted(glob.glob(f"{root}/*/*")):
        analyzer, ptm = ptm_dir.split("/")[-2:]
        if ptm not in PTMS:
            continue
        expected = expected_set(ptm)
        for label, sub, prefix, _ in STAGES:
            run = f"{ptm_dir}/{sub.format(st=strategy)}"
            if not os.path.exists(f"{run}/results/percolator/{prefix}.percolator.psms.txt"):
                continue
            d = cl.load(run, prefix, "psms", QGRID[-1], PTMS[ptm][0], UNIMOD[ptm], expected)
            d = d[d["has_ptm"] & d["expected"]]
            for t in QGRID:
                u = d[d["q-value"] <= t]
                n = u["peptidoform"].value_counts()
                rows.append({"analyzer": analyzer, "ptm": ptm, "stage": label, "q": t, "psms": len(u),
                             "peptides": len(n), "peptides (>=2 PSMs)": int((n >= 2).sum())})
    return pd.DataFrame(rows)


def panel_a(axes, ids, level, fdr):
    for ax, analyzer in zip(axes, ("OT", "IT")):
        style(ax)
        t = ids[ids["analyzer"] == analyzer]
        # pool only PTMs that have every stage present, so the lines are comparable
        have = t.groupby("ptm")["stage"].nunique()
        stages_here = [s for s, *_ in STAGES if s in set(t["stage"])]
        full = have[have == len(stages_here)].index
        t = t[t["ptm"].isin(full)]
        for label, _, _, color in STAGES:
            u = t[t["stage"] == label].groupby("q")[level].sum()
            if len(u):
                ax.plot(u.index, u.values, color=color, linewidth=2, label=label)
        ax.set_xscale("log")
        ax.axvline(fdr, color=MUTED, linewidth=0.8, linestyle=":")
        ax.set_xlabel("q-value cutoff", fontsize=8, color=MUTED)
        ax.set_ylabel(f"expected PTM {level} (sum over {len(full)} PTMs)", fontsize=8, color=MUTED)
        ax.set_title(f"a  {analyzer}: identifications vs FDR", fontsize=9, color=INK, loc="left")
    axes[0].legend(frameon=False, fontsize=7, loc="lower right")


COMPARISONS = {  # --compare: (baseline, rescoring) in meta.tsv
    "fragger": ("MSFragger", "Oktoberfest + MSFragger features"),
    "okt": ("Oktoberfest original (no predictions)", "Oktoberfest"),
}
INIT_COLORS = {"best-fit": "#2a78d6", "mean": "#e8890c", "random": "#1baf7a"}
BASE_COLOR = "#7a7974"  # base: PTM token embedding copied from the unmodified residue, no fine-tuning
COLORS = {**INIT_COLORS, "base": BASE_COLOR}
SA_BINS = {"OT": [0, 0.70, 0.80, 0.85, 0.88, 0.90, 1.01], "IT": [0, 0.65, 0.75, 0.80, 0.83, 0.86, 1.01]}


def model_gains(meta, level, fdr, compare):
    """All models of every PTM x analyzer: gain and median SA on our data; gain lost vs the PTM's best model."""
    base, resc = COMPARISONS[compare]
    m = meta[(meta["fdr"] == fdr) & (meta["baseline"] == base) & (meta["rescoring"] == resc)
             & (meta["level"] == level) & (meta["set"] == "expected")].dropna(subset=["sa_median_data"]).copy()
    m["init"] = m["strategy"].str.replace("initial-", "", regex=False)
    m["finetuned"] = ~m["strategy"].str.startswith("initial-") & (m["strategy"] != "base")
    m["lost"] = m["gain_pct"] - m.groupby(["analyzer", "ptm"])["gain_pct"].transform("max")
    return m


def noise_level(m):
    """Empirical noise of a gain, in %-points. Within a PTM x analyzer, a model with a higher SA (by > 0.005) should
    gain at least as much; a pair where it gains less can only be noise. Noise = NOISE_Q-th percentile of the size of
    those inverted differences, pooled over PTMs and analyzers, rounded up to 0.5."""
    d = []
    for _, g in m[m["strategy"] != "base"].groupby(["analyzer", "ptm"]):
        sa, gain = g["sa_median_data"].to_numpy(), g["gain_pct"].to_numpy()
        i, j = np.triu_indices(len(g), 1)
        dsa, dg = sa[j] - sa[i], gain[j] - gain[i]
        dg = np.where(dsa < 0, -dg, dg)
        d.append(-dg[(np.abs(dsa) > 0.005) & (dg < 0)])
    d = np.concatenate(d) if d else np.array([])
    return max(0.5, np.ceil(2 * np.percentile(d, NOISE_Q)) / 2) if len(d) else 1.0


def bin_labels(edges):
    lab = [f"{a:.2f}–{b:.2f}" for a, b in zip(edges[1:-2], edges[2:-1])]
    return [f"<{edges[1]:.2f}"] + lab + [f"≥{edges[-2]:.2f}"]


def panel_b(ax, m, an):
    """Gain over Oktoberfest original vs the model's SA; a PTM's model before -> after fine-tuning joined."""
    style(ax)
    ax.axhspan(-NOISE, NOISE, color=GRID, alpha=0.8, linewidth=0, zorder=0)
    d = m[m["analyzer"] == an]
    for (ptm, init), g in d[d["init"] != "base"].groupby(["ptm", "init"]):
        g = g.set_index("finetuned")
        if {True, False} <= set(g.index):
            ax.annotate("", (g.at[True, "sa_median_data"], g.at[True, "gain_pct"]),
                        (g.at[False, "sa_median_data"], g.at[False, "gain_pct"]),
                        arrowprops=dict(arrowstyle="-|>", color=COLORS[init], alpha=0.35, lw=0.8, mutation_scale=7))
    for init in ("best-fit", "mean", "random", "base"):
        for ft in (False, True):
            u = d[(d["init"] == init) & (d["finetuned"] == ft)]
            if len(u):
                ax.scatter(u["sa_median_data"], u["gain_pct"], s=26, marker="D" if init == "base" else "o", zorder=3,
                           color=COLORS[init] if ft else SURFACE, edgecolor=COLORS[init], linewidth=1.2)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("median SA of the model on the PTM peptides", fontsize=8, color=MUTED)
    ax.set_ylabel(f"gain over {COMPARISONS[COMPARE][0]} (%)", fontsize=8, color=MUTED)
    ax.set_title(f"b  {an}: gain vs model SA (open = before, filled = fine-tuned)",
                 fontsize=9, color=INK, loc="left")


def panel_c(ax, m, an):
    """Gain lost vs the PTM's best model per SA bin: one box per bin, share of models within noise above."""
    style(ax)
    ax.axhspan(-NOISE, 0, color=GRID, alpha=0.8, linewidth=0, zorder=0)
    d = m[m["analyzer"] == an]
    edges = SA_BINS[an]
    labels = bin_labels(edges)
    d = d.assign(bin=pd.cut(d["sa_median_data"], edges, labels=labels, right=False))
    for k, lab in enumerate(labels):
        u = d[d["bin"] == lab]["lost"]
        if u.empty:
            continue
        ax.boxplot(u, positions=[k], widths=0.55, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor="#c9d9ee", edgecolor=MUTED), medianprops=dict(color=INK, linewidth=2),
                   whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
        w = (u >= -NOISE).sum()
        ax.text(k, 1.02, f"{100 * w / len(u):.0f}%", transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=10, color=INK, fontweight="bold")
        ax.text(k, 1.0, f"{w} of {len(u)}", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7,
                color=MUTED)
    ax.set_xticks(range(len(labels)), labels, fontsize=8)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("median SA of the model on the PTM peptides", fontsize=8, color=MUTED)
    ax.set_ylabel("gain lost vs the PTM's best model (%-points)", fontsize=8, color=MUTED)
    ax.set_title(f"c  {an}: how far below the PTM's best model? (above: models within noise, grey band ±{NOISE:g})",
                 fontsize=9, color=INK, loc="left", pad=22)


PLATEAU = 95  # d: the pass-rate curve plateaus where >= PLATEAU % of the PTM PSMs pass


def d_data(root, strategy, analyzer, fdr=0.01):
    """Pass rate vs PSM SA (fine-tuned runs pooled) and the SA of the PTM PSMs before/after fine-tuning."""
    bins = np.round(np.arange(0.30, 1.0001, 0.025), 3)
    peptides = rt_qc_peptides()
    passed, total, sa_ft, sa_bf = np.zeros(len(bins) - 1), np.zeros(len(bins) - 1), [], []
    for run in sorted(glob.glob(f"{root}/{analyzer}/*/{strategy}/results/percolator/rescore.tab")):
        run = run.split("/results/")[0]
        ptm = run.split("/")[-2]
        perc = f"{run}/results/percolator"
        q = pd.read_csv(f"{perc}/rescore.percolator.psms.txt", sep="\t", usecols=["PSMId", "q-value"])
        ok = set(q.loc[q["q-value"] <= fdr, "PSMId"])
        tag = f"{PTMS[ptm][1]}[UNIMOD:{UNIMOD[ptm]}]"
        with open(f"{perc}/rescore.tab") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            i_id, i_lab, i_sa, i_pep = (h.index(c) for c in ("SpecId", "Label", "spectral_angle", "Peptide"))
            for line in fh:
                p = line.split("\t", i_pep + 1)
                if p[i_lab] == "1" and tag in p[i_pep]:
                    k = np.searchsorted(bins, float(p[i_sa]), side="right") - 1
                    if 0 <= k < len(total):
                        total[k] += 1
                        passed[k] += p[i_id] in ok
        before = run.replace(f"/{strategy}", f"/initial-{strategy}")
        if os.path.exists(f"{before}/results/percolator/rescore.tab"):
            a, b = read_run(run, ptm, peptides), read_run(before, ptm, peptides)
            sa_ft += list(a.loc[a["kind"] == "PTM", "sa"])
            sa_bf += list(b.loc[b["kind"] == "PTM", "sa"])
    return bins, passed, total, sa_ft, sa_bf


def panel_d(ax, data, strategy, analyzer, fdr=0.01):
    style(ax)
    bins, passed, total, sa_ft, sa_bf = data
    mid = (bins[:-1] + bins[1:]) / 2
    keep = total >= 50
    rate = 100 * passed[keep] / total[keep]
    ax.plot(mid[keep], rate, color=INK, linewidth=2, label=f"PTM PSMs passing {fdr:.1%} FDR")
    reach = np.flatnonzero(rate >= PLATEAU)
    if len(reach):
        x = mid[keep][reach[0]]
        ax.axvline(x, color=INK, linewidth=1, linestyle="--")
        ax.text(x, 0.03, f" plateau: ≥{PLATEAU}% pass\n from SA {x:.2f}", transform=ax.get_xaxis_transform(),
                fontsize=7.5, color=INK, va="bottom")
    # where the bulk of the PSMs sits: the medians of the SA distributions on the pass-rate curve
    for vals, c, ls, lab in ((sa_bf, "#7fb2ea", "--", "before"), (sa_ft, "#2a78d6", "-", "fine-tuned")):
        if vals:
            med = float(np.median(vals))
            r = float(np.interp(med, mid[keep], rate))
            ax.axvline(med, color=c, linewidth=1.4, linestyle=ls, zorder=2)
            ax.scatter([med], [r], s=60, color=c, edgecolor=SURFACE, linewidth=1, zorder=5)
            ax.text(0.02, 0.42 if lab == "before" else 0.32, f"median {lab}: SA {med:.2f} → {r:.0f}% pass",
                    transform=ax.transAxes, fontsize=8, color=c, fontweight="bold")
    ax.set_ylabel(f"PSMs passing {fdr:.1%} FDR (%)", fontsize=8, color=MUTED)
    ax.set_xlabel("spectral angle of the PSM", fontsize=8, color=MUTED)
    ax2 = ax.twinx()
    for vals, c, ls, lab in ((sa_bf, "#7fb2ea", "--", "before fine-tuning"), (sa_ft, "#2a78d6", "-", "fine-tuned")):
        if vals:
            ax2.hist(vals, bins=bins, density=True, histtype="step", linewidth=1.8, linestyle=ls, color=c,
                     label=f"SA distribution of PTM PSMs, {lab} (median {np.median(vals):.2f})")
    ax2.set_yticks([])
    ax2.spines[["top", "right", "left"]].set_visible(False)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=6.5, loc="upper left")
    ax.set_title(f"d  {analyzer}: why there is a cap ({strategy})", fontsize=9, color=INK, loc="left")


def panel_e(ax, paired, analyzer, rng):
    """Cost of fine-tuning: SA change (fine-tuned - before, median per peptide) on the PTM peptides vs on the
    unmodified RT/QC peptides, per initialization."""
    style(ax)
    if paired is None:
        ax.text(0.5, 0.5, "needs rt_qc_sa_paired.tsv (rt_qc_sa.py)", ha="center", transform=ax.transAxes,
                fontsize=8, color=MUTED)
        return
    d = paired[paired["analyzer"] == analyzer]
    xs, labels = [], []
    for i, init in enumerate(INIT_COLORS):
        for j, kind in enumerate(("PTM", "RT/QC")):
            x = i * 2.6 + j
            u = d[(d["strategy"] == init) & (d["kind"] == kind)]["delta_median_peptide"].dropna()
            xs.append(x)
            labels.append(f"{init}\n{'PTM' if kind == 'PTM' else 'RT/QC'}")
            if u.empty:
                continue
            c = INIT_COLORS[init]
            ax.boxplot(u, positions=[x], widths=0.6, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor=c if kind == "PTM" else SURFACE, edgecolor=c, alpha=0.85),
                       medianprops=dict(color=INK, linewidth=1.5), whiskerprops=dict(color=c), capprops=dict(color=c))
            q1, q3 = np.percentile(u, [25, 75])
            out = (u < q1 - 1.5 * (q3 - q1)) | (u > q3 + 1.5 * (q3 - q1))  # Tukey outliers
            jit = x + rng.uniform(-0.15, 0.15, len(u))
            ax.scatter(jit[~out.to_numpy()], u[~out], s=8, color=MUTED, zorder=3)
            ax.scatter(jit[out.to_numpy()], u[out], s=30, color=c, edgecolor=INK, linewidth=0.8, zorder=4)
            ptm = d.loc[u.index, "ptm"]
            for xi, yi, name in zip(jit[out.to_numpy()], u[out], ptm[out]):
                ax.annotate(name.split("_", 1)[1], (xi, yi), xytext=(5, 0), textcoords="offset points",
                            fontsize=6.5, color=INK, va="center")
            ax.text(x, 1.01, f"{u.median():+.3f}\n{100 * (u < 0).mean():.0f}% worse", transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=7, color=INK)
    ax.set_xticks(xs, labels, fontsize=7)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_ylabel("Δ median SA by fine-tuning (fine-tuned − before)", fontsize=8, color=MUTED)
    ax.set_title(f"e  {analyzer}: cost of fine-tuning, PTM vs unmodified RT/QC peptides\n"
                 f"    (above: median Δ SA, % of PTMs worse; labelled: outlier PTMs)", fontsize=9, color=INK, loc="left",
                 pad=26)


def panel_e_scatter(ax, paired, analyzer, rng):
    """Cost of fine-tuning per PTM: SA change (fine-tuned - before, median per peptide) on the PTM peptides (x) vs on
    the unmodified RT/QC peptides (y); the three initializations of a PTM are joined, Spearman rho per init."""
    from scipy.stats import spearmanr
    style(ax)
    if paired is None:
        ax.text(0.5, 0.5, "needs rt_qc_sa_paired.tsv (rt_qc_sa.py)", ha="center", transform=ax.transAxes,
                fontsize=8, color=MUTED)
        return
    p = paired[paired["analyzer"] == analyzer].pivot_table(index=["ptm", "strategy"], columns="kind",
                                                           values="delta_median_peptide").dropna().reset_index()
    for ptm, u in p.groupby("ptm"):
        u = u.sort_values("PTM")
        ax.plot(u["PTM"], u["RT/QC"], color=GRID, linewidth=0.9, zorder=1)
        top = u.iloc[-1]
        ax.annotate(ptm.split("_", 1)[1], (top["PTM"], top["RT/QC"]), xytext=(4, 0), textcoords="offset points",
                    fontsize=6, color=MUTED, va="center")
    for init, c in INIT_COLORS.items():
        u = p[p["strategy"] == init]
        rho = spearmanr(u["PTM"], u["RT/QC"])[0] if len(u) > 2 else np.nan
        ax.scatter(u["PTM"], u["RT/QC"], s=26, color=c, edgecolor=SURFACE, linewidth=0.6, zorder=3,
                   label=f"{init} (Spearman ρ {rho:+.2f})")
    rho = spearmanr(p["PTM"], p["RT/QC"])[0]
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.axvline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("Δ median SA by fine-tuning, PTM peptides (improvement)", fontsize=8, color=MUTED)
    ax.set_ylabel("Δ median SA by fine-tuning, unmodified RT/QC peptides (forgetting)", fontsize=8, color=MUTED)
    ax.set_title(f"e'  {analyzer}: cost of fine-tuning per PTM (lines join a PTM's 3 models; all: ρ {rho:+.2f})",
                 fontsize=9, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=7, loc="lower left")


WITHIN = 0.9  # f: threshold = lowest SA above which >= 90% of the models are within noise


def threshold(x, ok):
    """Lowest SA such that, of all models at or above it, >= WITHIN are within noise (and the model itself is)."""
    o = np.argsort(x)
    x, ok = np.asarray(x)[o], np.asarray(ok)[o]
    frac = np.cumsum(ok[::-1])[::-1] / np.arange(len(x), 0, -1)  # share within noise at or above each model
    good = np.flatnonzero((frac >= WITHIN) & ok)
    return (x[good[0]], frac[good[0]], len(x) - good[0]) if len(good) else (np.nan, np.nan, 0)


def panel_f(ax, m, an, show_ft=False, shade_above=True, short=False):
    """Every model before fine-tuning (circles; base: diamonds): its SA vs what the fine-tuned best-fit model still
    adds on top of it. show_ft: also the fine-tuned mean and random models (triangles) at their SA after fine-tuning;
    the fine-tuned best-fit model is the reference (y = 0). The threshold uses the models before fine-tuning only."""
    style(ax)
    ax.axhspan(-NOISE, NOISE, color=GRID, alpha=0.8, linewidth=0, zorder=0)
    d = m[m["analyzer"] == an]
    top = d[d["strategy"] == "best-fit"].set_index("ptm")["gain_pct"]
    s0 = d[~d["finetuned"]].copy()
    s0["add"] = top.reindex(s0["ptm"]).to_numpy() - s0["gain_pct"].to_numpy()
    s0 = s0.dropna(subset=["add"])
    s0["ok"] = s0["add"] <= NOISE
    for init, u in s0.groupby("init"):
        mk = "D" if init == "base" else "o"
        ax.scatter(u.loc[~u.ok, "sa_median_data"], u.loc[~u.ok, "add"], s=26, marker=mk, color=COLORS[init],
                   edgecolor=SURFACE, linewidth=0.6, zorder=3)
        ax.scatter(u.loc[u.ok, "sa_median_data"], u.loc[u.ok, "add"], s=26, marker=mk, color=SURFACE,
                   edgecolor=COLORS[init], linewidth=1.2, zorder=3)
    if show_ft:
        ft = d[d["finetuned"] & (d["strategy"] != "best-fit")].copy()
        ft["add"] = top.reindex(ft["ptm"]).to_numpy() - ft["gain_pct"].to_numpy()
        ft = ft.dropna(subset=["add"])
        ok = ft["add"] <= NOISE
        for init, u in ft.groupby("init"):
            k = ok[u.index]
            ax.scatter(u.loc[~k, "sa_median_data"], u.loc[~k, "add"], s=34, marker="^", color=COLORS[init],
                       edgecolor=INK, linewidth=0.6, zorder=4)
            ax.scatter(u.loc[k, "sa_median_data"], u.loc[k, "add"], s=34, marker="^", color=SURFACE,
                       edgecolor=COLORS[init], linewidth=1.3, zorder=4)
    cap, frac, n = threshold(s0["sa_median_data"], s0["ok"])
    if np.isfinite(cap):
        ax.axvline(cap, color=INK, linewidth=1, linestyle="--")
        if shade_above:
            ax.axvspan(cap, s0["sa_median_data"].max() + 0.02, color=GRID, alpha=0.35, linewidth=0, zorder=0)
        txt = f"SA ≥ {cap:.2f} " if short else \
            f"SA ≥ {cap:.2f}: fine-tuning adds within noise\nfor {frac:.0%} of {n} models before fine-tuning "
        ax.text(cap, 0.6, txt, transform=ax.get_xaxis_transform(), fontsize=9 if short else 8, color=INK, va="top",
                ha="right")
        for _, r in s0[(s0["sa_median_data"] >= cap) & ~s0["ok"]].iterrows():  # exceptions before fine-tuning
            ax.annotate(r["ptm"].split("_", 1)[1], (r["sa_median_data"], r["add"]), xytext=(4, 0),
                        textcoords="offset points", fontsize=6.5, color=MUTED, va="center")
    else:
        ax.text(0.02, 0.97, f"no SA threshold: at no SA are ≥ {WITHIN:.0%} of the models above it within noise",
                transform=ax.transAxes, fontsize=8, color=INK, va="top")
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("median SA of the model (● before fine-tuning" + (", ▲ fine-tuned)" if show_ft else ")"),
                  fontsize=8, color=MUTED)
    ax.set_ylabel("still to gain: fine-tuned best-fit minus this model (%-points)", fontsize=8, color=MUTED)
    ax.set_title(f"f  {an}: above which SA does fine-tuning stop adding? (open = within noise ±{NOISE:g})",
                 fontsize=9, color=INK, loc="left")



COMPARE = "okt"  # set in main(); b uses its baseline name


def legend(fig, y):
    h = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in COLORS.items()]
    h += [plt.Line2D([], [], marker="o", ls="", markerfacecolor=SURFACE, markeredgecolor=MUTED,
                     label="open = before fine-tuning")]
    fig.legend(handles=h, loc="upper center", ncol=5, frameon=False, fontsize=9, bbox_to_anchor=(0.5, y))


def main():
    global NOISE, COMPARE
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--levels", "--level", dest="levels", default="peptides (>=2 PSMs),psms")
    ap.add_argument("--fdr", type=float, default=0.01)
    ap.add_argument("--strategy", default="best-fit")
    ap.add_argument("--compare", default="okt")
    a = ap.parse_args()
    out = f"{a.root}/meta"
    ids = ids_vs_fdr(a.root, a.strategy)
    ids.to_csv(f"{out}/figure4_ids_vs_fdr_{a.strategy}.tsv", sep="\t", index=False)
    meta = pd.read_csv(f"{out}/meta.tsv", sep="\t")
    if os.path.exists(f"{out}/meta_min2psm.tsv"):  # peptides_min_psms.py: level 'peptides (>=2 PSMs)'
        meta = pd.concat([meta, pd.read_csv(f"{out}/meta_min2psm.tsv", sep="\t")], ignore_index=True)
    dd = {an: d_data(a.root, a.strategy, an, a.fdr) for an in ("OT", "IT")}
    pfile = f"{out}/rt_qc_sa_paired.tsv"
    paired = pd.read_csv(pfile, sep="\t") if os.path.exists(pfile) and os.path.getsize(pfile) > 10 else None
    for compare in a.compare.split(","):
        COMPARE = compare
        base, resc = COMPARISONS[compare]
        for level in a.levels.split(","):
            m = model_gains(meta, level, a.fdr, compare)
            if m.empty:
                print(f"{compare} {level} {a.fdr}: no rows in meta, skipped")
                continue
            NOISE = noise_level(m)
            print(f"{compare} {level} {a.fdr}: noise {NOISE:g} %-points")
            tag = level.replace(" (>=2 PSMs)", "_min2psm")
            what = f"{resc} vs {base}, expected {level} at {a.fdr:.1%} FDR (noise ±{NOISE:g} %-points)"
            # main figure: a, d, e, f
            rng = np.random.default_rng(0)
            fig = plt.figure(figsize=(14, 21))
            gs = fig.add_gridspec(4, 2, height_ratios=[1, 0.95, 1, 1], hspace=0.42, wspace=0.22)
            panel_a([fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])], ids, level, a.fdr)
            for col, analyzer in enumerate(("OT", "IT")):
                panel_d(fig.add_subplot(gs[1, col]), dd[analyzer], a.strategy, analyzer, a.fdr)
                panel_e(fig.add_subplot(gs[2, col]), paired, analyzer, rng)
                panel_f(fig.add_subplot(gs[3, col]), m, analyzer)
            fig.suptitle(f"Figure 4: rescoring ({os.path.basename(a.root.rstrip('/'))}); {what}", color=INK, y=0.91)
            name = f"{out}/figure4_{compare}_{tag}_fdr{a.fdr}.png"
            fig.savefig(name, dpi=130, facecolor=SURFACE, bbox_inches="tight")
            plt.close(fig)
            print("wrote", name)
            # supplement: b, c, e'
            rng = np.random.default_rng(0)
            fig = plt.figure(figsize=(14, 16))
            gs = fig.add_gridspec(3, 2, hspace=0.42, wspace=0.22)
            for col, analyzer in enumerate(("OT", "IT")):
                panel_b(fig.add_subplot(gs[0, col]), m, analyzer)
                panel_c(fig.add_subplot(gs[1, col]), m, analyzer)
                panel_e_scatter(fig.add_subplot(gs[2, col]), paired, analyzer, rng)
            legend(fig, 0.925)
            fig.suptitle(f"Figure 4 supplement ({os.path.basename(a.root.rstrip('/'))}); {what}", color=INK, y=0.94)
            name = f"{out}/figure4S_{compare}_{tag}_fdr{a.fdr}.png"
            fig.savefig(name, dpi=130, facecolor=SURFACE, bbox_inches="tight")
            plt.close(fig)
            print("wrote", name)


if __name__ == "__main__":
    main()
