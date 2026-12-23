"""Figures of experiment 1 (the base models), as vector PDFs.

    python tools/plot_base_models.py [runs/01_base_models] [--koina-dir DIR] [--format pdf|svg|png]
                                     [--run cid=cid_full_run_no_snapshot ...] [--full-axis]

Reads the stored test predictions of the TensorFlow runs `hcd`, `cid` and `combined`
(predictions.parquet: one row per test spectrum, keyed by `position` in the Hub split, with the spectral
angle (SA) of our prediction and of Koina's published Prosit 2020 model on the same spectrum). The combined
model is scored on each test split separately, joined to the single model by `position`. `--run` puts
another run folder in a model's place (e.g. a repeat of `cid`); its figures go to their own folder,
reports/figures/01_base_models-cid_full_run_no_snapshot/. Writes to reports/figures/01_base_models/.
Colours: Koina orange, the single DLOmix models blue, the combined model aqua. Violins: everything from all
spectra; the outline is a Gaussian kernel density that runs three bandwidths past each violin's most extreme
spectrum (clipped to the possible range), so every violin tapers to a point at both ends; the bar spans the
quartiles and the white dot is the median. An axis may cut
violins: SA axes start at a round value below the 5th percentile (1st in figures 6-8), figure 4 shows the
middle 98%; the y label says where and how many spectra lie outside. --full-axis draws every SA axis
from 0 to 1 instead, the same in all figures, with nothing cut (to reports/figures/<...>-full-axis/;
figure 4 shows SA differences and keeps its axis).

1. dlomix_vs_koina: SA per test spectrum, the single models (left) against Koina (right)
2. combined_vs_single: the single models (left) against the combined model (right)
3. combined_vs_koina: the combined model (left) against Koina (right)
4. difference_to_koina: per spectrum, our SA minus Koina's, for the single and the combined model
5. prediction_agreement: the SA between two models' predicted spectra (not against the measurement);
   needs Koina's predictions (--koina-dir, or KOINA_DIR in .env). Computed once (about 14 GB of memory)
   and cached in prediction_agreement.parquet; delete it to recompute
6. by_charge, 7. by_length, 8. by_collision_energy (HCD; needs --koina-dir for the energies): SA per
   subgroup, Koina, single and combined side by side
plus summary.csv, the numbers behind them.
"""

import argparse
import os
from pathlib import Path

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # a guest on a shared server
    os.environ.setdefault(var, "4")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

SPLITS = {"HCD": "Wilhelmlab/Prosit-2020-HCD", "CID": "Wilhelmlab/Prosit-2020-CID"}
KOINA_FILES = {"HCD": "koina_preds_hcd_ce_updated.parquet", "CID": "koina_preds_cid.parquet"}  # as experiment 1
MODELS = {"koina": ("Koina (Prosit 2020)", "#eb6834"), "single": ("DLOmix, single model", "#2a78d6"),
          "combined": ("DLOmix, combined model", "#1baf7a")}
INK, MUTED, AGREE, BAND = "#0b0b0b", "#52514e", "#7a7975", "#f4f3f0"
plt.rcParams.update({
    "pdf.fonttype": 42, "svg.fonttype": "none",  # text stays text in the vector files
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#ecebe7", "grid.linewidth": 0.8, "legend.frameon": False,
})
CHARGES = {"1": [1], "2": [2], "3": [3], "4": [4], "5–6": [5, 6]}
LENGTHS = [7, 10, 13, 16, 19, 22, 25, 31]  # bin edges: 7-9, 10-12, ..., 25-30 residues
ENERGIES = [0, 22, 25, 28, 31, 34, 37, 99]  # HCD, aligned NCE: <22, 22-25, ..., >=37
CHUNK = 200_000  # spectra per step when comparing predicted spectra


def load_env(path=".env"):
    """KEY=VALUE lines of .env into the environment; variables already set win."""
    if os.path.exists(path):
        for line in open(path):
            key, sep, value = line.strip().partition("=")
            if sep and not key.startswith("#"):
                os.environ.setdefault(key.strip(), value.strip().strip("'\""))


# --- data

def read(path, source=None):
    """Per test spectrum: position, SA, Koina's SA, peptide length, precursor charge (one source's rows)."""
    t = pq.read_table(path, columns=["position", "source", "_parsed_sequence", "precursor_charge_onehot",
                                     "spectral_angle", "spectral_angle_koina"])
    if source:
        t = t.filter(pc.equal(t["source"], source))
    charge = t["precursor_charge_onehot"].combine_chunks().flatten().to_numpy().reshape(len(t), -1)
    return pd.DataFrame({"position": t["position"].to_numpy(), "sa": t["spectral_angle"].to_numpy(),
                         "sa_koina": t["spectral_angle_koina"].to_numpy(),
                         "length": pc.list_value_length(t["_parsed_sequence"]).to_numpy(),
                         "charge": charge.argmax(axis=1) + 1})


def load(root, runs, koina_dir):
    """One table per test split: SA of Koina, the single model and the combined model per spectrum."""
    data = {}
    for split, source in SPLITS.items():
        single = read(root / runs[split.lower()] / "predictions.parquet")
        combined = read(root / runs["combined"] / "predictions.parquet", source)
        d = single.rename(columns={"sa": "single", "sa_koina": "koina"}).merge(
            combined[["position", "sa", "sa_koina"]].rename(columns={"sa": "combined"}), on="position", validate="1:1")
        assert len(d) == len(single) == len(combined), f"{split}: the two runs score different spectra"
        assert np.allclose(d["koina"], d["sa_koina"], atol=1e-6), f"{split}: Koina's SA differs between the runs"
        d = d.drop(columns="sa_koina")
        if koina_dir and split == "HCD":  # Koina's file is row-aligned with the Hub split: energies by position
            energy = pq.read_table(Path(koina_dir) / KOINA_FILES[split], columns=["collision_energies"])
            d["energy"] = energy["collision_energies"].to_numpy()[d["position"].to_numpy()]
        data[split] = d
        print(f"{split}: {len(d):,} test spectra")
    return data


def matrix(column):
    """A column of predicted spectra (174 ions, -1 where an ion cannot exist) as a float32 array."""
    return column.combine_chunks().flatten().to_numpy().astype(np.float32).reshape(len(column), -1)


def angle(x, y):
    """SA between two predicted spectra per row, over the ions that exist (x >= 0), as dlomix scores a prediction."""
    valid = x >= 0
    x, y = np.where(valid, x, 0), np.where(valid, np.clip(y, 0, None), 0)
    x = x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)
    y = y / np.maximum(np.linalg.norm(y, axis=1, keepdims=True), 1e-12)
    return 1 - 2 * np.arccos(np.clip((x * y).sum(axis=1), -1, 1)) / np.pi


def agreement(root, runs, koina_dir, data, cache):
    """Per split and spectrum, the SA between the predictions of each pair of models. Reads every predicted
    spectrum (about 14 GB of memory for HCD), so the result is cached and reused."""
    if cache.exists():
        return pd.read_parquet(cache)
    parts = []
    for split, source in SPLITS.items():
        keys = pq.read_table(root / runs["combined"] / "predictions.parquet", columns=["source", "position"])
        rows = np.flatnonzero(pc.equal(keys["source"], source).to_numpy(zero_copy_only=False))
        positions = data[split]["position"].to_numpy()  # the single model's row order
        assert np.array_equal(keys["position"].to_numpy()[rows], positions), f"{split}: rows in another order"
        single = matrix(pq.read_table(root / runs[split.lower()] / "predictions.parquet", columns=["intensities_pred"])[0])
        combined = matrix(pq.read_table(root / runs["combined"] / "predictions.parquet",
                                        columns=["intensities_pred"])[0].take(rows))
        koina = pq.read_table(Path(koina_dir) / KOINA_FILES[split], columns=["koina_preds"])[0]
        koina = matrix(koina.take(positions))  # Koina's file is row-aligned with the Hub split
        pairs = {c: np.empty(len(positions), dtype=np.float32) for c in PAIRS}
        for i in range(0, len(positions), CHUNK):
            s, c, k = (m[i:i + CHUNK] for m in (single, combined, koina))
            pairs["single_koina"][i:i + CHUNK], pairs["combined_koina"][i:i + CHUNK] = angle(s, k), angle(c, k)
            pairs["combined_single"][i:i + CHUNK] = angle(c, s)
        parts.append(pd.DataFrame({"split": split, "position": positions, **pairs}))
        print(f"{split}: compared {len(positions):,} predicted spectra")
        del single, combined, koina
    out = pd.concat(parts, ignore_index=True)
    out.to_parquet(cache)
    return out


# --- drawing

CUT = 3  # a violin runs this many bandwidths past its most extreme value, where its density is near zero


def density(values, domain=(0, 1)):
    """A violin's outline from all values: a Gaussian kernel density (Silverman's bandwidth), binned on a grid of a
    fifth of the bandwidth. It runs CUT bandwidths past the lowest and highest value, clipped to the values' possible
    `domain`, so every violin tapers to a point at both ends, whatever its size (seaborn's violins do the same)."""
    v = np.asarray(values, dtype=float)
    q1, q3 = np.percentile(v, [25, 75])
    spread = min(v.std(), (q3 - q1) / 1.34) or v.std()
    bw = 0.9 * spread * len(v) ** -0.2 if spread > 0 else 1e-3
    lo, hi = max(domain[0], v.min() - CUT * bw), min(domain[1], v.max() + CUT * bw)
    step = max(bw / 5, (hi - lo + 8 * bw) / 20_000)  # at most 20,000 bins
    edges = np.arange(lo - 4 * bw, hi + 4 * bw + step, step)
    counts, _ = np.histogram(v, edges)
    k = np.arange(-4 * bw, 4 * bw + step / 2, step)
    smooth = np.convolve(counts, np.exp(-0.5 * (k / bw) ** 2), mode="same")
    centres = (edges[:-1] + edges[1:]) / 2
    y = np.concatenate([[lo], centres[(centres > lo) & (centres < hi)], [hi]])
    return y, np.interp(y, centres, smooth)


def violin(ax, values, x, width, c, side=0, alpha=0.6, domain=(0, 1)):
    """A violin (or its left/right half) with an inner box: a bar over the quartiles, a white dot at the median.
    Its outline is the density of all values, scaled to `width` at its widest."""
    y, dens = density(values, domain)
    half = dens / dens.max() * width / 2
    left, right = (x - half if side <= 0 else np.full_like(half, x)), (x + half if side >= 0 else np.full_like(half, x))
    ax.fill_betweenx(y, left, right, facecolor=c, edgecolor=c, alpha=alpha, linewidth=0.6)
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    xi = x + side * width * 0.1  # inside the half, near its spine
    ax.vlines(xi, q1, q3, color=INK, lw=2.0 if not side else 1.8, zorder=3)
    ax.scatter([xi], [median], s=12 if not side else 10, color="white", edgecolor=INK, lw=0.5, zorder=4)
    return median


FULL_AXIS = False  # --full-axis: every SA axis from 0 to 1


def floor(*series, percentile=5):
    """A round lower limit for an SA axis: 0.1 steps below the lowest `percentile` (0 with --full-axis)."""
    if FULL_AXIS:
        return 0.0
    return max(0.0, np.floor(min(np.percentile(s, percentile) for s in series) * 10) / 10)


def sa_axis(ax, lo, series=(), label="spectral angle per test spectrum"):
    """The SA axis from `lo`; the label says where it starts and how many spectra lie below it. With
    --full-axis: 0 to 1 with the same ticks in every figure, and the label alone."""
    if FULL_AXIS:
        ax.set_ylim(0, 1)
        ax.set_yticks(np.linspace(0, 1, 6))
        ax.set_ylabel(label)
        return
    ax.set_ylim(lo, 1.005)
    below = np.mean(np.concatenate([np.asarray(s) for s in series]) < lo) if series and lo > 0 else 0
    note = f"axis from {lo:.1f}" + (f", {below:.1%} of spectra below" if below >= 0.0005 else "") if lo > 0 else ""
    ax.set_ylabel(label + (f"\n({note})" if note else ""))


def medians(ax, xs, values, fmt="{:.3f}"):
    """The medians as a row of numbers just above the plot, over their violins; the row labelled once, at its right
    end (the y label can reach the top on the left)."""
    if not getattr(ax, "median_row", False):
        ax.median_row = True
        ax.annotate("median", (1.0, 1.0), xycoords="axes fraction", xytext=(4, 3), textcoords="offset points",
                    ha="left", va="bottom", fontsize=8, color=MUTED)
    for x, v in zip(xs, values):
        text = fmt.format(v)
        ax.annotate("0.000" if text in ("+0.000", "-0.000") else text, (x, 1.0), xycoords=("data", "axes fraction"),
                    xytext=(0, 3), textcoords="offset points", ha="center", va="bottom", fontsize=8, color=INK)


def legend(ax, models, loc="lower right", anchor=(1, 1)):
    for m in models:
        ax.fill([], [], color=MODELS[m][1], alpha=0.6, lw=0, label=MODELS[m][0])
    ax.legend(loc=loc, bbox_to_anchor=anchor, fontsize=8, ncol=len(models), handlelength=1.2, borderaxespad=0.2)


def header(fig, title, handles, labels):
    """The figure's title, and under it the legend on one line; the panels below both."""
    height = fig.get_figheight()
    fig.suptitle(title, x=0.01, y=1 - 0.08 / height, ha="left", va="top", fontsize=10)
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.01, 1 - 0.3 / height), ncol=len(labels),
               fontsize=8, handlelength=1.4, columnspacing=1.4)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.42 / height), h_pad=1.2)


def fig_pair(data, left, right, title):
    """Per test split, one violin split in two: `left` on the left, `right` on the right; medians labelled."""
    fig, ax = plt.subplots(figsize=(4.4, 3.9))
    series = [data[s][m] for s in data for m in (left, right)]
    lo = floor(*series)
    for i, split in enumerate(data):
        values = [violin(ax, data[split][m], i, 0.8, MODELS[m][1], side) for m, side in ((left, -1), (right, 1))]
        medians(ax, [i - 0.2, i + 0.2], values)
    ax.set_xticks(range(len(data)), [f"{s} test\n{len(d):,} spectra" for s, d in data.items()])
    ax.set_xlim(-0.6, len(data) - 0.4)
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)
    sa_axis(ax, lo, series)
    legend(ax, [left, right], loc="lower left", anchor=(0, 1.07))
    ax.set_title(title, loc="left", pad=36)
    fig.tight_layout()
    return fig


def fig_difference(data):
    """Per spectrum, our SA minus Koina's on the same spectrum, for the single and the combined model."""
    fig, ax = plt.subplots(figsize=(4.6, 3.9))
    diffs = {(s, m): (data[s][m] - data[s]["koina"]).to_numpy() for s in data for m in ("single", "combined")}
    ax.axhline(0, color=MUTED, lw=1, zorder=1)
    for i, split in enumerate(data):
        values = [violin(ax, diffs[(split, m)], i + dx, 0.36, MODELS[m][1], domain=(-1, 1))
                  for m, dx in (("single", -0.2), ("combined", 0.2))]
        medians(ax, [i - 0.2, i + 0.2], values, "{:+.3f}")
    every = np.concatenate(list(diffs.values()))
    edge = max(abs(np.percentile(every, [1, 99])))  # symmetric about 0; the extreme 1% on either side is cut
    ax.set_ylim(-edge, edge)
    ax.set_xticks(range(len(data)), [f"{s} test" for s in data])
    ax.set_xlim(-0.6, len(data) - 0.4)
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(f"SA minus Koina's SA, same spectrum\n(above 0: DLOmix better;\n"
                  f"{np.mean(np.abs(every) > edge):.1%} of spectra outside the axis)")
    legend(ax, ["single", "combined"], loc="lower left", anchor=(0, 1.07))
    ax.set_title("Per-spectrum SA difference to Koina", loc="left", pad=36)
    fig.tight_layout()
    return fig, diffs


PAIRS = {"single_koina": "single\nvs Koina", "combined_koina": "combined\nvs Koina",
         "combined_single": "combined\nvs single"}


def fig_agreement(agree, data):
    """The SA between two models' predictions of the same spectrum, per split; the line: Koina's median SA
    against the measured spectra, for scale."""
    fig, axes = plt.subplots(1, len(data), figsize=(3.4 * len(data) + 0.6, 3.8), sharey=True, squeeze=False)
    lo = floor(*[agree[c] for c in PAIRS])
    for ax, split in zip(axes[0], data):
        a = agree[agree["split"] == split]
        measured = data[split]["koina"].median()
        ax.axhline(measured, color=MODELS["koina"][1], lw=1.2, zorder=1, label="Koina against the measured spectra (median)")
        medians(ax, range(len(PAIRS)), [violin(ax, a[c], i, 0.7, AGREE, alpha=0.5) for i, c in enumerate(PAIRS)])
        ax.set_xticks(range(len(PAIRS)), list(PAIRS.values()))
        ax.set_xlim(-0.55, len(PAIRS) - 0.45)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", length=0)
        ax.set_title(f"{split} test", loc="left", fontsize=9, pad=14)
    sa_axis(axes[0, 0], lo, [agree[c] for c in PAIRS], "SA between the two predicted spectra")
    header(fig, "Agreement between the models' predictions of the same spectrum",
           *axes[0, 0].get_legend_handles_labels())
    return fig


def groups(d, by):
    """(label, rows) per subgroup of one split's table."""
    if by == "charge":
        return [(k, d[d["charge"].isin(v)]) for k, v in CHARGES.items()]
    edges = LENGTHS if by == "length" else ENERGIES
    labels = ([f"{a}–{b - 1}" for a, b in zip(edges[:-1], edges[1:])] if by == "length" else
              [f"<{edges[1]}"] + [f"{a}–{b}" for a, b in zip(edges[1:-2], edges[2:-1])] + [f"≥{edges[-2]}"])
    column = d["length" if by == "length" else "energy"]
    return [(lab, d[(column >= a) & (column < b)]) for lab, a, b in zip(labels, edges[:-1], edges[1:])]


SUBGROUPS = {"charge": "precursor charge", "length": "peptide length (residues)",
             "energy": "collision energy (aligned NCE)"}


def fig_subgroups(data, by, splits):
    """Per subgroup, Koina, the single and the combined model side by side; spectra counted under each label."""
    shown = {s: [(lab, g) for lab, g in groups(data[s], by) if len(g) >= 20] for s in splits}
    n = max(len(v) for v in shown.values())
    fig, axes = plt.subplots(len(splits), 1, figsize=(max(5.5, 0.95 * n + 1.6), 2.7 * len(splits) + 0.8),
                             squeeze=False)
    width = 0.27
    rows = []
    for ax, split in zip(axes[:, 0], splits):
        for i, (label, g) in enumerate(shown[split]):
            for k, m in enumerate(MODELS):
                median = violin(ax, g[m], i + (k - 1) * width, width * 0.92, MODELS[m][1])
                rows.append({"figure": by, "split": split, "group": label, "model": m, "n": len(g), "median": median})
        for i in range(1, len(shown[split]), 2):
            ax.axvspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
        ax.set_xticks(range(len(shown[split])), [f"{lab}\n{len(g):,}" for lab, g in shown[split]], fontsize=8)
        ax.set_xlim(-0.5, len(shown[split]) - 0.5)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", length=0)
        ax.set_title(f"{split} test", loc="left", fontsize=9)
        series = [g[m] for _, g in shown[split] for m in MODELS]
        sa_axis(ax, floor(*series, percentile=1), series)
    axes[-1, 0].set_xlabel(f"{SUBGROUPS[by]}; spectra per group below the label")
    handles = [matplotlib.patches.Patch(color=MODELS[m][1], alpha=0.6, lw=0) for m in MODELS]
    header(fig, f"Spectral angle by {SUBGROUPS[by].split(' (')[0]}", handles, [MODELS[m][0] for m in MODELS])
    return fig, rows


def summarize(data, diffs, agree):
    rows = []
    for split, d in data.items():
        for m in MODELS:
            q1, med, q3 = np.percentile(d[m], [25, 50, 75])
            rows.append({"figure": "sa", "split": split, "group": "all", "model": m, "n": len(d), "median": med,
                         "q1": q1, "q3": q3, "mean": d[m].mean()})
    for (split, m), v in diffs.items():
        rows.append({"figure": "difference_to_koina", "split": split, "group": "all", "model": m, "n": len(v),
                     "median": np.median(v), "q1": np.percentile(v, 25), "q3": np.percentile(v, 75), "mean": v.mean(),
                     "share_better": (v > 0).mean(), "share_within_0.05": (np.abs(v) <= 0.05).mean()})
    if agree is not None:
        for split, a in agree.groupby("split", sort=False):
            for c in PAIRS:
                rows.append({"figure": "prediction_agreement", "split": split, "group": "all", "model": c,
                             "n": len(a), "median": a[c].median(), "q1": a[c].quantile(0.25),
                             "q3": a[c].quantile(0.75), "mean": a[c].mean()})
    return rows


def main():
    load_env()  # KOINA_DIR; see .env.example
    args = argparse.ArgumentParser()
    args.add_argument("root", nargs="?", default="runs/01_base_models", help="experiment 1's run folder")
    args.add_argument("--koina-dir", default=os.environ.get("KOINA_DIR"),
                      help="Koina's predictions (figure 5 and the collision energies of figure 8)")
    args.add_argument("--format", default="pdf", choices=["pdf", "svg", "png"])
    args.add_argument("--full-axis", action="store_true",
                      help="every SA axis from 0 to 1, the same in all figures (to a folder ending in -full-axis)")
    args.add_argument("--run", action="append", default=[], metavar="MODEL=FOLDER",
                      help="another run folder for hcd, cid or combined, e.g. cid=cid_full_run_no_snapshot; repeatable")
    args = args.parse_args()
    runs = {"hcd": "hcd", "cid": "cid", "combined": "combined"}
    for item in args.run:
        model, _, folder = item.partition("=")
        if model not in runs or not folder:
            args.error(f"--run takes hcd=, cid= or combined= and a run folder, got {item!r}")
        runs[model] = folder
    root, koina_dir = Path(args.root), args.koina_dir if args.koina_dir and Path(args.koina_dir).exists() else None
    global FULL_AXIS
    FULL_AXIS = args.full_axis
    out = Path("reports/figures") / (root.name + "".join(f"-{f}" for m, f in runs.items() if f != m)
                                     + ("-full-axis" if FULL_AXIS else ""))
    out.mkdir(parents=True, exist_ok=True)
    print(f"runs: {runs}")
    data = load(root, runs, koina_dir)
    agree = agreement(root, runs, koina_dir, data, out / "prediction_agreement.parquet") if koina_dir else None
    fig4, diffs = fig_difference(data)
    figures = {
        "1_dlomix_vs_koina": fig_pair(data, "single", "koina", "Single DLOmix models against Koina, same test spectra"),
        "2_combined_vs_single": fig_pair(data, "single", "combined", "One combined model against the single models"),
        "3_combined_vs_koina": fig_pair(data, "combined", "koina", "The combined model against Koina"),
        "4_difference_to_koina": fig4,
        "5_prediction_agreement": fig_agreement(agree, data) if agree is not None else None,
    }
    rows = summarize(data, diffs, agree)
    for k, (by, splits) in enumerate((("charge", list(data)), ("length", list(data)), ("energy", ["HCD"])), 6):
        if by == "energy" and "energy" not in data["HCD"]:
            figures[f"{k}_by_collision_energy"] = None
            continue
        figures[f"{k}_by_{'collision_energy' if by == 'energy' else by}"], sub = fig_subgroups(data, by, splits)
        rows += sub
    pd.DataFrame(rows).to_csv(out / "summary.csv", index=False)
    for name, fig in figures.items():
        if fig is None:
            print(f"{name}: skipped (needs Koina's predictions: --koina-dir or KOINA_DIR)")
            continue
        fig.savefig(out / f"{name}.{args.format}", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(out / f"{name}.{args.format}")


if __name__ == "__main__":
    main()
