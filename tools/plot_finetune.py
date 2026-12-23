"""Figures of experiment 2 (fine-tuning on one dataset), as vector PDFs.

    python tools/plot_finetune.py runs/02_finetune_<data> [--format pdf|svg|png] [--no-embeddings]

Reads the stored outputs only (metrics.json per size and learning rate,
predictions.parquet of the selected runs) and writes to reports/figures/<run folder>/:

1. sa_by_size: median test SA of the selected run per size, one line per strategy (dashed, with
   --proportional: best-fit's starting model of each size, before training), and
   the unexpanded base model, which reads unseen modifications as the unmodified residue (below a broken axis
   when it lies far below the curves)
2. diff_from_best_fit: each strategy's median SA minus best-fit's, per size
3. grid_heatmaps: test SA per learning rate x size, one panel per strategy; a ring
   marks the run val selected ("initial": the starting model won)
4. selected_lr: the selected candidate per size and strategy
5. best_passes: passes over the training data until the best checkpoint of the
   selected runs (log scale; an epoch repeats small subsets under --schedule repeat)
5b. best_spectra: spectra trained on until that checkpoint, repeats included: passes x training size
   (log scale; the amount of training, independent of hardware and of validation)
6. sa_distribution: per-spectrum SA of the selected runs; boxes
7. sa_violins: the same as violins, with the median and quartiles
8. paired_with_best_fit: per test spectrum, each strategy's SA minus best-fit's at the same size, and
   the share of spectra where it is higher (clearer than 6-7 when the differences are small)
9. sa_by_method: figure 7 with each violin split by fragmentation, HCD left and CID right (hatched)
10. embeddings: per new token, its embedding among the known tokens (PCA of the known tokens' rows): each
   strategy's starting model, then its selected model per size (models loaded on the CPU; --no-embeddings
   skips it)
plus summary.csv and grid.csv, the numbers behind them, and embeddings.csv (each row's coordinates and values).

Per new token (config.json's new_tokens), figures 1-3 and 6-9 again in <token>/ (e.g. S_UNIMOD_21/), on
the test spectra whose only new token it is (spectra with several new tokens are in no subset), plus
summary_by_token.csv and grid_by_token.csv. A spectrum's tokens come from modified_sequence in the
dataset's test split at the pinned commit, by position (predictions.parquet holds no termini). The
starting models of --proportional best-fit (one per size) have no stored predictions: no dashed line and no
"initial" row there. Size labels also give the distinct peptides
in each training subset (recorded by the run; for older runs, counted from the run's pinned dataset and
its train_positions.parquet).

Also reads a trial from before the grid (one rate per size, no lr folders).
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
import pyarrow.parquet as pq  # noqa: E402

LINE_ALPHA = 0.75  # strategies often coincide: a line drawn over another must not hide it
STRATEGIES = ["best-fit", "mean", "random"]  # fixed order: a strategy keeps its colour
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
plt.rcParams.update({
    "pdf.fonttype": 42, "svg.fonttype": "none",  # text stays text in the vector files
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#52514e", "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e",
    "ytick.color": "#52514e", "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#ecebe7", "grid.linewidth": 0.8, "legend.frameon": False,
})


def size_label(n, folder):
    return "all" if folder == "nall" else f"{n // 1000}k" if n >= 1000 else str(n)


def load(root):
    """One row per (strategy, size): the selection; one row per (strategy, size, rate)."""
    summary, grid, origin = [], [], {}
    for sdir in sorted(p for p in root.iterdir() if p.is_dir()):
        for ndir in sdir.glob("n*"):
            if not (ndir / "metrics.json").exists():
                continue
            m = json.loads((ndir / "metrics.json").read_text())
            cfg = json.loads((ndir / "config.json").read_text())
            origin.setdefault((sdir.name, ndir.name), set()).add(
                ((cfg.get("base") or {}).get("model_sha256"), cfg["train"].get("schedule", "repeat"),
                 bool(cfg["data"].get("proportional"))))
            n, runs, selected = m["n_train"], m.get("grid"), m.get("selected")
            if n and runs is None:  # a trial before the grid: one rate, stored in the size folder
                lr = cfg["train"]["learning_rate"]
                selected = f"lr{lr:.0e}"
                runs = {selected: {"learning_rate": lr, "sa_median": m["sa_median"], "val_loss": np.nan,
                                   "best_epoch": m["epochs"] - cfg["train"]["patience"],
                                   "epochs": m["epochs"], "train_seconds": m["train_seconds"]}}
            for r in (runs or {}).values():  # passes over the data: an epoch may repeat a small subset
                r.setdefault("best_passes", r["best_epoch"] * m.get("repeats", 1))
                # spectra trained on until the best checkpoint (--proportional: the 80% trained on)
                r["best_spectra"] = r["best_passes"] * m.get("n_fit", n)
            row = {"strategy": sdir.name, "folder": ndir.name, "n_train": n, "size": size_label(n, ndir.name),
                   "selected": selected or "initial", "sa_median": m["sa_median"],
                   "sa_median_base": m.get("sa_median_base", np.nan), "n_peptides": m.get("n_peptides", np.nan),
                   "initial_sa_median": m.get("initial_sa_median") or np.nan,  # per size: --proportional best-fit
                   "best_passes": runs[selected]["best_passes"] if n and selected != "initial" else np.nan,
                   "best_spectra": runs[selected]["best_spectra"] if n and selected != "initial" else np.nan}
            summary.append(row)
            for name, r in (runs or {}).items():
                grid.append({"strategy": sdir.name, "folder": ndir.name, "n_train": n, "size": row["size"],
                             "candidate": name,
                             "learning_rate": r["learning_rate"], "val_loss": r["val_loss"],
                             "best_epoch": r["best_epoch"], "best_passes": r["best_passes"],
                             "best_spectra": r["best_spectra"],
                             "sa_median": r["sa_median"],
                             "selected": name == selected})
    kinds = {}  # (base model, schedule) -> the runs made with it; one figure should show one kind
    for (s, n), o in origin.items():
        for kind in o:
            kinds.setdefault(kind, []).append(f"{s}/{n}")
    if len(kinds) > 1:
        print(f"WARNING: {root} mixes runs from different base models or schedules:")
        for (sha, schedule, proportional), where in kinds.items():
            print(f"  base {str(sha)[:12]}, schedule {schedule}{', proportional' if proportional else ''}: "
                  f"{', '.join(sorted(where))}")
    summary = pd.DataFrame(summary).sort_values(["strategy", "n_train"])
    grid = pd.DataFrame(grid)
    strategies = [s for s in STRATEGIES if s in set(summary["strategy"])] + \
        sorted(set(summary["strategy"]) - set(STRATEGIES))
    return summary, grid, strategies


def color(strategies, s):
    return COLORS[strategies.index(s) % len(COLORS)]


PEPTIDES = {}  # size label -> distinct training peptides, for the axis labels (set in main)
XLABEL = "training spectra and distinct peptides (evenly spaced, not to scale)"


def tick(size):
    return f"{size}\n{PEPTIDES[size]:,} pep." if PEPTIDES.get(size) else size


def hub_sequences(repo, sha, split):
    """modified_sequence of a split at a pinned commit, by row position: the sequence column only, no full
    dataset preparation."""
    from huggingface_hub import HfFileSystem
    fs = HfFileSystem()
    files = sorted(fs.glob(f"datasets/{repo}@{sha}/data/{split}-*.parquet"))
    return pd.concat([pq.read_table(f, columns=["modified_sequence"], filesystem=fs).to_pandas() for f in files],
                     ignore_index=True)["modified_sequence"]


def fill_peptides(root, summary):
    """Distinct training peptides per size, for runs made before n_peptides was recorded: from the run's
    pinned dataset (config.json) and the Hub positions it trained on (train_positions.parquet)."""
    summary.loc[summary["n_train"] == 0, "n_peptides"] = 0
    missing = summary[summary["n_peptides"].isna()]
    sequences = {}
    for i, r in missing.iterrows():
        folder = root / r["strategy"] / r["folder"]
        if not (folder / "train_positions.parquet").exists():
            continue
        (repo, sha), = json.loads((folder / "config.json").read_text())["data"]["source"].items()
        if (repo, sha) not in sequences:
            sequences[(repo, sha)] = hub_sequences(repo, sha, "train")
        positions = pd.read_parquet(folder / "train_positions.parquet")["position"]
        summary.loc[i, "n_peptides"] = sequences[(repo, sha)].iloc[positions].nunique()
    return summary


TOKEN = re.compile(r"^\[[^\]]*\]-|-\[[^\]]*\]$|[A-Z](?:\[[^\]]*\])?")  # N-term, C-term, residue(+mod)


def token_subsets(root):
    """Per new token, the test positions whose only new token it is, and the number of test spectra carrying
    several new tokens; among the spectra the runs tested (every run tests the same ones). New tokens from
    config.json; each spectrum's tokens from its modified_sequence in the pinned test split, by position
    (predictions.parquet has no termini)."""
    cfg = json.loads(next(root.glob("*/n*/config.json")).read_text())
    new = cfg.get("new_tokens") or []
    if not new:
        return {}, 0
    (repo, sha), = cfg["data"]["source"].items()
    tested = pd.read_parquet(next(root.glob("*/n*/**/predictions.parquet")), columns=["position"])["position"]
    unseen = hub_sequences(repo, sha, "test").iloc[tested].map(lambda q: frozenset(TOKEN.findall(q)) & set(new))
    subsets = {t: set(unseen.index[unseen == frozenset([t])]) for t in new}
    return subsets, int((unseen.map(len) > 1).sum())


def slug(token):
    """A token as a folder name, like experiment 3's group configs: S[UNIMOD:21] -> S_UNIMOD_21."""
    return re.sub(r"[^A-Za-z0-9]+", "_", token).strip("_")


def token_view(root, summary, grid, positions):
    """summary and grid with every median recomputed on `positions` from the stored predictions; the base
    model's from n0's spectral_angle_base. Starting models of their own per size have no predictions: NaN."""
    def median(strategy, folder, candidate, column="spectral_angle"):
        path = run_path(root, strategy, folder, candidate) / "predictions.parquet"
        if not path.exists() or column not in predictions(path):
            return np.nan
        return predictions(path).loc[lambda p: p.index.isin(positions), column].median()
    summary, grid = summary.copy(), grid.copy()
    summary["sa_median"] = [median(r["strategy"], r["folder"], r["selected"]) for _, r in summary.iterrows()]
    base = [median(s, "n0", "initial", "spectral_angle_base") for s in summary["strategy"].unique()]
    summary["sa_median_base"] = next((b for b in base if not np.isnan(b)), np.nan)  # the same in every n0
    summary["initial_sa_median"] = np.nan
    if not grid.empty:
        grid["sa_median"] = [median(r["strategy"], r["folder"], r["candidate"]) for _, r in grid.iterrows()]
    return summary, grid


def size_axis(ax, sizes):
    ax.set_xticks(range(len(sizes)), [tick(s) for s in sizes])
    ax.set_xlabel(XLABEL)
    ax.grid(axis="x", visible=False)


def end_labels(ax, ends):
    """Direct labels at the right end of each line, nudged apart."""
    ends = sorted(ends, key=lambda e: e[1])
    lo, hi = ax.get_ylim()
    gap = (hi - lo) * 0.05
    placed = []
    for x, y, text, c in ends:
        if placed and y - placed[-1] < gap:
            y = placed[-1] + gap
        placed.append(y)
        ax.annotate(text, (x, y), xytext=(6, 0), textcoords="offset points", va="center",
                    fontsize=8.5, color="#0b0b0b", annotation_clip=False)


def fig_sa_by_size(summary, strategies, sizes):
    base = summary["sa_median_base"].dropna()  # the same for every strategy: same base, same test rows
    b = base.iloc[0] if not base.empty else None
    label = "base model"  # as is: unseen modifications read as the unmodified residue
    lowest = summary["sa_median"].min()
    far = b is not None and b < lowest - 0.5 * (summary["sa_median"].max() - lowest)
    if far:  # a broken axis: the base model lies far below the curves
        fig, (ax, low) = plt.subplots(2, 1, sharex=True, figsize=(6.4, 4.1),
                                      gridspec_kw={"height_ratios": [5, 1], "hspace": 0.08})
        low.axhline(b, color="#52514e", lw=1.5, ls=":")
        low.set_ylim(b - 0.02, b + 0.02)
        low.set_yticks([b], [f"{b:.3f}"])
        low.annotate(f"{label}: {b:.3f}", (0, b), xytext=(4, 5), textcoords="offset points", fontsize=8,
                     color="#0b0b0b")
        low.spines["top"].set_visible(False)
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", bottom=False)
        ax.grid(axis="x", visible=False)
        for a, y in ((ax, 0), (low, 1)):  # the break marks
            a.plot([-0.012, 0.012], [y - 0.03, y + 0.03], transform=a.transAxes, color="#52514e", lw=1,
                   clip_on=False)
        size_axis(low, sizes)
    else:
        fig, ax = plt.subplots(figsize=(6.4, 3.6))
        if b is not None:
            ax.axhline(b, color="#52514e", lw=1.5, ls=":")
        size_axis(ax, sizes)
    ends = [(len(sizes) - 1, b, f"{label}: {b:.3f}", None)] if b is not None and not far else []
    for s in strategies:
        d = summary[summary["strategy"] == s].set_index("size").reindex(sizes)
        ax.plot(range(len(sizes)), d["sa_median"], color=color(strategies, s), lw=2, alpha=LINE_ALPHA, marker="o", ms=4.5,
                markeredgecolor="white", markeredgewidth=1, label=s)
        start = d["initial_sa_median"]
        if start.notna().any():  # --proportional best-fit: its own starting model per size
            ax.plot(range(len(sizes)), start, color=color(strategies, s), lw=1.3, ls="--",
                    marker="o", ms=4.5, markerfacecolor="white")
            ends.append((len(sizes) - 1, start.dropna().iloc[-1], f"{s}, before training", None))
    ax.set_ylabel("median spectral angle (test)")
    missing = [s for s in strategies if (summary["strategy"].eq(s) & summary["n_train"].eq(0)).sum() == 0]
    ax.set_title("Median SA by size (selected run)"
                 + (f"\n{', '.join(missing)}: none at size 0" if missing else ""), loc="left")
    end_labels(ax, ends)  # the reference lines; the strategies are in the legend
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)  # outside: never over a line
    return fig


def fig_diff(summary, strategies, sizes):
    if "best-fit" not in strategies:
        return None
    ref = summary[summary["strategy"] == "best-fit"].set_index("size")["sa_median"].reindex(sizes)
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.axhline(0, color="#7a7975", lw=1)
    for s in strategies:
        d = summary[summary["strategy"] == s].set_index("size")["sa_median"].reindex(sizes) - ref
        ax.plot(range(len(sizes)), d, color=color(strategies, s), lw=2, alpha=LINE_ALPHA, marker="o", ms=4.5,
                markeredgecolor="white", markeredgewidth=1, label=s)
    size_axis(ax, sizes)
    ax.set_ylabel("median SA minus best-fit's")
    ax.set_title("Difference from best-fit at the same size", loc="left")
    ax.legend(loc="lower right", fontsize=8)
    return fig


def fig_heatmaps(summary, grid, strategies, sizes):
    if grid.empty:
        return None
    candidates = ["initial"] + sorted(grid["candidate"].unique(), key=lambda c: float(c[2:]))
    trained = [s for s in sizes if s != "0"]
    cells = {}
    for s in strategies:
        start = summary[(summary["strategy"] == s) & (summary["n_train"] == 0)]["sa_median"]
        m = np.full((len(candidates), len(trained)), np.nan)
        sel = {}
        for j, size in enumerate(trained):
            own = summary[(summary["strategy"] == s) & (summary["size"] == size)]["initial_sa_median"]
            if not own.empty and own.notna().iloc[0]:  # this size's own starting model (--proportional best-fit)
                m[0, j] = own.iloc[0]
            elif not start.empty:
                m[0, j] = start.iloc[0]  # the starting model: the same test SA at every size
            for _, r in grid[(grid["strategy"] == s) & (grid["size"] == size)].iterrows():
                m[candidates.index(r["candidate"]), j] = r["sa_median"]
            row = summary[(summary["strategy"] == s) & (summary["size"] == size)]
            if not row.empty:
                sel[j] = candidates.index(row["selected"].iloc[0])
        cells[s] = (m, sel)
    values = np.concatenate([m[~np.isnan(m)] for m, _ in cells.values()])
    if not values.size:
        return None
    vmin, vmax = values.min(), values.max()
    fig, axes = plt.subplots(1, len(strategies), figsize=(2.4 * len(strategies) + 1.2, 0.42 * len(candidates) + 1.4),
                             sharey=True, squeeze=False)
    for ax, s in zip(axes[0], strategies):
        m, sel = cells[s]
        im = ax.imshow(m, cmap="Blues", vmin=vmin, vmax=vmax, aspect="auto")
        for (i, j), v in np.ndenumerate(m):
            if not np.isnan(v):
                ax.text(j, i, f"{v:.3f}"[1:], ha="center", va="center", fontsize=6.5,
                        color="white" if (v - vmin) / (vmax - vmin + 1e-12) > 0.6 else "#0b0b0b")
        for j, i in sel.items():
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="#0b0b0b", lw=1.6))
        ax.set_xticks(range(len(trained)), trained, fontsize=7.5)
        ax.set_yticks(range(len(candidates)), [c.replace("lr", "lr ") for c in candidates], fontsize=7.5)
        ax.set_title(s, loc="left")
        ax.grid(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
    fig.subplots_adjust(top=0.72, wspace=0.08)
    fig.colorbar(im, ax=axes[0].tolist(), shrink=0.85, label="median SA (test)")
    fig.suptitle("Test SA per learning rate and size (ring: selected on val loss)", x=0.02, y=0.99, ha="left",
                 fontsize=10)
    return fig


def fig_selected(summary, grid, strategies, sizes):
    if grid.empty:
        return None
    candidates = ["initial"] + sorted(grid["candidate"].unique(), key=lambda c: float(c[2:]))
    trained = [s for s in sizes if s != "0"]
    fig, ax = plt.subplots(figsize=(6.4, 0.45 * len(candidates) + 1.6))
    offsets = np.linspace(-0.18, 0.18, len(strategies))
    for k, s in enumerate(strategies):
        d = summary[(summary["strategy"] == s) & (summary["n_train"] > 0)].set_index("size").reindex(trained)
        ys = [candidates.index(c) + offsets[k] if isinstance(c, str) else np.nan for c in d["selected"]]
        ax.scatter(range(len(trained)), ys, s=36, color=color(strategies, s), edgecolor="white", lw=1, label=s,
                   zorder=3)
    ax.set_yticks(range(len(candidates)), [c.replace("lr", "lr ") for c in candidates])
    ax.set_ylim(-0.5, len(candidates) - 0.5)
    ax.set_xticks(range(len(trained)), [tick(t) for t in trained])
    ax.set_xlabel(XLABEL)
    ax.grid(axis="x", visible=False)
    ax.set_title("Selected candidate per size (lowest val loss)", loc="left")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), fontsize=8)
    return fig


def fig_best(summary, strategies, sizes, column, ylabel, title):
    """The selected runs' training until their best checkpoint, per size (log scale)."""
    trained = [s for s in sizes if s != "0"]
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    for s in strategies:
        d = summary[(summary["strategy"] == s) & (summary["n_train"] > 0)].set_index("size").reindex(trained)
        ax.plot(range(len(trained)), d[column], color=color(strategies, s), lw=2, alpha=LINE_ALPHA, marker="o", ms=4.5,
                markeredgecolor="white", markeredgewidth=1, label=s)
    ax.set_yscale("log")
    plain = matplotlib.ticker.FuncFormatter(
        lambda v, _: f"{v / 1e6:g}M" if v >= 1e6 else f"{v / 1e3:g}k" if v >= 1e3 else f"{v:g}")
    ax.yaxis.set_major_formatter(plain)
    low, high = ax.get_ylim()  # label the minor ticks only on a short axis, where majors are few
    ax.yaxis.set_minor_formatter(plain if high / low < 30 else matplotlib.ticker.NullFormatter())
    ax.set_xticks(range(len(trained)), [tick(t) for t in trained])
    ax.set_xlabel(XLABEL)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left")
    ax.legend(loc="best", fontsize=8)
    return fig


def run_path(root, strategy, folder, candidate):
    """The folder of a candidate's run: a rate's folder, or a trial's size folder. For "initial" (the starting
    model won), any rate's folder of the size: since dlomix 0.4.0, fine-tuning keeps the starting model when no
    epoch beats it, so that folder holds its predictions (also for a size with its own starting model); else n0."""
    sdir = root / strategy
    if candidate == "initial":
        kept = sorted((sdir / folder).glob("lr*/predictions.parquet"))
        return kept[0].parent if kept else sdir / "n0"
    return sdir / folder / candidate if (sdir / folder / candidate).is_dir() else sdir / folder


PREDICTIONS = {}  # path -> its predictions (SA, base SA, method), by position; read once


def predictions(path):
    if path not in PREDICTIONS:
        names = pq.read_schema(path).names
        columns = ["spectral_angle", "position", "method_nbr"] + [c for c in ["spectral_angle_base"] if c in names]
        PREDICTIONS[path] = pd.read_parquet(path, columns=columns).set_index("position")
    return PREDICTIONS[path]


def distributions(root, summary, positions=None):
    """Per-spectrum test SA of each strategy's selected run per size, and each spectrum's method_nbr
    (1 = CID, 2 = HCD), both indexed by the spectrum's position in the test split; `positions`: only those."""
    data, methods = {}, {}
    for _, r in summary.iterrows():
        path = run_path(root, r["strategy"], r["folder"], r["selected"]) / "predictions.parquet"
        if path.exists():
            p = predictions(path)
            p = (p if positions is None else p[p.index.isin(positions)]).dropna(subset=["spectral_angle"])
            data[(r["strategy"], r["size"])] = p["spectral_angle"]
            methods[(r["strategy"], r["size"])] = p["method_nbr"]
    return data, methods


KDE_SPECTRA = 20_000  # a violin's shape from at most this many spectra; medians and quartiles use all


def shape(values, seed=0):
    """At most KDE_SPECTRA values, a fixed random sample, for the density of a violin."""
    if len(values) <= KDE_SPECTRA:
        return values
    return np.random.default_rng(seed).choice(values, KDE_SPECTRA, replace=False)


def fig_distribution(data, strategies, sizes, subset=None):
    if not data:
        return None
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    width = 0.8 / len(strategies)
    for k, s in enumerate(strategies):
        pos = [i - 0.4 + width * (k + 0.5) for i, size in enumerate(sizes) if (s, size) in data]
        vals = [data[(s, size)].to_numpy() for size in sizes if (s, size) in data]
        if not vals:  # e.g. the starting model was selected at every size: it has no predictions.parquet
            continue
        b = ax.boxplot(vals, positions=pos, widths=width * 0.85, patch_artist=True, showfliers=False,
                       whis=(5, 95), medianprops={"color": "white", "lw": 1.2},
                       whiskerprops={"color": color(strategies, s)}, capprops={"color": color(strategies, s)})
        for box in b["boxes"]:
            box.set(facecolor=color(strategies, s), edgecolor=color(strategies, s))
        ax.plot([], [], color=color(strategies, s), lw=6, label=s)
    size_axis(ax, sizes)
    ax.set_ylabel("spectral angle per spectrum (test)")
    ax.set_title(f"Per-spectrum SA, {subset or 'all test spectra'} "
                 "(box: quartiles, whiskers: 5-95%)", loc="left")
    ax.legend(loc="lower right", fontsize=8, ncol=len(strategies))
    return fig


def fig_violins(data, strategies, sizes, subset=None):
    if not data:
        return None
    fig, ax = plt.subplots(figsize=(8.4, 3.8))
    width = 0.8 / len(strategies)
    for k, s in enumerate(strategies):
        pos = [i - 0.4 + width * (k + 0.5) for i, size in enumerate(sizes) if (s, size) in data]
        vals = [data[(s, size)].to_numpy() for size in sizes if (s, size) in data]
        v = ax.violinplot([shape(d) for d in vals], positions=pos, widths=width * 0.92, showextrema=False)
        for body in v["bodies"]:
            body.set(facecolor=color(strategies, s), edgecolor=color(strategies, s), alpha=0.75)
        for x, d in zip(pos, vals):  # median and quartiles of every spectrum, not of the shape's sample
            q1, median, q3 = np.percentile(d, [25, 50, 75])
            ax.hlines(median, x - width * 0.25, x + width * 0.25, color="#0b0b0b", lw=1.2)
            ax.hlines([q1, q3], x - width * 0.15, x + width * 0.15, color="#0b0b0b", lw=0.6)
        ax.plot([], [], color=color(strategies, s), lw=6, label=s)
    size_axis(ax, sizes)
    ax.set_ylabel("spectral angle per spectrum (test)")
    ax.set_title(f"Per-spectrum SA, {subset or 'all test spectra'} "
                 "(line: median, ticks: quartiles)", loc="left")
    ax.legend(loc="lower right", fontsize=8, ncol=len(strategies))
    return fig


def fig_paired(data, strategies, sizes, subset=None):
    """Per test spectrum, a strategy's SA minus best-fit's at the same size: small differences between the
    strategies, invisible in the distributions, become visible (above 0: better than best-fit)."""
    others = [s for s in strategies if s != "best-fit"]
    pairs = {(s, size): (data[(s, size)] - data[("best-fit", size)]).dropna()
             for s in others for size in sizes if (s, size) in data and ("best-fit", size) in data}
    if "best-fit" not in strategies or not pairs:
        return None
    shown = [size for size in sizes if any((s, size) in pairs for s in others)]
    fig, ax = plt.subplots(figsize=(8.4, 3.8))
    ax.axhline(0, color="#52514e", lw=1)
    width = 0.8 / len(others)
    for k, s in enumerate(others):
        pos = [i - 0.4 + width * (k + 0.5) for i, size in enumerate(shown) if (s, size) in pairs]
        vals = [pairs[(s, size)].to_numpy() for size in shown if (s, size) in pairs]
        v = ax.violinplot([shape(d) for d in vals], positions=pos, widths=width * 0.92, showextrema=False)
        for body in v["bodies"]:
            body.set(facecolor=color(strategies, s), edgecolor=color(strategies, s), alpha=0.75)
        for x, d in zip(pos, vals):  # median and quartiles of every spectrum, not of the shape's sample
            q1, median, q3 = np.percentile(d, [25, 50, 75])
            ax.hlines(median, x - width * 0.25, x + width * 0.25, color="#0b0b0b", lw=1.2)
            ax.hlines([q1, q3], x - width * 0.15, x + width * 0.15, color="#0b0b0b", lw=0.6)
        for x, d in zip(pos, vals):  # the share of spectra on which the strategy beats best-fit
            ax.annotate(f"{(d > 0).mean():.0%}", (x, 1), xycoords=("data", "axes fraction"), ha="center",
                        va="bottom", fontsize=7, color=color(strategies, s))
        ax.plot([], [], color=color(strategies, s), lw=6, label=s)
    every = np.concatenate([d.to_numpy() for d in pairs.values()])
    ax.set_ylim(*np.percentile(every, [1, 99]))  # the bulk; the extreme 1% on either side is cut off
    size_axis(ax, shown)
    ax.set_ylabel("SA minus best-fit's, same spectrum")
    ax.set_title(f"Per spectrum against best-fit, {subset or 'all test spectra'}"
                 " (above each: share better than best-fit)", loc="left", pad=14)
    ax.legend(loc="lower right", fontsize=8, ncol=len(others))
    return fig


def fig_methods(data, methods, strategies, sizes, subset=None):
    """Figure 7 with each violin split by fragmentation: HCD on the left half, CID on the right (hatched)."""
    if not data:
        return None
    fig, ax = plt.subplots(figsize=(11, 4.4))  # wider than figure 7: two halves per violin
    width = 0.8 / len(strategies)
    counts = {}
    for k, s in enumerate(strategies):
        for i, size in enumerate(sizes):
            if (s, size) not in data:
                continue
            x = i - 0.4 + width * (k + 0.5)
            for method, name, side, hatch in ((2, "HCD", -1, None), (1, "CID", 1, "////")):
                sa = data[(s, size)][methods[(s, size)] == method].to_numpy()
                counts[name] = len(sa)
                if len(sa) < 2:
                    continue
                body = ax.violinplot([shape(sa)], positions=[x], widths=width * 0.92,
                                     showextrema=False)["bodies"][0]
                verts = body.get_paths()[0].vertices  # keep one half of the violin
                verts[:, 0] = np.clip(verts[:, 0], x, np.inf) if side > 0 else np.clip(verts[:, 0], -np.inf, x)
                body.set(facecolor=color(strategies, s), edgecolor=color(strategies, s),
                         alpha=0.45 if hatch else 0.8, hatch=hatch, linewidth=0.6)
                q1, median, q3 = np.percentile(sa, [25, 50, 75])
                half = width * 0.46
                ends = (x, x + side * half)
                ax.hlines(median, min(ends), max(ends), color="#0b0b0b", lw=1.2)
                ax.hlines([q1, q3], min(ends), max(ends), color="#0b0b0b", lw=0.6)
        ax.plot([], [], color=color(strategies, s), lw=6, label=s)
    ax.fill([], [], facecolor="#b5b4ae", edgecolor="#7a7975", label="HCD (left)")
    ax.fill([], [], facecolor="#e4e3df", edgecolor="#7a7975", hatch="////", label="CID (right)")
    size_axis(ax, sizes)
    ax.set_ylabel("spectral angle per spectrum (test)")
    ax.set_title(f"Per-spectrum SA by fragmentation, {subset or 'all test spectra'}: "
                 f"HCD {counts.get('HCD', 0):,}, CID {counts.get('CID', 0):,} (lines: median, quartiles)",
                 loc="left")
    ax.legend(loc="lower right", fontsize=8, ncol=len(strategies) + 2)
    return fig


CLASSES = {"basic": (["R", "K", "H"], "#e34948"), "acidic": (["D", "E"], "#4a3aa7"),  # debug_cit_baseline.ipynb
           "polar, amide": (["N", "Q", "S", "T", "C[UNIMOD:4]"], "#008300"),
           "hydrophobic": (["A", "V", "L", "I", "M", "M[UNIMOD:35]", "F", "W", "Y", "P", "G"], "#7a7975"),
           "special tokens": (["-", "X", "[]-", "-[]"], "#b5b4ae")}


def embeddings(root, summary):
    """The embedding rows of each strategy's starting model (kind "start": one, or one per size with
    --proportional best-fit) and of its selected model per size (kind "selected"), as long rows: strategy,
    kind, size, token, model, then the row's values. The known tokens' rows come from the first starting
    model (they are the base model's, unchanged by the expansion)."""
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")  # loading only: on the CPU
    import dlomix  # noqa: F401  (registers dlomix's models with keras)
    import keras
    cache = {}

    def rows(path):
        if path not in cache:
            cache[path] = keras.models.load_model(path, compile=False).embedding.get_weights()[0]
        return cache[path]

    out = []
    for s in summary["strategy"].unique():
        sdir = root / s
        alphabet = json.loads((sdir / "initial.json").read_text()).get("alphabet") if (sdir / "initial.json").exists() else None
        if alphabet is None:  # per-size starting models: the alphabet is in each size's initial.json
            own = sorted(sdir.glob("n*/initial.json"))
            alphabet = json.loads(own[0].read_text())["alphabet"] if own else None
        if alphabet is None:
            continue
        new = json.loads(next(sdir.glob("n*/config.json")).read_text()).get("new_tokens") or []
        shared = sdir / "initial.keras"  # one starting model for every size; else one per size (--proportional best-fit)
        steps = [("start", "", shared)] if shared.exists() else []
        for _, r in summary[(summary["strategy"] == s) & (summary["n_train"] > 0)].sort_values("n_train").iterrows():
            start = shared if shared.exists() else sdir / r["folder"] / "initial.keras"
            if not shared.exists():
                steps.append(("start", r["size"], start))
            steps.append(("selected", r["size"], start if r["selected"] == "initial" else
                          run_path(root, s, r["folder"], r["selected"]) / "pipeline" / "model.keras"))
        for kind, size, path in steps:
            if not path.exists():
                continue
            w = rows(path)
            if not out:  # the known tokens, once
                out += [{"strategy": "known", "kind": "", "size": "", "token": t, "model": str(path),
                         **dict(enumerate(w[i]))} for t, i in alphabet.items() if t not in new]
            out += [{"strategy": s, "kind": kind, "size": size, "token": t, "model": str(path),
                     **dict(enumerate(w[alphabet[t]]))} for t in new]
    table = pd.DataFrame(out)
    return table.rename(columns={c: f"e{c}" for c in table.columns if isinstance(c, int)})


def fig_embeddings(table, strategies):
    """Per new token: the known tokens on the first two principal components of their rows (origin: their
    mean), and each strategy's path through its selected model per size, smallest to largest (small dots;
    diamond: the largest), from its starting model (large dot). With --proportional best-fit each size has its
    own starting model: hollow circles, off the path. All translucent, so overlapping tokens and paths stay
    visible."""
    if table.empty or not (table["strategy"] != "known").any():
        return None, table
    values = [c for c in table.columns if c.startswith("e")]
    known = table[table["strategy"] == "known"]
    center = known[values].to_numpy().mean(axis=0)
    _, sv, vt = np.linalg.svd(known[values].to_numpy() - center, full_matrices=False)
    explained = (sv[:2] ** 2).sum() / (sv ** 2).sum()
    xy = (table[values].to_numpy() - center) @ vt[:2].T
    table = table.assign(pc1=xy[:, 0], pc2=xy[:, 1])
    known = table[table["strategy"] == "known"]
    new = list(table.loc[table["strategy"] != "known", "token"].drop_duplicates())
    fig, axes = plt.subplots(1, len(new), figsize=(5.2 * len(new), 5.2), squeeze=False)
    token_color = {t: c for tokens, c in CLASSES.values() for t in tokens}
    for ax, t in zip(axes[0], new):
        ax.axhline(0, color="#d8d7d2", lw=1, zorder=0)
        ax.axvline(0, color="#d8d7d2", lw=1, zorder=0)
        for _, k in known.iterrows():
            c = token_color.get(k["token"], "#b5b4ae")
            ax.scatter(k["pc1"], k["pc2"], s=20, color=c, alpha=0.6, lw=0)
            ax.annotate(k["token"], (k["pc1"], k["pc2"]), xytext=(4, 3), textcoords="offset points", fontsize=6.5,
                        color=c, alpha=0.85)
        for s in strategies:
            mine = table[(table["strategy"] == s) & (table["token"] == t)]
            starts, chosen = mine[mine["kind"] == "start"], mine[mine["kind"] == "selected"]
            if mine.empty:
                continue
            c = color(strategies, s)
            trail = pd.concat([starts, chosen]) if len(starts) == 1 else chosen  # a shared start opens the path
            ax.plot(trail["pc1"], trail["pc2"], color=c, lw=1.2, alpha=0.55, zorder=2)
            ax.scatter(chosen["pc1"].iloc[:-1], chosen["pc2"].iloc[:-1], s=14, color=c, alpha=0.55, lw=0, zorder=2)
            if len(starts) == 1:
                ax.scatter(starts["pc1"], starts["pc2"], s=80, color=c, edgecolor="white", lw=1.2, alpha=0.7,
                           zorder=3, label=f"{s}: start")
            elif len(starts):  # --proportional best-fit: each size's own starting model, off the path
                ax.scatter(starts["pc1"], starts["pc2"], s=30, facecolor="none", edgecolor=c, lw=1, alpha=0.7,
                           zorder=3, label=f"{s}: start of each size")
            if len(chosen):
                ax.scatter(chosen["pc1"].iloc[-1], chosen["pc2"].iloc[-1], s=55, marker="D", color=c,
                           edgecolor="white", lw=1.0, alpha=0.8, zorder=3, label=f"{s}: {chosen['size'].iloc[-1]}")
        ax.set_title(t, loc="left")
        ax.set_xlabel("PC 1 of the known tokens")
        ax.set_ylabel("PC 2")
        ax.legend(loc="best", fontsize=7)
    fig.suptitle(f"New tokens among the known tokens' embeddings (PCA; two components hold {explained:.0%} of "
                 "the variance):\nstart (large dot), then the selected model of each size, smallest to largest "
                 "(small dots; diamond: the largest)", x=0.02, ha="left", fontsize=10)
    fig.tight_layout()
    return fig, table


def save(figures, out, fmt, scope=None):
    out.mkdir(parents=True, exist_ok=True)
    for name, fig in figures.items():
        if fig is None:
            print(f"{out / name}: skipped (no data for it)")
            continue
        if scope:  # which test spectra, above the figure's own title
            fig.text(0.01, 1.0, scope, ha="left", va="bottom", fontsize=8.5, color="#52514e",
                     transform=fig.transFigure)
        fig.savefig(out / f"{name}.{fmt}", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(out / f"{name}.{fmt}")


def main():
    args = argparse.ArgumentParser()
    args.add_argument("root", help="an experiment-2 output folder, e.g. runs/02_finetune_cit-noq")
    args.add_argument("--format", default="pdf", choices=["pdf", "svg", "png"])
    args.add_argument("--no-embeddings", action="store_true", help="skip figure 10 (it loads the models)")
    args = args.parse_args()
    root = Path(args.root)
    summary, grid, strategies = load(root)
    summary = fill_peptides(root, summary)
    if any(json.loads(c.read_text())["data"].get("proportional") for c in root.glob("*/n*/config.json")):
        global XLABEL
        XLABEL = "labelled spectra (80/20 by peptide: train/val) and distinct peptides (evenly spaced, not to scale)"
    PEPTIDES.update(summary.dropna(subset=["n_peptides"]).groupby("size")["n_peptides"].first().astype(int))
    sizes = list(summary.sort_values("n_train")["size"].drop_duplicates())
    out = Path("reports/figures") / root.name
    out.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out / "summary.csv", index=False)
    grid.to_csv(out / "grid.csv", index=False)

    def test_figures(summary, grid, positions=None, subset=None):  # the figures that depend on the test spectra
        spectra, methods = distributions(root, summary, positions)
        return {
            "1_sa_by_size": fig_sa_by_size(summary, strategies, sizes),
            "2_diff_from_best_fit": fig_diff(summary, strategies, sizes),
            "3_grid_heatmaps": fig_heatmaps(summary, grid, strategies, sizes),
            "6_sa_distribution": fig_distribution(spectra, strategies, sizes, subset),
            "7_sa_violins": fig_violins(spectra, strategies, sizes, subset),
            "8_paired_with_best_fit": fig_paired(spectra, strategies, sizes, subset),
            "9_sa_by_method": fig_methods(spectra, methods, strategies, sizes, subset),
        }

    figures = test_figures(summary, grid)
    figures.update({
        "4_selected_lr": fig_selected(summary, grid, strategies, sizes),
        "5_best_passes": fig_best(summary, strategies, sizes, "best_passes", "passes over the training data",
                                  "Training until the best checkpoint"),
        "5b_best_spectra": fig_best(summary, strategies, sizes, "best_spectra", "spectra trained on",
                                    "Spectra trained on until the best checkpoint (passes x size)"),
    })
    if not args.no_embeddings:
        figures["10_embeddings"], table = fig_embeddings(embeddings(root, summary), strategies)
        table.to_csv(out / "embeddings.csv", index=False)
    save(dict(sorted(figures.items(), key=lambda f: f[0])), out, args.format)

    subsets, several = token_subsets(root)  # per new token: its own test spectra
    by_token, grid_by_token = [], []
    for t, positions in subsets.items():
        if not positions:
            print(f"{t}: no test spectra whose only new token it is; no figures")
            continue
        s, g = token_view(root, summary, grid, positions)
        by_token.append(s.assign(token=t, n_test=len(positions)))
        grid_by_token.append(g.assign(token=t, n_test=len(positions)))
        scope = (f"{t}: the {len(positions):,} test spectra whose only new token it is "
                 f"({several:,} test spectra carry several new tokens and are in no token's subset)")
        save(test_figures(s, g, positions, f"spectra with {t} only"), out / slug(t), args.format, scope)
    if by_token:
        pd.concat(by_token).to_csv(out / "summary_by_token.csv", index=False)
        pd.concat(grid_by_token).to_csv(out / "grid_by_token.csv", index=False)


if __name__ == "__main__":
    main()
