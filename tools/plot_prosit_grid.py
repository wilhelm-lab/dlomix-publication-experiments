"""Figures and tables of experiment 1D (sizing and ablating Prosit intensity), as vector PDFs.

    python tools/plot_prosit_grid.py [runs/01d_prosit_grid] [--benchmark reports/inference_benchmark.csv]
                                     [--batch-size 1024] [--tolerance 0.04] [--resamples 500] [--format pdf|svg|png]

Reads every finished run (metrics.json, config.json, history.csv, predictions.parquet) and the throughput of
tools/benchmark_inference.py: each model's peak over the batch sweep (decision 33; the latest row per pipeline,
setting and batch size), and the latest row at --batch-size for comparison. One run stands for each
configuration: its _long run if it has one; seed replicates only give the noise. The reference is the grid's own
Prosit (`e32_b256_g512_d512_p3`). Configurations are written embedding/BiGRU/GRU/decoder, e.g. 64/128/256/256.
Open markers: still improving at the epoch cap, so a lower bound. Writes to reports/figures/01d_prosit_grid/ one
PDF per panel, overview.pdf with all of them, and to reports/prosit_grid/ (versioned):

    runs.csv, runs.md        one row per run: arguments, size, SA, difference from Prosit with its confidence
                             interval, epochs, time, spectra per second (peak, its batch size, at --batch-size)
    speed_by_batch.csv       the sweep: run, configuration, device, threads, batch size, spectra/s, peak GPU memory,
                             status (ok, oom, skipped)
    targets.md               the smallest and the fastest configuration reaching each target SA
    halving.md, fit.json     SA per halving of each argument (least squares over the argument-only configurations)

Confidence intervals: 95%, of the paired difference in median SA from the reference, resampling peptides (spectra
of one peptide are not independent; the test split holds 409,511 spectra of 69,847 peptides). They cover test-set
sampling only, not training: differences below NOISE (same-seed reruns differ by up to that) are not interpreted.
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
import matplotlib.ticker as ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

REFERENCE = "e32_b256_g512_d512_p3"  # Prosit 2020's arguments, trained in the grid
NOISE = 0.001  # the largest difference between two same-seed runs of one configuration
SEED = 0  # of the bootstrap
GROUPS = {  # series -> legend; identity by colour, always with the direct labels of the frontier
    "scale": ("all widths scaled", "#2a78d6"), "prosit-ofat": ("one argument from Prosit", "#4a3aa8"),
    "tiny-ofat": ("one argument from ¼ widths", "#b8306a"), "round2": ("targeted widths", "#1baf7a"),
    "structure": ("structure changed", "#eda100"), "recipe": ("dropout applied", "#0b0b0b"),
}
KOINA = "#eb6834"
SELECTED = {  # the models followed per spectrum, in order: name -> (label, colour)
    REFERENCE: ("Prosit", "#2a78d6"), "e32_b256_g512_d512_p3_bibi": ("Prosit, second layer bidirectional", "#eda100"),
    "e64_b128_g256_d256_p3": ("64/128/256/256", "#1baf7a"), "e32_b64_g128_d128_p3_long": ("¼ widths", "#b8306a"),
    "e32_b32_g64_d64_p3_long": ("⅛ widths", "#4a3aa8"),
}
ABLATION = [  # panel rows: (section, run, label)
    ("embedding", "e64_b256_g512_d512_p3", "32 → 64"), ("embedding", "e16_b256_g512_d512_p3", "32 → 16"),
    ("embedding", "e8_b256_g512_d512_p3", "32 → 8"),
    ("BiGRU", "e32_b128_g512_d512_p3", "256 → 128"), ("BiGRU", "e32_b64_g512_d512_p3", "256 → 64"),
    ("second GRU", "e32_b256_g256_d512_p3", "512 → 256"), ("second GRU", "e32_b256_g128_d512_p3", "512 → 128"),
    ("decoder GRU", "e32_b256_g512_d256_p3", "512 → 256"), ("decoder GRU", "e32_b256_g512_d128_p3", "512 → 128"),
    ("structure", "e32_b256_g512_d512_p3_bibi", "second layer bidirectional"),
    ("structure", "e32_b256_g512_d512_p3_mlpdec", "no recurrence in the decoder"),
    ("recipe", "e32_b256_g512_d512_p1_dropout", "dropout 0.1 applied"),
]
LENGTHS = [7, 10, 13, 16, 19, 22, 25, 31]  # bin edges: 7-9, 10-12, ..., 25-30 residues
KDE_SPECTRA = 20_000  # a violin's shape from at most this many spectra; medians use all
INK, MUTED, BAND = "#0b0b0b", "#52514e", "#f4f3f0"
plt.rcParams.update({
    "pdf.fonttype": 42, "svg.fonttype": "none",  # text stays text in the vector files
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#ecebe7", "grid.linewidth": 0.7, "legend.frameon": False,
})


# --- data

def label(r):
    """embedding/BiGRU/GRU/decoder, and the variant if any."""
    variant = f" {r['variant']}" if r["variant"] else ""
    return f"{r['e']}/{r['b']}/{r['g']}/{r['d']}{variant}"


def load(root):
    rows = []
    for run in sorted(root.iterdir()):
        if run.name.endswith("-rehearsal") or not (run / "metrics.json").exists():
            continue
        cfg, m = json.loads((run / "config.json").read_text()), json.loads((run / "metrics.json").read_text())
        model, train = cfg["model"], cfg["train"]
        capped = m["epochs"] >= train["max_epochs"] and m["best_epoch"] >= m["epochs"] - train["early_stopping"]["patience"]
        rows.append({"name": run.name, "series": cfg["series"], "variant": cfg.get("variant") or "", "run": str(run),
                     "e": model["embedding_output_dim"], "b": model["recurrent_layers_sizes"][0],
                     "g": model["recurrent_layers_sizes"][1], "d": model["regressor_layer_size"],
                     "capped": capped, "max_epochs": train["max_epochs"], "seed": cfg["data"]["seed"], **m})
    df = pd.DataFrame(rows)
    df["config"] = df.apply(label, axis=1)
    df["hours_to_best"] = df["seconds_to_best_epoch"] / 3600
    long = set(df.loc[df["name"].str.endswith("_long"), "name"].str.removesuffix("_long"))
    df["final"] = (df["seed"] == 42) & ~df["name"].isin(long)  # one run per configuration
    return df


def spectra(df):
    """SA per test spectrum and run, all on the same rows, plus peptide id, length and charge."""
    first = pq.read_table(Path(df["run"].iloc[0]) / "predictions.parquet", columns=["position", "_parsed_sequence",
                                                                                   "precursor_charge_onehot"]).to_pandas()
    peptides = first["_parsed_sequence"].map("".join)
    info = pd.DataFrame({"position": first["position"], "peptide": pd.factorize(peptides)[0],
                         "length": first["_parsed_sequence"].map(len),
                         "charge": np.stack(first["precursor_charge_onehot"].to_numpy()).argmax(1) + 1})
    sa = {}
    for r in df.itertuples():
        t = pq.read_table(Path(r.run) / "predictions.parquet", columns=["position", "spectral_angle"]).to_pandas()
        if not (t["position"].to_numpy() == info["position"].to_numpy()).all():
            raise SystemExit(f"{r.name}: another test row order")
        sa[r.name] = t["spectral_angle"].to_numpy()
    koina = pq.read_table(Path(df.loc[df["name"] == REFERENCE, "run"].iloc[0]) / "predictions.parquet",
                          columns=["spectral_angle_koina"]).to_pandas()["spectral_angle_koina"].to_numpy()
    return info, sa, koina


def bootstrap(info, sa, resamples):
    """The 95% interval of each run's paired difference in median SA from the reference, resampling peptides."""
    ids, n = info["peptide"].to_numpy(), info["peptide"].max() + 1
    rng = np.random.default_rng(SEED)
    orders = {k: np.argsort(v) for k, v in sa.items()}
    medians = {k: np.empty(resamples) for k in sa}
    for i in range(resamples):
        weights = np.bincount(rng.integers(n, size=n), minlength=n)[ids]
        half = weights.sum() / 2
        for k, order in orders.items():
            medians[k][i] = sa[k][order[np.searchsorted(np.cumsum(weights[order]), half)]]
    out = {}
    for k in sa:
        lo, hi = np.percentile(medians[k] - medians[REFERENCE], [2.5, 97.5])
        out[k] = (float(lo), float(hi))
    return out


def speeds(path, batch):
    """Per run name and setting (gpu, cpu1, cpu16, ...): spectra/s at `batch` (the latest row; sps<batch>_*), and from
    the batch sweep (decision 33: rows with a status; the latest row per batch size) the peak spectra/s (sps_*), its
    batch size (batch_*) and peak GPU memory there (mb_*). Also returns the sweep's rows."""
    if not path.exists():
        return pd.DataFrame(columns=["name"]).set_index("name"), pd.DataFrame()
    b = pd.read_csv(path)
    b = b[b["model"].str.contains("01d_prosit_grid/")].copy()  # not 01d_prosit_grid_hcd
    b["name"] = [Path(m).parent.name for m in b["model"]]
    b["setting"] = [f"cpu{int(t)}" if d == "cpu" else "gpu" for d, t in zip(b["device"], b["threads"].fillna(0))]
    at = b[b["batch_size"] == batch].sort_values("date").groupby(["name", "setting"], as_index=False).last()
    table = at.pivot(index="name", columns="setting", values="spectra_per_second").add_prefix(f"sps{batch}_")
    if "status" not in b or b["status"].isna().all():
        return table, pd.DataFrame()
    sweep = b[b["status"].notna()].sort_values("date").groupby(["name", "setting", "batch_size"], as_index=False).last()
    ok = sweep[sweep["status"] == "ok"]
    best = ok.loc[ok.groupby(["name", "setting"])["spectra_per_second"].idxmax()]
    for column, prefix in (("spectra_per_second", "sps_"), ("batch_size", "batch_"), ("gpu_peak_mb", "mb_")):
        wide = best.pivot(index="name", columns="setting", values=column).add_prefix(prefix)
        table = table.join(wide.astype("Int64") if prefix == "batch_" else wide, how="outer")
    return table, sweep


def frontier(df, x, larger_is_better=False):
    """The configurations no other one beats on both SA and `x`, from the worst x to the best."""
    part = df.dropna(subset=[x]).sort_values(x, ascending=not larger_is_better, kind="stable")
    keep, best = [], -np.inf
    for i, r in part.iterrows():
        if r["sa_median_cid"] > best:
            keep.append(i)
            best = r["sa_median_cid"]
    return df.loc[keep]


# --- panels: each draws on the axes it gets

def points(ax, df, x, y="sa_median_cid", size=26):
    for series, (name, colour) in GROUPS.items():
        part = df[df["series"] == series]
        done, capped = part[~part["capped"]], part[part["capped"]]
        ax.scatter(done[x], done[y], s=size, color=colour, edgecolor="white", lw=0.6, zorder=3, label=name)
        ax.scatter(capped[x], capped[y], s=size, facecolor="white", edgecolor=colour, lw=1.1, zorder=3)


def log_x(ax, label_):
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(ticker.LogLocator(subs=(1, 2, 5)))
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v / 1e6:g}M" if v >= 1e6 else f"{v / 1e3:g}k" if v >= 1e3 else f"{v:g}"))
    ax.xaxis.set_minor_formatter(ticker.NullFormatter())
    ax.set_xlabel(label_)


def references(ax, ref_sa, koina_sa, tol, right=False):
    """Koina's and the tolerance's lines, named at the side of the panel that has room."""
    ax.axhline(koina_sa, color=KOINA, ls="--", lw=1)
    ax.axhline(ref_sa - tol, color=MUTED, ls=":", lw=1)
    x, align = (0.98, "right") if right else (0.02, "left")
    ax.annotate(f"Koina {koina_sa:.3f}", (x, koina_sa), xycoords=("axes fraction", "data"), xytext=(0, 2), ha=align,
                textcoords="offset points", fontsize=6, color=INK)
    ax.annotate(f"Prosit − {tol}", (x, ref_sa - tol), xycoords=("axes fraction", "data"), xytext=(0, 2), ha=align,
                textcoords="offset points", fontsize=6, color=INK)


def place_labels(fig):
    """The frontier's labels, each at the first of a few spots free of other labels and of the markers. Runs after
    the layout, on the labels the panels left in `ax.pending`."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    spots = [(4, 4, "left"), (4, -8, "left"), (-4, 4, "right"), (-4, -8, "right"), (0, 9, "center"), (0, -14, "center"),
             (8, 12, "left"), (-8, 12, "right"), (8, -16, "left"), (-8, -16, "right"), (14, 20, "left"), (14, -24, "left"),
             (0, 24, "center"), (20, 4, "left"), (20, -8, "left")]
    for ax in fig.axes:
        markers, taken = getattr(ax, "marks", []), []
        boxes = [ax.transData.transform(m) for m in markers]
        for x, y, text in getattr(ax, "pending", []):
            for dx, dy, align in spots:
                note = ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", ha=align, fontsize=5.5, color=INK)
                box = note.get_window_extent(renderer).expanded(1.02, 1.05)
                inside = ax.get_window_extent(renderer).expanded(1.02, 1.05).contains(box.x0, box.y0) and \
                    ax.get_window_extent(renderer).expanded(1.02, 1.05).contains(box.x1, box.y1)
                if inside and not any(box.overlaps(t) for t in taken) and \
                        not any(box.x0 - 3 < bx < box.x1 + 3 and box.y0 - 3 < by < box.y1 + 3 for bx, by in boxes):
                    taken.append(box)
                    break
                note.remove()
            else:  # no free spot: the first one
                note = ax.annotate(text, (x, y), xytext=spots[0][:2], textcoords="offset points", fontsize=5.5, color=INK)
                taken.append(note.get_window_extent(renderer))


def frontier_panel(ax, df, x, xlabel, ref_sa, koina_sa, tol, larger_is_better=False):
    points(ax, df, x)
    front = frontier(df, x, larger_is_better)
    ax.plot(front[x], front["sa_median_cid"], color=MUTED, lw=0.8, zorder=2)
    ax.pending = [(r[x], r["sa_median_cid"], r["config"]) for _, r in front.iterrows()]
    ax.marks = [(a, b) for a, b in zip(df[x], df["sa_median_cid"]) if pd.notna(a)]
    references(ax, ref_sa, koina_sa, tol, right=larger_is_better)
    log_x(ax, xlabel)
    ax.set_ylabel("median test SA")


def ablation_panel(ax, df, ci):
    """One change from Prosit per row, grouped; the band is the noise of a rerun."""
    by_name = df.set_index("name")
    rows = [(s, n, t) for s, n, t in ABLATION if n in by_name.index]
    ys, labels, sections = [], [], []
    y = 0
    for i, (section, name, text) in enumerate(rows):
        if i and rows[i - 1][0] != section:
            y += 0.6
        ys.append(y)
        labels.append(f"{section}: {text}" if section not in ("structure", "recipe") else text)
        sections.append(section)
        y += 1
    ax.axvspan(-NOISE, NOISE, color=BAND, zorder=0)
    ax.axvline(0, color=MUTED, lw=0.8)
    for yi, (_, name, _) in zip(ys, rows):
        drop = by_name.loc[name, "drop"]
        lo, hi = ci[name]
        ax.plot([lo, hi], [yi, yi], color=GROUPS[by_name.loc[name, "series"]][1], lw=1.4)
        ax.scatter([drop], [yi], s=22, color=GROUPS[by_name.loc[name, "series"]][1], zorder=3)
    ax.set_yticks(ys, labels)
    ax.tick_params(axis="y", length=0)
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("median test SA − Prosit's (band: rerun noise)")


def training_panel(ax, df, y, ylabel):
    points(ax, df, "weights", y)
    log_x(ax, "weights")
    ax.set_ylabel(ylabel)


def curves_panel(ax, df):
    """Best val loss so far against training hours: small models take longer to arrive."""
    for name, (text, colour) in SELECTED.items():
        r = df[df["name"] == name].iloc[0]
        h = pd.read_csv(Path(r["run"]) / "history.csv")
        ax.plot(h["seconds"].cumsum() / 3600, 1 - h["val_loss"].cummin(), color=colour, lw=1.3, label=text)
    ax.set_xlabel("training hours")
    ax.set_ylabel("1 − best val loss so far (mean SA, unprocessed)")
    ax.set_ylim(0.72, 0.85)
    ax.legend(fontsize=6, loc="lower right")


def subgroup_panel(ax, info, sa, koina, key, xlabel):
    bins = pd.cut(info["length"], LENGTHS, right=False).cat.codes.to_numpy() if key == "length" else info["charge"].clip(upper=5).to_numpy()
    values = sorted(set(bins) - {-1})
    names = [f"{LENGTHS[v]}-{LENGTHS[v + 1] - 1}" for v in values] if key == "length" else ["5+" if v == 5 else str(v) for v in values]
    ax.plot(range(len(values)), [np.median(koina[bins == v]) for v in values], color=KOINA, ls="--", lw=1.1, label="Koina")
    for name, (text, colour) in SELECTED.items():
        ax.plot(range(len(values)), [np.median(sa[name][bins == v]) for v in values], "-o", ms=2.5, color=colour, lw=1.1, label=text)
    ax.set_xticks(range(len(values)), names)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("median test SA")
    ax.grid(axis="x", visible=False)


def distribution_panel(ax, sa, koina):
    series = [("Koina", koina, KOINA), *[(t.replace(", second layer ", "\n").replace("64/128/", "64/128/\n"), sa[n], c)
                                         for n, (t, c) in SELECTED.items()]]
    rng = np.random.default_rng(0)
    for i, (_, values, colour) in enumerate(series):
        sample = rng.choice(values, min(KDE_SPECTRA, len(values)), replace=False)
        body = ax.violinplot([sample], positions=[i], widths=0.8, showextrema=False)["bodies"][0]
        body.set(facecolor=colour, edgecolor=colour, alpha=0.6, linewidth=0.5)
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.vlines(i, q1, q3, color=INK, lw=1.6, zorder=3)
        ax.scatter([i], [median], s=8, color="white", edgecolor=INK, lw=0.4, zorder=4)
        ax.annotate(f"{median:.3f}", (i, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 2),
                    textcoords="offset points", ha="center", fontsize=6, color=INK)
    below = np.mean(np.concatenate([v for _, v, _ in series]) < 0.4)
    ax.set_ylim(0.4, 1.005)
    ax.set_ylabel(f"SA per test spectrum (axis from 0.4; {below:.1%} below)")
    ax.set_xticks(range(len(series)), [s[0] for s in series], fontsize=6)
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)


# --- tables

SETTING_NAMES = {"gpu": "GPU", "cpu1": "CPU1", "cpu16": "CPU16"}  # runs.csv's column prefixes


def table_runs(df, out, batch):
    columns = {"config": "configuration", "weights": "weights", "macs_per_spectrum": "multiply-adds", "sa_median_cid": "median SA",
               "drop": "difference", "ci_low": "CI low", "ci_high": "CI high", "epochs": "epochs", "best_epoch": "best epoch",
               "seconds_per_epoch": "s/epoch", "hours_to_best": "h to best"}
    for k, name in SETTING_NAMES.items():  # peak over the sweep (decision 33), its batch size, and at --batch-size
        columns.update({f"sps_{k}": f"{name} peak spectra/s", f"batch_{k}": f"{name} peak batch",
                        f"sps{batch}_{k}": f"{name} spectra/s at batch {batch}"})
    columns.update({"mb_gpu": "GPU peak MB", "capped": "at the cap", "name": "run"})
    table = df.sort_values("weights", ascending=False)[[c for c in columns if c in df]].rename(columns=columns)
    table.to_csv(out / "runs.csv", index=False)
    head = " | ".join(f"{n} peak (batch) | {n} at {batch:,}" for n in ("GPU", "CPU 1 thread", "CPU 16"))
    lines = [f"| configuration | weights | median SA | vs Prosit | 95% CI | epochs (best) | s/epoch | h to best | {head} |",
             "|---|---:|---:|---:|---:|---:|---:|---:|" + "---:|" * 6]
    for _, r in df.sort_values("sa_median_cid", ascending=False).iterrows():
        mark = " †" if r["capped"] else ""
        speed = []
        for k in SETTING_NAMES:
            peak, at = r.get(f"sps_{k}"), r.get(f"sps{batch}_{k}")
            speed.append(f"{peak:,.0f} ({r[f'batch_{k}']:,.0f})" if pd.notna(peak) else "")
            speed.append(f"{at:,.0f}" if pd.notna(at) else "")
        lines.append(f"| {r['config']}{mark} | {r['weights'] / 1e6:.2f}M | {r['sa_median_cid']:.4f} | {r['drop']:+.4f} | "
                     f"{r['ci_low']:+.4f} to {r['ci_high']:+.4f} | {r['epochs']} ({r['best_epoch']}) | {r['seconds_per_epoch']:.0f} | "
                     f"{r['hours_to_best']:.1f} | {' | '.join(speed)} |")
    (out / "runs.md").write_text("\n".join(lines) + "\n")


def table_targets(df, ref_sa, koina_sa, out):
    """For each target SA: the smallest configuration, and the fastest on GPU and CPU, that reach it."""
    targets = [("Koina", koina_sa), ("Prosit", ref_sa), ("Prosit − 0.005", ref_sa - 0.005), ("Prosit − 0.01", ref_sa - 0.01),
               ("Prosit − 0.02", ref_sa - 0.02), ("Prosit − 0.04", ref_sa - 0.04), ("0.82", 0.82)]
    lines = ["| target | median SA | smallest | fastest, GPU | fastest, 1 CPU thread |", "|---|---:|---|---|---|"]
    for name, target in targets:
        reached = df[df["sa_median_cid"] >= target - NOISE]  # within rerun noise of the target
        cells = []
        for column, larger in (("weights", False), ("sps_gpu", True), ("sps_cpu1", True)):
            part = reached.dropna(subset=[column]) if column in reached else reached.iloc[0:0]
            if part.empty:
                cells.append("")
                continue
            r = part.sort_values(column, ascending=not larger).iloc[0]
            value = f"{r[column] / 1e6:.2f}M" if column == "weights" else f"{r[column]:,.0f}/s"
            cells.append(f"{r['config']} ({value}, SA {r['sa_median_cid']:.4f})")
        lines.append(f"| {name} | {target:.4f} | {' | '.join(cells)} |")
    (out / "targets.md").write_text("\n".join(lines) + "\n")


def table_halving(df, out, fits):
    """SA per halving of each argument: least squares over the configurations with no structural change."""
    part = df[df["variant"] == ""]
    arguments = {"e": 32, "b": 256, "g": 512, "d": 512}
    X = np.column_stack([np.ones(len(part)), *[np.log2(arguments[k] / part[k].to_numpy()) for k in arguments]])
    y = part["drop"].to_numpy()
    coefficients, *_ = np.linalg.lstsq(X, y, rcond=None)
    fitted = X @ coefficients
    r2 = 1 - ((y - fitted) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    fits["halving"] = {"intercept": float(coefficients[0]), "r2": float(r2), "configurations": len(part),
                       **{k: float(c) for k, c in zip(arguments, coefficients[1:])}}
    names = {"e": "embedding", "b": "BiGRU", "g": "second GRU", "d": "decoder GRU"}
    lines = ["| argument (Prosit's value) | SA per halving |", "|---|---:|"]
    lines += [f"| {names[k]} ({arguments[k]}) | {c:+.4f} |" for k, c in zip(arguments, coefficients[1:])]
    lines.append(f"\nLeast squares over {len(part)} configurations, R² {r2:.2f}, intercept {coefficients[0]:+.4f}.")
    (out / "halving.md").write_text("\n".join(lines) + "\n")


def main():
    args = argparse.ArgumentParser()
    args.add_argument("root", nargs="?", default="runs/01d_prosit_grid")
    args.add_argument("--benchmark", default="reports/inference_benchmark.csv")
    args.add_argument("--batch-size", type=int, default=1024)
    args.add_argument("--tolerance", type=float, default=0.04)
    args.add_argument("--resamples", type=int, default=500)
    args.add_argument("--format", default="pdf", choices=["pdf", "svg", "png"])
    args = args.parse_args()
    root = Path(args.root)
    every = load(root)
    info, sa, koina = spectra(every)
    ci = bootstrap(info, sa, args.resamples)
    ref_sa = float(every.loc[every["name"] == REFERENCE, "sa_median_cid"].iloc[0])
    koina_sa = float(np.median(koina))
    every["drop"] = every["sa_median_cid"] - ref_sa
    every["ci_low"] = every["name"].map(lambda n: ci[n][0])
    every["ci_high"] = every["name"].map(lambda n: ci[n][1])
    sp, sweep = speeds(Path(args.benchmark), args.batch_size)
    base_names = every["name"].str.removesuffix("_long")  # a _long run has its configuration's speed
    for c in sp.columns:
        every[c] = base_names.map(sp[c])
    df = every[every["final"]].copy()

    fits = {"reference": REFERENCE, "reference_median": ref_sa, "koina_median": koina_sa, "noise_threshold": NOISE}
    seeds = {}
    for base in (REFERENCE, "e32_b64_g128_d128_p3"):
        values = every.loc[every["name"].str.fullmatch(base + r"(_s\d+)?"), "sa_median_cid"]
        seeds[base] = {"runs": len(values), "range": float(values.max() - values.min())}
    fits["seed_range"] = seeds

    tables = Path("reports/prosit_grid")
    tables.mkdir(parents=True, exist_ok=True)
    table_runs(df, tables, args.batch_size)
    if not sweep.empty:  # the sweep of the runs in runs.csv (a _long run: its configuration's pipeline)
        names = dict(zip(df["name"].str.removesuffix("_long"), df["config"]))
        part = sweep[sweep["name"].isin(names)]
        pd.DataFrame({"run": part["name"], "configuration": part["name"].map(names), "device": part["device"],
                      "threads": part["threads"].astype("Int64"), "batch size": part["batch_size"],
                      "spectra/s": part["spectra_per_second"], "peak GPU MB": part["gpu_peak_mb"],
                      "status": part["status"]}).sort_values(["run", "device", "threads", "batch size"]).to_csv(
            tables / "speed_by_batch.csv", index=False)
    table_targets(df, ref_sa, koina_sa, tables)
    table_halving(df, tables, fits)
    (tables / "fit.json").write_text(json.dumps(fits, indent=2))

    panels = {
        "size_frontier": lambda ax: frontier_panel(ax, df, "weights", "weights", ref_sa, koina_sa, args.tolerance),
        "ablation": lambda ax: ablation_panel(ax, df, ci),
        "speed_gpu": lambda ax: frontier_panel(ax, df, "sps_gpu", "peak spectra/s, GPU (GTX 1080, best batch)", ref_sa, koina_sa, args.tolerance, True),
        "speed_cpu1": lambda ax: frontier_panel(ax, df, "sps_cpu1", "peak spectra/s, 1 CPU thread (best batch)", ref_sa, koina_sa, args.tolerance, True),
        "speed_cpu16": lambda ax: frontier_panel(ax, df, "sps_cpu16", "peak spectra/s, 16 CPU threads (best batch)", ref_sa, koina_sa, args.tolerance, True),
        "training_epoch": lambda ax: training_panel(ax, df, "seconds_per_epoch", "seconds per epoch"),
        "training_best": lambda ax: training_panel(ax, df, "hours_to_best", "hours to the best epoch"),
        "learning_curves": lambda ax: curves_panel(ax, df),
        "by_length": lambda ax: subgroup_panel(ax, info, sa, koina, "length", "peptide length"),
        "by_charge": lambda ax: subgroup_panel(ax, info, sa, koina, "charge", "precursor charge"),
        "distribution": lambda ax: distribution_panel(ax, sa, koina),
    }
    panels = {k: v for k, v in panels.items() if not k.startswith("speed") or f"sps_{k[6:]}" in df}
    out = Path("reports/figures") / root.name
    out.mkdir(parents=True, exist_ok=True)
    wide = {"ablation": 5.0, "distribution": 5.0, "size_frontier": 4.6}
    for name, draw in panels.items():
        fig, ax = plt.subplots(figsize=(wide.get(name, 3.6), 3.0))
        draw(ax)
        fig.tight_layout()
        place_labels(fig)
        fig.savefig(out / f"{name}.{args.format}", bbox_inches="tight", dpi=200)
        plt.close(fig)
    columns = 3
    rows = -(-len(panels) // columns)
    fig, axes = plt.subplots(rows, columns, figsize=(4.6 * columns, 3.5 * rows))
    for i, (ax, (name, draw)) in enumerate(zip(axes.flat, panels.items())):
        draw(ax)
        ax.set_title(f"{chr(97 + i)}  {name.replace('_', ' ')}", loc="left", fontsize=9)
    for ax in axes.flat[len(panels):]:
        ax.axis("off")
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=6, fontsize=7)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    place_labels(fig)
    fig.savefig(out / f"overview.{args.format}", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print(out, tables)


if __name__ == "__main__":
    main()
