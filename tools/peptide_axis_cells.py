"""The peptide axis (decision 38, exchange/plan_peptide_axis.md §5.1): one row per run, "all" read from the nall folders.

    python tools/peptide_axis_cells.py [--tag peptide-axis] [--rehearsal] [--out DIR] [--forgetting DIR]
    python tools/peptide_axis_cells.py --tokens [--tag peptide-axis]   # after cells.csv: tokens.csv

Reads, per dataset, start and mode:
- K < all: runs/02_finetune_<data>[_train_new_tokens_only]-<tag>[-seed<S>]/<start>/p<K>/ (seed 42 without a suffix);
- all: experiment 2's runs/02_finetune_<data>/<start>/nall (all weights) and decision 35's
  runs/02_finetune_<data>_train_new_tokens_only-lr1e-3/<start>/nall (new token only), as they are (nothing is written
  into them); for the unmodified start, which has no such folder, ALL_UNMODIFIED.
The start's median SA is the size's own starting model (best-fit, one per size) or the strategy's size-0 run; forgetting
comes from reports/forgetting/<folder>.csv (score_forgetting.py; empty until scored); the peptides in the training and
validation parts from reports/finetune_data_cards.csv (its `peptides` selection for p<K>, `spectra` for all).
Writes <out>/cells.csv (default reports/figures/peptide_axis; a missing run is left out and counted;
--out writes the table elsewhere, so an existing cells.csv is kept as it is, and --forgetting takes one or more
folders read in order, e.g. `--forgetting reports/forgetting_f3 reports/forgetting` to prefer runs scored apart
from P-4's files and fall back to them for the cells they hold), and groups_e3.csv: experiment 3's
22 groups (best-fit runs) with their labelled spectra and peptides (training plus validation), to place them on the axis.

--tokens (figure S6, 2026-12-04) reads cells.csv and writes tokens.csv: per run and new token, the median SA on the test
spectra whose only new token it is (tools/plot_finetune.py's subsets: tokens from modified_sequence in the pinned test
split, by position), from the selected run's predictions.parquet; a run that kept its start reads the start's (size 0),
except best-fit, whose per-size start has no stored predictions (NaN, counted). The base model's per-token value is the
unmodified start's size 0 (decision 37: the base model's reading; 3P checks it against the base model).
"""

import argparse
import json
from pathlib import Path

import pandas as pd

DATASETS = ["cit-noq", "phospho", "pyroglu-e", "pyroglu-q", "ogalnac", "oglcnac"]
TOTALS = {"oglcnac": 390, "pyroglu-e": 989, "cit-noq": 1951, "ogalnac": 2110, "pyroglu-q": 4573, "phospho": 41224}
K_STEPS = [25, 50, 100, 250, 500, 1000, 2500, 5000, 10000]  # decision 38: each K below the dataset's total
# 43 and 44: the small-K replicates (25, 50 from P-3; 100 and 250 added by the stage-1 replicates of
# exchange/request_figure3_replicates_v2.6.md, item 1)
SEEDS = {42: K_STEPS, 43: [25, 50, 100, 250], 44: [25, 50, 100, 250]}
STARTS = ["best-fit", "mean", "random", "unmodified"]
MODES = {"all weights": "", "new token only": "_train_new_tokens_only"}
ALL_FOLDERS = {"all weights": "02_finetune_{data}", "new token only": "02_finetune_{data}_train_new_tokens_only-lr1e-3"}
# the unmodified start's "all" cells (decision 37; OS, 2026-11-26): `pall` in the peptide-axis folders
ALL_UNMODIFIED = "02_finetune_{data}{mode}-{tag}/unmodified/pall"
RUNS, OUT = Path("runs"), Path("reports/figures/peptide_axis")


def ks(data, seed):
    return [k for k in SEEDS[seed] if k < TOTALS[data]]


def forgetting(folder, roots=("reports/forgetting",)):
    """The drops of a folder, from the first of `roots` that holds its CSV (so runs scored apart, e.g.
    reports/forgetting_f3, are read before P-4's files without either being written to)."""
    path = next((Path(r) / f"{folder}.csv" for r in roots if (Path(r) / f"{folder}.csv").exists()), None)
    if path is None:
        return {}
    d = pd.read_csv(path, dtype={"size": str})
    return {(r.strategy, r.size): r.sa_median_drop for r in d.itertuples() if r.size != "base"}


def row(run, data, k, seed, start, mode, folder, drops, cards):
    m = json.loads((run / "metrics.json").read_text())
    config = json.loads((run / "config.json").read_text())
    trained = m["grid"][m["selected"]] if m["selected"] != "initial" else next(iter(m["grid"].values()))
    size0 = run.parent / ("p0" if run.name.startswith("p") else "n0") / "metrics.json"
    if m.get("initial_sa_median") is not None:  # best-fit: the size's own start
        start_sa = m["initial_sa_median"]
    elif size0.exists():
        start_sa = json.loads(size0.read_text())["sa_median"]
    else:  # new token only copies its starts (--start-from): the all-weights folder's size 0
        start_sa = json.loads((Path(config["start_from"]) / size0.parent.name / "metrics.json").read_text())["sa_median"] \
            if config.get("start_from") else None
    selection = "spectra" if k == "all" else "peptides"
    part = {p: cards.get((data, selection, str(k), float(seed), p), {}) for p in ("train", "val")}
    return {"dataset": data, "K": k, "seed": seed, "start": start, "mode": mode,
            "spectra_train": m["n_fit"], "spectra_val": m["n_val"],
            "peptides_train": part["train"].get("peptides"), "peptides_val": part["val"].get("peptides"),
            "sa_median_start": start_sa, "sa_median": m["sa_median"], "selected": m["selected"],
            "forgetting": drops.get((start, run.name[1:])),  # new token only: 0, asserted by score_forgetting.py
            "best_epoch": trained["best_epoch"], "epochs": trained["epochs"],
            "steps_to_best": trained["best_epoch"] * trained["steps_per_epoch"],
            "cap_reached": trained["epochs"] >= trained["max_epochs"], "run": str(run)}


def tokens(tag):
    """tokens.csv: one row per (run of cells.csv, new token)."""
    from plot_finetune import TOKEN, hub_sequences  # its per-token subsets, reused
    cells = pd.read_csv(OUT / "cells.csv")
    rows, no_predictions = [], 0
    for data in DATASETS:
        size0 = RUNS / f"02_finetune_{data}-{tag}/unmodified/p0"
        cfg = json.loads((size0 / "config.json").read_text())
        new = cfg["new_tokens"]
        (repo, sha), = cfg["data"]["source"].items()
        tested = pd.read_parquet(size0 / "predictions.parquet", columns=["position"])["position"]
        unseen = hub_sequences(repo, sha, "test").iloc[tested].map(lambda q: frozenset(TOKEN.findall(q)) & set(new))
        subsets = {t: set(unseen.index[unseen == frozenset([t])]) for t in new}

        def medians(path):
            p = pd.read_parquet(path, columns=["position", "spectral_angle"]).set_index("position")
            if set(p.index) != set(tested):
                raise SystemExit(f"{path}: not the test spectra of {size0}")
            return {t: p.loc[p.index.isin(pos), "spectral_angle"].median() for t, pos in subsets.items()}

        base = medians(size0 / "predictions.parquet")
        for r in cells[cells["dataset"] == data].itertuples():
            run = Path(r.run)
            path = run / r.selected / "predictions.parquet"
            if r.selected == "initial" and r.start == "best-fit":  # its per-size start: no stored predictions
                path = None
            elif r.selected == "initial":
                start = run.parent / ("p0" if run.name.startswith("p") else "n0")
                if not start.exists():  # new token only copies its starts (--start-from)
                    start = Path(json.loads((run / "config.json").read_text())["start_from"]) / start.name
                path = start / "predictions.parquet"
            values = medians(path) if path else {t: float("nan") for t in new}
            no_predictions += path is None
            rows += [{"dataset": data, "K": r.K, "seed": r.seed, "start": r.start, "mode": r.mode,
                      "peptides_train": r.peptides_train, "peptides_val": r.peptides_val, "token": t,
                      "n_test": len(subsets[t]), "sa_median": values[t], "sa_median_base": base[t],
                      "selected": r.selected, "run": r.run} for t in new]
    pd.DataFrame(rows).to_csv(OUT / "tokens.csv", index=False)
    print(f"wrote {OUT / 'tokens.csv'}: {len(rows)} rows from {len(cells)} runs; {no_predictions} runs kept best-fit's "
          "start, which has no stored predictions (NaN)")


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--tag", default="peptide-axis")
    args.add_argument("--rehearsal", action="store_true", help="the -rehearsal folders (and no 'all' cells)")
    args.add_argument("--tokens", action="store_true", help="tokens.csv from cells.csv (figure S6)")
    args.add_argument("--out", default=str(OUT), help="where cells.csv is written (default reports/figures/peptide_axis)")
    args.add_argument("--forgetting", nargs="+", default=["reports/forgetting"],
                      help="folders of the score_forgetting.py CSVs, read in order (first hit wins)")
    args = args.parse_args()
    globals()["OUT"] = Path(args.out)
    OUT.mkdir(parents=True, exist_ok=True)
    if args.tokens:
        return tokens(args.tag)
    cards = {(r["dataset"], r["selection"], str(r["size"]), r["seed"], r["part"]): r
             for r in pd.read_csv("reports/finetune_data_cards.csv").to_dict("records")}
    rows, missing = [], []
    for data in DATASETS:
        for mode, suffix in MODES.items():
            for seed in SEEDS:
                folder = f"02_finetune_{data}{suffix}-{args.tag}{'' if seed == 42 else f'-seed{seed}'}" \
                         f"{'-rehearsal' if args.rehearsal else ''}"
                drops = forgetting(folder, args.forgetting)
                for start in STARTS:
                    for k in ks(data, seed):
                        run = RUNS / folder / start / f"p{k}"
                        if (run / "metrics.json").exists():
                            rows.append(row(run, data, k, seed, start, mode, folder, drops, cards))
                        else:
                            missing.append(str(run))
            if args.rehearsal:
                continue
            for start in STARTS:  # "all": the spectra axis' nall runs, as they are
                folder = ALL_FOLDERS[mode].format(data=data)
                run = RUNS / folder / start / "nall"
                if start == "unmodified":
                    run = RUNS / ALL_UNMODIFIED.format(data=data, mode=suffix, tag=args.tag)
                    folder = run.parent.parent.name
                if (run / "metrics.json").exists():
                    rows.append(row(run, data, "all", 42, start, mode, folder, forgetting(folder), cards))
                else:
                    missing.append(str(run))
    OUT.mkdir(parents=True, exist_ok=True)
    name = "cells-rehearsal.csv" if args.rehearsal else "cells.csv"
    pd.DataFrame(rows).to_csv(OUT / name, index=False)
    print(f"wrote {OUT / name}: {len(rows)} runs; {len(missing)} not (yet) run")
    if not args.rehearsal:
        groups = []
        for path in sorted((RUNS / "03_finetune_ptms/best-fit").glob("*/metrics.json")):
            m = json.loads(path.read_text())
            groups.append({"ptm": m["ptm"], "spectra_train": m["n_train"], "spectra_val": m["n_val"],
                           "peptides_train": m["n_peptides_train"], "peptides_val": m["n_peptides_val"],
                           "peptides_labelled": m["n_peptides_train"] + m["n_peptides_val"]})
        pd.DataFrame(groups).to_csv(OUT / "groups_e3.csv", index=False)
        print(f"wrote {OUT / 'groups_e3.csv'}: {len(groups)} groups")


if __name__ == "__main__":
    main()
