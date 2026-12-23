"""Experiment 4r: how much do the fine-tuned models gain from having seen the rescored peptides? Two checks on existing
outputs, no rescoring and no training (OS, 2026-12-08; the test-split control, request 6, stays on hold).

1  Train vs validation in experiment 3: the loss at the restored (best) epoch, from each run's history.csv. The loss is
   the masked spectral distance, so SA is about 1 - loss (a mean, not a median). The train loss is computed with dropout
   on, which inflates it: the true gap is at most the one shown.
2  SA gained by fine-tuning on the rescored PSMs (Oktoberfest's spectral_angle, about 70% of the PSMs from training
   peptides; meta.tsv, sa_median_data) against the SA gained on experiment 3's test split (unseen peptides; meta.tsv,
   sa_median_train, from summary.csv). The models before fine-tuning saw neither, so the difference of the two gains
   ("excess") measures the advantage of the training peptides. The two SAs are computed differently on different
   spectra: read the excess as a direction and an order of size.

usage (repository root, on the server for check 1):
  python experiments/04r_rescoring/scripts/training_overlap_checks.py --runs runs/03_finetune_ptms --meta rescoring/meta
writes reports/04r_rescoring/training_overlap_train_val.csv and training_overlap_sa_excess.csv, and prints the summaries
"""
import argparse
import glob
import json
import os

import pandas as pd

LEFT_OUT = ("S_UNIMOD_21", "T_UNIMOD_21")  # experiment 3 is reported on 20 groups (decision 39)
OUT = "reports/04r_rescoring"


def train_val(runs):
    rows = []
    for path in sorted(glob.glob(f"{runs}/*/*/metrics.json")):
        run = os.path.dirname(path)
        strategy, group = run.split("/")[-2:]
        if group in LEFT_OUT:
            continue
        m = json.load(open(path))
        h = pd.read_csv(f"{run}/history.csv")
        best = h.iloc[m["best_epoch"] - 1]
        rows.append({"strategy": strategy, "group": group, "kept_model": m["kept_model"], "best_epoch": m["best_epoch"],
                     "epochs": m["epochs"], "n_peptides_train": m["n_peptides_train"],
                     "n_peptides_val": m["n_peptides_val"], "train_loss": best["loss"], "val_loss": best["val_loss"],
                     "gap": best["val_loss"] - best["loss"], "test_sa_before": m["sa_median_before"],
                     "test_sa_after": m["sa_median_after"]})
    return pd.DataFrame(rows)


def sa_excess(meta_dir):
    m = pd.read_csv(f"{meta_dir}/meta.tsv", sep="\t")
    m = m[(m["level"] == "psms") & (m["fdr"] == 0.01) & (m["set"] == "expected")
          & (m["baseline"] == "Oktoberfest original (no predictions)") & (m["rescoring"] == "Oktoberfest")]
    p = m.pivot_table(index=["analyzer", "ptm"], columns="strategy", values=["sa_median_data", "sa_median_train"])
    rows = []
    for st in ("best-fit", "mean", "random"):
        d = pd.DataFrame({"rescored_before": p[("sa_median_data", f"initial-{st}")],
                          "rescored_after": p[("sa_median_data", st)],
                          "test_before": p[("sa_median_train", f"initial-{st}")],
                          "test_after": p[("sa_median_train", st)]})
        d["gain_rescored"] = d["rescored_after"] - d["rescored_before"]
        d["gain_test"] = d["test_after"] - d["test_before"]
        d["excess"] = d["gain_rescored"] - d["gain_test"]
        rows.append(d.reset_index().assign(strategy=st))
    return pd.concat(rows, ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="runs/03_finetune_ptms")
    ap.add_argument("--meta", default="rescoring/meta")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    t = train_val(a.runs)
    t.to_csv(f"{OUT}/training_overlap_train_val.csv", index=False)
    print(f"1  train vs val, {len(t)} runs ({(t['kept_model'] != 'trained').sum()} kept the starting model; "
          f"{(t['epochs'] - t['best_epoch'] == 5).sum()} stopped 5 epochs after the best)")
    print(t.groupby("strategy")[["train_loss", "val_loss", "gap"]].median().round(3).to_string())
    print(t.sort_values("gap", ascending=False).head(3)[["strategy", "group", "train_loss", "val_loss", "gap",
                                                         "n_peptides_val"]].round(3).to_string(index=False))

    e = sa_excess(a.meta)
    e.to_csv(f"{OUT}/training_overlap_sa_excess.csv", index=False)
    print(f"\n2  SA gained, rescored PSMs vs test split, {len(e)} models; excess > 0 in {(e['excess'] > 0).mean():.0%}")
    print(e.groupby(["strategy", "analyzer"])[["gain_rescored", "gain_test", "excess"]].median().round(3).to_string())
    print(e.sort_values("excess", ascending=False).head(4)[["strategy", "analyzer", "ptm", "gain_rescored", "gain_test",
                                                            "excess"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
