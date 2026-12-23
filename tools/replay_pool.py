"""The forgetting set and the replay pool (decision 36, revised 2026-11-28), written once, before any replay run.

    python tools/replay_pool.py [--prosit runs/01_base_models/combined] [--rows 50000] [--pool 100000] [--seed 42]

Reads the combined model's processed Prosit-2020 dataset (its config.json pins the sources' commits) and writes:

- reports/forgetting/forgetting_set.parquet, .json: the test spectra forgetting is scored on, chosen exactly as
  tools/score_forgetting.py chooses them (np.sort(default_rng(seed).choice(len(test), rows, replace=False))), with
  their processed row, Hub source and position (the row in that source's test split at the pinned commit), raw file,
  scan number, peptide (the residues' tokens joined; Prosit-2020 has no terminal modifications), precursor charge and
  method; enough to publish and reuse them without this code.
- reports/replay/pool.parquet, .json: the training split in one shuffled order (default_rng(seed).permutation),
  every spectrum whose peptide occurs in the forgetting set dropped (counted in the JSON), the first --pool kept, in
  that order (`order`). A replay run takes the first R x (its training spectra) rows, so the ratios and the cells
  share one draw.

CPU only; no model is loaded.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")  # data only: no GPU
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import dlomix  # noqa: E402
from dlomix.data import load_processed_dataset  # noqa: E402

args = argparse.ArgumentParser()
args.add_argument("--prosit", default="runs/01_base_models/combined")
args.add_argument("--rows", type=int, default=50000, help="the forgetting set's size (score_forgetting.py's --rows)")
args.add_argument("--pool", type=int, default=100000, help="training spectra kept in the replay pool")
args.add_argument("--seed", type=int, default=42)
args.add_argument("--chunk", type=int, default=250000, help="training rows read at a time")
args = args.parse_args()

COLUMNS = ["position", "source", "raw_file", "scan_number", "_parsed_sequence", "precursor_charge_onehot", "method_nbr"]


def table(split, rows):
    t = split.select(rows).select_columns(COLUMNS).to_pandas()
    t.insert(0, "row", rows)
    t["peptide"] = t.pop("_parsed_sequence").map("".join)
    t["precursor_charge"] = t.pop("precursor_charge_onehot").map(lambda v: int(np.argmax(v)) + 1)
    return t


def digest(t):
    return hashlib.sha256("\n".join(f"{s}\t{p}" for s, p in zip(t["source"], t["position"])).encode()).hexdigest()


config = json.loads((Path(args.prosit) / "config.json").read_text())["data"]
dataset = load_processed_dataset(config["processed"])
test, train = dataset.hf_dataset["test"], dataset.hf_dataset["train"]
common = {"prosit": args.prosit, "processed": config["processed"], "sources": config["sources"], "seed": args.seed,
          "dlomix": dlomix.__version__}

# the forgetting set, as score_forgetting.py draws it
rows = np.sort(np.random.default_rng(args.seed).choice(len(test), args.rows, replace=False))
forget = table(test, rows)
peptides = set(forget["peptide"])
out = Path("reports/forgetting")
out.mkdir(parents=True, exist_ok=True)
forget.to_parquet(out / "forgetting_set.parquet", index=False)
(out / "forgetting_set.json").write_text(json.dumps({
    **common, "split": "test", "test_rows": len(test), "rows": len(forget), "peptides": len(peptides),
    "per_source": forget["source"].value_counts().to_dict(), "sha256_source_position": digest(forget),
    "drawn_as": "np.sort(np.random.default_rng(seed).choice(test_rows, rows, replace=False)), score_forgetting.py"},
    indent=2))
print(f"forgetting set: {len(forget):,} spectra, {len(peptides):,} peptides -> {out / 'forgetting_set.parquet'}")

# the replay pool: the training split in one order, forgetting-set peptides dropped
order = np.random.default_rng(args.seed).permutation(len(train))
kept, dropped, scanned = [], [], 0
for start in range(0, len(order), args.chunk):
    t = table(train, order[start:start + args.chunk])
    hit = t["peptide"].isin(peptides).to_numpy()
    free = np.flatnonzero(~hit)
    need = args.pool - sum(map(len, kept))
    if len(free) >= need:  # stop at the row that fills the pool
        t, hit = t.iloc[:free[need - 1] + 1], hit[:free[need - 1] + 1]
    kept.append(t[~hit])
    dropped.append(t[hit])
    scanned += len(t)
    if sum(map(len, kept)) == args.pool:
        break
if sum(map(len, kept)) < args.pool:
    raise SystemExit(f"the training split holds only {sum(map(len, kept)):,} spectra outside the forgetting set")
dropped = pd.concat(dropped)
pool = pd.concat(kept).reset_index(drop=True)
pool.insert(0, "order", np.arange(len(pool)))
assert not pool["peptide"].isin(peptides).any() and pool["row"].is_unique
out = Path("reports/replay")
out.mkdir(parents=True, exist_ok=True)
pool.to_parquet(out / "pool.parquet", index=False)
(out / "pool.json").write_text(json.dumps({
    **common, "split": "train", "train_rows": len(train), "size": len(pool), "scanned": scanned,
    "dropped_spectra": len(dropped), "dropped_peptides": int(dropped["peptide"].nunique()),
    "peptides": int(pool["peptide"].nunique()),
    "per_source": pool["source"].value_counts().to_dict(), "sha256_source_position": digest(pool),
    "forgetting_set_sha256": json.loads((Path("reports/forgetting") / "forgetting_set.json").read_text())[
        "sha256_source_position"],
    "drawn_as": "np.random.default_rng(seed).permutation(train_rows) in order, forgetting-set peptides dropped, the "
                "first size kept; a replay run takes the first R x n_train rows (order)"}, indent=2))
print(f"replay pool: {len(pool):,} spectra ({pool['peptide'].nunique():,} peptides) from the first {scanned:,} of the "
      f"shuffled training split; {len(dropped):,} spectra of {dropped['peptide'].nunique():,} forgetting-set peptides "
      "dropped")
