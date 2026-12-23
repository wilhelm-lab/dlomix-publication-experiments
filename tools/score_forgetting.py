"""Forgetting: every PTM group's (or size's) fine-tuned model scored on unmodified Prosit-2020 test spectra, next to the base.

    python tools/score_forgetting.py runs/03_finetune_ptms [runs/03_finetune_ptms_train_new_tokens_only ...]
        [--strategies best-fit,mean,random] [--prosit runs/01_base_models/combined] [--rows 50000] --gpu N
    python tools/score_forgetting.py runs/02_finetune_cit-noq runs/02_finetune_cit-noq_train_new_tokens_only --gpu N

Each folder is an experiment-3 folder (experiment 3, a tagged trial, or its --train new_tokens runs):
<folder>/<strategy>/<group>/pipeline/model.keras is the group's selected model (the fine-tuned one, or the
starting model when it won the selection). A fixed random subset of --rows test spectra (seed 42) of the
combined run's processed Prosit-2020 dataset is scored by the base model and by every group model, as experiment 3
scores (Prosit post-processing, spectral angle per spectrum). A group model's alphabet is the base's plus its PTM
token, and known tokens keep their index, so the processed Prosit-2020 inputs fit it unchanged. Refuses a folder
whose runs were trained from another base model (sha256 of model.keras, as recorded in each run's config.json).
Writes reports/forgetting/<folder name>.csv (one row per strategy and group: median SA, the drop from the base,
per source HCD/CID; plus the base's row) and <folder name>.json (settings: the processed dataset, rows, seed, base).

An experiment-2 folder (experiment 2A, decision 27: <folder>/<strategy>/n<size>/metrics.json) gives one row per
strategy and size instead (columns size, n_train, selected, model; the base's row has size "base"): the size's
selected model, <size>/<rate>/pipeline/model.keras, or its starting model (initial.keras, per size for best-fit
with --proportional, else the strategy's) when `selected` is "initial". A missing model stops the scoring.
A run trained with `trainable` new_tokens (either experiment) must score exactly the base's median SA: the script
stops otherwise (only the new tokens' rows changed, and the Prosit-2020 peptides carry none of them).

For checks outside the design's files (X-C3: is 50,000 spectra enough?), with the defaults unchanged:
--rows all scores every test spectrum; --only RUN_DIR ... keeps those runs' rows only (a folder with none of them
is refused); --out DIR writes there instead of reports/forgetting; --spectra also writes <folder name>.spectra.parquet,
one row per scored spectrum in the processed split's order (`row`, `position`, `source`) and one spectral-angle
column per model (`base`, then `<strategy>/<size or group>`).

    python tools/score_forgetting.py runs/02_finetune_cit-noq --only runs/02_finetune_cit-noq/best-fit/n100 \
        --rows all --spectra --out reports/forgetting_all_spectra --gpu N
"""

import argparse
import hashlib
import json
import os
import platform
import sys
from pathlib import Path

args = argparse.ArgumentParser()
args.add_argument("folders", nargs="+", help="experiment-3 folders, e.g. runs/03_finetune_ptms")
args.add_argument("--strategies", default="best-fit,mean,random")
args.add_argument("--prosit", default="runs/01_base_models/combined", help="experiment 1's run: base model and data")
args.add_argument("--rows", default="50000", help="test spectra to score, or 'all'")
args.add_argument("--seed", type=int, default=42)
args.add_argument("--gpu", help="GPU index (sets CUDA_VISIBLE_DEVICES)")
args.add_argument("--only", nargs="+", help="run folders to score (e.g. runs/02_finetune_phospho/random/n1000); default all")
args.add_argument("--out", default="reports/forgetting")
args.add_argument("--spectra", action="store_true", help="also write each spectrum's spectral angle per model")
args = args.parse_args()
if args.gpu is not None:
    os.environ["CUDA_VISIBLE_DEVICES"] = args.gpu
elif platform.system() == "Linux":
    sys.exit("give the GPU to use: --gpu N")

import dlomix  # noqa: E402  (after the GPU choice; sets KERAS_BACKEND)
import keras  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import tensorflow as tf  # noqa: E402

from dlomix.data import load_processed_dataset  # noqa: E402
from dlomix.reports import evaluate_intensity  # noqa: E402

if platform.system() == "Darwin":  # Apple GPU: standard GRU is slow there (dlomix README)
    tf.config.set_visible_devices([], "GPU")


def medians(test):
    row = {"sa_median": float(test["spectral_angle"].median())}
    for repo, part in test.groupby("source"):
        row[f"sa_median_{repo.split('-')[-1].lower()}"] = float(part["spectral_angle"].median())
    return row


prosit = Path(args.prosit)
base_path = prosit / "pipeline" / "model.keras"
base_sha = hashlib.sha256(base_path.read_bytes()).hexdigest()
processed = json.loads((prosit / "config.json").read_text())["data"]["processed"]
dataset = load_processed_dataset(processed)
dataset.batch_size = 1024  # batching only
test = dataset.hf_dataset["test"]
n_rows = len(test) if args.rows == "all" else min(int(args.rows), len(test))
rows = np.sort(np.random.default_rng(args.seed).choice(len(test), n_rows, replace=False))
only = None if args.only is None else {Path(p).resolve() for p in args.only}
for folder in map(Path, args.folders):
    if only is not None and not any(folder.resolve() in p.parents for p in only):
        sys.exit(f"--only names no run in {folder}")
if only is not None and (stray := [p for p in only if not any(Path(f).resolve() in p.parents for f in args.folders)]):
    sys.exit(f"--only names runs outside the folders given: {', '.join(map(str, stray))}")
dataset.hf_dataset["test"] = test.select(rows)
COLUMNS = ["position", "source"]
scores = evaluate_intensity(keras.models.load_model(base_path, compile=False), dataset, columns=COLUMNS)
spectra = scores[COLUMNS].assign(row=rows, base=scores["spectral_angle"].to_numpy())[["row", *COLUMNS, "base"]]
base = medians(scores)
del scores
print(f"base {base_path}: median SA {base['sa_median']:.4f} on {len(rows):,} Prosit-2020 test spectra")

def selected(run_dir):
    return only is None or run_dir.resolve() in only


def scored(path, run_dir, spectra, name):
    """Median SA of the model at `path` on the subset; refused if `run_dir` trained from another base."""
    config = json.loads((run_dir / "config.json").read_text())
    if config["base"]["model_sha256"] != base_sha:
        sys.exit(f"{run_dir} was trained from another base model ({config['base']['model_sha256'][:12]}), not "
                 f"{base_path} ({base_sha[:12]}): give that run with --prosit")
    if not path.exists():
        sys.exit(f"{run_dir}: its selected model {path} is missing")
    scores = evaluate_intensity(keras.models.load_model(path, compile=False), dataset, columns=COLUMNS)
    if args.spectra:
        spectra[name] = scores["spectral_angle"].to_numpy()
    row = medians(scores)
    drop = base["sa_median"] - row["sa_median"]
    if config["train"]["trainable"] == "new_tokens" and drop != 0.0:
        sys.exit(f"{run_dir} trained only the new tokens' rows, yet its median SA on Prosit-2020 moved by {-drop:+.6f}")
    return {**row, "sa_median_drop": drop}


def finetune_sizes(folder, strategy, spectra):
    """Experiment-2 rows: each finished size's selected model."""
    rows = []
    for done in (folder / strategy).glob("[np]*/metrics.json"):  # p<K>: sizes in peptides (decision 30)
        m, run_dir = json.loads(done.read_text()), done.parent
        if not selected(run_dir):
            continue
        if m["selected"] == "initial":
            path = run_dir / "initial.keras" if (run_dir / "initial.keras").exists() else folder / strategy / "initial.keras"
        else:
            path = run_dir / m["selected"] / "pipeline" / "model.keras"
        rows.append({"strategy": strategy, "size": run_dir.name[1:], "n_train": m["n_train"],
                     "n_peptides": m.get("n_peptides"), "selected": m["selected"],
                     "model": str(path), **scored(path, run_dir, spectra, f"{strategy}/{run_dir.name[1:]}")})
        print(f"{folder.name} {strategy} {run_dir.name}: {rows[-1]['sa_median']:.4f} (drop {rows[-1]['sa_median_drop']:+.4f})")
    return sorted(rows, key=lambda r: r["n_train"])


out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)
def write_spectra(folder, table):
    if args.spectra:
        table.to_parquet(out / f"{folder.name}.spectra.parquet", index=False)
        print(f"wrote {out / folder.name}.spectra.parquet")


for folder in map(Path, args.folders):
    table = spectra.copy()
    if any(folder.glob("*/[np]*/metrics.json")):  # experiment 2 (and its validation trials)
        result = [{"strategy": None, "size": "base", "n_train": None, "selected": None, "model": str(base_path), **base,
                   "sa_median_drop": 0.0}]
        for strategy in args.strategies.split(","):
            result += finetune_sizes(folder, strategy, table)
        pd.DataFrame(result).to_csv(out / f"{folder.name}.csv", index=False)
        (out / f"{folder.name}.json").write_text(json.dumps(
            {"folder": str(folder), "strategies": args.strategies.split(","), "prosit": str(prosit), "processed": processed,
             "rows": len(rows), "seed": args.seed, "base_model": str(base_path), "base_sha256": base_sha,
             **({"only": args.only} if args.only else {}), "dlomix": dlomix.__version__, "tensorflow": tf.__version__}, indent=2))
        print(f"wrote {out / folder.name}.csv")
        write_spectra(folder, table)
        continue
    result = [{"strategy": None, "group": None, "ptm": "base", "selected": None, **base, "sa_median_drop": 0.0}]
    for strategy in args.strategies.split(","):
        for done in sorted((folder / strategy).glob("*/metrics.json")):
            m = json.loads(done.read_text())
            if m.get("status") != "done" or not selected(done.parent):
                continue
            row = scored(done.parent / "pipeline" / "model.keras", done.parent, table, f"{strategy}/{done.parent.name}")
            result.append({"strategy": strategy, "group": done.parent.name, "ptm": m["ptm"], "selected": m["selected"],
                           **row})
            print(f"{folder.name} {strategy} {m['ptm']}: {row['sa_median']:.4f} (drop {result[-1]['sa_median_drop']:+.4f})")
    pd.DataFrame(result).to_csv(out / f"{folder.name}.csv", index=False)
    (out / f"{folder.name}.json").write_text(json.dumps(
        {"folder": str(folder), "strategies": args.strategies.split(","), "prosit": str(prosit), "processed": processed,
         "rows": len(rows), "seed": args.seed, "base_model": str(base_path), "base_sha256": base_sha,
         **({"only": args.only} if args.only else {}), "dlomix": dlomix.__version__, "tensorflow": tf.__version__}, indent=2))
    print(f"wrote {out / folder.name}.csv")
    write_spectra(folder, table)
