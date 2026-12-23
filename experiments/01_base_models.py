"""Experiment 1: Prosit intensity base models on Prosit-2020 HCD, CID, or both.

    python experiments/01_base_models.py --data hcd|cid|combined [--rehearsal] [--push]
    python experiments/01_base_models.py --data hcd --finish [--push]   # a run stopped by hand
    python experiments/01_base_models.py --data hcd --trial NAME [--dropout R] [--batch-size B] [--max-epochs N]
    python experiments/01_base_models.py --data combined --promote NAME [--push]   # a trial becomes the design run

The combined model gets a fragmentation-method one-hot ([CID, HCD]) as metadata.
Writes runs/01_base_models/<data>/ (see README.md, "Outputs"); a finished run is
skipped unless --force. --finish completes a run that was stopped before early stopping
ended it: its best checkpoint (the weights early stopping restores) goes through the same
test and store steps as a finished run, with the run's own configuration, logged to the
same W&B run, and pushed with --push. --trial is a run outside the design (docs/reruns.md, "Trials"):
it changes the dropout rate, the batch size or the number of epochs, and writes to runs/01_base_models-trials/NAME;
it is never pushed. --promote makes a finished trial that trained exactly CONFIG's setup the design run
(docs/decisions.md, 25): the folder moves to runs/01_base_models/<data>, config.json records the promotion, and
--push pushes its pipeline; its W&B run stays in the trials project.
"""

import argparse
import os
import platform
import sys


def load_env(path=".env"):
    """KEY=VALUE lines of .env into the environment; variables already set win."""
    if os.path.exists(path):
        for line in open(path):
            key, sep, value = line.strip().partition("=")
            if sep and not key.startswith("#"):
                os.environ.setdefault(key.strip(), value.strip().strip("'\""))


def select_gpu():
    """Make exactly one GPU visible (--gpu or GPU in .env, 0-3), before TensorFlow loads."""
    early = argparse.ArgumentParser(add_help=False)
    early.add_argument("--gpu", default=os.environ.get("GPU"))
    gpu = early.parse_known_args()[0].gpu
    if gpu is not None:
        if gpu not in {"0", "1", "2", "3"}:
            sys.exit(f"--gpu / GPU must be one of 0-3, got {gpu!r}")
        os.environ["CUDA_VISIBLE_DEVICES"] = gpu
    elif platform.system() == "Linux":
        sys.exit("Set the GPU to use: --gpu N or GPU=N in .env (0-3)")


load_env()  # WANDB_API_KEY, HF_TOKEN, HF_HOME, GPU; see .env.example
select_gpu()

import hashlib
import json
import math
import time
from pathlib import Path

import dlomix  # noqa: E402  (after select_gpu; before keras: sets KERAS_BACKEND)
import keras
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import tensorflow as tf
import wandb
from datasets import DatasetDict, concatenate_datasets, load_dataset
from huggingface_hub import HfApi
from wandb.integration.keras import WandbMetricsLogger

from dlomix.data import FragmentIonIntensityDataset, load_processed_dataset
from dlomix.callbacks import CyclicLR
from dlomix.losses import masked_pearson_correlation_distance, masked_spectral_distance
from dlomix.models import PrositIntensityPredictor
from dlomix.pipelines import InferencePipeline
from dlomix.reports import evaluate_intensity, score_intensity_predictions

SOURCES = {"hcd": "Wilhelmlab/Prosit-2020-HCD", "cid": "Wilhelmlab/Prosit-2020-CID"}
KOINA = {  # Koina predictions, row-aligned with each source's test split (docs/data.md)
    "Wilhelmlab/Prosit-2020-HCD": "koina_preds_hcd_ce_updated.parquet",
    "Wilhelmlab/Prosit-2020-CID": "koina_preds_cid.parquet",
}
CONFIG = {
    "data": {
        "max_seq_len": 30,
        "with_termini": True,
        "exclude_raw_files": [],  # every Prosit-2020 row, also the unlabelled TMT pools (decision 24)
        "seed": 42,
    },
    # as the published Prosit 2020 models: model.yml and config.yml shipped with their
    # weights (figshare 12936947, prosit_non_tryptic_fragmentation.zip); docs/decisions.md
    # (dropout 0.3 there; 0.1 here, applied in fit: docs/decisions.md, 25)
    "model": {"embedding_output_dim": 32, "recurrent_layers_sizes": [256, 512],
              "regressor_layer_size": 512, "dropout_rate": 0.1},
    "train": {
        # one setup for CID, HCD and combined (docs/decisions.md, 25)
        "batch_size": 512,
        "learning_rate": 1e-4,  # Adam's initial rate; CyclicLR sets it from the first batch
        # exp_range cycles between min_lr and a peak that decays by decay_per_cycle each
        # cycle; a half cycle (ramp up or down) lasts half_cycle_epochs epochs
        "cyclic_lr": {"min_lr": 1e-5, "max_lr": 1e-3, "half_cycle_epochs": 4, "decay_per_cycle": 0.95},
        # published: patience 64; 24 = three 8-epoch learning-rate cycles (docs/decisions.md)
        "early_stopping": {"monitor": "val_loss", "min_delta": 0.0, "patience": 24},
        "max_epochs": 1000,
        "wandb_log_freq": 100,  # batches
        "verbose": 1,  # 1: Keras progress bar; 2: one line per epoch (cleaner in a log file)
    },
}
REHEARSAL = {"rows": {"train": 5_000, "val": 1_000, "test": 1_000}, "max_epochs": 1}
DLOMIX_VERSION = "0.4.0"  # real runs refuse any other version; also the W&B project suffix and the Hub tag
WANDB_PROJECT = f"dlomix-base-models-v{DLOMIX_VERSION}"
SEQ, LABEL, CE, CHARGE, METHOD = (
    "modified_sequence", "intensities_raw", "collision_energy_aligned_normed",
    "precursor_charge_onehot", "method_onehot",
)
KEEP = ["position", "source", "raw_file", "scan_number", "method_nbr"]


def processed_dataset(name, key, build):
    """The processed dataset for `key`: loaded from PROCESSED_DIR if saved, else built
    by `build()` and saved. `key` holds everything that shapes the processed data, so a
    changed setting gets its own folder; key.json is written last and marks a complete save."""
    digest = hashlib.sha256(json.dumps(key, sort_keys=True, default=str).encode()).hexdigest()[:12]
    path = Path(os.environ.get("PROCESSED_DIR", "processed")) / f"{name}-{digest}"
    if (path / "key.json").exists():
        print(f"loading the processed dataset from {path}")
        return load_processed_dataset(str(path)), str(path)
    dataset = build()
    dataset.save_to_disk(str(path), overwrite=True)
    (path / "key.json").write_text(json.dumps(key, indent=2, default=str))
    return dataset, str(path)


def load_source(repo, revision, cfg, rows=None):
    # rehearsal: only the first shard of each split, so nothing big is downloaded
    files = {s: f"data/{s}-00000-*.parquet" for s in ("train", "val", "test")} if rows else None
    ds = load_dataset(repo, revision=revision, data_files=files,
                      verification_mode="no_checks" if rows else None)  # shard != card sizes
    out = {}
    for split in ("train", "val", "test"):
        d = ds[split].add_column("position", np.arange(len(ds[split])))  # row in the Hub split
        d = d.filter(lambda b: [not any(p in f for p in cfg["exclude_raw_files"]) for f in b["raw_file"]],
                     batched=True, num_proc=cfg["num_proc"])
        if rows:
            d = d.shuffle(seed=cfg["seed"]).select(range(min(rows[split], len(d)))).sort("position")
        d = d.map(lambda b: {"source": [repo] * len(b[SEQ]),
                             METHOD: [[float(m == 1), float(m == 2)] for m in b["method_nbr"]]},
                  batched=True, num_proc=cfg["num_proc"])
        out[split] = d.select_columns([SEQ, LABEL, CE, CHARGE, METHOD, *KEEP])
    return out


def test_and_store(model, dataset, cfg, run_dir, name, args, run, metrics):
    """The end of a run: test as Prosit does (and Koina), then store everything and push."""
    # 4. test: post-processed as Prosit does, then the spectral angle per spectrum
    test = evaluate_intensity(model, dataset, columns=KEEP)
    if args.koina_dir:  # Koina's predictions, joined by row position and scored the same way
        koina = np.full((len(test), len(test["intensities_pred"][0])), np.nan)
        for repo, file in KOINA.items():
            rows = (test["source"] == repo).to_numpy()
            if rows.any():
                table = pq.read_table(Path(args.koina_dir) / file, columns=["koina_preds"]).column(0)
                koina[rows] = table.take(test.loc[rows, "position"].to_numpy()).to_pylist()
        test["spectral_angle_koina"] = score_intensity_predictions(koina, dataset, columns=[])["spectral_angle"]

    # 5. store
    metrics["epochs"] = len(pd.read_csv(run_dir / "history.csv"))
    for repo, part in test.groupby("source"):
        key = repo.split("-")[-1].lower()
        metrics[f"sa_median_{key}"] = float(part["spectral_angle"].median())
        if "spectral_angle_koina" in part:
            metrics[f"sa_median_koina_{key}"] = float(part["spectral_angle_koina"].median())
    test.drop(columns=[LABEL]).to_parquet(run_dir / "predictions.parquet")  # labels: Hub, by position
    pipeline = InferencePipeline.from_model_and_dataset(model, dataset)
    pipeline.save(str(run_dir / "pipeline"), overwrite=True)  # new run, or --force
    if args.push:
        metrics["hub_repo"] = push(pipeline, f"{args.push}/dlomix-prosit-intensity-{name}")
    cfg["model_config"] = {k: v for k, v in model.get_config().items() if k != "alphabet"}
    cfg["environment"] = {"dlomix": dlomix.__version__, "tensorflow": tf.__version__,
                          "keras": keras.__version__, "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
                          "gpus": [tf.config.experimental.get_device_details(g).get("device_name") for g in tf.config.list_physical_devices("GPU")],
                          "host": platform.node(), "wandb_run": run.url}
    (run_dir / "config.json").write_text(json.dumps(cfg, indent=2, default=str))
    (run_dir / "metrics.json").write_text(json.dumps(metrics, indent=2))
    run.summary.update(metrics)
    run.finish()
    print(json.dumps(metrics, indent=2))


def push(pipeline, repo_id):
    """The inference bundle to the private repo's main, the commit tagged with the dlomix version."""
    pipeline.push_to_hub(repo_id, private=True)  # main; each dlomix version keeps its tag
    api, tag = HfApi(), f"v{DLOMIX_VERSION}"
    if any(t.name == tag for t in api.list_repo_refs(repo_id).tags):
        api.delete_tag(repo_id, tag=tag)  # a rerun: the tag moves to the new commit
    api.create_tag(repo_id, tag=tag)
    return repo_id


def promote(args):
    """A finished trial becomes the design run of its dataset (docs/decisions.md, 25), when it trained exactly
    CONFIG's setup on the design's data: its folder moves, config.json records the promotion, --push pushes."""
    suffix = "-rehearsal" if args.rehearsal else ""
    trial_dir = Path("runs/01_base_models-trials") / (args.promote + suffix)
    run_dir = Path("runs/01_base_models") / (args.data + suffix)
    if not (trial_dir / "metrics.json").exists():
        sys.exit(f"{trial_dir} has no metrics.json: not a finished trial")
    if run_dir.exists():
        sys.exit(f"{run_dir} exists: move it aside first (runs/01_base_models-superseded/, docs/reruns.md)")
    cfg = json.loads((trial_dir / "config.json").read_text())
    train, want = cfg["train"], CONFIG["train"]
    used = {"data": cfg["trial"]["data"], "model": cfg["model"], "exclude_raw_files": cfg["data"]["exclude_raw_files"],
            "batch_size": train["batch_size"], "learning_rate": train["learning_rate"],
            "min_lr": train["cyclic_lr_resolved"]["base_lr"], "max_lr": train["cyclic_lr_resolved"]["max_lr"],
            **{k: train["cyclic_lr"][k] for k in ("half_cycle_epochs", "decay_per_cycle")},
            "early_stopping": train["early_stopping"], "max_epochs": train["max_epochs"], "snapshots": train["snapshots"]}
    design = {"data": args.data, "model": CONFIG["model"], "exclude_raw_files": CONFIG["data"]["exclude_raw_files"],
              "batch_size": want["batch_size"], "learning_rate": want["learning_rate"],
              "min_lr": want["cyclic_lr"]["min_lr"], "max_lr": want["cyclic_lr"]["max_lr"],
              **{k: want["cyclic_lr"][k] for k in ("half_cycle_epochs", "decay_per_cycle")},
              "early_stopping": want["early_stopping"], "max_epochs": REHEARSAL["max_epochs"] if args.rehearsal
              else want["max_epochs"], "snapshots": False}
    differ = [f"{k}: trial {used[k]!r}, design {design[k]!r}" for k in design if used[k] != design[k]]
    if differ:
        sys.exit("the trial did not train the design's setup:\n  " + "\n  ".join(differ))
    metrics = json.loads((trial_dir / "metrics.json").read_text())
    if not args.rehearsal and metrics["epochs"] >= train["max_epochs"]:
        sys.exit(f"{trial_dir} ran to max_epochs: early stopping did not end it")
    run_dir.parent.mkdir(parents=True, exist_ok=True)
    trial_dir.rename(run_dir)
    cfg["promoted"] = {"from": str(trial_dir), "date": time.strftime("%Y-%m-%d"), "decision": 25,
                       "wandb_project": WANDB_PROJECT + "-trials" + suffix}
    (run_dir / "config.json").write_text(json.dumps(cfg, indent=2, default=str))
    if args.push:
        pipeline = InferencePipeline.load(str(run_dir / "pipeline"))
        metrics["hub_repo"] = push(pipeline, f"{args.push}/dlomix-prosit-intensity-{args.data}{suffix}")
        (run_dir / "metrics.json").write_text(json.dumps(metrics, indent=2))
    print(f"{trial_dir} promoted to {run_dir}" + (f", pushed to {metrics['hub_repo']}" if args.push else ""))


def finish(run_dir, name, args):
    """A run stopped before early stopping ended it: its best checkpoint through test_and_store, with
    the run's own configuration (as it started, not the script's current one), in its own W&B run.
    The checkpoint is the epoch with the lowest val loss, the weights early stopping restores."""
    if not (run_dir / "checkpoint.keras").exists() or not (run_dir / "history.csv").exists():
        sys.exit(f"{run_dir} has no checkpoint.keras and history.csv to finish from")
    wandb_run = (run_dir / "wandb" / "latest-run").resolve()  # e.g. run-20261007_101500-<id>
    run_id = wandb_run.name.split("-")[-1]
    project = WANDB_PROJECT + ("-trials" if args.trial else "") + ("-rehearsal" if args.rehearsal else "")
    if (run_dir / "config.json").exists():  # written when training started (since 2026-10-09)
        cfg = json.loads((run_dir / "config.json").read_text())
    elif (wandb_run / "files" / "config.yaml").exists():  # W&B's copy, made when the run started
        import yaml
        cfg = {k: v["value"] for k, v in yaml.safe_load((wandb_run / "files" / "config.yaml").read_text()).items()
               if k != "_wandb"}
    else:  # the same copy, from the W&B server
        api = wandb.Api()
        cfg = dict(api.run(f"{api.default_entity}/{project}/{run_id}").config)
    cfg["train"]["snapshots"] = (run_dir / "snapshots").is_dir()
    dataset = load_processed_dataset(cfg["data"]["processed"])
    dataset.batch_size = cfg["train"]["batch_size"]
    model = keras.models.load_model(run_dir / "checkpoint.keras", compile=False)
    history = pd.read_csv(run_dir / "history.csv")
    run = wandb.init(project=project, id=run_id, resume="allow", dir=run_dir)
    metrics = {"train_seconds": None,  # not measured: the run was stopped
               "finished_from_checkpoint": {"epochs_run": len(history),
                                            "best_epoch": int(history["val_loss"].idxmin()) + 1,
                                            "best_val_loss": float(history["val_loss"].min())}}
    test_and_store(model, dataset, cfg, run_dir, name, args, run, metrics)


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--data", choices=["hcd", "cid", "combined"], required=True)
    args.add_argument("--rehearsal", action="store_true", help="small subsets, 1 epoch")
    args.add_argument("--push", metavar="HUB_USER", help="push the inference bundle (private) to HUB_USER/...")
    args.add_argument("--koina-dir", default=os.environ.get("KOINA_DIR"))
    args.add_argument("--force", action="store_true")
    args.add_argument("--snapshots", action="store_true",
                      help="save the weights at each learning-rate minimum, for tools/average_snapshots.py")
    args.add_argument("--finish", action="store_true",
                      help="complete a run stopped by hand from its best checkpoint (test, store, --push)")
    args.add_argument("--trial", metavar="NAME", help="a run outside the design, in runs/01_base_models-trials/NAME, "
                      "with any of --dropout, --batch-size, --max-epochs")
    args.add_argument("--promote", metavar="NAME", help="make the finished trial NAME this dataset's design run")
    args.add_argument("--dropout", type=float, help="--trial: the dropout rate")
    args.add_argument("--batch-size", type=int, help="--trial: the batch size")
    args.add_argument("--max-epochs", type=int, help="--trial: stop after this many epochs")
    args.add_argument("--gpu", help="GPU index 0-3 (or GPU in .env); handled by select_gpu")
    args = args.parse_args()
    changes = {"dropout": args.dropout, "batch_size": args.batch_size, "max_epochs": args.max_epochs}
    if args.push and args.trial or not args.trial and any(v is not None for v in changes.values()):
        sys.exit("--dropout, --batch-size and --max-epochs need --trial NAME; a trial is not pushed")
    # real runs: the released wheel, not an editable checkout (both report the version)
    if not args.rehearsal and (dlomix.__version__ != DLOMIX_VERSION or "site-packages" not in dlomix.__file__):
        sys.exit(f"real runs need dlomix {DLOMIX_VERSION} installed from PyPI; "
                 f"found {dlomix.__version__} at {dlomix.__file__}")
    if platform.system() == "Linux" and len(tf.config.list_physical_devices("GPU")) != 1:
        sys.exit(f"expected exactly one visible GPU, CUDA_VISIBLE_DEVICES={os.environ.get('CUDA_VISIBLE_DEVICES')}")

    if args.promote:
        return promote(args)
    name = (args.trial or args.data) + ("-rehearsal" if args.rehearsal else "")
    run_dir = Path("runs/01_base_models" + ("-trials" if args.trial else "")) / name
    if (run_dir / "metrics.json").exists() and not args.force:
        print(f"{run_dir} is done; --force to rerun")
        return
    run_dir.mkdir(parents=True, exist_ok=True)
    if platform.system() == "Darwin":  # Apple GPU: standard GRU is slow there (dlomix README)
        tf.config.set_visible_devices([], "GPU")
    if args.finish:
        return finish(run_dir, name, args)

    cfg = json.loads(json.dumps(CONFIG))
    cfg["data"]["num_proc"] = min(8, os.cpu_count())
    cfg["train"]["batch_size"] = args.batch_size or cfg["train"]["batch_size"]
    if args.trial:  # outside the design: the changes are recorded with the run
        cfg["trial"] = {"name": args.trial, "data": args.data, **changes}
        cfg["model"]["dropout_rate"] = cfg["model"]["dropout_rate"] if args.dropout is None else args.dropout
        cfg["train"]["max_epochs"] = args.max_epochs or cfg["train"]["max_epochs"]
    if args.rehearsal:
        cfg["train"]["max_epochs"] = REHEARSAL["max_epochs"]
    repos = list(SOURCES.values()) if args.data == "combined" else [SOURCES[args.data]]
    cfg["data"]["sources"] = {r: HfApi().dataset_info(r).sha for r in repos}  # pinned revisions
    features = [CE, CHARGE] + ([METHOD] if args.data == "combined" else [])
    cfg["data"]["features"] = features
    keras.utils.set_random_seed(cfg["data"]["seed"])

    # 1. data: processed once, then reloaded from PROCESSED_DIR by later runs
    rows = REHEARSAL["rows"] if args.rehearsal else None

    def build():
        parts = [load_source(r, sha, cfg["data"], rows) for r, sha in cfg["data"]["sources"].items()]
        splits = DatasetDict({s: concatenate_datasets([p[s].cast(parts[0][s].features) for p in parts])
                              for s in ("train", "val", "test")})
        return FragmentIonIntensityDataset(
            data_source=splits, data_format="hf", sequence_column=SEQ, label_column=LABEL,
            model_features=features, dataset_columns_to_keep=KEEP,
            max_seq_len=cfg["data"]["max_seq_len"], with_termini=cfg["data"]["with_termini"],
            batch_size=cfg["train"]["batch_size"], shuffle=True, num_proc=cfg["data"]["num_proc"],
        )

    key = {k: cfg["data"][k] for k in ("sources", "exclude_raw_files", "features",
                                        "max_seq_len", "with_termini", "seed")}
    dataset, cfg["data"]["processed"] = processed_dataset(
        f"01-{args.data}", {**key, "rows": rows, "dlomix": dlomix.__version__}, build)
    dataset.batch_size = cfg["train"]["batch_size"]  # batching only; not part of the key
    # CyclicLR counts batches: convert the half cycle from epochs, and the per-cycle decay
    # into exp_range's per-batch gamma
    clr = cfg["train"]["cyclic_lr"]
    steps_per_epoch = math.ceil(len(dataset.hf_dataset["train"]) / cfg["train"]["batch_size"])
    step_size = clr["half_cycle_epochs"] * steps_per_epoch
    cfg["train"]["cyclic_lr_resolved"] = {
        "base_lr": clr["min_lr"], "max_lr": clr["max_lr"], "step_size": step_size,
        "mode": "exp_range", "gamma": clr["decay_per_cycle"] ** (1 / (2 * step_size))}
    cfg["data"]["rows"] = {s: len(dataset.hf_dataset[s]) for s in dataset.hf_dataset}

    # 2. model
    model = PrositIntensityPredictor.from_dataset(dataset, **cfg["model"])
    model.compile(optimizer=keras.optimizers.Adam(cfg["train"]["learning_rate"]),
                  loss=masked_spectral_distance,
                  metrics=["mse", masked_pearson_correlation_distance])

    # 3. train
    cfg["train"]["snapshots"] = args.snapshots
    run = wandb.init(project=WANDB_PROJECT + ("-trials" if args.trial else "") + ("-rehearsal" if args.rehearsal else ""),
                     name=name, config=cfg, dir=run_dir)
    # the configuration as the run starts: --finish uses it if the run is stopped by hand
    (run_dir / "config.json").write_text(json.dumps(cfg, indent=2, default=str))
    callbacks = [
        CyclicLR(**cfg["train"]["cyclic_lr_resolved"]),
        keras.callbacks.EarlyStopping(**cfg["train"]["early_stopping"], restore_best_weights=True),
        keras.callbacks.ModelCheckpoint(run_dir / "checkpoint.keras", monitor="val_loss",
                                        save_best_only=True),  # best model so far, if a run dies
        keras.callbacks.CSVLogger(run_dir / "history.csv"),
        WandbMetricsLogger(log_freq=cfg["train"]["wandb_log_freq"]),
    ]
    if args.snapshots:  # prototype of weight averaging over the cycles (PLAN_0.3.2.md)
        cycle = 2 * cfg["train"]["cyclic_lr"]["half_cycle_epochs"]  # the rate is at its minimum
        (run_dir / "snapshots").mkdir(exist_ok=True)                 # after every full cycle
        callbacks.append(keras.callbacks.LambdaCallback(on_epoch_end=lambda epoch, logs: (
            model.save_weights(run_dir / "snapshots" / f"epoch_{epoch + 1:04d}.weights.h5")
            if (epoch + 1) % cycle == 0 else None)))
    start = time.perf_counter()
    model.fit(
        dataset.tensor_train_data, validation_data=dataset.tensor_val_data,
        epochs=cfg["train"]["max_epochs"], verbose=cfg["train"]["verbose"],
        callbacks=callbacks,
    )
    train_seconds = time.perf_counter() - start
    test_and_store(model, dataset, cfg, run_dir, name, args, run, {"train_seconds": train_seconds})


if __name__ == "__main__":
    main()
