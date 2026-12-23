"""Experiment 3: fine-tune the combined base model once per PTM of the ptms holdout.

    python experiments/03_finetune_ptms.py --list                         # groups and sizes
    python experiments/03_finetune_ptms.py --ptm "R[UNIMOD:36]" --strategy best-fit
    python experiments/03_finetune_ptms.py --ptm all --strategy best-fit|mean|random
        [--base PATH_OR_HUB_ID[@REVISION]] [--train all|embedding|new_tokens] [--learning-rate 1e-3]
        [--start-from DIR] [--tag NAME] [--rehearsal] [--seed N] [--dropout RATE]

A PTM group holds the peptides of the ptms holdout whose only token unseen by the base
model is that PTM (docs/decisions.md), split sequence-unique (70/10/20 by peptide): one
config of the Hub dataset made by tools/create_ptm_groups.py, read at a pinned commit;
each row's only unseen token is checked against the base model used. Every group's
dataset is processed before any training. Per group, the base vocabulary is extended with
the PTM token (--strategy: dlomix's adapt_pretrained_model; best-fit searches a seeded
sample of the group's train split), saved as initial.keras ("before"), and fine-tuned on
the train split at one learning rate ("after"; val checked every pass, early stopping).
The starting model is kept (`selected`) if no epoch beats its val loss. The unexpanded base
model is scored on the same test spectra as a reference. --ptm takes one token, several
separated by commas, or all.

--train says what learns: all weights (the default), only the token embeddings (embedding),
or only the PTM token's row of the embedding, 32 numbers (new_tokens: "experiment 3, new
tokens only", decision 19). With new_tokens every other weight stays the base model's, so
predictions for peptides without the PTM cannot change; it trains with its own settings
(NEW_TOKENS_ONLY) and writes to its own folder. --start-from DIR copies each group's starting
model from another run of this script made with the same base model and alphabet (refused
otherwise), so two runs differ by the training alone.
Outputs: runs/03_finetune_ptms/<strategy>/<ptm>/ (new_tokens:
runs/03_finetune_ptms_train_new_tokens_only/, plus new_token_rows.json, the trained row);
finished groups are skipped, and a folder refuses runs with another base or training
settings (--tag NAME: another folder). Trials only (--tag or --rehearsal): --seed N another training seed
(batch order, dropout masks, the best-fit sample; the data keep CONFIG["data"]["seed"]), --dropout RATE the
dropout while fine-tuning (decision 26).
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
import re
import shutil
import time
from pathlib import Path

import dlomix  # noqa: E402  (after select_gpu; before keras: sets KERAS_BACKEND)
import keras
import numpy as np
import pandas as pd
import tensorflow as tf
import wandb
from datasets import get_dataset_config_names, load_dataset
from huggingface_hub import HfApi, hf_hub_download
from wandb.integration.keras import WandbMetricsLogger

from dlomix.data import FragmentIonIntensityDataset, extend_alphabet, find_new_tokens, load_processed_dataset
from dlomix.models import adapt_pretrained_model
from dlomix.pipelines import FineTunePipeline, InferencePipeline
from dlomix.reports import evaluate_intensity, score_intensity_predictions

DATA = "Wilhelmlab/prospect-ptm-groups-ms2"  # one config per PTM group: tools/create_ptm_groups.py
CONFIG = {
    "data": {"seed": 42},
    # one learning rate (no grid, unlike experiment 2); an epoch is one pass over the group's
    # train split, val is checked after each; early stopping after `patience` epochs without
    # a val loss drop of `min_delta`, at most `max_epochs` (high, so no run is cut off). The
    # starting model is kept if no epoch beats its val loss. dropout_rate None: the base
    # model's while fine-tuning (docs/decisions.md, 21); a number replaces it, e.g. 0.0
    "train": {"batch_size": 64, "learning_rate": 1e-4, "trainable": "all", "patience": 5, "min_delta": 0.0,
              "max_epochs": 1_000, "dropout_rate": None},
    "best_fit_examples": 1000,  # at most this many training spectra searched (a seeded sample)
}
# --train new_tokens: rate, minimum drop and cap from a pilot (decision 19); with 1e-4 and no
# minimum drop, 32 weights converge slowly and barely stop
NEW_TOKENS_ONLY = {"learning_rate": 1e-2, "min_delta": 1e-4, "max_epochs": 300}
REHEARSAL = {"rows": {"train": 1_400, "val": 200, "test": 400}, "max_epochs": 1}
DLOMIX_VERSION = "0.4.0"  # real runs refuse any other version; also the W&B project suffix
SEQ, LABEL, METHOD = "modified_sequence", "intensities_raw", "method_onehot"
KEEP = ["position", "holdout_position", "raw_file", "scan_number", "method_nbr"]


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


def load_base(base):
    """The base inference bundle and its identity: a local bundle, or a Hub repo pinned to a
    commit (repo@revision, else the current one)."""
    if Path(base).exists():
        pipeline, weights, revision = InferencePipeline.load(base), Path(base) / "model.keras", None
    else:
        base, _, revision = base.partition("@")
        revision = HfApi().model_info(base, revision=revision or None).sha
        pipeline = InferencePipeline.from_pretrained(base, revision=revision)
        weights = Path(hf_hub_download(base, "model.keras", revision=revision))
    return pipeline, {"base": base, "revision": revision,
                      "model_sha256": hashlib.sha256(weights.read_bytes()).hexdigest()}


def load_group(name, cfg, base_alphabet, features, rehearsal_rows=None):
    """One group (a config of DATA) at the pinned commit, with `position` (the row in its Hub split), and
    its PTM token: every peptide's only token unseen by this base model, checked."""
    splits = load_dataset(DATA, name, revision=cfg["data"]["source"][DATA])
    found = {tuple(find_new_tokens([q], base_alphabet)) for s in splits for q in set(splits[s][SEQ])}
    if len(found) != 1 or len(next(iter(found))) != 1:
        sys.exit(f"{name}: peptides with unseen tokens {sorted(found)}; the groups expect exactly one per peptide")
    for s in splits:
        d = splits[s].add_column("position", np.arange(len(splits[s])))
        if rehearsal_rows:
            d = d.shuffle(seed=cfg["data"]["seed"]).select(range(min(rehearsal_rows[s], len(d))))
        d = d.map(lambda b: {METHOD: [[float(m == 1), float(m == 2)] for m in b["method_nbr"]]}, batched=True)
        splits[s] = d.select_columns([SEQ, LABEL, *features, *KEEP])
    return next(iter(found))[0], splits


def safe(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def set_dropout(model, rate):
    """Every Dropout layer of the model at `rate` (CONFIG["train"]["dropout_rate"])."""
    layers = [model]
    for layer in layers:  # the model's layers, nested ones included
        layers += getattr(layer, "layers", [])
        if isinstance(layer, keras.layers.Dropout):
            layer.rate = rate


def train_one(initial, dataset, ptm, run_dir, cfg, wandb_kwargs):
    """Fine-tune the starting model; store it, its history and its test result."""
    train = cfg["train"]
    keras.utils.set_random_seed(train.get("seed", cfg["data"]["seed"]))  # the same result whatever ran before
    run = wandb.init(dir=run_dir, reinit="finish_previous", **wandb_kwargs)
    model = keras.models.load_model(initial)
    if train["dropout_rate"] is not None:
        set_dropout(model, train["dropout_rate"])
    pipeline = FineTunePipeline.from_dataset_and_model(
        dataset, model, epochs=train["max_epochs"], learning_rate=train["learning_rate"],
        trainable=train["trainable"], new_tokens=[ptm])
    stopping = keras.callbacks.EarlyStopping(patience=train["patience"], min_delta=train["min_delta"],
                                             restore_best_weights=True)
    start = time.perf_counter()
    history = pipeline.finetune(  # keeps the starting model if no epoch beats its val loss
        callbacks=[stopping, keras.callbacks.CSVLogger(run_dir / "history.csv"), WandbMetricsLogger()])
    seconds = time.perf_counter() - start
    test = evaluate_intensity(pipeline.model, dataset, columns=KEEP)
    pipeline.to_inference_pipeline().save(str(run_dir / "pipeline"), overwrite=True)
    row = model.embedding.get_weights()[0][model.alphabet[ptm]]  # the PTM token's embedding
    if train["trainable"] == "new_tokens":
        (run_dir / "new_token_rows.json").write_text(json.dumps({"rows": {model.alphabet[ptm]: row.tolist()}}))
    trained = {"all": model.trainable_weights, "embedding": model.embedding.weights, "new_tokens": [row]}
    val_loss = history.history["val_loss"]
    # the epoch early stopping restored (the last to beat the best by min_delta) and its val loss; with
    # min_delta > 0 a later epoch can have a slightly lower one (history's minimum, kept apart)
    metrics = {"learning_rate": train["learning_rate"], "val_loss": float(stopping.best),
               "best_epoch": int(stopping.best_epoch) + 1, "epochs": len(val_loss),
               "lowest_val_loss": float(min(val_loss)), "lowest_val_loss_epoch": int(np.argmin(val_loss)) + 1,
               "initial_val_loss": float(history.starting_val_loss), "kept_model": history.kept_model,
               "train_seconds": seconds, "trainable": train["trainable"],
               "trainable_weights": int(sum(np.prod(w.shape) for w in trained[train["trainable"]])),
               "patience": train["patience"], "min_delta": train["min_delta"], "max_epochs": train["max_epochs"]}
    return metrics, test, run


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--ptm", help='a PTM token, e.g. "R[UNIMOD:36]", several separated by commas, or "all"')
    args.add_argument("--strategy", choices=["random", "mean", "best-fit"], default="best-fit")
    args.add_argument("--list", action="store_true", help="print the PTM groups and exit")
    args.add_argument("--base", help="base inference bundle: local dir or Hub repo id[@revision]")
    args.add_argument("--train", choices=["all", "embedding", "new_tokens"], default=CONFIG["train"]["trainable"],
                      help="all weights, only the token embeddings, or only the PTM token's embedding row")
    args.add_argument("--learning-rate", type=float, help="another rate than the configured one (a trial: --tag)")
    args.add_argument("--start-from", help="a folder of this script's runs (e.g. runs/03_finetune_ptms/best-fit) "
                                           "whose groups' starting models are copied, made with the same base")
    args.add_argument("--rehearsal", action="store_true", help="groups capped at 2k spectra, 1 epoch")
    args.add_argument("--tag", help="a trial: outputs in runs/<folder>-TAG/, W&B project with -TAG")
    args.add_argument("--seed", type=int, help="a trial: the training seed (batch order, dropout, best-fit sample)")
    args.add_argument("--dropout", type=float, help="a trial: the dropout rate while fine-tuning, e.g. 0.0")
    args.add_argument("--force", action="store_true")
    args.add_argument("--gpu", help="GPU index 0-3 (or GPU in .env); handled by select_gpu")
    args = args.parse_args()
    # real runs: the released wheel, not an editable checkout (both report the version)
    if not args.rehearsal and (dlomix.__version__ != DLOMIX_VERSION or "site-packages" not in dlomix.__file__):
        sys.exit(f"real runs need dlomix {DLOMIX_VERSION} installed from PyPI; "
                 f"found {dlomix.__version__} at {dlomix.__file__}")
    if platform.system() == "Linux" and len(tf.config.list_physical_devices("GPU")) != 1:
        sys.exit(f"expected exactly one visible GPU, CUDA_VISIBLE_DEVICES={os.environ.get('CUDA_VISIBLE_DEVICES')}")
    if (args.seed is not None or args.dropout is not None) and not (args.tag or args.rehearsal):
        sys.exit("--seed and --dropout are for trials: give --tag (or --rehearsal)")
    if not args.list and not args.ptm:
        sys.exit("--ptm is required (or --list)")
    suffix = (f"-{args.tag}" if args.tag else "") + ("-rehearsal" if args.rehearsal else "")
    new_tokens_only = args.train == "new_tokens"
    root = Path(f"runs/03_finetune_ptms{'_train_new_tokens_only' if new_tokens_only else ''}{suffix}") / args.strategy
    project = f"dlomix-finetune-ptms{'-new-tokens-only' if new_tokens_only else ''}-v{DLOMIX_VERSION}{suffix}"
    if platform.system() == "Darwin":  # Apple GPU: standard GRU is slow there (dlomix README)
        tf.config.set_visible_devices([], "GPU")

    cfg = json.loads(json.dumps(CONFIG))
    cfg["data"]["source"] = {DATA: HfApi().dataset_info(DATA).sha}
    cfg["train"].update(NEW_TOKENS_ONLY if new_tokens_only else {}, trainable=args.train)
    if args.learning_rate:
        cfg["train"]["learning_rate"] = args.learning_rate
    if args.rehearsal:
        cfg["train"]["max_epochs"] = REHEARSAL["max_epochs"]
    if args.seed is not None:  # recorded only when given: the design runs' settings stay as they are
        cfg["train"]["seed"] = args.seed
    if args.dropout is not None:
        cfg["train"]["dropout_rate"] = args.dropout
    cfg["start_from"] = args.start_from
    seed = cfg["train"].get("seed", cfg["data"]["seed"])  # training and best-fit; the data use CONFIG["data"]

    # 1. base model and groups
    base, base_id = load_base(
        args.base or f"runs/01_base_models/combined{'-rehearsal' if args.rehearsal else ''}/pipeline")
    cfg.update(strategy=args.strategy, base=base_id)
    base_alphabet = dict(base.model.alphabet)
    settings = base.preprocessor.dataset_settings  # sequence column and length, termini, features
    cfg["data"].update(max_seq_len=settings["max_seq_len"], with_termini=settings["with_termini"])
    features = settings["model_features"]
    configs = get_dataset_config_names(DATA, revision=cfg["data"]["source"][DATA])  # one per group
    if args.list:
        sizes = []
        for name in configs:
            ptm, splits = load_group(name, cfg, base_alphabet, features)
            sizes.append({"ptm": ptm, **{s: len(splits[s]) for s in splits},
                          "peptides": len(set().union(*(splits[s][SEQ] for s in splits)))})
        print(pd.DataFrame(sizes).set_index("ptm").sort_values("train", ascending=False).to_string())
        return
    names = configs if args.ptm == "all" else [safe(p) for p in args.ptm.split(",")]
    if missing := sorted(set(names) - set(configs)):
        sys.exit(f"{missing} not PTM groups of {DATA}; see --list")

    # the folder guard: every finished group in it ran with this base and these training settings
    folder = {"model_sha256": base_id["model_sha256"], **cfg["train"], "best_fit_examples": cfg["best_fit_examples"]}
    rerun = set(names) if args.force else set()
    for done in root.glob("*/metrics.json"):
        info = done.parent / "initial.json"
        ran_with = json.loads(info.read_text()).get("settings") if info.exists() else None
        if done.parent.name not in rerun and ran_with != folder:
            sys.exit(f"{done.parent} ran with {ran_with}, this run with {folder}: use --tag for other "
                     f"settings, or --force to rerun that group")

    # 2. processed datasets of every group, before any training: parallel strategies share them,
    # so all are saved once the first strategy has printed "Epoch 1/"
    groups = []
    for name in names:
        run_dir = root / name
        if (run_dir / "metrics.json").exists() and not args.force:
            print(f"{run_dir} is done; --force to rerun")
            continue
        ptm, splits = load_group(name, cfg, base_alphabet, features, REHEARSAL["rows"] if args.rehearsal else None)
        alphabet = extend_alphabet(base_alphabet, [ptm])  # known tokens keep their index
        dataset, processed_path = processed_dataset(
            f"03-{name}",
            {"source": cfg["data"]["source"], "config": name, "seed": cfg["data"]["seed"],
             "rehearsal_rows": REHEARSAL["rows"] if args.rehearsal else None,
             "alphabet": alphabet, "settings": settings, "dlomix": dlomix.__version__},
            lambda: FragmentIonIntensityDataset(
                data_source=splits, data_format="hf", label_column=LABEL, alphabet=alphabet,
                dataset_columns_to_keep=KEEP, batch_size=cfg["train"]["batch_size"], shuffle=True,
                **settings))  # as the base model's data
        dataset.batch_size = cfg["train"]["batch_size"]  # batching only; not part of the key
        metrics = {"ptm": ptm, "strategy": args.strategy, "n_spectra": sum(len(splits[s]) for s in splits),
                   "n_peptides": len(set().union(*(splits[s][SEQ] for s in splits))), "processed": processed_path,
                   **{f"n_{s}": len(splits[s]) for s in splits},
                   **{f"n_peptides_{s}": len(set(splits[s][SEQ])) for s in splits}}
        groups.append((ptm, run_dir, splits, alphabet, dataset, metrics))

    environment = {"dlomix": dlomix.__version__, "tensorflow": tf.__version__,
                   "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
                   "gpus": [tf.config.experimental.get_device_details(g).get("device_name")
                            for g in tf.config.list_physical_devices("GPU")],
                   "host": platform.node()}
    for ptm, run_dir, splits, alphabet, dataset, metrics in groups:
        run_dir.mkdir(parents=True, exist_ok=True)
        for split in ("train", "val"):  # test positions are in predictions.parquet
            pd.DataFrame({c: splits[split][c] for c in ("position", "holdout_position")}, dtype="int64").to_parquet(
                run_dir / f"{split}_positions.parquet")

        # 3. starting model: the base model with its vocabulary extended by the PTM token; reused
        # unless --force or built with other settings (a group without metrics.json)
        initial = run_dir / "initial.keras"
        source = Path(args.start_from) / run_dir.name if args.start_from else None
        if source and (not initial.exists() or args.force):  # another run's start, made with the same base
            source_info = json.loads((source / "initial.json").read_text())
            if source_info["base"]["model_sha256"] != base_id["model_sha256"] or source_info["alphabet"] != alphabet:
                sys.exit(f"{source} was made with another base model or alphabet")
            shutil.copy(source / "initial.keras", initial)
            (run_dir / "initial.json").write_text(json.dumps({**source_info, "settings": folder,
                                                              "copied_from": str(source)}, indent=2))
        info = json.loads((run_dir / "initial.json").read_text()) if (run_dir / "initial.json").exists() else {}
        if not initial.exists() or args.force and not source or info.get("settings") != folder:
            keras.utils.set_random_seed(seed)
            start = time.perf_counter()
            if args.strategy == "best-fit":
                model, fit = adapt_pretrained_model(
                    base.model, alphabet, initialization_strategy="best-fit", random_seed=seed,
                    best_fit_kwargs={
                        "new_hf_data": splits["train"], "n_examples_for_eval": cfg["best_fit_examples"],
                        "dataset_kwargs": {k: v for k, v in settings.items() if k != "sequence_column"},
                        "return_fit_info": True})
            else:
                fit = {}
                model = adapt_pretrained_model(base.model, alphabet, initialization_strategy=args.strategy,
                                               random_seed=seed)
            model.save(initial)
            info = {"seconds": time.perf_counter() - start, "alphabet": alphabet, "base": base_id, "settings": folder,
                    # the pick and its median SA on the spectra searched, and every candidate's
                    "best_fit": {t: f["old_token"] and {"old_token": f["old_token"], "median_sa": f["eval"]}
                                 for t, f in fit.items()} or None,
                    "best_fit_search": {t: {"with_token": f["n_with_token"], "searched": f["n_searched"],
                                            "scores": f["scores"]} for t, f in fit.items()} or None}
            (run_dir / "initial.json").write_text(json.dumps(info, indent=2))
        fit = info["best_fit"] or {}
        metrics["init_seconds"] = info["seconds"]
        if args.strategy == "best-fit":
            metrics.update(best_fit={t: f and f["old_token"] for t, f in fit.items()},
                           best_fit_median_sa={t: f and f["median_sa"] for t, f in fit.items()})

        # 4. before (the starting model), the unexpanded base model as a reference, fine-tune, after
        before = evaluate_intensity(keras.models.load_model(initial), dataset, columns=KEEP)
        base_predictions = base.predict(splits["test"].select_columns([SEQ, *features]).to_dict())
        sa_base = score_intensity_predictions(base_predictions, dataset, columns=[])["spectral_angle"]
        run_config = {**cfg, "ptm": ptm, "alphabet": alphabet, "processed": metrics["processed"]}
        trained, after, run = train_one(initial, dataset, ptm, run_dir, cfg, {
            "project": project, "group": args.strategy, "name": f"{args.strategy}-{ptm}", "config": run_config})

        # 5. select on val loss only: the starting model wins if no epoch beats it; store
        after["spectral_angle_before"] = before["spectral_angle"]
        after["spectral_angle_base"] = sa_base
        selected = "initial" if trained["initial_val_loss"] <= trained["val_loss"] else "finetuned"
        metrics.update(status="done", **trained, selected=selected,
                       sa_median_base=float(sa_base.median()),
                       sa_median_before=float(before["spectral_angle"].median()),
                       sa_median_after=float(after["spectral_angle"].median()))
        metrics["sa_median"] = metrics["sa_median_before" if selected == "initial" else "sa_median_after"]
        after.drop(columns=[LABEL]).to_parquet(run_dir / "predictions.parquet")
        (run_dir / "config.json").write_text(json.dumps(
            {**run_config, "environment": {**environment, "wandb_run": run.url}}, indent=2, default=str))
        (run_dir / "metrics.json").write_text(json.dumps(metrics, indent=2))
        run.summary.update({k: v for k, v in metrics.items() if not isinstance(v, dict)})
        run.finish()
        print(json.dumps({k: v for k, v in metrics.items() if not isinstance(v, dict)}))


if __name__ == "__main__":
    main()
