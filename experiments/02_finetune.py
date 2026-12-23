"""Experiment 2: fine-tune the combined base model on one modification dataset.

    python experiments/02_finetune.py --data cit-noq|phospho|pyroglu|ogalnac|oglcnac|pyroglu-e|pyroglu-q|cit|hexnac
        --strategy random|mean|best-fit|unmodified [--sizes 0,100,500,1000,5000,10000,20000,all]
        [--base PATH_OR_HUB_ID[@REVISION]] [--learning-rates 1e-4] [--train all|embedding|new_tokens]
        [--start-from DIR] [--proportional] [--tag NAME] [--rehearsal] [--seed N] [--peptides] [--replay R]
        [--patience N]

--data picks the dataset (DATASETS: cit, and the modification datasets made by
tools/create_ptm_datasets.py); everything else is the same for every dataset. cit-noq is cit
without the spectra carrying Q[UNIMOD:28] (EXCLUDE_TOKENS); ogalnac and oglcnac replace hexnac,
split by raw file.

Only peptides with a token the base model has not seen are used (docs/decisions.md). The base
vocabulary is extended with the new tokens, their embeddings initialized by --strategy (dlomix's
adapt_pretrained_model; best-fit searches, per new token, only training spectra whose sole new
token it is, and initial.json keeps every candidate's score; unmodified, decision 37: each new token's row is set to its
unmodified residue's, or the plain terminus', and size 0 must score as the base model on the test spectra with each new
token replaced by that residue). That starting model is fine-tuned on
nested training subsets of each size, once per learning rate (1e-4, decision 11); size 0 is the "before"
snapshot (no fine-tuning, plus the unexpanded base model as a reference). Per size, the rate with
the lowest validation loss is selected, and the starting model is kept when no epoch beats its
validation loss (FineTunePipeline.finetune). --learning-rates 1e-5,3e-5,1e-4: a grid instead. --train
embedding fine-tunes only the token embeddings; --train new_tokens only the new tokens' embedding rows
(experiment 2A, decision 27: experiment 3's NEW_TOKENS_ONLY settings, every other weight checked unchanged after
each run, outputs in runs/02_finetune_<data>_train_new_tokens_only/ with new_token_rows.json). --start-from DIR
copies the starting models from another folder of this script made with the same base, alphabet and data
(e.g. runs/02_finetune_<data>/<strategy>), so two folders differ by the training alone. --proportional treats each size N as all the
labelled data there is: its spectra are split by peptide, 80% to train on and 20% to validate on
(early stopping, the rate selection, the starting model's val loss), and best-fit searches the 80%
only (one starting model per size; none at size 0). Test stays the full split.
Outputs: runs/02_finetune_<data>/<strategy>/n<size>/ (lr<rate>/ per rate, metrics.json with the
selection); finished runs are skipped. --tag NAME writes to runs/02_finetune_<data>-NAME/ instead,
for a trial (with --rehearsal: runs/02_finetune_<data>-NAME-rehearsal/). Figures: tools/plot_finetune.py;
2A against all weights: tools/plot_finetune_options_sizes.py.
Validation trials only (--tag or --rehearsal; decision 30, docs/plan_validation_e2e3.md): --seed N replaces
CONFIG["data"]["seed"] everywhere it acts (which spectra make each size, training, the start, best-fit's sample);
--peptides counts --sizes in distinct peptides (decision 38: the train split's distinct peptides, sorted and permuted
with the seed; all spectra of the first K, nested; folders p<K>; V1's first-appearance order is at commit 80d8a06).
--patience N replaces CONFIG["train"]["patience"] (the stopping diagnostic of decision 42: the design keeps 5,
decisions 20, 34, 35; everything else, model selection by validation loss with the best weights restored included,
stays as it is). All three are recorded in config.json only when given, and keep a folder apart from a design run's.
--replay R (decision 36, a trial: needs --tag, --start-from and --train all): each size trains on its training part plus
the first R x (its training spectra) rows of the replay pool (reports/replay/pool.parquet, tools/replay_pool.py:
Prosit-2020 training spectra in one fixed order, none sharing a peptide with the forgetting set), read from the Hub at
the pool's pinned commits; validation, test, start and model selection stay the 0:1 run's. replay_positions.parquet
keeps the rows used; with --rehearsal only the rows in each source's first shard are used.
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
import shutil
import time
from pathlib import Path

import dlomix  # noqa: E402  (after select_gpu; before keras: sets KERAS_BACKEND)
import keras
import numpy as np
import pandas as pd
import tensorflow as tf
import wandb
from datasets import DatasetDict, concatenate_datasets, load_dataset
from huggingface_hub import HfApi, hf_hub_download
from wandb.integration.keras import WandbMetricsLogger

from dlomix.data import (FragmentIonIntensityDataset, extend_alphabet, find_new_tokens,
                         load_processed_dataset, sequence_tokens)
from dlomix.models import adapt_pretrained_model
from dlomix.pipelines import FineTunePipeline, InferencePipeline
from dlomix.reports import evaluate_intensity, score_intensity_predictions

DATASETS = {  # --data -> Hub dataset (train/val/test); the modification datasets: docs/data.md
    "cit": "Wilhelmlab/prospect-cit-ms2",
    "phospho": "Wilhelmlab/prospect-phospho-ms2",
    "pyroglu": "Wilhelmlab/prospect-pyroglu-ms2",
    "hexnac": "Wilhelmlab/prospect-hexnac-ms2",  # replaced by ogalnac and oglcnac (2026-10-11)
    "ogalnac": "Wilhelmlab/prospect-ogalnac-ms2",  # hexnac's O-GalNAc raw files
    "oglcnac": "Wilhelmlab/prospect-oglcnac-ms2",  # hexnac's O-GlcNAc raw files
    "cit-noq": "Wilhelmlab/prospect-cit-ms2",  # without Q[UNIMOD:28]: EXCLUDE_TOKENS
    "pyroglu-e": "Wilhelmlab/prospect-pyroglu-e-ms2",  # built on request: tools/create_ptm_datasets.py --datasets
    "pyroglu-q": "Wilhelmlab/prospect-pyroglu-q-ms2",
}
EXCLUDE_TOKENS = {"cit-noq": ["Q[UNIMOD:28]"]}  # spectra carrying these are dropped from every split
CONFIG = {
    "data": {"exclude_raw_files": ["TMT", "combPTM"], "seed": 42},
    # every size is trained with each rate; the lowest val loss is selected. An epoch is one pass
    # over the size's data ("schedule": "pass"), val is checked after each; early stopping after
    # `patience` epochs without improvement, at every size, at most `max_epochs` (high, so small
    # sizes are never cut off). trainable "all": every weight; "embedding": only the token
    # embeddings. dropout_rate None: the base model's while fine-tuning (docs/decisions.md, 21);
    # a number replaces it, e.g. 0.0 to fine-tune without dropout. min_delta: the val loss drop early
    # stopping counts as an improvement (0.0, Keras' default)
    "train": {"batch_size": 64, "learning_rates": [1e-4], "schedule": "pass", "trainable": "all",
              "patience": 5, "min_delta": 0.0, "max_epochs": 1_000, "dropout_rate": None},
    # per new token: at most this many training spectra whose only new token it is (a seeded sample)
    "best_fit_examples": 1000,
}
# --train new_tokens (experiment 2A, decision 27): experiment 3's settings (decision 19), unchanged
NEW_TOKENS_ONLY = {"learning_rates": [1e-2], "min_delta": 1e-4, "max_epochs": 300}
REHEARSAL = {"rows": {"train": 2_000, "val": 500, "test": 500}, "max_epochs": 1, "sizes": "0,100,500"}
DLOMIX_VERSION = "0.4.0"  # real runs refuse any other version; also the W&B project suffix
SEQ, LABEL, METHOD = "modified_sequence", "intensities_raw", "method_onehot"
KEEP = ["position", "raw_file", "scan_number", "method_nbr"]
VAL_SHARE = 0.2  # --proportional: share of a size's peptides kept for validation
REPLAY_POOL = Path("reports/replay/pool.parquet")  # --replay (decision 36): tools/replay_pool.py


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


def in_val(sequence):
    """--proportional: whether a peptide is validated on, fixed by its sequence, so it stays on the same
    side at every size (the val parts are nested like the sizes)."""
    return int(hashlib.sha256(sequence.encode()).hexdigest()[:8], 16) / 16 ** 8 < VAL_SHARE


def replay_pool(rehearsal):
    """--replay: the pool (its order), its JSON, and the Prosit-2020 training splits at its pinned commits;
    --rehearsal: each split's first shard only, and the pool's rows in it (nothing big is downloaded)."""
    pool, meta = pd.read_parquet(REPLAY_POOL), json.loads(REPLAY_POOL.with_suffix(".json").read_text())
    sources = {repo: load_dataset(repo, revision=revision, split="train",
                                  data_files={"train": "data/train-00000-*.parquet"} if rehearsal else None,
                                  verification_mode="no_checks" if rehearsal else None)
               for repo, revision in meta["sources"].items()}
    pool = pool[[p < len(sources[s]) for s, p in zip(pool["source"], pool["position"])]].reset_index(drop=True)
    return pool, meta, sources


def replay_part(pool, sources, m, like):
    """The pool's first m rows, in its order, as `like`'s columns and types (each row's peptide checked against the
    Hub's sequence, so the positions are the pool's)."""
    take = pool.iloc[:m]
    if len(take) < m:
        sys.exit(f"--replay needs {m:,} pool rows, the pool holds {len(take):,}")
    parts, order = [], []
    for repo, rows in take.groupby("source", sort=False):
        d = sources[repo].select(rows["position"].to_numpy()).add_column("position", rows["position"].to_numpy())
        if [q.removeprefix("[]-").removesuffix("-[]") for q in d[SEQ]] != rows["peptide"].tolist():
            sys.exit(f"{REPLAY_POOL}: its {repo} positions do not hold its peptides at the pinned commit")
        parts.append(d)
        order += rows["order"].tolist()
    d = concatenate_datasets(parts).select(np.argsort(order))
    d = d.map(lambda b: {METHOD: [[float(x == 1), float(x == 2)] for x in b["method_nbr"]]}, batched=True)
    return d.select_columns(list(like.features)).cast(like.features)


def residue(token):
    """The unmodified token a new token's row is copied from: E[UNIMOD:27] -> E, [UNIMOD:1]- -> []-, -[UNIMOD:2] -> -[]."""
    return "[]-" if token.endswith("-") else "-[]" if token.startswith("-") else token[0]


def set_dropout(model, rate):
    """Every Dropout layer of the model at `rate` (CONFIG["train"]["dropout_rate"])."""
    layers = [model]
    for layer in layers:  # the model's layers, nested ones included
        layers += getattr(layer, "layers", [])
        if isinstance(layer, keras.layers.Dropout):
            layer.rate = rate


def check_frozen(model, initial, rows):
    """--train new_tokens: every weight but the embedding's `rows` equals the starting model's (decision 27)."""
    start = keras.models.load_model(initial).weights  # same file, same order (paths carry per-load counters)
    if len(start) != len(model.weights):
        sys.exit(f"the trained model has {len(model.weights)} weights, its start {len(start)}")
    for w, s in zip(model.weights, start):
        now, was = keras.ops.convert_to_numpy(w), keras.ops.convert_to_numpy(s)
        if now.shape != was.shape:
            sys.exit(f"{w.path} has shape {now.shape}, its start {was.shape}")
        if w is model.embedding.embeddings:
            now, was = np.delete(now, rows, axis=0), np.delete(was, rows, axis=0)
        if not np.array_equal(now, was):
            sys.exit(f"--train new_tokens changed {w.path}, which should stay frozen")
    return len(start)


def train_one(initial, dataset, lr, run_dir, cfg, schedule, wandb_kwargs):
    """Fine-tune the starting model at one learning rate; store the result and its test scores."""
    keras.utils.set_random_seed(cfg["data"]["seed"])  # the same result whatever ran before
    run = wandb.init(dir=run_dir, reinit="finish_previous", **wandb_kwargs)
    model = keras.models.load_model(initial)
    if cfg["train"]["dropout_rate"] is not None:
        set_dropout(model, cfg["train"]["dropout_rate"])
    pipeline = FineTunePipeline.from_dataset_and_model(
        dataset, model, epochs=schedule["max_epochs"], learning_rate=lr, trainable=cfg["train"]["trainable"],
        new_tokens=cfg["new_tokens"])
    stopping = keras.callbacks.EarlyStopping(patience=schedule["patience"], min_delta=cfg["train"]["min_delta"],
                                             restore_best_weights=True)
    start = time.perf_counter()
    history = pipeline.finetune(callbacks=[  # keeps the starting model if no epoch beats its val loss
        stopping, keras.callbacks.CSVLogger(run_dir / "history.csv"), WandbMetricsLogger()])
    seconds = time.perf_counter() - start
    rows = [model.alphabet[t] for t in cfg["new_tokens"]]
    if cfg["train"]["trainable"] == "new_tokens":  # before anything is stored: a failed check leaves no metrics.json
        checked = check_frozen(model, initial, rows)
        table = model.embedding.get_weights()[0]
        (run_dir / "new_token_rows.json").write_text(json.dumps(
            {"rows": {t: {"index": i, "row": table[i].tolist()} for t, i in zip(cfg["new_tokens"], rows)},
             "frozen_weights_checked": checked}))
    test = evaluate_intensity(pipeline.model, dataset, columns=KEEP)
    test.drop(columns=[LABEL]).to_parquet(run_dir / "predictions.parquet")
    pipeline.to_inference_pipeline().save(str(run_dir / "pipeline"), overwrite=True)
    val_loss = history.history["val_loss"]
    # the epoch early stopping restored (the last to beat the best by min_delta) and its val loss; with
    # min_delta > 0 a later epoch can have a slightly lower one (history's minimum, kept apart; experiment 3's)
    best = int(stopping.best_epoch) + 1
    dim = model.embedding.embeddings.shape[1]
    trained = {"all": model.trainable_weights, "embedding": model.embedding.weights,
               "new_tokens": [np.zeros((len(rows), dim))]}[cfg["train"]["trainable"]]
    metrics = {"learning_rate": lr, "val_loss": float(stopping.best), "best_epoch": best,
               "lowest_val_loss": float(min(val_loss)), "lowest_val_loss_epoch": int(np.argmin(val_loss)) + 1,
               "best_step": best * schedule["steps_per_epoch"], "epochs": len(val_loss),
               "initial_val_loss": float(history.starting_val_loss), "kept_model": history.kept_model,
               "train_seconds": seconds, "sa_median": float(test["spectral_angle"].median()),
               "trainable": cfg["train"]["trainable"], "min_delta": cfg["train"]["min_delta"],
               "trainable_weights": int(sum(np.prod(w.shape) for w in trained)), **schedule}
    run.summary.update(metrics)
    run.finish()
    return metrics, run.url


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--data", choices=list(DATASETS), required=True)
    args.add_argument("--strategy", choices=["random", "mean", "best-fit", "unmodified"], required=True)
    args.add_argument("--sizes", help="comma-separated training sizes; 0 = before, all = full")
    args.add_argument("--base", help="base inference bundle: local dir or Hub repo id[@revision]")
    args.add_argument("--rehearsal", action="store_true", help="small subsets, 1 epoch")
    args.add_argument("--tag", help="a trial: outputs in runs/02_finetune_<data>-TAG/, W&B project with -TAG")
    args.add_argument("--start-from", help="a folder of this script's runs (e.g. runs/02_finetune_cit-noq/best-fit) "
                                           "whose starting models are copied, made with the same base and data")
    args.add_argument("--learning-rates", help="comma-separated rates instead of CONFIG's, e.g. 1e-5,3e-5,1e-4 (a grid)")
    args.add_argument("--train", choices=["all", "embedding", "new_tokens"], default=CONFIG["train"]["trainable"],
                      help="all weights, only the token embeddings, or only the new tokens' rows (the rest frozen)")
    args.add_argument("--proportional", action="store_true",
                      help="each size is all the labelled data: an 80/20 peptide split for training and val, "
                           "best-fit on the 80%%; test stays the full split")
    args.add_argument("--seed", type=int, help="a validation trial: another seed for the data draw, training and start")
    args.add_argument("--peptides", action="store_true", help="a trial: --sizes count distinct peptides (uniform draw)")
    args.add_argument("--patience", type=int,
                      help="a trial (decision 42): early stopping's patience instead of CONFIG's 5")
    args.add_argument("--replay", type=float, metavar="R",
                      help="a trial (decision 36): add R x the training spectra from the replay pool (1 = 1:1)")
    args.add_argument("--force", action="store_true")
    args.add_argument("--gpu", help="GPU index 0-3 (or GPU in .env); handled by select_gpu")
    args = args.parse_args()
    if (args.seed is not None or args.peptides) and not (args.tag or args.rehearsal):
        sys.exit("--seed and --peptides are for validation trials: give --tag (or --rehearsal)")
    if args.patience is not None and not (args.tag or args.rehearsal):
        sys.exit("--patience is for the stopping diagnostic (decision 42): give --tag (or --rehearsal)")
    if args.patience is not None and args.patience < 1:
        sys.exit("--patience counts epochs without improvement: 1 or more")
    if args.replay is not None and not (args.tag and args.start_from and args.train == "all" and args.replay > 0):
        sys.exit("--replay R > 0 is a trial on all weights from the 0:1 run's starts: "
                 "give --tag, --start-from, --train all")
    # real runs: the released wheel, not an editable checkout (both report the version)
    if not args.rehearsal and (dlomix.__version__ != DLOMIX_VERSION or "site-packages" not in dlomix.__file__):
        sys.exit(f"real runs need dlomix {DLOMIX_VERSION} installed from PyPI; "
                 f"found {dlomix.__version__} at {dlomix.__file__}")
    if platform.system() == "Linux" and len(tf.config.list_physical_devices("GPU")) != 1:
        sys.exit(f"expected exactly one visible GPU, CUDA_VISIBLE_DEVICES={os.environ.get('CUDA_VISIBLE_DEVICES')}")
    suffix = (f"-{args.tag}" if args.tag else "") + ("-rehearsal" if args.rehearsal else "")
    new_tokens_only = args.train == "new_tokens"
    base_path = args.base or f"runs/01_base_models/combined{'-rehearsal' if args.rehearsal else ''}/pipeline"
    sizes = (args.sizes or (REHEARSAL["sizes"] if args.rehearsal else "0,100,500,1000,5000,10000,20000,all")).split(",")
    data = DATASETS[args.data]
    root = Path(f"runs/02_finetune_{args.data}{'_train_new_tokens_only' if new_tokens_only else ''}{suffix}") / args.strategy
    project = f"dlomix-finetune-{args.data}{'-new-tokens-only' if new_tokens_only else ''}-v{DLOMIX_VERSION}{suffix}"
    if platform.system() == "Darwin":  # Apple GPU: standard GRU is slow there (dlomix README)
        tf.config.set_visible_devices([], "GPU")

    cfg = json.loads(json.dumps(CONFIG))
    cfg["data"]["source"] = {data: HfApi().dataset_info(data).sha}
    if new_tokens_only:
        cfg["train"].update(NEW_TOKENS_ONLY)
    if args.start_from:  # recorded only when given: E2's settings stay as they are
        cfg["start_from"] = args.start_from
    if args.rehearsal:
        cfg["train"]["max_epochs"] = REHEARSAL["max_epochs"]
    if args.learning_rates:
        cfg["train"]["learning_rates"] = [float(r) for r in args.learning_rates.split(",")]
    cfg["train"]["trainable"] = args.train
    cfg["data"]["proportional"] = VAL_SHARE if args.proportional else None
    cfg["data"]["exclude_tokens"] = EXCLUDE_TOKENS.get(args.data, [])
    per_size = args.proportional and args.strategy == "best-fit"  # best-fit searches each size's own data
    if args.seed is not None:  # recorded only when given (decision 30): the design runs keep 42
        cfg["data"]["seed"] = args.seed
    if args.peptides:
        cfg["data"]["peptides"] = "uniform"  # decision 38 (V1's first-appearance order was `true`)
    if args.patience is not None:  # recorded only when given (decision 42): the design runs keep 5
        cfg["train"]["patience"] = args.patience
    if args.replay is not None:  # recorded only when given (decision 36)
        pool_rows, pool_meta, replay_sources = replay_pool(args.rehearsal)
        cfg["replay"] = {"ratio": args.replay, "pool": str(REPLAY_POOL),
                         "pool_sha256": pool_meta["sha256_source_position"],
                         "forgetting_set_sha256": pool_meta["forgetting_set_sha256"], "sources": pool_meta["sources"],
                         "pool_rows": len(pool_rows)}
    seed = cfg["data"]["seed"]
    keras.utils.set_random_seed(seed)

    # 1. base model and data: keep only peptides with a token the base model has not seen
    base, base_id = load_base(base_path)
    cfg.update(strategy=args.strategy, base=base_id)
    # the folder's settings: one base model and one kind of run per folder
    folder = {"base": base_id, "trainable": args.train, "proportional": args.proportional, "per_size": per_size}
    folder.update({k: v for k, v in (("seed", args.seed), ("peptides", "uniform" if args.peptides else None),
                                    ("patience", args.patience)) if v is not None})
    if (root / "initial.json").exists() and not args.force:
        ran_with = json.loads((root / "initial.json").read_text())
        if differs := {k: ran_with.get(k) for k, v in folder.items() if ran_with.get(k) != v}:
            sys.exit(f"{root} holds runs made with {differs}; use another --tag, or --force to rebuild it")
    base_alphabet = dict(base.model.alphabet)
    settings = base.preprocessor.dataset_settings  # sequence column and length, termini, features
    cfg["data"].update(max_seq_len=settings["max_seq_len"], with_termini=settings["with_termini"])
    features = settings["model_features"]
    excluded = set(cfg["data"]["exclude_tokens"])
    raw = load_dataset(data, revision=cfg["data"]["source"][data])
    splits, counts = {}, {}
    for split in ("train", "val", "test"):
        d = raw[split].add_column("position", np.arange(len(raw[split])))
        d = d.filter(lambda b: [not any(p in f for p in cfg["data"]["exclude_raw_files"]) for f in b["raw_file"]],
                     batched=True)
        n = len(d)
        d = d.filter(lambda b: [not excluded & set(sequence_tokens(s)) for s in b[SEQ]], batched=True)
        kept = len(d)
        d = d.filter(lambda b: [bool(find_new_tokens([s], base_alphabet)) for s in b[SEQ]], batched=True)
        counts[split] = {"after_exclusions": n, "without_excluded_tokens": kept, "with_unseen_token": len(d)}
        if args.rehearsal:
            d = d.shuffle(seed=seed).select(range(min(REHEARSAL["rows"][split], len(d))))
        d = d.map(lambda b: {METHOD: [[float(m == 1), float(m == 2)] for m in b["method_nbr"]]}, batched=True)
        splits[split] = d.select_columns([SEQ, LABEL, *features, *KEEP])
    cfg["data"]["rows"] = counts
    new_tokens = find_new_tokens([*splits["train"][SEQ], *splits["val"][SEQ]], base_alphabet)
    alphabet = extend_alphabet(base_alphabet, new_tokens)  # known tokens keep their index
    cfg["new_tokens"] = new_tokens
    print(f"{len(new_tokens)} new tokens: {new_tokens}; rows: {counts}")

    # 2. processed datasets of every size, before any training: parallel strategies share
    # them, so all are saved once the first strategy has printed "Epoch 1/"
    pool = splits["train"].shuffle(seed=seed)  # nested subsets: prefixes of one shuffle
    if args.peptides:  # each peptide's rank: the train split's distinct peptides, sorted, permuted (decision 38)
        peptides = sorted(set(pool[SEQ]))
        rank = {q: i for i, q in enumerate(np.array(peptides)[np.random.default_rng(seed).permutation(len(peptides))])}
        ranks = np.array([rank[q] for q in pool[SEQ]])
    runs = []
    for size in sizes:
        run_dir = root / f"{'p' if args.peptides else 'n'}{size}"
        if (run_dir / "metrics.json").exists() and not args.force:
            print(f"{run_dir} is done; --force to rerun")
            continue
        if args.peptides:  # all spectra of the first K peptides
            k = len(rank) if size == "all" else min(int(size), len(rank))
            chosen = np.flatnonzero(ranks < k)
            n = len(chosen)
        else:
            n = len(pool) if size == "all" else min(int(size), len(pool))
        if per_size and not n:
            print("best-fit needs labelled spectra to search: no size 0 with --proportional")
            continue
        subset = (pool.select(chosen) if args.peptides else pool.select(range(n))) if n \
            else pool.select(range(min(64, len(pool))))  # n=0: unused
        train_part, val_part = subset, splits["val"]
        if args.proportional and n:  # this size is all the labelled data: 80/20 by peptide
            side = [in_val(q) for q in subset[SEQ]]
            train_part = subset.select([i for i, v in enumerate(side) if not v])
            val_part = subset.select([i for i, v in enumerate(side) if v])
            if not len(train_part) or not len(val_part):
                sys.exit(f"size {size}: the 80/20 peptide split leaves {len(train_part)} spectra to train on "
                         f"and {len(val_part)} to validate on; use a larger size")
        replay = None
        if args.replay is not None and n:  # the pool's first R x (training spectra) rows join the training part
            replay = replay_part(pool_rows, replay_sources, round(args.replay * len(train_part)), train_part)
        # only when given: the design keys stay as they are; the draw keeps V1's processed folders apart
        key = {"peptides": int(k), "peptide_draw": "uniform"} if args.peptides else {}
        if replay is not None:
            key.update(replay=args.replay, n_replay=len(replay), replay_pool=cfg["replay"]["pool_sha256"])
        dataset, processed_path = processed_dataset(
            f"02-{args.data}-{run_dir.name}",
            {**key, "source": cfg["data"]["source"], "exclude_raw_files": cfg["data"]["exclude_raw_files"],
             "exclude_tokens": cfg["data"]["exclude_tokens"], "seed": seed, "n_train": len(subset),
             "rehearsal_rows": REHEARSAL["rows"] if args.rehearsal else None,
             "proportional": cfg["data"]["proportional"] if n else None,
             "alphabet": alphabet, "settings": settings, "dlomix": dlomix.__version__},
            lambda: FragmentIonIntensityDataset(
                data_source=DatasetDict({"train": train_part if replay is None else
                                         concatenate_datasets([train_part, replay]),
                                         "val": val_part, "test": splits["test"]}),
                data_format="hf", label_column=LABEL, alphabet=alphabet, dataset_columns_to_keep=KEEP,
                batch_size=cfg["train"]["batch_size"], shuffle=True, **settings))  # as the base model's data
        dataset.batch_size = cfg["train"]["batch_size"]  # batching only; not part of the key
        runs.append({"size": size, "n": n, "run_dir": run_dir, "dataset": dataset, "processed": processed_path,
                     "peptides": len(set(subset[SEQ])) if n else 0,  # distinct modified sequences
                     "train_part": train_part if n else None, "replay": replay,
                     "val_part": val_part if args.proportional and n else None})

    # 3. starting model: the base model with its vocabulary extended by the new tokens
    root.mkdir(parents=True, exist_ok=True)
    initial = root / "initial.keras"  # one per strategy; with per_size, one per size (step 4)
    if initial.exists() and args.force:  # a new starting model: no size may keep runs from the old one
        stale = sorted(d.name for d in root.glob("n*") if (d / "metrics.json").exists()
                       and d.name not in {f"n{size}" for size in sizes})
        if stale:
            sys.exit(f"--force rebuilds {initial}, but {stale} would keep runs from the old one: "
                     f"add them to --sizes, or use another --tag")

    def build_initial(path, examples):
        """Save the starting model; best-fit searches `examples`, only spectra with a single new token."""
        start = time.perf_counter()
        if args.strategy == "best-fit":
            model, fit = adapt_pretrained_model(
                base.model, alphabet, initialization_strategy="best-fit", random_seed=seed,
                best_fit_kwargs={
                    "new_hf_data": examples, "n_examples_for_eval": cfg["best_fit_examples"],
                    "min_examples_for_eval": 0,  # never fill up with spectra carrying other new tokens
                    "dataset_kwargs": {k: v for k, v in settings.items() if k != "sequence_column"},
                    "return_fit_info": True})
        elif args.strategy == "unmodified":  # decision 37: expand (mean rows), then copy each residue's row
            fit = {}
            model = adapt_pretrained_model(base.model, alphabet, initialization_strategy="mean", random_seed=seed)
            rows = model.embedding.get_weights()[0].copy()
            for token in new_tokens:
                rows[alphabet[token]] = rows[alphabet[residue(token)]]
            model.embedding.set_weights([rows])
        else:
            fit = {}
            model = adapt_pretrained_model(base.model, alphabet, initialization_strategy=args.strategy,
                                           random_seed=seed)
        model.save(path)
        info = {**folder, "seconds": time.perf_counter() - start, "alphabet": alphabet,
                **({"rows_from": {t: residue(t) for t in new_tokens}} if args.strategy == "unmodified" else {}),
                # the pick and its median SA on the spectra searched (None: no spectra, the mean row stays)
                "best_fit": {t: f["old_token"] and {"old_token": f["old_token"], "median_sa": f["eval"]}
                             for t, f in fit.items()} or None,
                "best_fit_search": {t: {"with_token": f["n_with_token"], "left_out_other_unseen": f["n_left_out"],
                                        "searched": f["n_searched"], "scores": f["scores"]}
                                    for t, f in fit.items()} or None}
        path.with_suffix(".json").write_text(json.dumps(info, indent=2))
        return info

    def copy_initial(source, path):
        """--start-from: another folder's starting model, made with the same base, alphabet and data."""
        info = json.loads(source.with_suffix(".json").read_text())
        # trainable and patience are training settings: a start made with either may be trained with another
        if differs := {k: info.get(k) for k in folder if k not in ("trainable", "patience")
                       and info.get(k) != folder[k]}:
            sys.exit(f"{source} was made with {differs}, this run has {folder}")
        if info["alphabet"] != alphabet:
            sys.exit(f"{source} was made with another alphabet")
        shutil.copy(source, path)
        info = {**info, **folder, "copied_from": str(source)}
        path.with_suffix(".json").write_text(json.dumps(info, indent=2))
        return info

    if per_size:  # the folder's settings only: each size builds its own starting model (step 4)
        (root / "initial.json").write_text(json.dumps(folder, indent=2))
    elif args.start_from and (not initial.exists() or args.force):
        copy_initial(Path(args.start_from) / "initial.keras", initial)
    elif not initial.exists() or args.force:
        build_initial(initial, pool)
    init_info = json.loads((root / "initial.json").read_text())

    # 4. per size: one run per learning rate, then select by val loss
    environment = {"dlomix": dlomix.__version__, "tensorflow": tf.__version__,
                   "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
                   "gpus": [tf.config.experimental.get_device_details(g).get("device_name")
                            for g in tf.config.list_physical_devices("GPU")],
                   "host": platform.node()}
    for r in runs:
        size, n, run_dir, dataset = r["size"], r["n"], r["run_dir"], r["dataset"]
        run_dir.mkdir(parents=True, exist_ok=True)
        for part in ("train", "val"):  # the Hub positions trained and (--proportional) validated on
            if r[f"{part}_part"] is not None:
                pd.DataFrame({"position": r[f"{part}_part"]["position"]}, dtype="int64").to_parquet(
                    run_dir / f"{part}_positions.parquet")
        if r["replay"] is not None:  # the pool's rows trained on, in its order
            pool_rows.iloc[:len(r["replay"])][["order", "source", "position"]].to_parquet(
                run_dir / "replay_positions.parquet", index=False)
        start_model, size_info = initial, init_info
        if per_size:  # best-fit on this size's training part only
            start_model = run_dir / "initial.keras"
            if start_model.exists() and not args.force:
                size_info = json.loads((run_dir / "initial.json").read_text())
            elif args.start_from:
                size_info = copy_initial(Path(args.start_from) / run_dir.name / "initial.keras", start_model)
            else:
                size_info = build_initial(start_model, r["train_part"])
        metrics = {"strategy": args.strategy, "n_train": n, "n_peptides": r["peptides"],
                   "n_fit": len(r["train_part"]) if n else 0,  # spectra trained on (with --proportional: the 80%)
                   "n_val": len(r["val_part"]) if r["val_part"] is not None else None,
                   **({"n_replay": len(r["replay"]) if r["replay"] is not None else 0} if args.replay is not None else {}),
                   "init_seconds": size_info["seconds"], "best_fit": size_info["best_fit"]}
        schedule = {"steps_per_epoch": math.ceil(len(dataset.hf_dataset["train"]) / cfg["train"]["batch_size"]),
                    "patience": cfg["train"]["patience"], "max_epochs": cfg["train"]["max_epochs"]}
        run_config = {**cfg, "n_train": n, "processed": r["processed"], "schedule": schedule}
        if not n:  # before fine-tuning: the starting model, and the unexpanded base model
            test = evaluate_intensity(keras.models.load_model(start_model), dataset, columns=KEEP)
            base_predictions = base.predict(splits["test"].select_columns([SEQ, *features]).to_dict())
            test["spectral_angle_base"] = score_intensity_predictions(
                base_predictions, dataset, columns=[])["spectral_angle"]
            test.drop(columns=[LABEL]).to_parquet(run_dir / "predictions.parquet")
            metrics.update(selected="initial", initial_val_loss=None, sa_median=float(test["spectral_angle"].median()),
                           sa_median_base=float(test["spectral_angle_base"].median()))
            if args.strategy == "unmodified":  # decision 37: the start is the base model reading each residue
                as_residues = [{SEQ: "".join(residue(t) if t in new_tokens else t for t in sequence_tokens(q))}
                               for q in splits["test"][SEQ]]
                plain = splits["test"].select_columns(features).to_dict()
                plain[SEQ] = [r[SEQ] for r in as_residues]
                residue_sa = score_intensity_predictions(base.predict(plain), dataset, columns=[])["spectral_angle"]
                gap = float(np.abs(test["spectral_angle"].to_numpy() - residue_sa.to_numpy()).max())
                metrics.update(sa_median_base_residues=float(residue_sa.median()), residue_assert_max_difference=gap)
                if gap > 1e-5:
                    sys.exit(f"{run_dir}: the unmodified start differs from the base model reading residues by up to "
                             f"{gap:.2e} in spectral angle (decision 37's size-0 assert)")
        else:
            grid = {}
            for lr in cfg["train"]["learning_rates"]:
                lr_dir = run_dir / f"lr{lr:.0e}"
                if (lr_dir / "metrics.json").exists() and not args.force:
                    grid[lr_dir.name] = json.loads((lr_dir / "metrics.json").read_text())
                    continue
                lr_dir.mkdir(exist_ok=True)
                grid[lr_dir.name], url = train_one(start_model, dataset, lr, lr_dir, cfg, schedule, {
                    "project": project, "group": args.strategy,
                    "name": f"{args.strategy}-{run_dir.name}-{lr_dir.name}",
                    "config": {**run_config, "learning_rate": lr}})
                (lr_dir / "config.json").write_text(json.dumps(
                    {**run_config, "learning_rate": lr, "environment": {**environment, "wandb_run": url}},
                    indent=2, default=str))
                (lr_dir / "metrics.json").write_text(json.dumps(grid[lr_dir.name], indent=2))
            # selection on val loss only; the starting model wins if no rate beats it
            selected = min(grid, key=lambda k: grid[k]["val_loss"])
            if grid[selected]["kept_model"] == "starting":
                selected = "initial"
            # the starting model's test SA: needed when it wins, and per size when each size has its own
            start_sa = (float(evaluate_intensity(keras.models.load_model(start_model), dataset)["spectral_angle"].median())
                        if selected == "initial" or per_size else None)
            metrics.update(grid=grid, selected=selected, initial_sa_median=start_sa,
                           initial_val_loss=next(iter(grid.values()))["initial_val_loss"],
                           sa_median=start_sa if selected == "initial" else grid[selected]["sa_median"])
        (run_dir / "config.json").write_text(json.dumps(
            {**run_config, "environment": environment}, indent=2, default=str))
        (run_dir / "metrics.json").write_text(json.dumps(metrics, indent=2))
        print(json.dumps({k: v for k, v in metrics.items() if k not in ("best_fit", "grid")}))


if __name__ == "__main__":
    main()
