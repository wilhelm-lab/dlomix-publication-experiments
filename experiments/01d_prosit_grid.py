"""Experiment 1D: how small can Prosit intensity get? A grid over PrositIntensityPredictor's arguments on CID.

    python experiments/01d_prosit_grid.py --list                       # the grid, largest first
    python experiments/01d_prosit_grid.py --next --gpu N [--rehearsal] # train the next unclaimed config
    while python experiments/01d_prosit_grid.py --next --gpu N; do :; done   # a worker (tmux): until none left
    python experiments/01d_prosit_grid.py --run e32_b64_g128_d128_p3 --gpu N   # one config by name
    python experiments/01d_prosit_grid.py --push Wilhelmlab/dlomix-prosit-cid-grid  # finished runs to one Hub repo
    python experiments/01d_prosit_grid.py --data hcd --list            # the HCD check (decision 32): four points
    python experiments/01d_prosit_grid.py --data hcd --run e32_b128_g256_d256_p3 --gpu N

Every config trains from scratch on experiment 1's processed CID dataset (its config.json pins it), with one
fixed training setup (CONFIG["train"]: experiment 1's CID schedule, patience 8), so the configs differ only by
the model's arguments. The splits are held in memory (enable_tf_dataset_cache); dlomix reshuffles the training
batches every epoch.
Each run: runs/01d_prosit_grid/<name>/ with config.json, metrics.json (test SA, Koina's SA on the same
spectra, weights, multiply-adds, seconds per epoch, ...), history.csv (with `seconds` per epoch),
predictions.parquet, pipeline/, checkpoint.keras; one W&B project. A worker claims a config by creating
<name>/claim.json; a failed run keeps its claim (delete claim.json to retry). Speed: tools/benchmark_inference.py.

Round 2 (2026-10-19, CONFIG["round2"]): an ablation of Prosit's recipe and structure, up to 200 epochs. Dropout
applied (variant="dropout"), embedding 64, a bidirectional second encoder layer and a non-recurrent decoder
(PrositVariant, variant="bibi" / "mlpdec"), and compact configs built on round 1's findings. The subclass changes
one thing per variant and keeps the rest of dlomix's PrositIntensityPredictor; to load its model.keras elsewhere,
import this file first (tools/benchmark_inference.py --classes experiments/01d_prosit_grid.py).

HCD (decision 32, 2026-11-24, docs/plan_experiment1d_hcd.md): --data hcd trains four points of the scaled path (and Prosit's seed 2) on
experiment 1's processed HCD dataset, the same recipe with one cap for all (CONFIG["hcd"]), into
runs/01d_prosit_grid_hcd/<name>/ (names without _long; config.json names the CID run, cid_counterpart).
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
    early.add_argument("--list", action="store_true")
    early.add_argument("--push")
    known = early.parse_known_args()[0]
    if known.list or known.push:  # no training: no GPU needed
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
        return
    if known.gpu is not None:
        if known.gpu not in {"0", "1", "2", "3"}:
            sys.exit(f"--gpu / GPU must be one of 0-3, got {known.gpu!r}")
        os.environ["CUDA_VISIBLE_DEVICES"] = known.gpu
    elif platform.system() == "Linux":
        sys.exit("Set the GPU to use: --gpu N or GPU=N in .env (0-3)")


if __name__ == "__main__":  # imported for its classes (benchmark, loading a bundle): the caller chose the device
    load_env()  # WANDB_API_KEY, HF_TOKEN, HF_HOME, GPU, KOINA_DIR; see .env.example
    select_gpu()

import json
import time
from pathlib import Path

import dlomix  # noqa: E402  (after select_gpu; before keras: sets KERAS_BACKEND)
import keras
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import tensorflow as tf
from datasets import DatasetDict

from dlomix.callbacks import CyclicLR
from dlomix.data import load_processed_dataset
from dlomix.layers.attention import DecoderAttentionLayer
from dlomix.layers.gru_kernel import gru_kernel_kwargs
from dlomix.losses import masked_pearson_correlation_distance, masked_spectral_distance
from dlomix.models import PrositIntensityPredictor
from dlomix.pipelines import InferencePipeline
from dlomix.reports import score_intensity_predictions

# per source: experiment 1's run (its config.json pins the processed dataset), the output root, and Koina's
# predictions, row-aligned with that test split (docs/data.md)
SOURCES = {"cid": (Path("runs/01_base_models/cid"), Path("runs/01d_prosit_grid"), "koina_preds_cid.parquet"),
           "hcd": (Path("runs/01_base_models/hcd"), Path("runs/01d_prosit_grid_hcd"), "koina_preds_hcd_ce_updated.parquet")}
BASE_RUN, ROOT, KOINA_FILE = SOURCES["cid"]  # main() sets them from --data
CONFIG = {
    "data": {"source": "cid", "seed": 42},
    # fixed for every config: experiment 1's CID run as trained (Adam, batch 512, exp_range cyclic rate 1e-5
    # to 1e-3, half cycle 4 epochs, peak x0.95 per cycle), with patience 8 (one rate cycle) and at most 60
    # epochs to fit the grid in about a day; no XLA (no Conv1D kernel on the GTX 1080, and the GRUs never use it)
    "train": {
        "batch_size": 512, "learning_rate": 1e-4,
        "cyclic_lr": {"min_lr": 1e-5, "max_lr": 1e-3, "half_cycle_epochs": 4, "decay_per_cycle": 0.95},
        "early_stopping": {"monitor": "val_loss", "min_delta": 0.0, "patience": 8},
        "max_epochs": 60, "jit_compile": False, "verbose": 2, "wandb_log_freq": 100,
    },
    # 2026-10-19: the small configs were still improving at 60 epochs (best at 56, the last rate minimum);
    # the key ones are retrained to convergence as <name>_long, same setup otherwise
    "long_max_epochs": 200,
    # round 2 (rehearsed 2026-10-19); its runs go up to long_max_epochs
    "round2": {"enabled": True},
    # Dropout is not a grid axis (docs/decisions.md, 25): every config trains without it, whatever its
    # dropout_rate (and name) says, except variant="dropout", applied at its own rate: A1 (Prosit's size) and
    # C1d (C1's widths), both at 0.1, experiment 1's rate. True would train every config with its dropout_rate.
    "dropout_everywhere": False,
    # decision 32 (2026-11-24): does the scaled path's trend hold on HCD? Four points (by their CID runs), the same
    # recipe, at most 60 epochs for all: 200 CID epochs in optimizer steps (200 x 2,964,623 / 9,937,728 = 59.7).
    # The rate cycle and the patience stay in epochs (OS). Last, Prosit with seed 2: HCD's run-to-run noise (OS).
    "hcd": {"points": ["e32_b256_g512_d512_p3", "e32_b128_g256_d256_p3_long", "e32_b64_g128_d128_p3_long",
                       "e32_b32_g64_d64_p3_long", "e32_b256_g512_d512_p3_s2"], "max_epochs": 60},
    # Prosit 2020 (experiment 1): embedding 32, BiGRU 256, GRU 512, decoder 512, dropout 0.3.
    "prosit": {"embedding_output_dim": 32, "recurrent_layers_sizes": [256, 512], "regressor_layer_size": 512,
               "dropout_rate": 0.3},
}
TINY = {"embedding_output_dim": 32, "recurrent_layers_sizes": [64, 128], "regressor_layer_size": 128,
        "dropout_rate": 0.3}  # Prosit's proportions at a quarter of its widths
REHEARSAL = {"rows": {"train": 5_000, "val": 1_000, "test": 1_000}, "max_epochs": 1}
DLOMIX_VERSION = "0.4.0"  # real runs refuse any other version; also the W&B project suffix
LABEL = "intensities_raw"
KEEP = ["position", "source", "raw_file", "scan_number", "method_nbr"]


def config(base, series, seed=42, long=False, variant=None, round2=False, **change):
    """One grid point: `base` with `change` (e, b, g, d, p: embedding, BiGRU, GRU, decoder, dropout), trained
    with `seed` (weights' initialization and batch order); a seed other than 42 is in the name (_s2). `long`:
    up to CONFIG["long_max_epochs"] instead of 60 (name _long), for configs still improving at the cap.
    `variant` (name suffix): "dropout" (applied in fit), "bibi", "mlpdec" (PrositVariant). `round2`: round 2,
    up to CONFIG["long_max_epochs"]."""
    m = dict(base, recurrent_layers_sizes=list(base["recurrent_layers_sizes"]))
    names = {"e": "embedding_output_dim", "d": "regressor_layer_size", "p": "dropout_rate"}
    for k, v in change.items():
        if k == "b":
            m["recurrent_layers_sizes"][0] = v
        elif k == "g":
            m["recurrent_layers_sizes"][1] = v
        else:
            m[names[k]] = v
    b, g = m["recurrent_layers_sizes"]
    name = f"e{m['embedding_output_dim']}_b{b}_g{g}_d{m['regressor_layer_size']}_p{round(m['dropout_rate'] * 10)}"
    name += (f"_s{seed}" if seed != 42 else "") + ("_long" if long else "") + (f"_{variant}" if variant else "")
    return {"name": name, "series": series, "changed": sorted(change), "model": m, "seed": seed, "long": long,
            "variant": variant, "round2": round2}


def macs(m, variant=None, length=32, ions=29):
    """Multiply-adds per spectrum of the three GRUs (the rest is negligible): input and recurrent matrices,
    3 gates, per step; BiGRU both directions. bibi: the second layer is two GRUs of g/2; mlpdec: the decoder is
    two dense layers per position (g to d, d to d), no gates."""
    e, (b, g), d = m["embedding_output_dim"], m["recurrent_layers_sizes"], m["regressor_layer_size"]
    second = length * 2 * 3 * (2 * b * g // 2 + (g // 2) ** 2) if variant == "bibi" else length * 3 * (2 * b * g + g * g)
    decoder = ions * (g * d + d * d) if variant == "mlpdec" else ions * 3 * (g * d + d * d)
    return length * 2 * 3 * (e * b + b * b) + second + decoder


def grid(include_round2=None):
    """Width scaling of the whole model, one factor at a time from Prosit, one factor at a time from the tiny
    model (interactions: what a small model needs may differ), and seed replicates of both (run-to-run noise,
    to read small differences). Largest first, so the long runs start early."""
    P = CONFIG["prosit"]
    points = [config(P, "scale")]
    for s in (2, 4, 8):
        points.append(config(P, "scale", b=256 // s, g=512 // s, d=512 // s))
    points += [config(P, "prosit-ofat", b=128), config(P, "prosit-ofat", b=64),
               config(P, "prosit-ofat", g=256), config(P, "prosit-ofat", g=128),
               config(P, "prosit-ofat", d=256), config(P, "prosit-ofat", d=128),
               config(P, "prosit-ofat", e=16), config(P, "prosit-ofat", e=8)]
    points += [config(TINY, "tiny-ofat", e=16), config(TINY, "tiny-ofat", d=256), config(TINY, "tiny-ofat", b=256)]
    points += [config(P, "seed", seed=2), config(TINY, "seed", seed=2), config(TINY, "seed", seed=3)]
    points += [config(P, "scale", long=True, b=128, g=256, d=256), config(TINY, "scale", long=True),
               config(TINY, "tiny-ofat", long=True, d=256), config(P, "scale", long=True, b=32, g=64, d=64)]
    if CONFIG["round2"]["enabled"] if include_round2 is None else include_round2:
        r2 = lambda base, series, **kw: config(base, series, round2=True, **kw)  # noqa: E731
        points += [
            r2(P, "recipe", variant="dropout", p=0.1),               # A1: Prosit with experiment 1's dropout
            r2(P, "round2", e=64),                                    # A2: embedding 64 at full size
            r2(P, "structure", variant="bibi"),                       # A3: second encoder layer bidirectional
            r2(P, "structure", variant="mlpdec"),                     # A4: no recurrence in the decoder
            r2(P, "round2", e=64, b=128, g=256, d=256),               # B1: half widths, embedding 64
            r2(P, "round2", e=64, b=128, g=256, d=512),               # B2: half widths, decoder 2g
            r2(P, "round2", e=64, b=128, g=128, d=256),               # B3: narrow second GRU, decoder 2g
            r2(P, "round2", e=64, b=32, g=64, d=128),                 # C1: the best very small model
            r2(P, "round2", b=16, g=32, d=64),                        # C2: where SA falls below 0.82
            r2(TINY, "structure", variant="mlpdec"),                  # C3: tiny, no recurrence in the decoder
            r2(P, "structure", variant="bibi", b=128, g=256, d=256),  # B4: half widths, bidirectional (A3 was positive)
            r2(P, "structure", variant="bibi", e=64, b=128, g=256, d=256),  # B5: the best compact widths, bidirectional
            r2(P, "recipe", variant="dropout", p=0.1, e=64, b=32, g=64, d=128),  # C1d: C1 with dropout (decision 25)
        ]
    seen, unique = set(), []
    for p in points:  # a point reachable from two series is trained once, under the first
        if p["name"] not in seen:
            seen.add(p["name"])
            unique.append(p)
    return sorted(unique, key=lambda p: -macs(p["model"], p["variant"]))


def hcd_grid():
    """CONFIG["hcd"]["points"] as HCD runs: named without _long (one cap for all), each with its CID run."""
    cid = {p["name"]: p for p in grid(include_round2=True)}
    return [dict(cid[n], name=n.removesuffix("_long"), long=False, cid_counterpart=n) for n in CONFIG["hcd"]["points"]]


@keras.saving.register_keras_serializable(package="experiment1d")
class PositionEmbedding(keras.layers.Layer):
    """A learned vector per position, added to its input (batch, positions, width)."""

    def build(self, input_shape):
        self.positions = self.add_weight(shape=tuple(input_shape[1:]), initializer="glorot_uniform", name="positions")

    def call(self, x):
        return x + self.positions


@keras.saving.register_keras_serializable(package="experiment1d")
class PrositVariant(PrositIntensityPredictor):
    """dlomix's PrositIntensityPredictor with one structural change; every other layer is dlomix's.
    variant="bibi": the second encoder layer bidirectional, g/2 units per direction (the same output width g, so
    the metadata layer and the decoder are unchanged). variant="mlpdec": the decoder GRU replaced by a learned
    position embedding added to the repeated latent vector, then two per-position dense layers of width d, then
    dlomix's DecoderAttentionLayer, as before: no recurrence.

    The variants are not in dlomix, so this class overrides two private builders of the model,
    _build_encoders and _build_decoder: the one accepted use of private dlomix names in this repository
    (docs/dlomix-0.4.0.md, docs/dlomix_candidates.md, 11)."""

    def __init__(self, variant=None, **kwargs):
        self.variant = variant  # before super().__init__, which builds the layers
        super().__init__(**kwargs)

    def _build_encoders(self):
        super()._build_encoders()
        if self.variant == "bibi":
            b, g = self.recurrent_layers_sizes
            self.sequence_encoder = tf.keras.Sequential([
                tf.keras.layers.Bidirectional(tf.keras.layers.GRU(units=b, return_sequences=True, **gru_kernel_kwargs())),
                tf.keras.layers.Dropout(rate=self.dropout_rate),
                tf.keras.layers.Bidirectional(tf.keras.layers.GRU(units=g // 2, return_sequences=True, **gru_kernel_kwargs())),
                tf.keras.layers.Dropout(rate=self.dropout_rate),
            ])

    def _build_decoder(self):
        if self.variant != "mlpdec":
            return super()._build_decoder()
        d = self.regressor_layer_size
        self.decoder = tf.keras.Sequential([
            PositionEmbedding(name="positions"),
            tf.keras.layers.TimeDistributed(tf.keras.layers.Dense(d, activation="relu"), name="decoder_dense_1"),
            tf.keras.layers.Dropout(rate=self.dropout_rate),
            tf.keras.layers.TimeDistributed(tf.keras.layers.Dense(d, activation="relu"), name="decoder_dense_2"),
            tf.keras.layers.Dropout(rate=self.dropout_rate),
            DecoderAttentionLayer(self.max_ion),
        ])

    def get_config(self):
        return {**super().get_config(), "variant": self.variant}


class EpochTimer(keras.callbacks.Callback):
    """Adds `seconds` (training and validation of the epoch) to the epoch's logs, so history.csv and W&B
    record it; listed first, so the loggers after it see it."""

    def on_epoch_begin(self, epoch, logs=None):
        self.start = time.perf_counter()

    def on_epoch_end(self, epoch, logs=None):
        if logs is not None:
            logs["seconds"] = time.perf_counter() - self.start


def claim(point, rehearsal, gpu):
    """Atomically claim a config for this worker: False if finished or claimed by another."""
    run_dir = ROOT / (point["name"] + ("-rehearsal" if rehearsal else ""))
    run_dir.mkdir(parents=True, exist_ok=True)
    if (run_dir / "metrics.json").exists():
        return False
    try:
        fd = os.open(run_dir / "claim.json", os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    with os.fdopen(fd, "w") as f:
        json.dump({"host": platform.node(), "gpu": gpu, "pid": os.getpid(), "time": time.strftime("%Y-%m-%d %H:%M:%S")}, f)
    return True


def train(point, args):
    import wandb
    from wandb.integration.keras import WandbMetricsLogger

    name = point["name"] + ("-rehearsal" if args.rehearsal else "")
    run_dir = ROOT / name
    cfg = json.loads(json.dumps(CONFIG))
    del cfg["prosit"], cfg["long_max_epochs"], cfg["round2"], cfg["dropout_everywhere"], cfg["hcd"]
    dropout = bool(CONFIG["dropout_everywhere"]) or point["variant"] == "dropout"
    cfg.update(name=point["name"], series=point["series"], changed=point["changed"], model=point["model"],
               variant=point["variant"], round2=point["round2"], macs_per_spectrum=macs(point["model"], point["variant"]),
               dropout_applied=dropout)  # see CONFIG["dropout_everywhere"]
    cfg["data"].update(source=args.data, seed=point["seed"])
    if args.data == "hcd":
        cfg["cid_counterpart"] = point["cid_counterpart"]
    base_run = BASE_RUN
    if args.rehearsal and not (BASE_RUN / "config.json").exists():  # e.g. on the Mac: experiment 1's rehearsal
        base_run = BASE_RUN.with_name(f"{args.data}-rehearsal")
    base = json.loads((base_run / "config.json").read_text())
    cfg["data"].update(processed=base["data"]["processed"], sources=base["data"]["sources"], base_run=str(base_run))
    if point["long"] or point["round2"]:
        cfg["train"]["max_epochs"] = CONFIG["long_max_epochs"]
    if args.data == "hcd":
        cfg["train"]["max_epochs"] = CONFIG["hcd"]["max_epochs"]
    cfg["long"] = point["long"]
    if args.rehearsal:
        cfg["train"]["max_epochs"] = REHEARSAL["max_epochs"]
    keras.utils.set_random_seed(cfg["data"]["seed"])

    # 1. data: experiment 1's processed dataset of this source, its splits in memory
    dataset = load_processed_dataset(cfg["data"]["processed"])
    if args.rehearsal:
        dataset.hf_dataset = DatasetDict({s: d.select(range(min(REHEARSAL["rows"][s], len(d))))
                                          for s, d in dataset.hf_dataset.items()})
    dataset.batch_size, dataset.enable_tf_dataset_cache = cfg["train"]["batch_size"], True
    start = time.perf_counter()
    train_data, val_data, test_data = dataset.tensor_train_data, dataset.tensor_val_data, dataset.tensor_test_data
    load_seconds = time.perf_counter() - start
    cfg["data"]["rows"] = {s: len(d) for s, d in dataset.hf_dataset.items()}
    clr = cfg["train"]["cyclic_lr"]
    step_size = clr["half_cycle_epochs"] * len(train_data)  # batches per epoch
    cfg["train"]["cyclic_lr_resolved"] = {"base_lr": clr["min_lr"], "max_lr": clr["max_lr"], "step_size": step_size,
                                          "mode": "exp_range", "gamma": clr["decay_per_cycle"] ** (1 / (2 * step_size))}

    # 2. model: dlomix's Prosit, or a variant of it, with the arguments the dataset fixes taken from it
    arguments = dict(point["model"], dropout_rate=point["model"]["dropout_rate"] if dropout else 0.0)
    if point["variant"] in ("bibi", "mlpdec"):
        model = PrositVariant.from_dataset(dataset, variant=point["variant"], **arguments)
    else:
        model = PrositIntensityPredictor.from_dataset(dataset, **arguments)
    model.compile(optimizer=keras.optimizers.Adam(cfg["train"]["learning_rate"]), loss=masked_spectral_distance,
                  metrics=["mse", masked_pearson_correlation_distance], jit_compile=cfg["train"]["jit_compile"])

    # 3. train
    project = "dlomix-prosit-grid" + ("-hcd" if args.data == "hcd" else "") + f"-v{DLOMIX_VERSION}"
    run = wandb.init(project=project + ("-rehearsal" if args.rehearsal else ""), name=name,
                     group=point["series"], config=cfg, dir=run_dir)
    (run_dir / "config.json").write_text(json.dumps(cfg, indent=2, default=str))  # as the run starts
    callbacks = [
        EpochTimer(),  # first: the loggers below record its `seconds`
        CyclicLR(**cfg["train"]["cyclic_lr_resolved"]),
        keras.callbacks.EarlyStopping(**cfg["train"]["early_stopping"], restore_best_weights=True),
        keras.callbacks.ModelCheckpoint(run_dir / "checkpoint.keras", monitor="val_loss", save_best_only=True),
        keras.callbacks.CSVLogger(run_dir / "history.csv"),
        WandbMetricsLogger(log_freq=cfg["train"]["wandb_log_freq"]),
    ]
    start = time.perf_counter()
    model.fit(train_data, validation_data=val_data, epochs=cfg["train"]["max_epochs"],
              verbose=cfg["train"]["verbose"], callbacks=callbacks)
    train_seconds = time.perf_counter() - start

    # 4. test: post-processed as Prosit does, then the spectral angle per spectrum (and Koina's on the same spectra)
    start = time.perf_counter()
    predictions = model.predict(test_data, verbose=0)
    predict_seconds = time.perf_counter() - start
    test = score_intensity_predictions(predictions, dataset, columns=KEEP)
    if os.environ.get("KOINA_DIR"):  # joined by row position
        koina = pq.read_table(Path(os.environ["KOINA_DIR"]) / KOINA_FILE, columns=["koina_preds"]).column(0)
        test["spectral_angle_koina"] = score_intensity_predictions(
            koina.take(test["position"].to_numpy()).to_pylist(), dataset, columns=[])["spectral_angle"]

    # 5. store
    history = pd.read_csv(run_dir / "history.csv")
    best = int(history["val_loss"].idxmin())
    metrics = {
        f"sa_median_{args.data}": float(test["spectral_angle"].median()),
        f"sa_mean_{args.data}": float(test["spectral_angle"].mean()),
        "weights": int(sum(np.prod(w.shape) for w in model.weights)), "macs_per_spectrum": cfg["macs_per_spectrum"],
        "epochs": len(history), "best_epoch": best + 1, "best_val_loss": float(history["val_loss"][best]),
        "train_loss_at_best": float(history["loss"][best]),
        "seconds_per_epoch": float(history["seconds"].median()),
        "seconds_to_best_epoch": float(history["seconds"][:best + 1].sum()),
        "train_seconds": train_seconds, "in_memory_load_seconds": load_seconds,
        "test_spectra_per_second": len(test) / predict_seconds,  # with the input pipeline: see the benchmark
    }
    if "spectral_angle_koina" in test:
        metrics[f"sa_median_koina_{args.data}"] = float(test["spectral_angle_koina"].median())
    test.drop(columns=[LABEL]).to_parquet(run_dir / "predictions.parquet")  # labels: Hub, by position
    InferencePipeline.from_model_and_dataset(model, dataset).save(str(run_dir / "pipeline"), overwrite=True)
    cfg["model_config"] = {k: v for k, v in model.get_config().items() if k != "alphabet"}
    cfg["environment"] = {"dlomix": dlomix.__version__, "tensorflow": tf.__version__, "keras": keras.__version__,
                          "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
                          "gpus": [tf.config.experimental.get_device_details(g).get("device_name")
                                   for g in tf.config.list_physical_devices("GPU")],
                          "host": platform.node(), "wandb_run": run.url}
    (run_dir / "config.json").write_text(json.dumps(cfg, indent=2, default=str))
    (run_dir / "metrics.json").write_text(json.dumps(metrics, indent=2))  # last: marks the run finished
    run.summary.update(metrics)
    run.finish()
    print(json.dumps(metrics, indent=2))


def push(repo_id):
    """Every finished run (not rehearsals) to one private Hub repo, a folder per config: pipeline/,
    config.json, metrics.json, history.csv; plus grid.csv, one row per config."""
    from huggingface_hub import HfApi

    api = HfApi()
    api.create_repo(repo_id, private=True, exist_ok=True)
    rows = []
    for point in grid(include_round2=True):
        run_dir = ROOT / point["name"]
        if not (run_dir / "metrics.json").exists():
            print(f"{point['name']}: not finished, skipped")
            continue
        rows.append({"name": point["name"], "series": point["series"], **point["model"],
                     **json.loads((run_dir / "metrics.json").read_text())})
        api.upload_folder(repo_id=repo_id, folder_path=str(run_dir), path_in_repo=point["name"],
                          allow_patterns=["pipeline/*", "config.json", "metrics.json", "history.csv"],
                          commit_message=f"{point['name']}")
        print(f"{point['name']}: pushed")
    table = ROOT / "grid.csv"
    pd.DataFrame(rows).to_csv(table, index=False)
    api.upload_file(path_or_fileobj=str(table), path_in_repo="grid.csv", repo_id=repo_id, commit_message="grid.csv")
    readme = ROOT / "README.md"  # how to load the bundles, and where the results are
    readme.write_text(f"""# dlomix Prosit intensity, sizing grid on Prosit-2020 CID

Experiment 1D of dlomix-publication (`experiments/01d_prosit_grid.py`, `docs/report_prosit_grid.md`): {len(rows)}
models trained from scratch with dlomix {DLOMIX_VERSION}, one folder each, named
`e<embedding>_b<BiGRU>_g<second GRU>_d<decoder>_p<dropout setting x 10>` with suffixes `_s<seed>`, `_long` (up to
200 epochs), `_dropout` (dropout applied, at the rate `p` names), `_bibi` (bidirectional second layer), `_mlpdec` (no recurrence in the
decoder). `grid.csv`: arguments and metrics of every model; median spectral angle on the CID test split.

Load a bundle (`folder/pipeline`) with `dlomix.pipelines.InferencePipeline.load(path)`. The `_bibi` and `_mlpdec`
models are subclasses defined in `experiments/01d_prosit_grid.py`: import that file first, e.g. with
`importlib.util.spec_from_file_location`, so Keras finds the classes. All other bundles load with dlomix alone.
""")
    api.upload_file(path_or_fileobj=str(readme), path_in_repo="README.md", repo_id=repo_id, commit_message="README")
    tag = f"v{DLOMIX_VERSION}"  # main holds the newest grid; each dlomix version keeps its tag
    if any(t.name == tag for t in api.list_repo_refs(repo_id).tags):
        api.delete_tag(repo_id, tag=tag)
    api.create_tag(repo_id, tag=tag)
    print(f"https://huggingface.co/{repo_id}")


def main():
    global BASE_RUN, ROOT, KOINA_FILE
    args = argparse.ArgumentParser()
    args.add_argument("--data", choices=sorted(SOURCES), default="cid", help="hcd: the four-point check (decision 32)")
    args.add_argument("--list", action="store_true", help="print the grid and exit")
    args.add_argument("--next", action="store_true", help="train the next unclaimed config; exit 3 when none is left")
    args.add_argument("--run", metavar="NAME", help="train one config by name")
    args.add_argument("--push", metavar="REPO_ID", help="push every finished run to one private Hub repo")
    args.add_argument("--rehearsal", action="store_true", help="small subsets, 1 epoch")
    args.add_argument("--gpu", help="GPU index 0-3 (or GPU in .env); handled by select_gpu")
    args = args.parse_args()
    BASE_RUN, ROOT, KOINA_FILE = SOURCES[args.data]
    if args.data == "hcd":
        points = hcd_grid()
    else:
        points = grid(include_round2=True if args.rehearsal else None)  # rehearsals: round 2 before it is enabled
    if args.list:
        for p in points:
            done = (ROOT / p["name"] / "metrics.json").exists()
            print(f"{p['name']:34s} {p['series']:12s} {macs(p['model'], p['variant']) / 1e6:7.1f}M MACs  {'done' if done else ''}")
        return
    if args.push:
        if args.data != "cid":
            sys.exit("--push is for the CID grid (the HCD runs go to the Hub only on OS's call)")
        return push(args.push)
    if not args.rehearsal and (dlomix.__version__ != DLOMIX_VERSION or "site-packages" not in dlomix.__file__):
        sys.exit(f"real runs need dlomix {DLOMIX_VERSION} installed from PyPI; found {dlomix.__version__} at {dlomix.__file__}")
    if platform.system() == "Linux" and len(tf.config.list_physical_devices("GPU")) != 1:
        sys.exit(f"expected exactly one visible GPU, CUDA_VISIBLE_DEVICES={os.environ.get('CUDA_VISIBLE_DEVICES')}")
    gpu = os.environ.get("CUDA_VISIBLE_DEVICES")
    if args.run:
        chosen = [p for p in points if p["name"] == args.run]
        if not chosen:
            sys.exit(f"no config named {args.run}; see --list")
        if not claim(chosen[0], args.rehearsal, gpu):
            sys.exit(f"{args.run} is finished or claimed (delete its claim.json to retry)")
        return train(chosen[0], args)
    if args.next:
        for p in points:
            if claim(p, args.rehearsal, gpu):
                return train(p, args)
        print("nothing left to train")
        sys.exit(3)
    sys.exit("give --list, --next, --run NAME or --push REPO_ID")


if __name__ == "__main__":
    main()
