"""Check that the paper's Listing 1 (Section 2.1) runs on dlomix 0.4.0 (docs/handoff_listing1_check.md).

    python tools/check_listing1.py --gpu N --run a|b|c [--base REPO_OR_PATH] [--tag TAG] [--learning-rate 1e-2]

The listing sits between the markers `# --- Listing 1 ---` and `# --- end ---`, its placeholders filled.
Lines marked `# check:` belong to the check, not to the listing (a seeded subset of 2,000 training and
1,000 validation spectra as in notebooks/guide_02_finetune.ipynb, 30 epochs, patience 3).
--run a: the listing verbatim; b: plus the method one-hot column (the guide's line);
c: b plus EarlyStopping(restore_best_weights=True). --learning-rate 1e-2 (check only) makes early stopping
trigger, to see which epoch's weights finetune.model holds without and with restore_best_weights.
After the listing it prints the answers to the handoff's questions 1-8. The fine-tuned bundle is saved to a
temporary folder, reloaded and used to predict; nothing is pushed and nothing is written to runs/.
Report: reports/listing1_check.md (by hand, from the printed output).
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


load_env()  # HF_TOKEN, HF_HOME, GPU; see .env.example
select_gpu()

import importlib.metadata
import inspect
import tempfile
from pathlib import Path

import dlomix  # noqa: E402  (after select_gpu; before keras: sets KERAS_BACKEND)
import numpy as np
import tensorflow as tf
from datasets import DatasetDict
from huggingface_hub import HfApi

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--gpu")
parser.add_argument("--run", choices=["a", "b", "c"], required=True)
parser.add_argument("--base", default="Wilhelmlab/dlomix-prosit-intensity-combined", help="Hub repo id (or a local bundle)")
parser.add_argument("--tag", default="v0.3.1", help="revision of --base (no v0.4.0 tag on 2026-11-17)")
parser.add_argument("--learning-rate", type=float, default=1e-4, help="check only: e.g. 1e-2 to force early stopping")
args = parser.parse_args()
if platform.system() == "Linux" and len(tf.config.list_physical_devices("GPU")) != 1:
    sys.exit("exactly one GPU must be visible")

BASE, TAG = args.base, args.tag
DATA, COMMIT = "Wilhelmlab/prospect-pyroglu-e-ms2", "026d1add7ed96dd27c20d30143917f6becd1f84a"  # experiment 2's pin
EPOCHS, PATIENCE = 30, 3  # the listing: 200, 8


def subset(data):
    """The guide's subset: 2,000 training and 1,000 validation spectra, seeded; the whole test split."""
    return DatasetDict({"train": data["train"].shuffle(seed=42).select(range(2_000)),
                        "val": data["val"].shuffle(seed=42).select(range(1_000)), "test": data["test"]})


print(f"== run ({args.run}, rate {args.learning_rate:g}): dlomix {dlomix.__version__} at {dlomix.__file__}")

# --- Listing 1 ---
import keras
from datasets import load_dataset
from dlomix.pipelines import FineTunePipeline, InferencePipeline
from dlomix.reports import evaluate_intensity

base = InferencePipeline.from_pretrained(BASE, revision=TAG)
data = load_dataset(DATA, revision=COMMIT)   # train / val / test
if args.run != "a":  # check: run (a) leaves the next line out
    data = data.map(lambda x: {"method_onehot": [float(x["method_nbr"] == 1), float(x["method_nbr"] == 2)]})
data = subset(data)  # check: small subset

finetune = FineTunePipeline.from_pretrained(
    base, data,
    initialization_strategy="best-fit",   # or "mean", "random"
    trainable="new_tokens",               # or "embedding", "all"
    learning_rate=args.learning_rate, epochs=EPOCHS,  # check: 1e-4 and 200 in the listing
)
history = finetune.finetune(callbacks=[keras.callbacks.EarlyStopping(  # check: `history =` kept for the checks
    patience=PATIENCE, restore_best_weights=args.run == "c")])         # check: run (c) restores

scores = evaluate_intensity(finetune.model, finetune.dataset, split="test")
print(finetune.new_tokens, scores["spectral_angle"].median())

with tempfile.TemporaryDirectory() as tmp:  # check: saved and reloaded, not pushed
    finetune.to_inference_pipeline().save(tmp, overwrite=True)
    bundle = InferencePipeline.load(tmp)
    rows = data["test"].select(range(5)).select_columns(["modified_sequence", *bundle.preprocessor.model_features])
    reloaded = bundle.predict(rows.to_dict())
    in_memory = finetune.to_inference_pipeline().predict(rows.to_dict())
# --- end ---

print("\n== checks")
print("1 revision:", TAG, "->", HfApi().model_info(BASE, revision=TAG).sha if not Path(BASE).exists() else "local")

new = finetune.new_tokens
for name in data:
    seqs = data[name]["modified_sequence"]
    without = sum(not any(t in s for t in new) for s in seqs)
    print(f"2 {name}: {len(seqs)} spectra, {without} without a new token ({without / len(seqs):.1%})")

reference = InferencePipeline.from_pretrained(BASE, revision=TAG).model  # a fresh copy of the base weights
new_rows = [finetune.model.alphabet[t] for t in new]
changed = []
for w_ref, w_base, w_new in zip(reference.weights, base.model.weights, finetune.model.weights):
    a, b, c = w_ref.numpy(), w_base.numpy(), w_new.numpy()
    assert np.array_equal(a, b), f"the listing's base model changed: {w_ref.path}"
    if a.shape != c.shape:  # the embedding: known rows must be unchanged
        same = np.array_equal(a, c[:len(a)])  # new rows come after the known ones
        print(f"3 {w_new.path}: {a.shape} -> {c.shape}, known rows unchanged: {same}; "
              f"new rows {new_rows} differ from their best-fit source: "
              f"{[not np.array_equal(c[r], a[base.model.alphabet[finetune.best_fit_info[t]['old_token']]]) for t, r in zip(new, new_rows)]}")
        changed += [] if same else [w_new.path]
    elif not np.array_equal(a, c):
        changed.append(w_new.path)
print(f"3 weights other than the new rows that changed: {changed or 'none'} (of {len(reference.weights)})")

val = history.history["val_loss"]
now = finetune.model.evaluate(finetune.dataset.tensor_val_data, verbose=0, return_dict=True)["loss"]
print(f"4 epochs trained {len(val)}, best epoch {int(np.argmin(val)) + 1}; val loss: starting "
      f"{history.starting_val_loss:.5f}, best {min(val):.5f}, last {val[-1]:.5f}, finetune.model {now:.5f}; "
      f"kept_model={history.kept_model}")
print(f"5 scores columns {list(scores.columns)}; {len(scores)} test spectra; "
      f"median SA {scores['spectral_angle'].median():.4f}")
fit = finetune.best_fit_info
print("6 new_tokens", new, "| best-fit:", {t: (v["old_token"], round(float(v["eval"]), 4)) for t, v in fit.items()})
print(f"7 keras {keras.__version__}, tensorflow {tf.__version__}, backend {keras.backend.backend()}, "
      f"keras.callbacks.EarlyStopping is tf.keras.callbacks.EarlyStopping: "
      f"{keras.callbacks.EarlyStopping is tf.keras.callbacks.EarlyStopping}")
print("8 dlomix requires:", [r for r in importlib.metadata.requires("dlomix") if "extra ==" not in r])
print(f"save/load: reloaded prediction {reloaded.shape}, finite {np.isfinite(reloaded).all()}, "
      f"equal to the in-memory pipeline's {np.allclose(reloaded, in_memory)}")
print("push_to_hub", inspect.signature(InferencePipeline.push_to_hub), "on", type(finetune.to_inference_pipeline()).__name__)
