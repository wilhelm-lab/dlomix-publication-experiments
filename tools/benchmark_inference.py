"""Inference speed of intensity models: spectra predicted per second, on one GPU or the CPU.

    python tools/benchmark_inference.py MODEL [MODEL ...] --processed PATH --gpu N | --cpu [THREADS]
        [--rows 10000] [--batch-sizes 1,64,1024] [--repeats 3] [--min-batches 4]

MODEL is an inference bundle (`pipeline/`), a `.keras` model or a `.tflite` model; each
must take the processed dataset's columns as named inputs. The first --rows test spectra of the processed
dataset (PROCESSED_DIR/<name>-<digest>/, as in a run's config.json) are predicted in batches; the first
batch is a warm-up, then the median time of --repeats passes is kept. A pass is at least --min-batches full
batches: a batch size above --rows / --min-batches repeats the test spectra (decision 33). Batch size 1
predicts at most 1,000 spectra. A .tflite model has a fixed batch size (its export's), so only that one is
measured. On a GPU the peak memory of each setting is TensorFlow's own counter (nvidia-smi shows the whole card
reserved); an out-of-memory setting is written with status `oom` and no speed, and that model's larger batch
sizes with status `skipped`. Adds one row per model and batch size to reports/inference_benchmark.csv (device,
threads, CPU/GPU name, host; `batches` and `repeats` per setting); the rows already there are kept.
On the Mac the Apple GPU is hidden, as in the experiments: CPU only.
"""

import argparse
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

args = argparse.ArgumentParser()
args.add_argument("models", nargs="+", help="pipeline/ folders, .keras or .tflite files")
args.add_argument("--processed", required=True, help="a processed dataset folder (its test split is predicted)")
args.add_argument("--rows", type=int, default=10_000)
args.add_argument("--batch-sizes", default="1,64,1024")
args.add_argument("--repeats", type=int, default=3)
args.add_argument("--min-batches", type=int, default=4, help="full batches per pass at least (spectra repeated)")
args.add_argument("--gpu", help="GPU index 0-3 (sets CUDA_VISIBLE_DEVICES)")
args.add_argument("--cpu", nargs="?", const=8, type=int, metavar="THREADS", help="CPU only, THREADS threads (default 8)")
args.add_argument("--out", default="reports/inference_benchmark.csv")
args.add_argument("--classes", metavar="FILE", help="a script whose registered Keras classes the models need, "
                  "e.g. experiments/01d_prosit_grid.py for its PrositVariant models")
args = args.parse_args()
if (args.gpu is None) == (args.cpu is None) and platform.system() != "Darwin":
    sys.exit("give exactly one of --gpu N or --cpu [THREADS]")
os.environ["CUDA_VISIBLE_DEVICES"] = "" if args.cpu else args.gpu or ""

import dlomix  # noqa: E402,F401  (after the device choice; sets KERAS_BACKEND)
import keras  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import tensorflow as tf  # noqa: E402

from dlomix.data import load_processed_dataset  # noqa: E402

if args.classes:  # registers the script's classes (its start-up code is guarded by __main__)
    import importlib.util  # noqa: E402

    spec = importlib.util.spec_from_file_location("model_classes", args.classes)
    spec.loader.exec_module(importlib.util.module_from_spec(spec))

SEQ = "modified_sequence"
if args.cpu:
    tf.config.threading.set_intra_op_parallelism_threads(args.cpu)
    tf.config.threading.set_inter_op_parallelism_threads(min(2, args.cpu))
if platform.system() == "Darwin":  # Apple GPU: standard GRU is slow there (dlomix README)
    tf.config.set_visible_devices([], "GPU")
gpus = tf.config.list_physical_devices("GPU")
if not args.cpu and len(gpus) != 1 and platform.system() != "Darwin":
    sys.exit(f"expected exactly one visible GPU, CUDA_VISIBLE_DEVICES={os.environ.get('CUDA_VISIBLE_DEVICES')}")


def cpu_name():
    """The processor's model name (platform.processor() is empty on most Linux hosts)."""
    if Path("/proc/cpuinfo").exists():
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    if platform.system() == "Darwin":
        return subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
    return platform.processor()


def timed(predict, data, batch, rows):
    """Median seconds of `repeats` passes over at least `min_batches` full batches of `rows` spectra (repeated when
    there are too few), after one warm-up batch. Returns (spectra per pass, seconds)."""
    rows = max(rows // batch, args.min_batches) * batch
    n = len(next(iter(data.values())))
    if rows > n:  # repeat the test spectra (decision 33)
        data = {k: np.resize(v, (rows, *v.shape[1:])) for k, v in data.items()}
    chunks = [{k: v[i:i + batch] for k, v in data.items()} for i in range(0, rows, batch)]
    predict(chunks[0])
    passes = []
    for _ in range(args.repeats):
        start = time.perf_counter()
        for chunk in chunks:
            predict(chunk)
        passes.append(time.perf_counter() - start)
    return rows, float(np.median(passes))


def keras_model(path):
    path = Path(path)
    model = keras.models.load_model(path / "model.keras" if path.is_dir() else path, compile=False)
    model.jit_compile = False  # as the experiments train: XLA finds no Conv1D kernel on the GTX 1080
    keys = [SEQ, *model.meta_data_keys] if hasattr(model, "meta_data_keys") else list(model.input)
    params = int(sum(np.prod(w.shape) for w in model.weights))
    return keys, {None: lambda x: model.predict_on_batch(x)}, params


def tflite_model(path):
    interpreter = tf.lite.Interpreter(model_path=str(path), num_threads=args.cpu or None)
    runner = interpreter.get_signature_runner()
    inputs = runner.get_input_details()
    batch = int(next(iter(inputs.values()))["shape"][0])
    dtypes = {k: d["dtype"] for k, d in inputs.items()}
    return list(inputs), {batch: lambda x: runner(**{k: v.astype(dtypes[k]) for k, v in x.items()})}, None


test = load_processed_dataset(args.processed).hf_dataset["test"]
n = min(args.rows, len(test))
device = "cpu" if args.cpu or platform.system() == "Darwin" else "gpu"
rows = []
for model_path in args.models:
    keys, predictors, params = (tflite_model if model_path.endswith(".tflite") else keras_model)(model_path)
    data = test.select(range(n)).select_columns(keys).with_format("numpy")[:]
    data = {k: np.asarray(v) for k, v in data.items()}
    for batch, predict in predictors.items():
        status = "ok"
        for size in [batch] if batch else [int(b) for b in args.batch_sizes.split(",")]:
            done = seconds = peak = None
            if status == "ok":
                if device == "gpu":
                    tf.config.experimental.reset_memory_stats("GPU:0")
                try:
                    done, seconds = timed(predict, data, size, min(n, 1_000) if size == 1 else n)
                except (tf.errors.ResourceExhaustedError, tf.errors.InternalError) as e:
                    # cuDNN's GRU reports the allocator's out-of-memory as an internal error ("Failed to call
                    # DoRnnForward"; the allocator's log above it says it ran out of memory)
                    if not isinstance(e, tf.errors.ResourceExhaustedError) and not any(
                            k in str(e) for k in ("memory", "DoRnnForward", "DoRnnBackward")):
                        raise
                    status = "oom"
                if device == "gpu":
                    peak = tf.config.experimental.get_memory_info("GPU:0")["peak"] / 2**20
            rows.append({"model": model_path, "format": "tflite" if batch else "keras", "params": params,
                         "file_mb": sum(f.stat().st_size for f in Path(model_path).rglob("*") if f.is_file()) / 1e6
                         if Path(model_path).is_dir() else Path(model_path).stat().st_size / 1e6,
                         "device": device, "threads": args.cpu, "batch_size": size, "spectra": done,
                         "batches": done // size if done else None, "repeats": args.repeats if done else None,
                         "seconds": seconds, "spectra_per_second": done / seconds if done else None,
                         "status": status, "gpu_peak_mb": peak,
                         "cpu": cpu_name(),
                         "gpu": tf.config.experimental.get_device_details(gpus[0]).get("device_name") if device == "gpu" else None,
                         "host": platform.node(), "tensorflow": tf.__version__, "processed": args.processed,
                         "date": time.strftime("%Y-%m-%d %H:%M")})
            speed = f"{done / seconds:,.0f} spectra/s" if done else status
            print(f"{model_path} [{rows[-1]['format']}, {device}, batch {size}]: {speed}"
                  + (f", peak {peak:,.0f} MB" if peak is not None else ""), flush=True)
            if status == "oom":
                status = "skipped"  # the larger batch sizes of this model: not run
        del predictors
        keras.backend.clear_session()
out = Path(args.out)
out.parent.mkdir(parents=True, exist_ok=True)
new = pd.DataFrame(rows)
if out.exists():  # the new columns (batches, repeats, status, gpu_peak_mb) are empty in the older rows
    new = pd.concat([pd.read_csv(out), new], ignore_index=True)
new.to_csv(out, index=False)
print(f"added {len(rows)} rows to {out} ({len(new)} in all)")
