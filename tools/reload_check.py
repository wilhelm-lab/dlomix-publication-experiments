"""Reload check: a stored inference bundle, loaded in a fresh environment, against the predictions its run stored.

    python tools/reload_check.py BUNDLE --stored runs/.../predictions.parquet --device gpu|cpu [--rows N]
                                 [--pipeline DIR] [--out reports/reload_check]
    python tools/reload_check.py LABEL --repo REPO [--folder DIR] --stored ... --device cpu   # any Hub repo (WP23-5)
    python tools/reload_check.py --report [--out reports/reload_check]

BUNDLE is one of cid, hcd, combined (loaded with `InferencePipeline.from_pretrained` from the Hub repo
Wilhelmlab/dlomix-prosit-intensity-<name> at the tag v0.4.0; private: HF_TOKEN) or e3 (a fine-tuned bundle of
experiment 3, not on the Hub: `InferencePipeline.load(--pipeline)`). Meant to run in an environment that did not
train the models (exchange/request_figure2_reload_v2.4.md item 2): a new virtual environment with dlomix 0.4.0
from PyPI and nothing else of this repository, an empty HF_HOME. It imports dlomix, datasets, pyarrow, pandas,
numpy only.

The inputs are the raw test rows of the Hub split the run recorded (dataset and commit in the run's config.json,
read from --config, default next to --stored), selected at the stored `position`s: the bundle's own preprocessing
turns the sequences into tensors, no processed dataset is read. The one input the Hub rows lack is
`method_onehot` ([CID, HCD] from `method_nbr`), which the experiment scripts add and the combined and fine-tuned
bundles need. Predictions are scored with `dlomix.reports.score_intensity_predictions` on a test split built
from the same raw rows with the bundle's settings, as the run's `evaluate_intensity` scored them (negatives clipped,
impossible ions -1, base peak 1, SA against the Hub's `intensities_raw`). Compared with the stored rows, joined by position (raw_file and scan_number checked):
the largest absolute difference of a predicted intensity (all 174 entries), the largest absolute difference of the
SA per spectrum, the median SA (reloaded and stored, six decimals).

--repo (WP23-5): load from that Hub repository at the tag v0.4.0 instead, the whole repo with
`InferencePipeline.from_pretrained`, or with --folder one folder of it (`snapshot_download` of that folder, then
`InferencePipeline.load`: dlomix 0.4.0 has no `subfolder`); BUNDLE is then a free label for the output file. Experiment
2's runs read the full test split of their modification dataset (no config name).

--device cpu hides every GPU (CUDA_VISIBLE_DEVICES=-1) before TensorFlow loads; gpu needs CUDA_VISIBLE_DEVICES set
to one index. --rows N keeps the first N stored rows of each test split (the combined run: per source).
Writes <out>/<bundle>-<device>-<host>.json; --report collects them into reports/reload_check_v0.4.0.{md,csv}.
"""

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

HUB = {"cid": "Wilhelmlab/dlomix-prosit-intensity-cid", "hcd": "Wilhelmlab/dlomix-prosit-intensity-hcd",
       "combined": "Wilhelmlab/dlomix-prosit-intensity-combined"}
TAG = "v0.4.0"
CHUNK = 200_000  # rows per prediction step


def args_():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("bundle", nargs="?", help="cid, hcd, combined, e3; with --repo a free label")
    p.add_argument("--repo", help="a Hub repository to load from at the tag v0.4.0 (WP23-5)")
    p.add_argument("--folder", help="with --repo: one folder of it holding a bundle")
    p.add_argument("--stored", help="the run's predictions.parquet")
    p.add_argument("--config", help="the run's config.json (default: next to --stored)")
    p.add_argument("--pipeline", help="e3: the stored bundle folder")
    p.add_argument("--device", choices=["gpu", "cpu"])
    p.add_argument("--rows", type=int, help="first N stored rows of each test split")
    p.add_argument("--out", default="reports/reload_check")
    p.add_argument("--report", action="store_true")
    return p.parse_args()


def main():
    a = args_()
    if a.report:
        return report(Path(a.out))
    if not (a.bundle and a.stored and a.device):
        sys.exit("BUNDLE, --stored and --device are needed (or --report)")
    if not a.repo and a.bundle not in ("cid", "hcd", "combined", "e3"):
        sys.exit("BUNDLE is cid, hcd, combined or e3 unless --repo is given")
    if a.bundle == "e3" and not a.pipeline:
        sys.exit("e3: the bundle is not on the Hub, give --pipeline")
    if a.device == "cpu":
        os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
    elif not os.environ.get("CUDA_VISIBLE_DEVICES", "").isdigit():
        sys.exit("--device gpu: set CUDA_VISIBLE_DEVICES to one GPU index")
    hf_home = os.environ.get("HF_HOME", "~/.cache/huggingface")
    cache_files_at_start = sum(1 for _ in Path(hf_home).expanduser().rglob("*") if _.is_file()) \
        if Path(hf_home).expanduser().exists() else 0

    import numpy as np
    import pyarrow.parquet as pq
    import dlomix
    import tensorflow as tf
    from datasets import load_dataset
    from huggingface_hub import HfApi, hf_hub_download, snapshot_download
    from dlomix.pipelines import InferencePipeline
    from dlomix.data import FragmentIonIntensityDataset
    from dlomix.reports import score_intensity_predictions

    gpus = [tf.config.experimental.get_device_details(g).get("device_name") for g in tf.config.list_physical_devices("GPU")]
    if (a.device == "gpu") != bool(gpus) or len(gpus) > 1:
        sys.exit(f"--device {a.device}, but TensorFlow sees GPUs {gpus}")
    stored_path = Path(a.stored)
    cfg = json.loads(Path(a.config or stored_path.parent / "config.json").read_text())

    # 1. the bundle
    t0 = time.time()
    if a.pipeline:  # a local bundle folder (experiment 3, or a rehearsal)
        source = {"path": str(a.pipeline)}
        pipeline = InferencePipeline.load(a.pipeline)
        weights = Path(a.pipeline) / "model.keras"
    elif a.repo:  # WP23-5: any repository, whole or one folder
        commit = HfApi().model_info(a.repo, revision=TAG).sha
        source = {"repo": a.repo, "revision": TAG, "commit": commit, "folder": a.folder}
        if a.folder:
            root = snapshot_download(a.repo, revision=TAG, allow_patterns=f"{a.folder}/*")
            pipeline = InferencePipeline.load(str(Path(root) / a.folder))
            weights = Path(root) / a.folder / "model.keras"
        else:
            pipeline = InferencePipeline.from_pretrained(a.repo, revision=TAG)
            weights = Path(hf_hub_download(a.repo, "model.keras", revision=TAG))
    else:
        repo = HUB[a.bundle]
        commit = HfApi().model_info(repo, revision=TAG).sha
        source = {"repo": repo, "revision": TAG, "commit": commit}
        pipeline = InferencePipeline.from_pretrained(repo, revision=TAG)
        weights = Path(hf_hub_download(repo, "model.keras", revision=TAG))
    source["model_sha256"] = hashlib.sha256(weights.read_bytes()).hexdigest()
    load_seconds = time.time() - t0
    prep = pipeline.preprocessor
    print(f"{a.bundle}: {source}; inputs {prep.input_columns}, features {prep.model_features}")

    # 2. the stored rows, per test split (Hub dataset, config, commit)
    columns = ["position", "raw_file", "scan_number", "intensities_pred", "spectral_angle"]
    names = pq.ParquetFile(stored_path).schema_arrow.names
    stored = pq.read_table(stored_path, columns=columns + (["source"] if "source" in names else [])).to_pandas()
    if "sources" in cfg["data"]:  # experiment 1: Prosit-2020 HCD and/or CID
        splits = [(repo, None, commit) for repo, commit in cfg["data"]["sources"].items()]
        if "source" not in stored:
            stored["source"] = splits[0][0]
    else:  # experiment 3: one config of the PTM-groups dataset; experiment 2: a modification dataset's test split
        (repo, commit), = cfg["data"]["source"].items()
        splits = [(repo, stored_path.parent.name if repo.endswith("ptm-groups-ms2") else None, commit)]
        stored["source"] = repo

    rows = []
    for repo, name, commit in splits:
        part = stored[stored["source"] == repo].reset_index(drop=True)
        if a.rows:
            part = part.iloc[:a.rows]
        positions = part["position"].to_numpy()
        files = {"test": "data/test-*.parquet"} if name is None and "Prosit-2020" in repo else None  # experiment 1: the test split only
        hub = load_dataset(repo, name, revision=commit, data_files=files, split="test",
                           verification_mode="no_checks" if files else None)
        hub = hub.select(positions).flatten_indices()
        table = hub.data.table
        for c in ("raw_file", "scan_number"):
            assert np.array_equal(table[c].to_numpy(), part[c].to_numpy()), f"{repo}: {c} differs at the stored positions"
        if "method_onehot" in prep.model_features:
            hub = hub.map(lambda b: {"method_onehot": [[float(m == 1), float(m == 2)] for m in b["method_nbr"]]},
                          batched=True)
        hub = hub.add_column("position", positions)
        sa_new, max_int, same_mask, predict_seconds = [], 0.0, True, 0.0
        mask_differs, label_masked, pred_masked = 0, 0, 0  # -1 in the prediction (post-processing) vs in the label
        for i in range(0, len(hub), CHUNK):
            chunk = hub.select(range(i, min(i + CHUNK, len(hub))))
            t1 = time.time()
            raw = pipeline.predict(chunk, verbose=0)  # the bundle's own preprocessing of the raw rows
            predict_seconds += time.time() - t1
            # scored as the run scored them: dlomix's post-processing and SA, on the same rows as a test split
            scoring = FragmentIonIntensityDataset(test_data_source=chunk, data_format="hf", label_column="intensities_raw",
                                                  alphabet=dict(prep.alphabet), dataset_columns_to_keep=["position"],
                                                  **prep.dataset_settings)
            out = score_intensity_predictions(raw, scoring, columns=["position"])
            assert np.array_equal(out["position"].to_numpy(), chunk["position"]), "scoring reordered or dropped rows"
            new = np.stack(out["intensities_pred"].to_numpy()).astype(np.float64)
            old = np.stack(part["intensities_pred"].iloc[i:i + CHUNK].to_numpy())
            assert new.shape == old.shape
            same_mask &= bool(np.array_equal(new == -1, old == -1))
            max_int = max(max_int, float(np.abs(new - old).max()))
            sa_new.append(out["spectral_angle"].to_numpy())
            label = np.stack(out["intensities_raw"].to_numpy())
            mask_differs += int(np.sum((label == -1) != (new == -1)))
            label_masked, pred_masked = label_masked + int(np.sum(label == -1)), pred_masked + int(np.sum(new == -1))
            print(f"  {repo} rows {i:,}-{i + len(chunk):,}: largest intensity difference so far {max_int:.3g}")
        sa_new = np.concatenate(sa_new)
        d_sa = np.abs(sa_new - part["spectral_angle"].to_numpy())
        rows.append({
            "bundle": a.bundle, "split": repo.split("/")[-1] + (f"/{name}" if name else ""), "device": a.device,
            "host": platform.node().split(".")[0], "gpu": gpus[0] if gpus else None, "rows": len(part),
            "max_abs_intensity": max_int, "max_abs_sa": float(d_sa.max()),
            "rows_sa_over_1e-6": int((d_sa > 1e-6).sum()),
            "median_sa_reloaded": float(np.median(sa_new)),
            "median_sa_stored": float(np.median(part["spectral_angle"])), "same_mask": same_mask,
            "entries_label_minus1": label_masked, "entries_pred_minus1": pred_masked,
            "entries_masks_differ": mask_differs,
            "predict_seconds": round(predict_seconds, 1)})
        print(json.dumps(rows[-1]))

    result = {"rows": rows, "source": source, "load_seconds": round(load_seconds, 1),
              "stored": str(stored_path), "inputs": {"dataset": [s[:2] for s in splits],
                                                     "commits": [s[2] for s in splits]},
              "environment": {"dlomix": dlomix.__version__, "dlomix_file": dlomix.__file__,
                              "tensorflow": tf.__version__, "python": platform.python_version(),
                              "platform": platform.platform(), "hf_home": hf_home,
                              "hf_home_files_at_start": cache_files_at_start,
                              "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"), "gpus": gpus,
                              "venv": sys.prefix}}
    out_dir = Path(a.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{a.bundle.replace('/', '_')}-{a.device}-{platform.node().split('.')[0]}{'-' + str(a.rows) if a.rows else ''}.json"
    path.write_text(json.dumps(result, indent=2))
    print(f"wrote {path}")


def report(out_dir):
    import pandas as pd
    results = [json.loads(p.read_text()) for p in sorted(out_dir.glob("*.json"))]
    if not results:
        sys.exit(f"no results in {out_dir}")
    table = pd.DataFrame([{**r, "commit": (res["source"].get("commit") or "")[:7],
                           "tensorflow": res["environment"]["tensorflow"]}
                          for res in results for r in res["rows"]])
    order = {"cid": 0, "hcd": 1, "combined": 2, "e3": 3}
    table = table.sort_values(["bundle", "split", "device", "host", "rows"],
                              key=lambda s: s.map(order) if s.name == "bundle" else s).reset_index(drop=True)
    csv = Path("reports/reload_check_v0.4.0.csv")
    table.to_csv(csv, index=False)
    fmt = {"max_abs_intensity": "{:.2e}", "max_abs_sa": "{:.2e}", "median_sa_reloaded": "{:.6f}",
           "median_sa_stored": "{:.6f}"}
    cols = ["bundle", "split", "device", "host", "rows", "max_abs_intensity", "max_abs_sa", "rows_sa_over_1e-6",
            "median_sa_reloaded", "median_sa_stored", "same_mask"]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for d in table.to_dict("records"):
        lines.append("| " + " | ".join(fmt[c].format(d[c]) if c in fmt else f"{d[c]:,}" if c == "rows" else str(d[c])
                                       for c in cols) + " |")
    md = Path("reports/reload_check_v0.4.0.md")
    md.write_text(md.read_text().split("<!-- table -->")[0] + "<!-- table -->\n\n" + "\n".join(lines) + "\n"
                  if md.exists() and "<!-- table -->" in md.read_text() else "\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"wrote {csv}, {md}")


if __name__ == "__main__":
    main()
