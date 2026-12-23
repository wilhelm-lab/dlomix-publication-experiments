"""Publish the submission artifacts to the Hub (WP23 steps 2 and 3, exchange/request_artifacts_wp23.md).

    python tools/publish_artifacts.py build-k25                 # the one experiment-2 bundle the run did not store
    python tools/publish_artifacts.py stage NAME                # NAME: subsets, data-size, ptm-groups, model-size
    python tools/publish_artifacts.py upload NAME [--apply]     # private repo, upload, tag v0.4.0, verify hashes
    python tools/publish_artifacts.py base-cards [--apply]      # the three base models: README on main only
    python tools/publish_artifacts.py cards NAME [--apply]      # a new repo's README on main only (WP23-8)

Run from the repository root on the server, after tools/artifacts_inventory.py (reports/artifacts_wp23/).
Staging is artifacts_stage/<NAME>/ (git-ignored). The run files are hard links, so every staged file is the stored
bytes, and the upload checks each model.keras on the Hub against the run's SHA-256. The one exception is the bundle
build-k25 makes (OS, reply to WP23): cit-noq / all-weights / best-fit / K25 selected its starting model, which the
run kept only as initial.keras. Nothing is re-saved through push_to_hub. Without --apply, upload, base-cards and
cards print what they would do.

The model cards show the one-call load `InferencePipeline.from_pretrained(repo, subfolder=..., revision="v0.4.0")`
(dlomix 0.4.2 or later, released 2026-12-23) next to the snapshot_download form for 0.4.0 and 0.4.1. `cards` rebuilds
a new repository's README.md from the index.csv (and, for subsets, the parquet files) at the tag v0.4.0, commits only
README.md on main, and checks that the tag did not move and that no other file changed (WP23-8).
"""
import argparse, hashlib, json, os, re, shutil, sys
from pathlib import Path

import pandas as pd

for line in Path(".env").read_text().splitlines() if Path(".env").exists() else []:
    k, _, v = line.strip().partition("=")
    if k in ("HF_TOKEN", "HF_HOME") and v and k not in os.environ:
        os.environ[k] = v.strip().strip("'\"")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "-1")  # CPU only: nothing here trains

ORG, TAG, DLOMIX = "Wilhelmlab", "v0.4.0", "0.4.0"
STAGE, INV = Path("artifacts_stage"), Path("reports/artifacts_wp23")
BUILT = STAGE / "built" / "cit-noq/all-weights/best-fit/K25"
K25_RUN = Path("runs/02_finetune_cit-noq-peptide-axis/best-fit/p25")
REPOS = {"subsets": (f"{ORG}/dlomix-finetuning-subsets", "dataset"),
         "data-size": (f"{ORG}/dlomix-prosit-intensity-finetuning-data-size", "model"),
         "ptm-groups": (f"{ORG}/dlomix-prosit-intensity-finetuning-ptm-groups", "model"),
         "model-size": (f"{ORG}/dlomix-prosit-intensity-model-size", "model")}
BASE = f"{ORG}/dlomix-prosit-intensity-combined"
BASE_COMMIT = "44eacfcc9d34721dd1b3fd4c3e83149495d5b474"
DATASETS = {"cit-noq": "Wilhelmlab/prospect-cit-ms2", "phospho": "Wilhelmlab/prospect-phospho-ms2",
            "pyroglu-e": "Wilhelmlab/prospect-pyroglu-e-ms2", "pyroglu-q": "Wilhelmlab/prospect-pyroglu-q-ms2",
            "ogalnac": "Wilhelmlab/prospect-ogalnac-ms2", "oglcnac": "Wilhelmlab/prospect-oglcnac-ms2"}
PINS = {"Wilhelmlab/prospect-cit-ms2": "e4beccd30ab8aa386f12aecf4ff1464826f958ae",
        "Wilhelmlab/prospect-phospho-ms2": "fbb89b6bb265e392b31374743fe0eda15b5ce8a2",
        "Wilhelmlab/prospect-pyroglu-e-ms2": "026d1add7ed96dd27c20d30143917f6becd1f84a",
        "Wilhelmlab/prospect-pyroglu-q-ms2": "61a5582f48d750652055789c3d72db713916987f",
        "Wilhelmlab/prospect-ogalnac-ms2": "eb3d69d5071f3e1d7e628098e8b0544a1139f2a1",
        "Wilhelmlab/prospect-oglcnac-ms2": "12ec59b98356c5e4e0430ad23332b7676357ca3a",
        "Wilhelmlab/prospect-ptm-groups-ms2": "a542643ab074b2868d8466646339d080dccaae8a",
        "Wilhelmlab/Prosit-2020-HCD": "24036b50e4b87ee408c1135b91fd800d614fa3c3",
        "Wilhelmlab/Prosit-2020-CID": "d67c4c466fe649300c8561dcaabbb71970e483fe"}
HASH_NOTE = ("Model files and hashes: a `model.keras` uploaded earlier with dlomix's `push_to_hub` (the three base "
             "models, first under `omsh/`) is not byte-identical to the run's own file, because `push_to_hub` saves "
             "the model again; the predictions are identical (reload check, `reports/reload_check_v0.4.0.md` of the "
             "code repository). Two hashes for one model are therefore not two models.")
OPT_NOTE = ("Some model files carry the optimizer's state (Adam), which inference does not use: those files are "
            "about 43 MB, the others about 14.5 MB, for the same architecture. The files are uploaded exactly as the "
            "runs stored them, so every SHA-256 in `index.csv` is the run's.")
METHOD_NOTE = ("`method_onehot`: the fragmentation method as a one-hot vector `[CID, HCD]`, built from the datasets' "
               "`method_nbr` (1 = CID, 2 = HCD), e.g. `[[float(m == 1), float(m == 2)] for m in method_nbr]`.")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def link(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def stage_bundle(pipeline, extra, dst):
    """The bundle's files byte for byte into dst/, plus the run files in extra (name -> path)."""
    for f in sorted(Path(pipeline).iterdir()):
        link(f, dst / f.name)
    for name, f in extra.items():
        link(Path(f), dst / name)
    assert sha256(dst / "model.keras") == sha256(Path(pipeline) / "model.keras")
    return sha256(dst / "model.keras")


def features(pipeline):
    return json.loads((Path(pipeline) / "dlomix_preprocessor.json").read_text())["model_features"]


def load_snippet(repo, folder, extra=""):
    return f"""With dlomix 0.4.2 or later, in one call (only that folder is downloaded):

```python
from dlomix.pipelines import InferencePipeline
{extra}
pipeline = InferencePipeline.from_pretrained("{repo}", subfolder="{folder}", revision="{TAG}")
```

With dlomix 0.4.0 or 0.4.1, which have no `subfolder` argument, download the folder, then load it:

```python
from huggingface_hub import snapshot_download
from dlomix.pipelines import InferencePipeline
{extra}
folder = "{folder}"
root = snapshot_download("{repo}", revision="{TAG}", allow_patterns=f"{{folder}}/*")
pipeline = InferencePipeline.load(f"{{root}}/{{folder}}")
```"""


def index_snippet(repo):
    return f"""```python
import pandas as pd
from huggingface_hub import hf_hub_download

index = pd.read_csv(hf_hub_download("{repo}", "index.csv", revision="{TAG}"))
```"""


def cell(v):
    """A table cell: empty where nothing was measured, never `nan`."""
    if v is None or (isinstance(v, float) and v != v):
        return ""
    return f"{v:.4f}" if isinstance(v, float) else str(v)


def md_table(df):
    cols = list(df.columns)
    rows = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        rows.append("| " + " | ".join(cell(v) for v in r) + " |")
    return "\n".join(rows)


def example_row(index, folder):
    """One row of index.csv as a two-column table, every value as stored (floats rounded)."""
    r = index[index.folder == folder]
    assert len(r) == 1, folder
    return md_table(pd.DataFrame({"column": r.columns, "value": list(r.iloc[0])}))


# ---------------------------------------------------------------------------------------------- build-k25
def build_k25():
    """Wrap the K25 run's initial.keras with the run's preprocessor (as make_initial_models.py does) and check its
    median SA on the run's test rows against the value the run stored for that model (initial_sa_median)."""
    import keras
    import numpy as np
    from datasets import load_dataset
    from dlomix.data import FragmentIonIntensityDataset
    from dlomix.pipelines import InferencePipeline
    from dlomix.reports import score_intensity_predictions
    metrics = json.loads((K25_RUN / "metrics.json").read_text())
    assert metrics["selected"] == "initial", metrics["selected"]
    tuned = InferencePipeline.load(str(K25_RUN / "lr1e-04" / "pipeline"))  # same preprocessor for all rates
    out = BUILT / "pipeline"
    InferencePipeline(keras.models.load_model(K25_RUN / "initial.keras"), tuned.preprocessor).save(str(out), overwrite=True)
    built = InferencePipeline.load(str(out))
    # the run's test rows: the positions its scored predictions hold (the same test split for every rate)
    stored = pd.read_parquet(K25_RUN / "lr1e-04" / "predictions.parquet", columns=["position", "raw_file", "scan_number"])
    cfg = json.loads((K25_RUN / "config.json").read_text())
    (repo, commit), = cfg["data"]["source"].items()
    hub = load_dataset(repo, revision=commit, split="test").select(stored["position"].to_numpy()).flatten_indices()
    assert hub["raw_file"] == stored["raw_file"].tolist() and hub["scan_number"] == stored["scan_number"].tolist()
    hub = hub.map(lambda b: {"method_onehot": [[float(m == 1), float(m == 2)] for m in b["method_nbr"]]}, batched=True)
    hub = hub.add_column("position", stored["position"].to_numpy())
    prep = built.preprocessor
    scoring = FragmentIonIntensityDataset(test_data_source=hub, data_format="hf", label_column="intensities_raw",
                                          alphabet=dict(prep.alphabet), dataset_columns_to_keep=["position"],
                                          **prep.dataset_settings)
    res = {}
    for name, model in (("built bundle", built), ("initial.keras with the run's preprocessor",
                         InferencePipeline(keras.models.load_model(K25_RUN / "initial.keras"), tuned.preprocessor))):
        out_ = score_intensity_predictions(model.predict(hub, verbose=0), scoring, columns=["position"])
        res[name] = (np.stack(out_["intensities_pred"].to_numpy()), out_["spectral_angle"].to_numpy())
    (a_int, a_sa), (b_int, b_sa) = res.values()
    check = {"rows": len(hub), "median_sa_built": float(np.median(a_sa)), "initial_sa_median_stored": metrics["initial_sa_median"],
             "abs_diff_median_sa": abs(float(np.median(a_sa)) - metrics["initial_sa_median"]),
             "max_abs_intensity_vs_initial_keras": float(np.abs(a_int - b_int).max()),
             "max_abs_sa_vs_initial_keras": float(np.abs(a_sa - b_sa).max()),
             "model_sha256": sha256(out / "model.keras"), "initial_keras_sha256": sha256(K25_RUN / "initial.keras"),
             "note": "the run stored no per-spectrum predictions of its starting model, only initial_sa_median"}
    (BUILT / "check.json").write_text(json.dumps(check, indent=2))
    print(json.dumps(check, indent=2))


# ---------------------------------------------------------------------------------------------- stage
def stage_data_size(dst):
    inv = pd.read_csv(INV / "models_exp2.csv")
    rows = []
    for r in inv.to_dict("records"):
        folder = dst / r["folder"]
        if r["bundle_exists"]:
            sha = stage_bundle(r["pipeline"], {"config.json": Path(r["run"]) / "config.json",
                                               "metrics.json": Path(r["run"]) / "metrics.json"}, folder)
            assert sha == r["model_sha256"]
            how = "stored"
        else:  # the K25 exception
            assert r["folder"] == "cit-noq/all-weights/best-fit/K25", r["folder"]
            sha = stage_bundle(BUILT / "pipeline", {"config.json": K25_RUN / "config.json",
                                                    "metrics.json": K25_RUN / "metrics.json",
                                                    "initial.json": K25_RUN / "initial.json"}, folder)
            how = "built from initial.keras"
        rows.append({"folder": r["folder"], "dataset": r["dataset"], "approach": r["approach"],
                     "initialization": r["initialization"], "K": r["K"], "selected": r["selected"], "bundle": how,
                     "sa_median_test": r["sa_median"], "forgetting": r["forgetting"], "model_sha256": sha,
                     "model_bytes": (folder / "model.keras").stat().st_size, "run": r["run"]})
    index = pd.DataFrame(rows)
    index.to_csv(dst / "index.csv", index=False)
    (dst / "README.md").write_text(card_data_size(index))
    return index


K_ORDER = ["25", "50", "100", "250", "500", "1000", "2500", "5000", "10000", "all"]


def card_data_size(index):
    cfg = json.loads((Path(index.run.iloc[0]) / "config.json").read_text())
    index = index.assign(K=index.K.astype(str))
    counts = index.groupby(["dataset", "approach"]).size().unstack().reset_index()
    sizes = index.groupby("dataset").K.apply(lambda k: ", ".join(f"`K{x}`" for x in K_ORDER if x in set(k)))
    repo, example = REPOS["data-size"][0], "phospho/all-weights/best-fit/K100"
    return f"""---
library_name: dlomix
tags: [dlomix, proteomics, fragment-ion-intensity, prosit]
---

# Prosit intensity models fine-tuned on K labeled peptides (data-size experiment)

The data-size experiment of the DLOmix paper: the combined Prosit intensity base model
([`{BASE}`](https://huggingface.co/{BASE}), tag `{TAG}`, commit `{BASE_COMMIT[:7]}`) fine-tuned for one new
modification on K labeled peptides (K = 25 to 10,000, or all), for six modification datasets, four initializations of
the new token's embedding and two approaches. Trained with dlomix {DLOMIX} (TensorFlow). This repository holds the
models of the seed-42 draw ({len(index)} models), one folder each.

- Data: K peptides drawn from the dataset's training split (seed 42; the draws are nested: the first K peptides of one
  seeded permutation), all their spectra, split 80/20 into training and validation by a hash of the peptide sequence;
  early stopping on the validation loss (patience {cfg['train'].get('patience', 5)}); the model kept is the one with the lowest
  validation loss, or the starting model if training did not improve it (`selected` = `initial`). Test: the
  dataset's full test split. The drawn peptides and spectra are in
  [`{REPOS['subsets'][0]}`](https://huggingface.co/datasets/{REPOS['subsets'][0]}) (`peptide_draws`).
- Each folder: the stored inference bundle (`dlomix_inference_pipeline.json`, `dlomix_preprocessor.json`,
  `model.keras`), the run's `config.json` and `metrics.json`. {int((index.bundle != 'stored').sum())} folder
  (`cit-noq/all-weights/best-fit/K25`) holds a bundle built after the run from its `initial.keras` (the selected
  starting model, which the run stored without its preprocessor) and that run's preprocessor, with the run's
  `initial.json`; `index.csv`, column `bundle`, says which.
- Inputs: `modified_sequence` (`[N-term]-SEQUENCE-[C-term]`, UNIMOD notation), `collision_energy_aligned_normed`,
  `precursor_charge_onehot`, `method_onehot`. {METHOD_NOTE}

## Folders

One folder per model: `<dataset>/<approach>/<initialization>/K<k>/`.

- `<dataset>`: {', '.join(f'`{d}`' for d in DATASETS)} (the Hub datasets are listed below).
- `<approach>`: `all-weights` (all weights trained, learning rate 1e-4) or `new-embeddings` (only the new token's
  embedding trained, learning rate 1e-3).
- `<initialization>` of the new token's embedding: `best-fit`, `mean`, `random` or `unmodified` (the unmodified
  residue's row).
- `K<k>`: the number of labeled peptides, up to the number the dataset's training split holds:
""" + "\n".join(f"  - `{d}`: {sizes[d]}" for d in DATASETS) + f"""

## Index

`index.csv` in the repository root has one row per folder, with the scores, forgetting, hashes and source run of every
model. Columns: `folder`; `dataset`, `approach`, `initialization`, `K` (the parts of the folder name); `selected` (the
learning rate whose model was kept, or `initial` for the starting model); `bundle` (`stored`, or `built from
initial.keras`); `sa_median_test` (median spectral angle on the dataset's test split); `forgetting` (drop in median
spectral angle on 50,000 test spectra of unmodified peptides of Prosit 2020 against the base model; 0 for
`new-embeddings` by design); `model_sha256` and `model_bytes` (of `model.keras`); `run` (the run's folder in the
paper's code repository). Read it with:

{index_snippet(repo)}

## Example

The folder `{example}/`: phosphorylation, all weights trained, best-fit initialization, 100 labeled peptides.
Its row of `index.csv`:

{example_row(index, example)}

{load_snippet(repo, example)}

{OPT_NOTE}

{HASH_NOTE}

## Datasets

| dataset | Hub dataset | commit |
|---|---|---|
""" + "\n".join(f"| `{d}` | [`{r}`](https://huggingface.co/datasets/{r}) | `{PINS[r]}` |" for d, r in DATASETS.items()) + f"""

`cit-noq` is `prospect-cit-ms2` without the spectra of peptides that carry pyro-glutamate from glutamine.

## Models per dataset and approach

{md_table(counts)}
"""


def stage_ptm_groups(dst):
    inv = pd.read_csv(INV / "models_exp3.csv")
    inv = inv[inv.reported]
    rows = []
    for r in inv.to_dict("records"):
        folder, run = dst / r["folder"], Path(r["run"])
        m = json.loads((run / "metrics.json").read_text()) if (run / "metrics.json").exists() else {}
        if r["kind"] == "fine-tuned":
            extra, sa, kind = {"config.json": run / "config.json", "metrics.json": run / "metrics.json"}, m["sa_median"], "fine-tuned"
        elif r["initialization"] == "base":
            # no stored test SA for this model (the runs' sa_median_base is the unexpanded base model's)
            extra, sa, kind = {}, None, "base model, new token copied from the unmodified residue"
        else:
            extra, sa, kind = {"initial.json": run / "initial.json"}, m["sa_median_before"], "before fine-tuning"
        sha = stage_bundle(r["pipeline"], extra, folder)
        assert sha == r["model_sha256"]
        rows.append({"folder": r["folder"], "group": r["group"], "kind": kind, "approach": r["approach"],
                     "initialization": r["initialization"], "sa_median_test": sa, "model_sha256": sha,
                     "model_bytes": (folder / "model.keras").stat().st_size, "source": r["pipeline"]})
    index = pd.DataFrame(rows)
    forget = pd.read_csv("reports/results/ptm_groups/forgetting.csv").dropna(subset=["group"])
    fmap = {(g, s): d for g, s, d in zip(forget.group, forget.strategy, forget.sa_median_drop)}
    index["forgetting"] = [fmap.get((g, s)) if a == "all-weights" else (0.0 if a == "new-embeddings" else None)
                           for g, s, a in zip(index.group, index.initialization, index.approach)]
    index.to_csv(dst / "index.csv", index=False)
    (dst / "README.md").write_text(card_ptm_groups(index))
    return index


def card_ptm_groups(index):
    repo, example = REPOS["ptm-groups"][0], "R_UNIMOD_7/all-weights/best-fit"
    groups = sorted(index.group.unique())
    assert len(groups) == 20 and not {"S_UNIMOD_21", "T_UNIMOD_21"} & set(groups), groups
    token = lambda g: g.replace("_UNIMOD_", "[UNIMOD:") + "]"
    return f"""---
library_name: dlomix
tags: [dlomix, proteomics, fragment-ion-intensity, prosit, ptm]
---

# Prosit intensity models for 20 PTM groups (PTM-group experiment)

The PTM-group experiment of the DLOmix paper: the combined Prosit intensity base model
([`{BASE}`](https://huggingface.co/{BASE}), tag `{TAG}`, commit `{BASE_COMMIT[:7]}`) extended by one new token per
group of [`Wilhelmlab/prospect-ptm-groups-ms2`](https://huggingface.co/datasets/Wilhelmlab/prospect-ptm-groups-ms2)
(commit `{PINS['Wilhelmlab/prospect-ptm-groups-ms2']}`) and fine-tuned on that group. Trained with dlomix {DLOMIX}
(TensorFlow). The repository holds the 20 groups the paper reports, which are all groups of the dataset except
phosphorylated serine and threonine (`S[UNIMOD:21]`, `T[UNIMOD:21]`): {len(index)} models.

Three kinds of model per group, all used by the paper's rescoring example:

- **fine-tuned**: trained on the group's spectra, split by peptide 70/10/20 (seed 42), with early stopping on the
  validation loss (patience 5). Each folder holds the run's `config.json` and `metrics.json`.
- **before fine-tuning**: the base model with the new token added and initialized, not trained; built from the run's
  `initial.keras` and the run's preprocessor (`experiments/04r_rescoring/scripts/make_initial_models.py`), with the
  run's `initial.json` (for best-fit: the token chosen and the scores of every candidate).
- **base model**: the base model with the new token's embedding copied from the unmodified residue's (e.g.
  `K[UNIMOD:1]` from `K`), no training (`experiments/04r_rescoring/scripts/make_base_models.py`). No run files.

The rescoring example used, per group, the base model, the three models before fine-tuning, the three fine-tuned with
all weights, and best-fit with only the new embedding trained.

Inputs: `modified_sequence` (`[N-term]-SEQUENCE-[C-term]`, UNIMOD notation), `collision_energy_aligned_normed`,
`precursor_charge_onehot`, `method_onehot`. {METHOD_NOTE}

## Folders

- Fine-tuned: `<group>/<approach>/<initialization>/`.
- Before fine-tuning: `<group>/initial/<initialization>/`.
- Base model: `<group>/initial/base/`.

The parts take these values:

- `<group>`: the new token, written as a folder name (`R[UNIMOD:7]` is `R_UNIMOD_7`):
  {', '.join(f'`{g}`' for g in groups)}.
- `<approach>`: `all-weights` (all weights trained, learning rate 1e-4) or `new-embeddings` (only the new token's
  embedding trained, learning rate 1e-2).
- `<initialization>` of the new token's embedding: `best-fit`, `mean` or `random`.

## Index

`index.csv` in the repository root has one row per folder, with the scores, forgetting, hashes and source folder of
every model. Columns: `folder`; `group`; `kind` (`fine-tuned`, `before fine-tuning`, or `base model, new token
copied from the unmodified residue`); `approach` (`initial` for the two kinds that were not trained);
`initialization` (`base` for the base model); `sa_median_test` (median spectral angle on the group's test split;
empty for the base model, which has no stored value); `model_sha256` and `model_bytes` (of `model.keras`); `source`
(the stored bundle's folder in the paper's code repository); `forgetting` (drop in median spectral angle on 50,000
test spectra of unmodified peptides of Prosit 2020 against the base model; 0 for `new-embeddings` by design; empty
where not measured). Read it with:

{index_snippet(repo)}

## Example

The folder `{example}/`: citrullination (`{token('R_UNIMOD_7')}`), all weights trained, best-fit initialization.
Its row of `index.csv`:

{example_row(index, example)}

{load_snippet(repo, example)}

{OPT_NOTE}

{HASH_NOTE}
"""


def stage_model_size(dst):
    inv = pd.read_csv(INV / "models_exp1d.csv")
    rows = []
    for r in inv.to_dict("records"):
        folder = dst / r["folder"]
        sha = stage_bundle(r["pipeline"], {"config.json": Path(r["run"]) / "config.json",
                                           "metrics.json": Path(r["run"]) / "metrics.json"}, folder)
        assert sha == r["model_sha256"]
        m = json.loads((Path(r["run"]) / "metrics.json").read_text())
        rows.append({"folder": r["folder"], "source": r["source"], "configuration": r["configuration"],
                     "weights": m.get("weights"), "subclass": any(v in r["run_name"] for v in ("_bibi", "_mlpdec")),
                     "sa_median_test": r["sa_median"], "model_sha256": sha,
                     "model_bytes": (folder / "model.keras").stat().st_size, "run": r["run"]})
    index = pd.DataFrame(rows)
    index.to_csv(dst / "index.csv", index=False)
    (dst / "README.md").write_text(card_model_size(index))
    return index


def card_model_size(index):
    repo = REPOS["model-size"][0]
    sub = index[index.subclass].folder.tolist()
    return f"""---
library_name: dlomix
tags: [dlomix, proteomics, fragment-ion-intensity, prosit]
---

# Prosit intensity models of different sizes (model-size experiment)

The model-size experiment of the DLOmix paper: Prosit intensity models trained from scratch on Prosit 2020 with
dlomix {DLOMIX} (TensorFlow), one training setup for all, differing only in the model's arguments.
{int((index.source == 'cid').sum())} configurations on CID
([`Wilhelmlab/Prosit-2020-CID`](https://huggingface.co/datasets/Wilhelmlab/Prosit-2020-CID), commit
`{PINS['Wilhelmlab/Prosit-2020-CID']}`) and {int((index.source == 'hcd').sum())} on HCD
([`Wilhelmlab/Prosit-2020-HCD`](https://huggingface.co/datasets/Wilhelmlab/Prosit-2020-HCD), commit
`{PINS['Wilhelmlab/Prosit-2020-HCD']}`).

- Folders: `cid/<name>/`, `hcd/<name>/`, named `e<embedding>_b<first (bidirectional) GRU>_g<second GRU>_d<decoder>_p<dropout x 10>`;
  `_long`: up to 200 epochs; `_bibi`: a bidirectional second GRU layer; `_mlpdec`: a decoder without recurrence.
  The column `configuration` gives the four sizes as embedding/GRU/GRU/decoder.
- Each folder: the stored inference bundle, the run's `config.json` and `metrics.json`.
- Inputs: `modified_sequence`, `collision_energy_aligned_normed`, `precursor_charge_onehot` (no `method_onehot`).
- `index.csv`: `sa_median_test` is the median spectral angle on the source's test split, `weights` the number of
  weights, `subclass` whether the model needs its class definition.

**Subclasses.** {len(sub)} models are a subclass of dlomix's `PrositIntensityPredictor` (`PrositVariant`, with
`PositionEmbedding`), registered with Keras under the package `experiment1d`: {', '.join(f'`{f}`' for f in sub)}.
Their class definition is in `experiments/01d_prosit_grid.py` of the paper's code repository; import that file
before loading (it does nothing else on import), e.g. as `tools/benchmark_inference.py --classes` does. All other
models load with dlomix alone.

## Load one model

{load_snippet(repo, "cid/e32_b256_g512_d512_p3")}

{OPT_NOTE}

{HASH_NOTE}

## Index

{md_table(index[['folder', 'configuration', 'weights', 'subclass', 'sa_median_test']])}
"""


def stage_subsets(dst):
    """Three configurations: forgetting_set, replay_pool, peptide_draws; checks against pool.json and cells.csv."""
    from datasets import load_dataset
    meta = json.loads(Path("reports/replay/pool.json").read_text())
    fmeta = json.loads(Path("reports/forgetting/forgetting_set.json").read_text())
    digest = lambda t: hashlib.sha256("\n".join(f"{s}\t{p}" for s, p in zip(t["source"], t["position"])).encode()).hexdigest()
    checks = {}
    forget = pd.read_parquet("reports/forgetting/forgetting_set.parquet")
    pool = pd.read_parquet("reports/replay/pool.parquet")
    for name, t, split in (("forgetting_set", forget, "test"), ("replay_pool", pool, "train")):
        t = t.copy()
        t.insert(t.columns.get_loc("source") + 1, "commit", [PINS[s] for s in t["source"]])
        t.insert(t.columns.get_loc("commit") + 1, "split", split)
        (dst / name).mkdir(parents=True, exist_ok=True)
        t.to_parquet(dst / name / f"{name}.parquet", index=False)
        checks[name] = {"rows": len(t), "sha256_source_position": digest(t)}
    checks["forgetting_set"]["recorded"] = meta["forgetting_set_sha256"]
    checks["replay_pool"]["recorded"] = meta["sha256_source_position"]
    # the runs' configs record the same two (experiment 2 with --replay)
    recorded = set()
    for f in Path("runs").glob("02_finetune_*replay*/*/*/config.json"):
        rep = json.loads(f.read_text()).get("replay") or {}
        recorded.add((rep.get("pool_sha256"), rep.get("forgetting_set_sha256")))
    checks["runs_replay_configs"] = sorted(map(list, recorded))
    # draws: one per (dataset, K, seed); the 4 initializations x 2 approaches of a draw must hold the same positions
    cells = pd.read_csv("reports/results/peptide_axis/cells.csv")
    seqs, draws, mism, counts = {}, [], [], []
    for d, repo in DATASETS.items():
        seqs[d] = load_dataset(repo, revision=PINS[repo], split="train").to_pandas()["modified_sequence"].tolist()
    for (d, k, s), g in cells.groupby(["dataset", "K", "seed"], sort=False):
        parts = {}
        for c in g.itertuples():
            pos = {p: pd.read_parquet(Path(c.run) / f"{p}_positions.parquet")["position"].to_numpy() for p in ("train", "val")}
            pep = {p: len({seqs[d][i] for i in pos[p]}) for p in pos}
            counts.append({"run": c.run, "spectra_ok": len(pos["train"]) == c.spectra_train and len(pos["val"]) == c.spectra_val,
                           "peptides_ok": pep["train"] == c.peptides_train and pep["val"] == c.peptides_val,
                           "peptides": pep, "expected": (c.peptides_train, c.peptides_val)})
            key = {p: tuple(sorted(pos[p])) for p in pos}
            if parts and key != parts:
                mism.append(c.run)
            parts = parts or key
        repo = DATASETS[d]
        for p, positions in parts.items():
            for i in positions:
                draws.append((d, repo, PINS[repo], "train", str(k), int(s), p, int(i), seqs[d][i]))
    draws = pd.DataFrame(draws, columns=["dataset", "source", "commit", "split", "K", "seed", "part", "position", "peptide"])
    (dst / "peptide_draws").mkdir(parents=True, exist_ok=True)
    draws.to_parquet(dst / "peptide_draws" / "peptide_draws.parquet", index=False)
    c = pd.DataFrame(counts)
    checks["peptide_draws"] = {"rows": len(draws), "draws": int(draws.groupby(["dataset", "K", "seed"]).ngroups),
                               "runs": len(c), "runs_spectra_equal": int(c.spectra_ok.sum()),
                               "runs_peptides_equal": int(c.peptides_ok.sum()), "runs_with_other_positions": mism,
                               "peptides_differ": c[~c.peptides_ok].head(5).to_dict("records")}
    for name in ("forgetting_set", "replay_pool", "peptide_draws"):
        checks.setdefault(name, {})["parquet_sha256"] = sha256(dst / name / f"{name}.parquet")
    (dst.parent / "subsets_checks.json").write_text(json.dumps(checks, indent=2, default=str))
    (dst / "README.md").write_text(card_subsets(len(forget), len(pool), draws, checks))
    print(json.dumps(checks, indent=2, default=str))
    return checks


def card_subsets(n_forget, n_pool, draws, checks):
    meta = json.loads(Path("reports/replay/pool.json").read_text())
    fmeta = json.loads(Path("reports/forgetting/forgetting_set.json").read_text())
    assert n_forget == fmeta["rows"] and n_pool == meta["size"], (n_forget, n_pool)
    comp = draws.groupby(["dataset", "K", "seed", "part"]).agg(spectra=("position", "size"), peptides=("peptide", "nunique"))
    comp = comp.unstack("part").reset_index()
    comp.columns = [" ".join(x).strip() if isinstance(x, tuple) else x for x in comp.columns]
    order = {k: i for i, k in enumerate(K_ORDER)}
    comp = comp.sort_values(["dataset", "K", "seed"], key=lambda s: s.map(order) if s.name == "K" else s)
    return f"""---
license: other
license_name: as-the-sources
tags: [proteomics, mass-spectrometry, dlomix]
configs:
- config_name: forgetting_set
  data_files: forgetting_set/forgetting_set.parquet
- config_name: replay_pool
  data_files: replay_pool/replay_pool.parquet
- config_name: peptide_draws
  data_files: peptide_draws/peptide_draws.parquet
---

# DLOmix fine-tuning subsets

The subsets of public datasets that the DLOmix paper's fine-tuning experiments drew: which spectra, identified by
source dataset, pinned commit, split and row position. No spectra are copied: a row points to a row of its source
dataset (`load_dataset(source, revision=commit, split=split)[position]`).

| configuration | rows | what it is |
|---|---:|---|
| `forgetting_set` | {n_forget:,} | test spectra of unmodified peptides of Prosit 2020 (HCD and CID test splits), on which forgetting is measured: the drop in median spectral angle of a fine-tuned model against the base model |
| `replay_pool` | {n_pool:,} | training spectra of Prosit 2020 in a fixed order; a replay run with ratio R adds the first R x (training spectra) rows to its training data |
| `peptide_draws` | {len(draws):,} | per modification dataset, K and seed: the peptides drawn and the positions of their spectra, `part` = `train` or `val` |

## How they were drawn

- `forgetting_set`: written by `tools/replay_pool.py` of the paper's code repository, which draws the rows the same
  way `tools/score_forgetting.py` does when it scores forgetting. It takes {fmeta['rows']:,} of the
  {fmeta['test_rows']:,} test rows of the two Prosit 2020 splits at random, without replacement, with NumPy's random
  generator seeded {fmeta['seed']}, and keeps them in row order. They are {fmeta['peptides']:,} peptides: HCD
  {fmeta['per_source']['Wilhelmlab/Prosit-2020-HCD']:,} and CID {fmeta['per_source']['Wilhelmlab/Prosit-2020-CID']:,}
  spectra.
- `replay_pool` (`tools/replay_pool.py`): the training rows of the two Prosit 2020 splits in one random order, a
  permutation with NumPy's random generator seeded {meta['seed']}. Spectra of peptides in the forgetting set are
  dropped, and the first {meta['size']:,} spectra left are kept, in that order (column `order`). Filling it took the
  first {meta['scanned']:,} rows of the order and dropped {meta['dropped_spectra']:,} spectra of
  {meta['dropped_peptides']:,} peptides. The pool holds {meta['peptides']:,} peptides: HCD
  {meta['per_source']['Wilhelmlab/Prosit-2020-HCD']:,} and CID {meta['per_source']['Wilhelmlab/Prosit-2020-CID']:,}
  spectra. A replay run with ratio R takes the first R x (its training spectra) rows.
- `peptide_draws` (`experiments/02_finetune.py`): from the training split of each modification dataset (spectra
  without a token the base model has not seen, and TMT and combPTM pools, removed first), the distinct peptides are
  sorted and permuted with `numpy.random.default_rng(seed)`; a draw of K takes the first K of that permutation and
  all their spectra, so the draws are nested within a seed. Seeds 42 (every K), 43 and 44 (K = 25, 50, 100, 250).
  Each peptide goes to validation if the first 8 hex digits of the SHA-256 of its sequence, read as a fraction of
  16^8, are below 0.2, else to training; the split is fixed per peptide, so it is nested too. `K` = `all`: every
  peptide of the split. One draw serves all four initializations and both approaches (checked: their stored
  positions are identical).

## Hashes

Two kinds, for two purposes:

- `sha256_source_position`: the SHA-256 of the lines `source<TAB>position` of a table, in its row order
  (`tools/replay_pool.py`). The paper's runs record it (`pool_sha256`, `forgetting_set_sha256` in their `config.json`):
  forgetting set `{checks['forgetting_set']['sha256_source_position']}`, replay pool
  `{checks['replay_pool']['sha256_source_position']}`. It does not change with columns or file format.
- the SHA-256 of the parquet file uploaded here: `forgetting_set.parquet` `{checks['forgetting_set']['parquet_sha256']}`,
  `replay_pool.parquet` `{checks['replay_pool']['parquet_sha256']}`, `peptide_draws.parquet`
  `{checks['peptide_draws']['parquet_sha256']}`.

## Sources

| source | commit | used by |
|---|---|---|
| [`Wilhelmlab/Prosit-2020-HCD`](https://huggingface.co/datasets/Wilhelmlab/Prosit-2020-HCD) | `{PINS['Wilhelmlab/Prosit-2020-HCD']}` | `forgetting_set` (test), `replay_pool` (train) |
| [`Wilhelmlab/Prosit-2020-CID`](https://huggingface.co/datasets/Wilhelmlab/Prosit-2020-CID) | `{PINS['Wilhelmlab/Prosit-2020-CID']}` | `forgetting_set` (test), `replay_pool` (train) |
""" + "\n".join(f"| [`{r}`](https://huggingface.co/datasets/{r}) | `{PINS[r]}` | `peptide_draws` (`{d}`, train) |" for d, r in DATASETS.items()) + f"""

`cit-noq` is `prospect-cit-ms2` without the spectra of peptides that carry pyro-glutamate from glutamine
(`Q[UNIMOD:28]`). License: as the sources': the Prosit 2020 rows (`forgetting_set`, `replay_pool`) Apache-2.0,
the PROSPECT rows (`peptide_draws`) CC-BY-4.0.

## Composition of `peptide_draws`

{md_table(comp)}
"""


def stage(name):
    dst = STAGE / name
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    out = {"subsets": stage_subsets, "data-size": stage_data_size, "ptm-groups": stage_ptm_groups,
           "model-size": stage_model_size}[name](dst)
    files = [p for p in dst.rglob("*") if p.is_file()]
    print(f"{dst}: {len(files)} files, {sum(p.stat().st_size for p in files) / 1e9:.2f} GB")
    if name != "subsets":  # every staged bundle loads
        from dlomix.pipelines import InferencePipeline
        if name == "model-size":
            import importlib.util
            spec = importlib.util.spec_from_file_location("model_classes", "experiments/01d_prosit_grid.py")
            spec.loader.exec_module(importlib.util.module_from_spec(spec))
        for f in out.folder:
            InferencePipeline.load(str(dst / f))
        print(f"{len(out)} bundles load")


# ---------------------------------------------------------------------------------------------- upload
def upload(name, apply):
    from huggingface_hub import HfApi
    api = HfApi()
    repo, kind = REPOS[name]
    dst = STAGE / name
    files = sorted(p.relative_to(dst).as_posix() for p in dst.rglob("*") if p.is_file() and ".cache" not in p.parts)
    print(f"{repo} ({kind}, private): {len(files)} files, {sum((dst / f).stat().st_size for f in files) / 1e9:.2f} GB")
    if not apply:
        return
    api.create_repo(repo, repo_type=kind, private=True, exist_ok=False)
    api.upload_large_folder(repo_id=repo, folder_path=str(dst), repo_type=kind, private=True)
    head = api.repo_info(repo, repo_type=kind).sha
    api.create_tag(repo, tag=TAG, revision=head, repo_type=kind)
    # verify: every file there, every LFS file's SHA-256 = the staged (= the run's) file's
    tree = {e.path: e for e in api.list_repo_tree(repo, repo_type=kind, recursive=True, revision=TAG, expand=True)
            if hasattr(e, "size")}
    missing = [f for f in files if f not in tree]
    bad = [f for f in files if f in tree and tree[f].lfs and tree[f].lfs.sha256 != sha256(dst / f)]
    report = {"repo": repo, "commit": head, "tag": TAG, "files": len(files), "on_hub": len(tree),
              "missing": missing, "lfs_sha_mismatch": bad,
              "lfs_checked": sum(1 for f in files if f in tree and tree[f].lfs)}
    (STAGE / f"{name}_upload.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    if missing or bad:
        sys.exit("upload check failed")


# ---------------------------------------------------------------------------------------------- base cards
def base_cards(apply):
    from huggingface_hub import HfApi, hf_hub_download
    api = HfApi()
    out = {}
    for n, sources in (("cid", ["Wilhelmlab/Prosit-2020-CID"]), ("hcd", ["Wilhelmlab/Prosit-2020-HCD"]),
                       ("combined", ["Wilhelmlab/Prosit-2020-HCD", "Wilhelmlab/Prosit-2020-CID"])):
        repo = f"{ORG}/dlomix-prosit-intensity-{n}"
        run = Path("runs/01_base_models") / n
        m = json.loads((run / "metrics.json").read_text())
        sa = {k: v for k, v in m.items() if k.startswith("sa_median") and isinstance(v, float)}
        feats = features(run / "pipeline")
        old = Path(hf_hub_download(repo, "README.md", revision=TAG)).read_text()
        head = old.split("## Usage")[0].replace(f"# omsh/dlomix-prosit-intensity-{n}", f"# {repo}")
        hub_sha = [e for e in api.list_repo_tree(repo, revision=TAG, expand=True) if e.path == "model.keras"][0].lfs.sha256
        run_sha = sha256(run / "pipeline" / "model.keras")
        cols = "\n    ".join(f'"{c}": [...],  # one entry per sequence' for c in feats)
        text = head + f"""## Usage

```python
from dlomix.pipelines import InferencePipeline

pipeline = InferencePipeline.from_pretrained("{repo}", revision="{TAG}")
predictions = pipeline.predict({{
    "modified_sequence": ["PEPTIDEK", "ACDEM[UNIMOD:35]K"],
    {cols}
}})
```

> Load under the same `DLOMIX_BACKEND` (tensorflow) used when the pipeline was saved.

## Training and test data

Experiment 1 of the DLOmix paper, trained with dlomix {DLOMIX} (TensorFlow); the model is the tag `{TAG}`.

| dataset | commit |
|---|---|
""" + "\n".join(f"| [`{s}`](https://huggingface.co/datasets/{s}) | `{PINS[s]}` |" for s in sources) + f"""

Median spectral angle on the test split{'s' if len(sources) > 1 else ''}: """ + ", ".join(
            f"{k.removeprefix('sa_median').strip('_').upper() or 'all'} {v:.4f}" for k, v in sa.items() if "koina" not in k) + "." + (
            f"\n\n{METHOD_NOTE}" if "method_onehot" in feats else "") + f"""

## Model file

SHA-256 of `model.keras` at `{TAG}`: `{hub_sha}`. The run's own file has `{run_sha}`. {HASH_NOTE}
""" + ("\nThis file carries the optimizer's state (Adam), which inference does not use; that is why it is about 43 MB "
       "and the combined model's about 14.5 MB.\n" if os.path.getsize(run / "pipeline" / "model.keras") > 3e7 else "")
        out[repo] = text
        path = STAGE / "cards" / f"{n}.md"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        print(f"--- {repo}\n{text}")
        if apply:
            info = api.upload_file(path_or_fileobj=str(path), path_in_repo="README.md", repo_id=repo,
                                   commit_message="Card: datasets with commits, test SA, revision v0.4.0, method_onehot, file hashes")
            tags = {t.name: t.target_commit for t in api.list_repo_refs(repo).tags}
            out[repo] = {"main": info.oid, "v0.4.0": tags[TAG]}
            print(out[repo])
    if apply:
        (STAGE / "base_cards.json").write_text(json.dumps(out, indent=2))


# ---------------------------------------------------------------------------------------------- cards (WP23-8)
def cards(name, apply):
    """Rebuild a new repository's README.md from what is at the tag (index.csv; for subsets the parquet files and the
    staged checks), commit it alone on main, and check that the tag stayed and no other file changed."""
    from huggingface_hub import HfApi, hf_hub_download
    api = HfApi()
    repo, kind = REPOS[name]
    tag_before = {t.name: t.target_commit for t in api.list_repo_refs(repo, repo_type=kind).tags}[TAG]
    get = lambda f: hf_hub_download(repo, f, repo_type=kind, revision=TAG)
    if name == "subsets":
        checks = json.loads((STAGE / "subsets_checks.json").read_text())
        draws_file = get("peptide_draws/peptide_draws.parquet")
        assert sha256(draws_file) == checks["peptide_draws"]["parquet_sha256"]
        draws = pd.read_parquet(draws_file)
        text = card_subsets(checks["forgetting_set"]["rows"], checks["replay_pool"]["rows"], draws, checks)
    else:
        index = pd.read_csv(get("index.csv"), dtype={"K": str} if name == "data-size" else None)
        text = {"data-size": card_data_size, "ptm-groups": card_ptm_groups, "model-size": card_model_size}[name](index)
    assert not re.search(r"\bnan\b", text, re.I), "nan in the card"
    path = STAGE / "cards" / f"{name}.md"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    print(f"{repo}: {path} ({len(text.splitlines())} lines, was {len(Path(get('README.md')).read_text().splitlines())})")
    if not apply:
        return
    main_before = api.repo_info(repo, repo_type=kind).sha
    info = api.upload_file(path_or_fileobj=str(path), path_in_repo="README.md", repo_id=repo, repo_type=kind,
                           commit_message="Card: one-call load with subfolder (dlomix 0.4.2), shorter (WP23-8)")
    tree = lambda rev: {e.path: e.blob_id for e in api.list_repo_tree(repo, repo_type=kind, recursive=True, revision=rev)
                        if hasattr(e, "blob_id")}
    at_tag, at_main = tree(TAG), tree(info.oid)
    changed = sorted(f for f in at_tag.keys() | at_main.keys() if at_tag.get(f) != at_main.get(f))
    tag_after = {t.name: t.target_commit for t in api.list_repo_refs(repo, repo_type=kind).tags}[TAG]
    report = {"repo": repo, "main_before": main_before, "main": info.oid, "tag": TAG, "tag_before": tag_before,
              "tag_after": tag_after, "files": len(at_main), "changed_against_tag": changed,
              "readme_equals_local": Path(hf_hub_download(repo, "README.md", repo_type=kind, revision=info.oid)).read_text() == text}
    (STAGE / f"{name}_card_wp23-8.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    if tag_after != tag_before or changed != ["README.md"] or not report["readme_equals_local"]:
        sys.exit("card check failed")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=["build-k25", "stage", "upload", "base-cards", "cards"])
    p.add_argument("name", nargs="?", choices=list(REPOS))
    p.add_argument("--apply", action="store_true")
    a = p.parse_args()
    if a.command == "build-k25":
        build_k25()
    elif a.command == "stage":
        stage(a.name)
    elif a.command == "upload":
        upload(a.name, a.apply)
    elif a.command == "cards":
        cards(a.name, a.apply)
    else:
        base_cards(a.apply)


if __name__ == "__main__":
    main()
