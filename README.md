# DLOmix: experiment scripts and result tables

The experiment and analysis scripts, the result tables and the final figures of the paper

> **DLOmix: a deep learning framework for training, adapting, and sharing peptide property prediction models in
> proteomics.** Omar Shouman, Wassim Gabriel, Eva Ayla Schröder, Victor-George Giurcoiu, Mathias Wilhelm.
> *Journal and DOI: to be added on publication.*

DLOmix itself is at [wilhelm-lab/dlomix](https://github.com/wilhelm-lab/dlomix) and on PyPI.

This is the state of the code **as it was run, on dlomix 0.4.0** (`SOURCE.md` names the commit it was copied from
and the few files changed before the first commit). Later commits clean up identifiers, paths and documentation
without changing what the code does. A refactored version on a later dlomix release will follow as later commits;
the tag `submission-v1` marks the state at submission.

## Experiments

One script per experiment, in `experiments/`: configuration first, then data, model, training, evaluation and the
stored outputs. Each relies on the public interface of dlomix only. Every run writes, under `runs/` (not part of
this repository): `config.json` (the settings, the pinned Hub commit of every dataset read, the environment),
`metrics.json`, `predictions.parquet`, `history.csv` and the inference bundle `pipeline/`.

| experiment | script | what it produces | in the paper |
|---|---|---|---|
| 1: base models | `experiments/01_base_models.py --data hcd\|cid\|combined` | Prosit models trained on Prosit 2020 HCD, CID and both; test-set predictions, with the published models' (Koina) for comparison | Figure 2, Figure S1; Note S2.1 (reloading, `reports/reload_check_v0.4.0.md`); the base model of experiments 2, 3 and 4r |
| 1D: model size | `experiments/01d_prosit_grid.py` (`--list`, `--next`, `--run NAME`; `--data hcd` for the HCD runs) | Prosit with smaller and changed configurations on Prosit 2020 CID, four of them also on HCD | Figure 5, Figures S6, S7, Tables S5, S6 |
| 2: fine-tuning by amount of data | `experiments/02_finetune.py --data <dataset> --strategy <initialization>` (`--peptides`: by labeled peptides; `--train new_tokens`: only the new embedding; `--replay R`: replay of pre-training spectra) | the combined model fine-tuned on six modification datasets, four initializations, two approaches | Figure 3, Notes S3.1 to S3.6; `reports/results/peptide_axis/cells.csv`, `reports/results/replay/results.csv` |
| 3: PTM groups | `experiments/03_finetune_ptms.py --ptm all --strategy <initialization>` (`--train new_tokens`) | the combined model fine-tuned on the 22 PTM groups of the hold-out dataset (`reports/ptm_groups.md`); the paper reports 20, without phospho-S and -T | Figure 4 A, Figures S2, S3, Table S8; `reports/results/ptm_groups/` |
| 4r: rescoring | `experiments/04r_rescoring/scripts/pipeline.py` and the scripts beside it (`experiments/04r_rescoring/PROVENANCE.md`) | Oktoberfest rescoring of 42 MSFragger searches (21 pools, two analyzers) with the base model and the models of experiment 3, before and after fine-tuning, CPU only | Figure 4 B, C, Figures S4, S5, Tables S3, S4; `reports/results/04r_rescoring/` |

Table S7 (datasets and splits) is computed by `tools/dataset_table_counts.py` (`reports/dataset_table_counts.md`),
Table S9 (hyperparameters) is the `CONFIG` of the scripts above. `docs/data.md` collects the facts about the datasets
that the scripts rely on.

## Figures and tables

`python tools/plot_paper_figures.py --only FINAL` draws the paper's Figures 2 to 5 and S1 to S7 into
`reports/figures/final/` (included, with `figures.md`: per panel the files and columns read and every number
printed). It reads the tables under `reports/figures/` (among them experiment 4r's 20-pool tables in
`reports/figures/04r_rescoring/20pools/`), `reports/forgetting/`, `reports/replay/` and `reports/prosit_grid/` that
are included here, and from `runs/`:

- Figures 2, 5 A and S6 read test-set predictions of experiments 1 and 1D (`runs/*/predictions.parquet`, not
  included), Figure 5 A also each 1D run's `config.json` and, for HCD, `metrics.json`: rerun the experiments. Figure 2 C also needs
  `reports/figures/01_base_models/prediction_agreement.parquet` (25 MB, not included), which
  `tools/plot_base_models.py` rebuilds from experiment 1's predictions and the Koina predictions.

The tools behind the other tables: `tools/peptide_axis_cells.py`, `tools/replay_results.py`, `tools/replay_pool.py`,
`tools/score_forgetting.py` (forgetting, on a GPU), `tools/plot_finetune_ptms.py`, `tools/plot_finetune_options.py`,
`tools/plot_prosit_grid.py`, `tools/report_prosit_grid_hcd.py`, `tools/benchmark_inference.py` (prediction speed),
`tools/reload_check.py`, `tools/check_listing1.py` (the paper's Listing 1), and for experiment 4r
`meta_analysis.py`, `peptides_min_psms.py`, `figure4_main.py`, `merge_pools.py`, `sa_limit.py` and
`results_tables.py` in `experiments/04r_rescoring/scripts/`.

- `peptide_axis_cells.py` and `replay_results.py` rebuild `reports/results/peptide_axis/cells.csv` and
  `reports/results/replay/results.csv` from the runs of experiment 2, the forgetting scores that
  `score_forgetting.py` wrote for them (`reports/forgetting/`, `reports/forgetting_f3/`) and the data cards
  `reports/finetune_data_cards.csv`, all included. The cited `cells.csv` is
  `python tools/peptide_axis_cells.py --out reports/figures/peptide_axis/replicates --forgetting reports/forgetting_f3 reports/forgetting`.
- `results_tables.py` writes the numbers of the rescoring results from experiment 4r's 21-pool tables: `meta.tsv`
  with all rows, `meta_min2psm.tsv`, `spectral_angle.tsv`, `figure4_data/cd_boxes.csv` and
  `figure4_data/d_boxes.csv`. They are not in this repository; the Zenodo record holds them (`results_tables.tar.gz`:
  `rescoring/meta/`, and the full `meta.tsv` as `reports/results/04r_rescoring/meta.tsv`).

## Result tables: `reports/results/`

The per-run and per-group tables the Supporting Information cites (Notes S3.6 and S4.11), with their column
definitions in [`reports/results/README.md`](reports/results/README.md). Each is a byte copy of the table the
analysis wrote, except `04r_rescoring/meta.tsv` and `meta_20pools.tsv`. They keep only the comparison the paper
reports, rescoring with Oktoberfest against Oktoberfest's original run (4,032 of 16,128 and 3,840 of 15,360 rows).
The 20-pool tables the figure build reads (`reports/figures/04r_rescoring/20pools/meta.tsv` and `meta_min2psm.tsv`)
are reduced the same way; `SOURCE.md` lists every file that differs from its source. The rows left out compare with
MSFragger's own Percolator results, which the paper does not report; the full tables
are in the Zenodo record (below), and `meta_analysis.py` writes all rows when rerun with that baseline present.

## Data and models

On the Hugging Face Hub, under [Wilhelmlab](https://huggingface.co/Wilhelmlab); each run's `config.json` records the
commit it read.

- **Datasets:** `Wilhelmlab/Prosit-2020-HCD`, `Wilhelmlab/Prosit-2020-CID` (experiment 1),
  `Wilhelmlab/prospect-cit-ms2`, `prospect-phospho-ms2`, `prospect-pyroglu-e-ms2`, `prospect-pyroglu-q-ms2`,
  `prospect-ogalnac-ms2`, `prospect-oglcnac-ms2` (experiment 2; made by `tools/create_ptm_datasets.py` except cit),
  `prospect-ptms-ms2` and `prospect-ptm-groups-ms2` (experiment 3; `tools/create_ptm_groups.py`). The holdout of
  `prospect-ptms-ms2` was corrected once on the Hub before experiment 3 (`tools/fix_holdout_ptms.py`,
  `reports/fix_holdout_ptms.md`); its groups are listed in `reports/ptm_groups.md`. `02_finetune.py` also knows the
  keys `hexnac` and `pyroglu`, whose datasets (`Wilhelmlab/prospect-hexnac-ms2`, `prospect-pyroglu-ms2`) are not
  public; no result of the paper uses them.
- **The forgetting set, the replay pool and the peptide draws** of experiment 2: `Wilhelmlab/dlomix-finetuning-subsets`.
- **Models,** tag `v0.4.0`: the base models `Wilhelmlab/dlomix-prosit-intensity-{hcd,cid,combined}`, and three
  repositories with one folder per model: `Wilhelmlab/dlomix-prosit-intensity-finetuning-data-size` (experiment 2,
  e.g. `cit-noq/all-weights/best-fit/K25`), `Wilhelmlab/dlomix-prosit-intensity-finetuning-ptm-groups` (experiment 3,
  e.g. `K_UNIMOD_1/all-weights/best-fit`), `Wilhelmlab/dlomix-prosit-intensity-model-size` (experiment 1D, e.g.
  `cid/e64_b256_g512_d512_p3`). With dlomix 0.4.2 or later, one call loads a folder:

  ```python
  from dlomix.pipelines import InferencePipeline
  pipeline = InferencePipeline.from_pretrained("Wilhelmlab/dlomix-prosit-intensity-model-size",
                                               subfolder="cid/e64_b256_g512_d512_p3", revision="v0.4.0")
  ```

  With dlomix 0.4.0 or 0.4.1, download the folder with `huggingface_hub.snapshot_download(...,
  allow_patterns="<folder>/*")` and load it with `InferencePipeline.load`. The model cards say more.
- **Raw files** of the PTM pools rescored in experiment 4r: ProteomeXchange/PRIDE, PXD009449.
- **Search and rescoring outputs** of experiment 4r (configurations, logs, Percolator results, the full rescoring
  tables): Zenodo, *DOI to be added*.
- **Koina predictions.** Figure 2 compares with the published Prosit 2020 models; their predictions for the same
  test spectra were obtained from [Koina](https://koina.wilhelmlab.org) and are not on the Hub. Experiment 1 reads
  them from `KOINA_DIR` (`koina_preds_hcd_ce_updated.parquet`, `koina_preds_cid.parquet`) and joins them to the test
  splits by row position (`docs/data.md`).

## Setup

```bash
git clone https://github.com/wilhelm-lab/dlomix-publication-experiments.git && cd dlomix-publication-experiments
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt     # dlomix[tf-cuda]==0.4.0 (on macOS: dlomix[tf]==0.4.0)
cp .env.example .env                # see below
python -m dlomix                    # version, install path, visible GPUs
```

Experiment 4r runs in an environment of its own (`requirements-rescoring.txt`, exact versions in
`requirements-rescoring.lock`) with Percolator installed on the system.

`.env` (read by the scripts at start-up; variables set in the shell win) holds:

| variable | |
|---|---|
| `HF_TOKEN` | Hugging Face token; needed only to push models (`--push`) |
| `HF_HOME` | the Hugging Face cache, on a large disk (Prosit 2020 HCD alone is 4 GB of parquet) |
| `PROCESSED_DIR` | processed datasets, reused by later runs with the same data settings |
| `GPU` | the one GPU (0-3) a run uses; `--gpu N` overrides it. On Linux the experiment scripts do not start without it, nor with more than one GPU visible |
| `WANDB_API_KEY` | optional: Weights & Biases logs the training of each run to your own account |
| `KOINA_DIR` | the Koina predictions, for experiment 1's comparison |
| `RESCORING_SOURCE`, `FRAGPIPE_DIR` | experiment 4r, set in the shell: the folder of the MSFragger searches, mzML and FASTA files, and the FragPipe 24.0 installation; neither has a default |

**Rehearse first:** `--rehearsal` runs the same code on small subsets for one epoch, with its own output folders.
Real runs refuse any dlomix other than 0.4.0 installed from PyPI. A finished run (its `metrics.json` exists) is
skipped; `--force` reruns it.

```bash
python experiments/01_base_models.py --data combined --rehearsal --gpu 0
python experiments/01_base_models.py --data combined --gpu 0          # also hcd, cid; --push HUB_USER
python experiments/02_finetune.py --data cit-noq --strategy best-fit --proportional --learning-rates 1e-4
python experiments/03_finetune_ptms.py --ptm all --strategy best-fit  # also mean, random
```

Experiments 2 and 3 start from `runs/01_base_models/combined/pipeline`, or from a Hub id with `--base`. Each script's
`--help` and docstring give its options; each run's `config.json` records the settings it ran with.

## What is not here

- A PyTorch version of experiment 1, which the paper reports no result of.
- The one-time edits of the Hub datasets behind the pinned commits (the rewrite of the hold-outs' sequence
  notation, a relabelling in `prospect-ptms-irt`); `docs/data.md` describes them, with the commits.
- The authors' internal planning documents. Comments in the scripts that cite decision numbers, `docs/` files or
  hand-offs refer to that internal log.
- The runs themselves (`runs/`, `rescoring/`): the models are on the Hub, the rescoring outputs on Zenodo.

The Hub repositories were first under a personal namespace and now belong to the Wilhelmlab organization, under the
same names and commits. Four lines keep the former namespace, because they act on or quote the text of the public
cards: `tools/dataset_cards.py:191,195`, `tools/publish_artifacts.py:55,688` (`SOURCE.md`).

The scripts were written with the assistance of an AI coding agent (Claude, Anthropic).

## Licence

MIT, see `LICENSE`.
