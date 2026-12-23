# DLOmix: experiment scripts and result tables

Code, result tables and final figures of the paper

> **DLOmix: a deep learning framework for training, adapting, and sharing peptide property prediction models in
> proteomics.** Omar Shouman, Wassim Gabriel, Eva Ayla Schröder, Victor-George Giurcoiu, Mathias Wilhelm.
> Submitted to the *Journal of Proteome Research*.

DLOmix itself: [wilhelm-lab/dlomix](https://github.com/wilhelm-lab/dlomix) and PyPI.

The scripts are kept as they were run, on dlomix 0.4.0. The tag `submission-v1` marks the state at submission;
`SOURCE.md` says where the files come from.

## Experiments

One self-contained script per experiment, in `experiments/`.

| experiment | script | in the paper |
|---|---|---|
| 1: base models on Prosit 2020 (HCD, CID, combined) | `01_base_models.py --data hcd\|cid\|combined` | Figures 2, S1 |
| 1D: model size | `01d_prosit_grid.py` | Figures 5, S6, S7; Tables S5, S6 |
| 2: fine-tuning by amount of data, six modifications | `02_finetune.py --data <dataset> --strategy <initialization>` | Figure 3; Notes S3.1 to S3.6 |
| 3: fine-tuning on PTM groups | `03_finetune_ptms.py --ptm all --strategy <initialization>` | Figures 4 A, S2, S3; Table S8 |
| 4r: rescoring with Oktoberfest | `04r_rescoring/scripts/pipeline.py` (see `04r_rescoring/PROVENANCE.md`) | Figures 4 B, C, S4, S5; Tables S3, S4 |

Options of experiment 2: `--peptides` (`--sizes` counts labeled peptides), `--train new_tokens` (only the new
embedding; also in experiment 3), `--replay R` (replay of pre-training spectra). Each script's `--help` lists the
rest.

### Outputs

A run writes to `runs/` (not in this repository): `config.json` (settings, environment, and the Hub commit of every
dataset read), `metrics.json`, `predictions.parquet`, `history.csv` and the inference bundle `pipeline/`.

## Result tables and figures

- `reports/results/`: the per-run and per-group tables the Supporting Information cites; columns in
  [`reports/results/README.md`](reports/results/README.md).
- `reports/figures/final/`: Figures 2 to 5 and S1 to S7, with `figures.md` (what each panel reads and every number
  printed in it).
- `python tools/plot_paper_figures.py --only FINAL` redraws them from the tables under `reports/`. Figures 2, 5 A
  and S6 also read test-set predictions from `runs/`, so they need experiments 1 and 1D to be rerun first.
- `tools/` holds the analysis behind the tables and the scripts that created the datasets; each file's docstring
  says what it reads and writes. `docs/data.md` collects the facts about the datasets that the scripts rely on.

## Data and models

All on the Hugging Face Hub under [Wilhelmlab](https://huggingface.co/Wilhelmlab).

| | repositories |
|---|---|
| Prosit 2020 | `Prosit-2020-HCD`, `Prosit-2020-CID` |
| Modification datasets (experiment 2) | `prospect-cit-ms2`, `prospect-phospho-ms2`, `prospect-pyroglu-e-ms2`, `prospect-pyroglu-q-ms2`, `prospect-ogalnac-ms2`, `prospect-oglcnac-ms2` |
| PTM groups (experiment 3) | `prospect-ptm-groups-ms2`, built from `prospect-ptms-ms2` |
| Forgetting set, replay pool, peptide draws | `dlomix-finetuning-subsets` |
| Base models | `dlomix-prosit-intensity-hcd`, `-cid`, `-combined` |
| Fine-tuned and size models, one folder per model | `dlomix-prosit-intensity-finetuning-data-size`, `-finetuning-ptm-groups`, `-model-size` |

Models carry the tag `v0.4.0`. With dlomix 0.4.2 or later, one call loads a model from its folder:

```python
from dlomix.pipelines import InferencePipeline
pipeline = InferencePipeline.from_pretrained("Wilhelmlab/dlomix-prosit-intensity-model-size",
                                             subfolder="cid/e64_b256_g512_d512_p3", revision="v0.4.0")
```

Outside the Hub:

- Raw files of the rescored PTM pools: PRIDE, [PXD009449](https://www.ebi.ac.uk/pride/archive/projects/PXD009449).
- Search and rescoring outputs of experiment 4r, with the full rescoring tables: Zenodo,
  [10.5281/zenodo.25564732](https://doi.org/10.5281/zenodo.25564732).
- Predictions of the published Prosit 2020 models (Figure 2) were obtained from
  [Koina](https://koina.wilhelmlab.org) and are read from `KOINA_DIR`.

## Setup

```bash
git clone https://github.com/wilhelm-lab/dlomix-publication-experiments.git && cd dlomix-publication-experiments
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt     # dlomix[tf-cuda]==0.4.0 (macOS: dlomix[tf]==0.4.0)
cp .env.example .env                # cache folders, GPU index, optional tokens
```

Experiment 4r has its own environment (`requirements-rescoring.txt`) and needs Percolator, plus `RESCORING_SOURCE`
and `FRAGPIPE_DIR` set in the shell.

```bash
python experiments/01_base_models.py --data combined --rehearsal --gpu 0   # small subsets, one epoch
python experiments/01_base_models.py --data combined --gpu 0
python experiments/02_finetune.py --data cit-noq --strategy best-fit --proportional --learning-rates 1e-4
python experiments/03_finetune_ptms.py --ptm all --strategy best-fit
```

Real runs require dlomix 0.4.0 from PyPI and one GPU. A finished run is skipped; `--force` reruns it. Experiments 2
and 3 start from `runs/01_base_models/combined/pipeline`, or from a Hub model with `--base`.

## Notes

- The rescoring tables in this repository hold the comparison the paper reports (against Oktoberfest without
  predictions). The full tables are in the Zenodo record.
- A PyTorch version of experiment 1 and a refactoring on a later DLOmix release are not part of this state.
- The scripts were written with the assistance of an AI coding agent (Claude, Anthropic), as the paper states.

## License

MIT, see `LICENSE`.
