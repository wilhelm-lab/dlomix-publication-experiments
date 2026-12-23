# Source of this repository

The files were copied on 2026-12-23 from the authors' working repository (commit `63a59e4`), as run with dlomix
0.4.0. Generated tables and figures that the working repository does not track come from the same working copies.
Each stored run's `config.json` records its own environment and the Hub commit of every dataset it read.

Copies are unchanged except for the following:

| files | change |
|---|---|
| `reports/results/04r_rescoring/meta.tsv`, `meta_20pools.tsv`; `reports/figures/04r_rescoring/20pools/meta.tsv`, `meta_min2psm.tsv` | Only the rows of the comparison the paper reports (against Oktoberfest without predictions) are kept: 4,032 of 16,128, 3,840 of 15,360 (twice) and 320 of 1,280 rows. Kept rows are unchanged and in their order. The full tables are in the Zenodo record |
| `reports/inference_benchmark.csv`, `reports/reload_check_v0.4.0.md`, `reports/figures/final/figures.md`, `reports/figures/paper/figures.md`, `experiments/04r_rescoring/PROVENANCE.md`, `requirements-rescoring.txt` | Machine names replaced by `gpu-server` (a Linux server with four GPUs) and `macbook-pro` |
| Scripts, tools, `docs/data.md`, `reports/ptm_groups.md`, `reports/reload_check_v0.4.0.md`, `reports/finetune_data_cards.csv` | Hub identifiers name the `Wilhelmlab` organization. The repositories were transferred there from a personal namespace under the same names; the pinned commits are unchanged |

Stored records (`reports/forgetting*/*.json`, `reports/results/replay/pool.json`) keep the path of the processed
dataset they read, as written.

Later commits clean up paths and documentation without changing what the code does.
