# Source of this repository

The scripts, tools, result tables and final figures of the paper, copied on 2026-12-23 from the authors' private
working repository at commit **`63a59e4`** (branch `dlomix-0.4.0`), as run with **dlomix 0.4.0**. That commit
already holds the corrected Percolator version (3.06.1 for Oktoberfest's runs).

- The 73 code and documentation files and tracked tables are copied from that commit, with the same relative paths.
- 48 files that the working repository does not track (its `.gitignore` excludes generated figures and tables) are
  copied from the same working copy: the 25 tables that `tools/plot_paper_figures.py --only FINAL` reads, and
  `reports/figures/final/` (the final figures and their notes, built 2026-12-19). Where the GPU server held the same
  file, the two copies were checked equal (SHA-256).
- Each stored run's `config.json` (in the runs, not in this repository) records its own environment and the pinned
  Hub commit of every dataset it read.
- Every copied file is byte-identical to its source (SHA-256 checked), except the files below, which were changed
  before the first commit:

| file | change | SHA-256 of the source | SHA-256 here |
|---|---|---|---|
| `reports/results/04r_rescoring/meta.tsv` | rows against "Oktoberfest original (no predictions)" only: 4,032 of 16,128; header and kept rows byte-identical, in their order | `ddf64c029783` | `e2285fa5b66e` |
| `reports/results/04r_rescoring/meta_20pools.tsv` | rows against "Oktoberfest original (no predictions)" only: 3,840 of 15,360; header and kept rows byte-identical, in their order | `0ff6390c3fea` | `f7f50e829123` |
| `reports/figures/04r_rescoring/20pools/meta.tsv` | rows against "Oktoberfest original (no predictions)" only: 3,840 of 15,360; header and kept rows byte-identical, in their order | `0ff6390c3fea` | `f7f50e829123` |
| `reports/inference_benchmark.csv` | host names replaced by neutral labels (1344 occurrences); no other byte changed | `3031424b43a5` | `4befb35ff076` |
| `reports/reload_check_v0.4.0.md` | host names replaced by neutral labels (16 occurrences); no other byte changed; and the Hub organization (H) on 1 line | `80f25dd44f4c` | `b83cbfcb1798` |
| `reports/figures/final/figures.md` | host names replaced by neutral labels (1 occurrence); no other byte changed | `bf04943cf560` | `f3696ce2323e` |
| `reports/figures/paper/figures.md` | host names replaced by neutral labels (1 occurrence); no other byte changed | `290e80f5cb05` | `b7e7641992a4` |
| `experiments/04r_rescoring/PROVENANCE.md` | the server's name in one sentence reworded to "the lab's GPU server"; no other byte changed | `d9a583838ea1` | `d0968728c93b` |
| `requirements-rescoring.txt` | the server's name in one sentence reworded to "the lab's GPU server"; no other byte changed | `d0ff45c98e93` | `7c2444217c64` |
| `docs/data.md` | the Hub organization (H): 11 identifiers on 10 lines; no other byte changed | `cbd5597fbe87` | `166fc0cd0835` |
| `experiments/01d_prosit_grid.py` | the Hub organization (H): 1 identifier on 1 line; no other byte changed | `0fb18e4f7672` | `f24706939956` |
| `experiments/02_finetune.py` | the Hub organization (H): 7 identifiers on 7 lines; no other byte changed | `b349107bf21e` | `59744d05bcba` |
| `experiments/03_finetune_ptms.py` | the Hub organization (H): 1 identifier on 1 line; no other byte changed | `f32f77fec801` | `5a618660b80e` |
| `reports/ptm_groups.md` | the Hub organization (H): 1 identifier on 1 line; no other byte changed | `3287a1cad7f5` | `0bd6cad166d4` |
| `tools/check_listing1.py` | the Hub organization (H): 2 identifiers on 2 lines; no other byte changed | `f4c123b6aeb9` | `2867ce7d78a4` |
| `tools/create_ptm_datasets.py` | the Hub organization (H): 7 identifiers on 7 lines; no other byte changed | `2120c6616a6c` | `78f8b8e134b8` |
| `tools/create_ptm_groups.py` | the Hub organization (H): 2 identifiers on 2 lines; no other byte changed | `7500ce9e2eed` | `90a31bd6d262` |
| `tools/reload_check.py` | the Hub organization (H): 4 identifiers on 3 lines; no other byte changed | `9c4997051663` | `09d7782c9922` |

Added in a later commit (the one that names them), from the same sources:

| file | source | change | SHA-256 of the source | SHA-256 here |
|---|---|---|---|---|
| `reports/figures/04r_rescoring/20pools/meta_min2psm.tsv` | working copy (untracked) | rows against "Oktoberfest original (no predictions)" only: 320 of 1,280; header and kept rows byte-identical, in their order | `a303afa5427c` | `1f0db21c9238` |
| `reports/finetune_data_cards.csv` | commit `63a59e4` (equal on the GPU server) | the Hub organization (H) in the `source` column: 709 lines; no other byte changed | `a7eef81d3b62` | `850de039d50e` |
| `reports/forgetting/02_*.csv` (156 files) | the GPU server's working copy (untracked) | none | | |
| `reports/forgetting_f3/` (48 files) | the GPU server's working copy (untracked) | none | | |

The forgetting tables are outputs of `tools/score_forgetting.py` and inputs of `tools/peptide_axis_cells.py` and
`tools/replay_results.py`. Like `reports/forgetting/03_finetune_ptms.json` and `reports/results/replay/pool.json`,
their JSON records keep the server path of the processed dataset they read, as written.

**(H) Hub organization in identifiers:** the Hub repositories were first under a personal namespace and were
transferred to the Wilhelmlab organization under the same names; the pinned commits are unchanged. The identifiers
name `Wilhelmlab/`. Four lines keep the former namespace: `tools/dataset_cards.py:191,195` and
`tools/publish_artifacts.py:688` find or assert the old text of a card, and `tools/publish_artifacts.py:55` is the
text of the public model cards, which say where the base models were first.

The labels stand for the two machines the work ran on: `gpu-server` is a Linux server with four GPUs,
`macbook-pro` a MacBook Pro. The full rescoring tables, with the rows against MSFragger's own Percolator results that
the paper does not report, are in the Zenodo record of the search and rescoring outputs.

Later commits of this repository clean up identifiers, paths and documentation without changing what the code does;
each commit message says what it changes.
