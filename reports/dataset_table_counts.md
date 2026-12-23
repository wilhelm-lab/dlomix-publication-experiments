# Datasets table: spectra, distinct modified sequences, CID / HCD

`tools/dataset_table_counts.py`, for the manuscript's Table S3 (v2.7, `exchange/request_si_figures_v2.7.md` item 5). Distinct modified sequences: distinct `modified_sequence` values, as `docs/data.md` counts peptides.

| dataset | source | split | spectra | distinct modified sequences | CID | HCD |
|---|---|---|---:|---:|---:|---:|
| Prosit 2020 HCD | `Wilhelmlab/Prosit-2020-HCD@24036b50` | train | 9,937,728 | 593,710 | 0 | 9,937,728 |
| Prosit 2020 HCD | `Wilhelmlab/Prosit-2020-HCD@24036b50` | val | 2,839,371 | 170,236 | 0 | 2,839,371 |
| Prosit 2020 HCD | `Wilhelmlab/Prosit-2020-HCD@24036b50` | test | 1,419,705 | 84,620 | 0 | 1,419,705 |
| Prosit 2020 CID | `Wilhelmlab/Prosit-2020-CID@d67c4c46` | train | 2,964,623 | 499,940 | 2,964,623 | 0 |
| Prosit 2020 CID | `Wilhelmlab/Prosit-2020-CID@d67c4c46` | val | 847,035 | 142,673 | 847,035 | 0 |
| Prosit 2020 CID | `Wilhelmlab/Prosit-2020-CID@d67c4c46` | test | 423,519 | 71,344 | 423,519 | 0 |
| Citrullination (cit-noq, a token unknown to the base model) | `Wilhelmlab/prospect-cit-ms2@e4beccd3` | train | 47,870 | 1,951 | 14,910 | 32,960 |
| Citrullination (cit-noq, a token unknown to the base model) | `Wilhelmlab/prospect-cit-ms2@e4beccd3` | val | 13,496 | 535 | 4,168 | 9,328 |
| Citrullination (cit-noq, a token unknown to the base model) | `Wilhelmlab/prospect-cit-ms2@e4beccd3` | test | 6,498 | 250 | 1,955 | 4,543 |

Summed over the three splits:

| dataset | spectra | CID | HCD |
|---|---:|---:|---:|
| Prosit 2020 HCD | 14,196,804 | 0 | 14,196,804 |
| Prosit 2020 CID | 4,235,177 | 4,235,177 | 0 |
| Citrullination (cit-noq, a token unknown to the base model) | 67,864 | 21,033 | 46,831 |

- Prosit 2020 HCD: modified sequences in two splits: train/val 0, train/test 0, val/test 0
- Prosit 2020 CID: modified sequences in two splits: train/val 0, train/test 0, val/test 1

Rows checked against `runs/01_base_models/{hcd,cid}/config.json` (`data.rows`) and `runs/02_finetune_cit-noq/mean/n1000/config.json` (`data.rows.*.with_unseen_token`); the splits are the Hub splits train / val / test.
