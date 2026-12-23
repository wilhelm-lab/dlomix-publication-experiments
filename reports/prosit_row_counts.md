# Prosit-2020 rows: Hub, exclusion, processing

`tools/prosit_row_counts.py`. Processed rows: each run's `config.json` (`data.rows`).

| data | split | Hub | raw file TMT | raw file combPTM | excluded | after exclusion | processed | lost in processing | tokens excluded | tokens kept |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| cid | train | 2,964,623 | 98,430 | 0 | 3.32% | 2,866,193 | 2,866,193 | 0 | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` |
| cid | val | 847,035 | 27,902 | 0 | 3.29% | 819,133 | 819,133 | 0 | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` |
| cid | test | 423,519 | 14,008 | 0 | 3.31% | 409,511 | 409,511 | 0 | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` |
| hcd | train | 9,937,728 | 288,253 | 0 | 2.90% | 9,649,475 | 9,649,475 | 0 | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` |
| hcd | val | 2,839,371 | 82,113 | 0 | 2.89% | 2,757,258 | 2,757,258 | 0 | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` |
| hcd | test | 1,419,705 | 38,619 | 0 | 2.72% | 1,381,086 | 1,381,086 | 0 | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` | `-[]`, `C[UNIMOD:4]`, `M[UNIMOD:35]`, `[]-` |

## Koina predictions against the test splits

| data | test rows | Koina rows | same raw file, scan, peptide, charge, labels | of them in TMT pools | rows without a prediction |
|---|---:|---:|---:|---:|---:|
| cid | 423,519 | 423,519 | 423,519 | 14,008 of 14,008 | 0 |
| hcd | 1,419,705 | 1,419,705 | 1,419,705 | 38,619 of 38,619 | 0 |

Pinned commits: see `runs/01_base_models/{cid,hcd}/config.json` (`data.sources`).
