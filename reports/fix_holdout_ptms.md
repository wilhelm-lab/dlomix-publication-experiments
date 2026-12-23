# Holdout fix: biotin added, glutaryl relabelled

`tools/fix_holdout_ptms.py`, 2026-10-10, `Wilhelmlab/prospect-ptms-ms2` @ `87e258bf`, config `holdout`.

- Rows: 783,150 -> 789,085.
- Glutaryl: 7,204 `K[UNIMOD:121]` rows removed, 7,204 `K[UNIMOD:1848]` rows from `Kmod_Glutaryl.parquet` inserted at row 46,276 (removed rows contiguous: False).
- Biotin: 5,935 `K[UNIMOD:3]` rows from `Kmod_Biotin.parquet` appended.
- Sources (sha256): `Kmod_Biotin.parquet` `292b70d14aef`, `Kmod_Glutaryl.parquet` `cb2e3042a3aa`

| pool | | rows | tokens |
|---|---|---|---|
| biotin | before | 1,969 | `C[UNIMOD:4]` 3, `M[UNIMOD:35]` 19 |
| biotin | after | 7,904 | `C[UNIMOD:4]` 299, `K[UNIMOD:3]` 5,935, `M[UNIMOD:35]` 1,086 |
| glutaryl | before | 9,206 | `C[UNIMOD:4]` 473, `K[UNIMOD:121]` 7,204, `M[UNIMOD:35]` 1,291 |
| glutaryl | after | 9,206 | `C[UNIMOD:4]` 473, `K[UNIMOD:1848]` 7,204, `M[UNIMOD:35]` 1,291 |

Checks: passed.
