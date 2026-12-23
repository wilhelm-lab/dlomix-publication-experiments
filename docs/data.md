# Data

Facts the experiment scripts rely on, checked on 2026-10-05/06 (`tools/data_checks.py`,
`tools/ptm_grouping_analysis.py`, `tools/notation_matrix.py`; outputs in `reports/`).
Every run pins the Hub commit of each dataset it reads (`config.json`, `data.source` or `data.sources`).

## Datasets

| dataset | used by | splits | sequence notation |
|---|---|---|---|
| `Wilhelmlab/Prosit-2020-HCD` | experiment 1 | train 9,937,728, val 2,839,371, test 1,419,705 | `[]-SEQ-[]` |
| `Wilhelmlab/Prosit-2020-CID` | experiment 1 | train 2,964,623, val 847,035, test 423,519 | `[]-SEQ-[]` |
| `Wilhelmlab/prospect-cit-ms2` | experiment 2 | train 85,666, val 23,074, test 11,881 | `[]-SEQ-[]`, `[UNIMOD:1]-SEQ-[]` |
| `Wilhelmlab/prospect-ptms-ms2`, config `holdout` | experiment 3 | test 789,085 (783,150 before 2026-10-10, see below) | `[]-SEQ-[]` (since 2026-10-06, see below) |

Columns used: `modified_sequence`, `intensities_raw` (174 values, -1 = impossible ion),
`precursor_charge_onehot` (6), `collision_energy_aligned_normed`, `method_nbr`, and
`raw_file` / `scan_number` for bookkeeping. All peptides are 7-30 residues.

- **`method_nbr`: 1 = CID, 2 = HCD**, in every dataset. Prosit-2020 HCD is all 2, CID
  all 1. In cit and the holdout, every `method_nbr == 1` spectrum has the fixed CID
  energy 0.35 while `== 2` varies. Raw-file names are not reliable (`2xIT_2xHCD` files
  hold both). The scripts encode it as the one-hot `method_onehot` = [CID, HCD].
- **Experiment 1 trains on about 3% fewer rows than the Prosit-2020 splits hold, all of them
  spectra from TMT raw files** (checked 2026-11-16, `tools/prosit_row_counts.py`, report
  `reports/prosit_row_counts.md`). The raw-file exclusion (`TMT`, `combPTM`) removes
  98,430 / 27,902 / 14,008 CID rows (3.3% of each split) and 288,253 / 82,113 / 38,619 HCD rows
  (2.7-2.9%), train / val / test; no Prosit-2020 raw file is a combPTM pool. dlomix's processing
  then drops no row: every remaining peptide has at most 30 residues and only the tokens `[]`,
  `M[UNIMOD:35]` and `C[UNIMOD:4]`. Experiment 1 keeps 2,866,193 / 819,133 / 409,511 (CID) and
  9,649,475 / 2,757,258 / 1,381,086 (HCD); combined is their sum.
  **The excluded rows carry no TMT label and no other token:** the same `[]-`, `-[]`,
  `M[UNIMOD:35]`, `C[UNIMOD:4]`, 20 standard residues and lengths 7-30 as the kept rows. Their
  raw files are the ProteomeTools pools `TUM_proteo_TMT_21` to `_24`, whose unlabelled spectra
  are in Prosit-2020; "TMT" names the pool. So in experiment 1 the exclusion removes ordinary
  peptides, not labelled ones (in the PTM holdout it does remove the TMT-labelled peptides).
  **Since 2026-11-16 experiment 1 keeps them** (decision 24): its splits are the Hub's, whole.
- **The Koina predictions cover both Prosit-2020 test splits whole** (checked 2026-11-16,
  `tools/prosit_row_counts.py`): one row per test row, in the Hub's order (423,519 CID, 1,419,705
  HCD), with the same raw file, scan, peptide, charge and labels on every row, the TMT-pool rows
  included, and a prediction on every row. Experiment 1's comparison with Koina is on whole test sets.
- **Dtypes differ between datasets** (charge one-hot int32/int64, energy
  float32/float64); experiment 1 casts before concatenating HCD and CID.
- **Distinct modified sequences per split** (checked 2026-12-18, `tools/dataset_table_counts.py`, report
  `reports/dataset_table_counts.md`; every row of each Hub split, as experiment 1 reads them, decision 24; another
  oxidized M or site is another sequence): HCD 593,710 / 170,236 / 84,620, CID 499,940 / 142,673 / 71,344
  (train / val / test). **No sequence is in two HCD splits; one is in both the CID val and test splits**:
  `[]-EGHVYWTDDEVWAIR-[]`, 1 val and 10 test spectra, all from the pool `TUM_second_addon_34` (all other CID split
  pairs share none; found by a one-off read of the pinned splits, 2026-12-18). Reported, not changed.

## Prosit-2020: training spectra that share a peptide with the forgetting set (2026-11-28)

- **The forgetting set** (the 50,000 test spectra all forgetting is scored on, seed 42; HCD 38,585, CID 11,415) holds
  38,987 peptides. **2.3% of the combined training split's spectra share a peptide with it**: in the first 102,388
  spectra of the shuffled training split, 2,388 (2,216 peptides) do, **all of them across methods** (1,330 HCD
  training spectra of a CID test peptide, 1,058 the reverse; none within a method): the Prosit-2020 splits are
  peptide-disjoint within a method, not across HCD and CID (checked 2026-11-28 on these 102,388 spectra).
  The replay pool drops them (decision 36). Checked and written by `tools/replay_pool.py`
  (`reports/forgetting/forgetting_set.json`, `reports/replay/pool.json`).

## Holdout notation (fixed on the Hub, 2026-10-06)

The `holdout` configs of `prospect-ptms-ms2` and `prospect-ptms-irt` were written
without termini (`PEPTIDE`), with N-terminal mods glued to the first residue
(`[UNIMOD:737]PEPTIDE`); their `data` configs spell out `[]-SEQ-[]`. dlomix 0.3.1
rejects the hyphen-less form. `tools/unify_holdout_notation.py` rewrote both holdouts
to `[N-term]-SEQ-[C-term]` (ms2: commit `87e258bf`, irt: `2b14991a`) and verified row
count, row order and every other column against the saved pre-state (`backups/`).

## Holdout biotin and glutaryl (fixed on the Hub, 2026-10-10)

The ms2 holdout was checked against the per-pool parquet files it was built from
(`/cmnfs/data/proteomics/Prosit_PTMs/21PTMs`, all but `Kmod_Malonyl_nl`), by raw file and
scan. Every row of 19 pools is in it, except about 2% that appear under another scan of
the same peptide. Some intensities differ in a few weak peaks (13% of matched rows,
Malonyl 52%). The two exceptions, both already in the 2024 upload and not caused by the
notation rewrite:

- **Biotin** (`Kmod_Biotin`): none of its 5,935 `K[UNIMOD:3]` spectra were in the holdout,
  only the pool's 1,969 unmodified ones.
- **Glutaryl** (`Kmod_Glutaryl`): its 7,204 glutaryl spectra were labelled `K[UNIMOD:121]`
  (GG); with `K[UNIMOD:1848]` they match the parquet exactly.

`tools/fix_holdout_ptms.py` appended the biotin rows and replaced the 7,204 GG rows of the
Glutaryl pool with the parquet's `K[UNIMOD:1848]` rows, in the pool's place (commit
`68f263aa`, 789,085 rows; report `reports/fix_holdout_ptms.md`). Only the Glutaryl pool's
own rows changed position; every other row kept its position and content. Runs pinned
to `87e258bf` are unaffected. The holdout also holds 27,281 exact duplicate rows (up to five
copies of a spectrum, mostly TrainKit and `PTM_1..8_01` files); they are left as they are.

**irt and charge holdouts** (checked 2026-10-13/14, against the same parquet and the biotin
MaxQuant search). irt (45,264 rows, one spectrum per peptide and pool) had the same GG label
on 126 Glutaryl-pool peptides: `tools/fix_holdout_irt_glutaryl.py` relabelled them in place
to `K[UNIMOD:1848]` (commit `f6def479`; only `modified_sequence` of those rows changed; report
`reports/fix_holdout_irt_glutaryl.md`). charge (42,028 rows, one per peptide) already has
glutaryl right. Neither has the biotin peptides; adding them needs the curators' build rules
(open questions in `docs/curators_prospect_ptms_holdouts.md`). irt also has 11 rows with NaN
`indexed_retention_time`.

## Modification datasets (2026-10-08)

Five datasets made from the default config (train/val/test) of `Wilhelmlab/prospect-ptms-ms2`
(commit `87e258bf`; that config is byte-identical at `68f263aa`, so they stand) by `tools/create_ptm_datasets.py`,
private under `omsh` until reviewed (to move to Wilhelmlab): a spectrum
is kept when the target is its peptide's only modification besides `C[UNIMOD:4]` and `M[UNIMOD:35]`,
and its raw file is not a TMT or combPTM pool. Splits, row order and columns as upstream. The pyro-glu
dataset holds both forms, each its own token: from E (`E[UNIMOD:27]`) and from Q (`Q[UNIMOD:28]`); the
two forms also exist apart (`--datasets pyroglu-e pyroglu-q`), their rows exactly those of the combined one.

| dataset | UNIMOD | train | val | test | peptides (train/val/test) | sites | CID / HCD |
|---|---|---|---|---|---|---|---|
| `Wilhelmlab/prospect-phospho-ms2` | 21 | 874,327 | 250,856 | 125,236 | 41,224 / 11,851 / 5,911 | Y, S, T | 337,522 / 912,897 |
| `Wilhelmlab/prospect-pyroglu-ms2` | 27, 28 | 233,557 | 71,140 | 30,984 | 5,562 / 1,694 / 772 | E 40,635 and Q 295,046, always the first residue | 86,054 / 249,627 |
| `Wilhelmlab/prospect-pyroglu-e-ms2` | 27 | 29,115 | 8,215 | 3,305 | 989 / 283 / 125 | E 40,635, the first residue | 10,297 / 30,338 |
| `Wilhelmlab/prospect-pyroglu-q-ms2` | 28 | 204,442 | 62,925 | 27,679 | 4,573 / 1,411 / 647 | Q 295,046, the first residue | 75,757 / 219,289 |
| `Wilhelmlab/prospect-hexnac-ms2` | 43 | 88,196 | 26,073 | 11,846 | 2,498 / 757 / 349 | T, S (O-GalNAc pools) | 25,171 / 100,944 |
| `Wilhelmlab/prospect-ogalnac-ms2` | 43 | 75,576 | 22,226 | 10,477 | 2,110 / 627 / 303 | T 64,180, S 44,099 (O-GalNAc raw files) | 21,429 / 86,850 |
| `Wilhelmlab/prospect-oglcnac-ms2` | 43 | 12,620 | 3,847 | 1,369 | 390 / 130 / 46 | S 10,892, T 10,825 (O-GlcNAc raw files) | 3,742 / 14,094 |

- **Upstream splits are peptide-disjoint** for every modification: no peptide in two splits. "Peptides"
  counts distinct modified sequences (another site or an oxidised M is another peptide); there are
  about 20-45 spectra per peptide.
- **What the rule removes:** phospho loses 1,218,480 of its 2,468,899 spectra (1,212,309 carry the
  TMT label `[UNIMOD:737]`; 6,171 more come from TMT or combPTM raw files); pyro-glu Q loses the 313
  spectra that also carry citrulline; pyro-glu E and HexNAc lose nothing.
- **Overlap with the `holdout` config** (experiment 3): 68 phospho peptides appear identically in both
  (325 share the unmodified sequence); none for the other three. Relevant only if a model fine-tuned on
  the phospho dataset is scored on the holdout's phospho groups.
- **HexNAc by sugar** (checked 2026-10-11 on `Wilhelmlab/prospect-hexnac-ms2`; `create_ptm_datasets.py` checks
  that the two split it exactly): by the sugar in the raw file, O-GalNAc train 75,576 / val 22,226 / test
  10,477 spectra (2,110 / 627 / 303 peptides), O-GlcNAc 12,620 / 3,847 / 1,369 (390 / 130 / 46). The
  `package` column names the other sugar for 75 train spectra (raw files `TUM_mod_OGlcNAc_3`, `_11`, `_14`
  with packages `TUM_mod_OGalNAc_5`, `_13`); 2 train peptides occur in both. Peptides can carry
  `S[UNIMOD:43]` and `T[UNIMOD:43]` together. `Wilhelmlab/prospect-ogalnac-ms2` and `Wilhelmlab/prospect-oglcnac-ms2`
  were made by `tools/create_ptm_datasets.py --datasets ogalnac oglcnac --push` (2026-10-11, commits `eb3d69d5`
  and `12ec59b9`, verified; `reports/ptm_datasets_ogalnac_oglcnac.md`).
- **cit was made differently**, from the citrullination raw files (`package` values such as
  `TUM_first_pool_51` sit inside them), so 44% of it carries no citrulline. Filtering upstream by
  `[UNIMOD:7]` gives exactly its citrullinated spectra (train 47,943, val 13,489, test 6,499).

## PTM groups of the holdout (2026-10-10, 22 groups since 2026-10-11)

`Wilhelmlab/prospect-ptm-groups-ms2` (private until reviewed, like the modification datasets), made by
`tools/create_ptm_groups.py` from the `holdout` config of `Wilhelmlab/prospect-ptms-ms2`: experiment 3's
data. One config per group, named like experiment 3's run folders (`R_UNIMOD_36`), each with
train/val/test: the group's peptides split 70/10/20 by dlomix's `sequence_unique` splitter, seed 42. Rows
keep the holdout's columns, in holdout order, plus `holdout_position`. The counts per group are in
`reports/ptm_groups.md` and the dataset card.

- **Two versions.** Commit `2d5b8897` (2026-10-10): 20 groups from the holdout at `87e258bf`, the
  `Kmod_Glutaryl` pool excluded. Commit `a542643a` (2026-10-11): 22 groups from the fixed holdout at
  `68f263aa` ("Holdout biotin and glutaryl" above), the Glutaryl pool included (decision 14): biotin
  `K[UNIMOD:3]` (5,935 spectra, 230 peptides) and glutaryl `K[UNIMOD:1848]` (7,204, 233) are new. The other
  20 groups are identical in both, every row and column, `holdout_position` included.
- **What is left out** (at `68f263aa`): the TMT and combPTM pools (789,085 -> 244,489 spectra), and the
  95,470 spectra with no token unseen by the base model (2,002 of them the Glutaryl pool's unmodified
  ones); none carry several. 149,019 spectra remain in 22 groups, from `R[UNIMOD:36]` (11,137 spectra, 204
  peptides) to `T[UNIMOD:21]` (1,418, 183).
- **Splits:** no peptide in two splits; train holds 117-185 peptides per group, val 17-33, test 29-50.
  They are identical, position for position, to the splits experiment 3 made in memory before the dataset.
- `--verify` rebuilds the groups from the pinned holdout and checks the Hub copy: configs, rows, row order,
  every column, each row's only unseen token, and the splits.

## Excluded raw files

TMT and combPTM pools are excluded from every experiment (`docs/decisions.md`), by
raw-file name. In the holdout every TMT-labelled peptide comes from a raw file with
`TMT` in its name; after excluding `TMT` and `combPTM`, 238,554 of 783,150 spectra
remain (229,348 also without the Glutaryl pool). Prosit-2020 and cit contain neither.

## Tokens the base model has not seen

The base model's alphabet (Prosit-2020): the 20 residues, `C[UNIMOD:4]`,
`M[UNIMOD:35]`, the termini `[]-` / `-[]`, padding `-` and unknown `X`.

- **cit**, after keeping only peptides with an unseen token: train 48,360, val 13,655,
  test 6,568 spectra. Unseen tokens (train): `R[UNIMOD:7]` 47,943, `[UNIMOD:1]-` 4,927,
  `Q[UNIMOD:28]` 490.
- **cit-noq** (cit without `Q[UNIMOD:28]`, 2026-10-11): train 85,176, val 22,915, test 11,811 spectra after
  dropping them; with an unseen token 47,870 / 13,496 / 6,498. Citrulline alone 42,943 / 12,122 / 5,786,
  citrulline with the acetylated N-terminus 4,778 / 1,322 / 667, acetyl alone only 149 / 52 / 45: best-fit
  searches 149 spectra for `[UNIMOD:1]-`, and its per-token test figures rest on 45 spectra. Counted by
  `experiments/02_finetune.py --data cit-noq` (`config.json`, `data.rows`). Of these rows (with an unseen token),
  **CID / HCD 21,033 / 46,831** over the three splits (train 14,910 / 32,960, val 4,168 / 9,328, test 1,955 /
  4,543), and **1,951 / 535 / 250 distinct modified sequences** in the Hub splits train / val / test (checked
  2026-12-18, `tools/dataset_table_counts.py`; the same as `reports/finetune_data_comparison_datasets.csv`).
- **ptms holdout**: 22 PTM groups, see `docs/decisions.md` and "PTM groups of the holdout" above.

## Koina predictions

`koina_preds_hcd_ce_updated.parquet` and `koina_preds_cid.parquet` (path in
`KOINA_DIR`) are the Prosit-2020 HCD / CID **test splits, row for row** (raw file,
scan, energy and sequence match at every position): join by row position. `raw_file`
+ `scan_number` is not a key, because Prosit-2020 lists a spectrum once per energy
shift. Median SA against the labels: HCD 0.909, CID 0.888. The first HCD file was
predicted with the normalised energy instead of NCE (median SA 0.49) and is replaced.
