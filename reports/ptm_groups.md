# PTM groups from Wilhelmlab/prospect-ptms-ms2 (holdout)

Made by `tools/create_ptm_groups.py` on 2026-10-11, from commit `68f263aa`, for `Wilhelmlab/prospect-ptm-groups-ms2`.

Raw files of TMT and combPTM pools are left out. A spectrum belongs to the group of the one token its peptide carries that a base
model trained on Prosit-2020 does not know (the 20 residues, `C[UNIMOD:4]`, `M[UNIMOD:35]` and the
termini); peptides with no such token are left out (95,470 spectra), peptides with
several would be (0). Each group is split by peptide (no peptide in two
splits) into 70/10/20% of its peptides with dlomix's `sequence_unique` splitter, seed 42. Rows keep the
holdout's columns unchanged, in holdout order, plus `holdout_position` (the row in the holdout).

| config | token | modification | train | val | test | peptides (train/val/test) | CID / HCD |
|---|---|---|---|---|---|---|---|
| `R_UNIMOD_36` | `R[UNIMOD:36]` | dimethyl | 8,009 | 1,140 | 1,988 | 150 / 17 / 37 | 3,266 / 7,871 |
| `K_UNIMOD_121` | `K[UNIMOD:121]` | GG (ubiquitin remnant) | 7,455 | 919 | 2,267 | 163 / 22 / 42 | 2,714 / 7,927 |
| `K_UNIMOD_34` | `K[UNIMOD:34]` | methyl | 6,005 | 874 | 1,601 | 158 / 20 / 44 | 2,310 / 6,170 |
| `Y_UNIMOD_21` | `Y[UNIMOD:21]` | phospho | 5,890 | 626 | 1,497 | 149 / 18 / 39 | 2,143 / 5,870 |
| `K_UNIMOD_58` | `K[UNIMOD:58]` | propionyl | 5,546 | 769 | 1,596 | 172 / 21 / 49 | 2,158 / 5,753 |
| `K_UNIMOD_1363` | `K[UNIMOD:1363]` | crotonyl | 5,203 | 746 | 1,468 | 161 / 25 / 49 | 2,045 / 5,372 |
| `K_UNIMOD_36` | `K[UNIMOD:36]` | dimethyl | 5,210 | 687 | 1,474 | 132 / 19 / 38 | 2,081 / 5,290 |
| `Y_UNIMOD_354` | `Y[UNIMOD:354]` | nitro | 5,064 | 783 | 1,432 | 145 / 22 / 38 | 1,939 / 5,340 |
| `K_UNIMOD_122` | `K[UNIMOD:122]` | formyl | 5,000 | 759 | 1,489 | 159 / 24 / 48 | 2,015 / 5,233 |
| `K_UNIMOD_1848` | `K[UNIMOD:1848]` | glutaryl | 5,107 | 743 | 1,354 | 168 / 21 / 44 | 1,948 / 5,256 |
| `K_UNIMOD_1849` | `K[UNIMOD:1849]` | hydroxyisobutyryl | 5,066 | 628 | 1,384 | 158 / 25 / 43 | 1,912 / 5,166 |
| `K_UNIMOD_64` | `K[UNIMOD:64]` | succinyl | 4,998 | 635 | 1,391 | 164 / 19 / 50 | 1,952 / 5,072 |
| `K_UNIMOD_1289` | `K[UNIMOD:1289]` | butyryl | 4,936 | 652 | 1,371 | 173 / 23 / 45 | 2,111 / 4,848 |
| `K_UNIMOD_1` | `K[UNIMOD:1]` | acetyl | 4,889 | 666 | 1,371 | 158 / 24 / 47 | 1,929 / 4,997 |
| `R_UNIMOD_34` | `R[UNIMOD:34]` | methyl | 4,621 | 791 | 1,223 | 150 / 22 / 37 | 2,015 / 4,620 |
| `R_UNIMOD_7` | `R[UNIMOD:7]` | citrullination | 4,671 | 594 | 1,083 | 145 / 23 / 43 | 1,922 / 4,426 |
| `K_UNIMOD_37` | `K[UNIMOD:37]` | trimethyl | 4,369 | 505 | 1,200 | 126 / 18 / 36 | 1,832 / 4,242 |
| `K_UNIMOD_3` | `K[UNIMOD:3]` | biotin | 4,147 | 578 | 1,210 | 161 / 25 / 44 | 1,707 / 4,228 |
| `P_UNIMOD_35` | `P[UNIMOD:35]` | hydroxyproline | 3,557 | 456 | 840 | 117 / 17 / 29 | 1,389 / 3,464 |
| `K_UNIMOD_747` | `K[UNIMOD:747]` | malonyl | 3,354 | 445 | 900 | 155 / 21 / 46 | 1,451 / 3,248 |
| `S_UNIMOD_21` | `S[UNIMOD:21]` | phospho | 1,466 | 427 | 476 | 185 / 33 / 50 | 1,178 / 1,191 |
| `T_UNIMOD_21` | `T[UNIMOD:21]` | phospho | 920 | 178 | 320 | 129 / 17 / 37 | 768 / 650 |

"Peptides" counts distinct modified sequences. `method_nbr`: 1 = CID, 2 = HCD.
