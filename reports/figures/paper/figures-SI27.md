# Paper figures: sources and numbers

Built 2026-12-18 11:22 UTC by `python tools/plot_paper_figures.py` from the dlomix 0.4.0 results in `./reports/` and `./runs/` (never `archive/`). Font DejaVu Sans, 7 pt (panel letters 8 pt bold), width 7 in. Numbers are printed to three decimals as in the CSVs; a value here is the CSV's, rounded.

Colours, one per concept in every figure: best-fit `#0072B2`, mean `#E69F00`, random `#009E73`, published `#9A6324`, single `#56B4E9`, combined `#6A51A3`, all weights `#AA3377`, new token only `#D55E00`, base model (unmodified residue) `#8c8c8c`.

## File names and the manuscript's numbers

File names stay as they are; the manuscript numbers the figures. Manuscript v2.4, as stated in the paper session's reply in `exchange/request_figure2_reload_v2.4.md` (2026-12-08); a blank is for the paper session to state. `figureS9`, `figureS10` (experiment 1D) keep their names although the manuscript numbers them S12 and S13.

| file | in the manuscript |
|---|---|
| `figure2C` | Figure 2 |
| `figure2C_draft1` | draft of Figure 2 |
| `figure2C_draft2` | draft, not used |
| `figure2` | not used (v2.4 uses figure2C) |
| `figure3R` | Figure 3 |
| `figure3R2` | Figure 3 rebuilt from the replicates, no seed bars (v2.6 variant a; OS picks) |
| `figure3R2b` | the same with the range of the three seeds (v2.6 variant b) |
| `figure3P` | not used (v2.4 uses figure3R) |
| `figure3` | archived (manuscript v2.2 used figure3P) |
| `figure3_alt-3A-one-panel` | not used |
| `figure4_e3` | Figure 4 |
| `figure4_e3_draft1` | draft of Figure 4 |
| `figure4_e3_draft2` | draft, not used |
| `figure5` | Figure 5 |
| `figureS1` | Figure S1 |
| `figureS2` | not used (v2.4) |
| `figureS3` | Figure S2 |
| `figureS4` | Figure S3 |
| `figureS5` | Figure S4 |
| `figureS6` | Figure S5 |
| `figureS7` | Figure S6 |
| `figureS8` | Figure S7 |
| `figureS17` | Figure S8 |
| `figure4_supp_scatter` | Figure S9 (experiment 4r's figure4_main.py) |
| `figure4_supp_per_ptm` | Figure S10 (experiment 4r's figure4_main.py) |
| `figure4_backup_new_token_vs_all` | Figure S11 (experiment 4r's figure4_main.py) |
| `figureS9` | Figure S12 |
| `figureS10` | Figure S13 |
| `figureS16` | Figure S14 |

## figureS7

Files: `figureS7b.pdf`, `figureS7b.png`; 7 x 3.8 in.

Labels only (manuscript v2.7, item 1): figureS7 drawn as before, then xticks `^(.+) \((.+)\)$` → `\1 ← \2`; text `^(best-fit|mean|random) start$` → `\1 initialization`; text `^median spectral angle \(test\)\nbefore fine-tuning$` → `median spectral angle (test), before training`. figureS7 stays.

### A: starting points per PTM group, before any fine-tuning

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy, ptm, sa_median_base, sa_median_before, best_fit).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]) x 3 strategies; medians over each group's test spectra; ordered by best-fit's jump over the base model; best-fit's pick in brackets

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| group | ptm | base model | best-fit | mean | random |
|---|---|---|---|---|---|
| citrulline | R[UNIMOD:7] | 0.452 | 0.843 | 0.791 | 0.777 |
| butyryl-K | K[UNIMOD:1289] | 0.694 | 0.864 | 0.830 | 0.811 |
| formyl-K | K[UNIMOD:122] | 0.735 | 0.905 | 0.883 | 0.856 |
| hydroxyisobutyryl-K | K[UNIMOD:1849] | 0.709 | 0.873 | 0.838 | 0.820 |
| propionyl-K | K[UNIMOD:58] | 0.716 | 0.873 | 0.856 | 0.835 |
| acetyl-K | K[UNIMOD:1] | 0.729 | 0.871 | 0.854 | 0.843 |
| crotonyl-K | K[UNIMOD:1363] | 0.712 | 0.854 | 0.814 | 0.795 |
| succinyl-K | K[UNIMOD:64] | 0.736 | 0.871 | 0.831 | 0.807 |
| glutaryl-K | K[UNIMOD:1848] | 0.712 | 0.846 | 0.808 | 0.788 |
| trimethyl-K | K[UNIMOD:37] | 0.716 | 0.848 | 0.325 | 0.389 |
| dimethyl-K | K[UNIMOD:36] | 0.764 | 0.885 | 0.309 | 0.365 |
| malonyl-K | K[UNIMOD:747] | 0.461 | 0.575 | 0.536 | 0.541 |
| biotin-K | K[UNIMOD:3] | 0.650 | 0.735 | 0.704 | 0.695 |
| nitro-Y | Y[UNIMOD:354] | 0.827 | 0.903 | 0.860 | 0.807 |
| methyl-K | K[UNIMOD:34] | 0.796 | 0.864 | 0.389 | 0.469 |
| phospho-Y | Y[UNIMOD:21] | 0.768 | 0.812 | 0.783 | 0.741 |
| GG-K | K[UNIMOD:121] | 0.733 | 0.759 | 0.638 | 0.692 |
| dimethyl-R | R[UNIMOD:36] | 0.874 | 0.874 | 0.453 | 0.530 |
| hydroxy-P | P[UNIMOD:35] | 0.927 | 0.927 | 0.725 | 0.686 |
| methyl-R | R[UNIMOD:34] | 0.890 | 0.890 | 0.440 | 0.511 |

Left out: nothing the sources hold.

## figureS17b

Files: `figureS17b.pdf`, `figureS17b.png`; 5.8 x 4.6 in.

5.8 in wide (the SI's width). Replaces figureS17's layout (manuscript v2.7, item 2); figureS17 stays. Checks:

| check | value |
|---|---|
| gains <= 0 (fine-tuning all weights / training only the new embedding) | 0 / 0 |
| groups whose best-fit initialization equals the base model (pick: the unmodified residue) | hydroxy-P, methyl-R, dimethyl-R |
| smallest gain (all weights / new embedding) | 0.006 / 0.003 |
| x axis | symmetric, ±0.25 |

### A: per group: the gain of each approach on the group's test spectra over the best-fit extended model before training, and the forgetting of fine-tuning all weights

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy == best-fit: ptm, sa_median_before, sa_median (gain = sa_median - sa_median_before)); `reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv` (strategy == best-fit: sa_median (same start, checked)); `reports/forgetting/03_finetune_ptms.csv` (strategy == best-fit: ptm, sa_median_drop); `reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv` (sa_median_drop: checked 0 for every group (no bar)).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]), best-fit initialization; rows in figure 4_e3's A order (the base model's median SA, highest at the top); forgetting on 50,000 spectra of unmodified peptides (seed 42)

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| group | UNIMOD | fine-tuning all weights: gain | training only the new embedding: gain | forgetting of all weights (drop, drawn as its negative) |
|---|---|---|---|---|
| hydroxy-P | UNIMOD:35 (Oxidation) | 0.006 | 0.008 | 0.012 |
| methyl-R | UNIMOD:34 (Methyl) | 0.009 | 0.003 | 0.006 |
| dimethyl-R | UNIMOD:36 (Dimethyl) | 0.028 | 0.020 | 0.014 |
| nitro-Y | UNIMOD:354 (Nitro) | 0.009 | 0.019 | 0.020 |
| methyl-K | UNIMOD:34 (Methyl) | 0.039 | 0.014 | 0.024 |
| phospho-Y | UNIMOD:21 (Phospho) | 0.062 | 0.047 | 0.059 |
| dimethyl-K | UNIMOD:36 (Dimethyl) | 0.020 | 0.006 | 0.019 |
| succinyl-K | UNIMOD:64 (Succinyl) | 0.047 | 0.048 | 0.024 |
| formyl-K | UNIMOD:122 (Formyl) | 0.019 | 0.020 | 0.016 |
| GG-K | UNIMOD:121 (GG) | 0.129 | 0.059 | 0.059 |
| acetyl-K | UNIMOD:1 (Acetyl) | 0.031 | 0.033 | 0.020 |
| propionyl-K | UNIMOD:58 (Propionyl) | 0.037 | 0.036 | 0.017 |
| trimethyl-K | UNIMOD:37 (Trimethyl) | 0.072 | 0.052 | 0.040 |
| crotonyl-K | UNIMOD:1363 (Crotonyl) | 0.050 | 0.053 | 0.020 |
| glutaryl-K | UNIMOD:1848 (Gluratylation) | 0.066 | 0.060 | 0.030 |
| hydroxyisobutyryl-K | UNIMOD:1849 (hydroxyisobutyryl) | 0.047 | 0.045 | 0.019 |
| butyryl-K | UNIMOD:1289 (Butyryl) | 0.042 | 0.042 | 0.020 |
| biotin-K | UNIMOD:3 (Biotin) | 0.160 | 0.130 | 0.056 |
| malonyl-K | UNIMOD:747 (Malonyl) | 0.237 | 0.162 | 0.197 |
| citrulline | UNIMOD:7 (Deamidated) | 0.056 | 0.049 | 0.029 |

Left out: mean and random initializations; training only the new embedding's forgetting: 0 by design, no bar (the caption says it); the Spearman correlations (figureS17's notes)

## figureS3_5

Files: `figureS3_5.pdf`, `figureS3_5.png`; 5.8 x 6.4 in.

5.8 in wide. figureS3, S4, S5 merged (manuscript v2.7, item 3), the same plotted values (the rows of summary.csv that figureS3, S4, S5 draw); the three files stay.

### A-C: median SA by precursor charge (A), peptide length (B), collision energy (C): published, single and combined model

Reads: `reports/figures/01_base_models/summary.csv` (figure in (charge, length, energy): split, group, model, n, median).

Counts: all test spectra of each subgroup; the numbers of test spectra are below (left out of the panels at this width)

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| row | split | group | koina | single | combined |
|---|---|---|---|---|---|
| A | HCD | 1 | 0.913 | 0.920 | 0.922 |
| A | HCD | 2 | 0.922 | 0.930 | 0.931 |
| A | HCD | 3 | 0.898 | 0.908 | 0.909 |
| A | HCD | 4 | 0.850 | 0.858 | 0.859 |
| A | HCD | 5–6 | 0.770 | 0.774 | 0.769 |
| A | CID | 1 | 0.926 | 0.930 | 0.933 |
| A | CID | 2 | 0.910 | 0.911 | 0.909 |
| A | CID | 3 | 0.824 | 0.825 | 0.833 |
| A | CID | 4 | 0.649 | 0.655 | 0.687 |
| A | CID | 5–6 | 0.476 | 0.477 | 0.575 |
| B | HCD | 7–9 | 0.931 | 0.940 | 0.941 |
| B | HCD | 10–12 | 0.920 | 0.929 | 0.930 |
| B | HCD | 13–15 | 0.907 | 0.916 | 0.917 |
| B | HCD | 16–18 | 0.890 | 0.899 | 0.900 |
| B | HCD | 19–21 | 0.870 | 0.879 | 0.880 |
| B | HCD | 22–24 | 0.850 | 0.859 | 0.859 |
| B | HCD | 25–30 | 0.820 | 0.829 | 0.827 |
| B | CID | 7–9 | 0.924 | 0.925 | 0.924 |
| B | CID | 10–12 | 0.901 | 0.902 | 0.901 |
| B | CID | 13–15 | 0.874 | 0.876 | 0.876 |
| B | CID | 16–18 | 0.843 | 0.845 | 0.849 |
| B | CID | 19–21 | 0.786 | 0.788 | 0.796 |
| B | CID | 22–24 | 0.730 | 0.729 | 0.746 |
| B | CID | 25–30 | 0.640 | 0.643 | 0.677 |
| C | HCD | <22 | 0.910 | 0.923 | 0.926 |
| C | HCD | 22–25 | 0.911 | 0.923 | 0.925 |
| C | HCD | 25–28 | 0.914 | 0.925 | 0.926 |
| C | HCD | 28–31 | 0.899 | 0.909 | 0.909 |
| C | HCD | 31–34 | 0.909 | 0.917 | 0.917 |
| C | HCD | 34–37 | 0.905 | 0.911 | 0.910 |
| C | HCD | ≥37 | 0.905 | 0.912 | 0.911 |

Left out: the numbers of test spectra under the group labels (here only: precursor charge, HCD: spectra per group (not printed in the panel): 1: 63,279; 2: 794,827; 3: 450,363; 4: 99,201; 5–6: 12,035; precursor charge, CID: spectra per group (not printed in the panel): 1: 23,755; 2: 264,912; 3: 119,498; 4: 14,712; 5–6: 642; peptide length, HCD: spectra per group (not printed in the panel): 7–9: 322,981; 10–12: 417,938; 13–15: 310,663; 16–18: 173,975; 19–21: 104,647; 22–24: 48,005; 25–30: 41,496; peptide length, CID: spectra per group (not printed in the panel): 7–9: 103,295; 10–12: 137,767; 13–15: 98,318; 16–18: 53,107; 19–21: 22,501; 22–24: 6,290; 25–30: 2,241; collision energy, HCD: spectra per group (not printed in the panel): <22: 81,911; 22–25: 216,295; 25–28: 323,240; 28–31: 155,048; 31–34: 378,945; 34–37: 101,714; ≥37: 162,552); CID in C: the CID split has no aligned collision energy in the summary; the per-spectrum distributions; medians only

## figureS16

Files: `figureS16b.pdf`, `figureS16b.png`; 7 x 2.5 in.

Labels only (manuscript v2.7, item 4): figureS16 drawn as before, then text `^Prosit$` → `reference`; text `^(½|¼|⅛) widths$` → `\1 sizes`. figureS16 stays.

### A-C: spectra per second against batch size: 1 and 16 CPU threads and the GPU, the scaled models

Reads: `reports/prosit_grid/speed_by_batch.csv` (run, device, threads, batch size, spectra/s, status).

Counts: the four scaled models; Keras, in-memory test spectra, at least 4 full batches per pass, median of the passes (decision 33)

Printed in the panel:

| where | value |
|---|---|
| 1 CPU thread, Prosit: peak | 281 at 1,024 |
| 1 CPU thread, ½ widths: peak | 934 at 1,024 |
| 1 CPU thread, ¼ widths: peak | 2,941 at 256 |
| 1 CPU thread, ⅛ widths: peak | 6,901 at 256 |
| 16 CPU threads, Prosit: peak | 1,249 at 4,096 |
| 16 CPU threads, ½ widths: peak | 2,508 at 4,096 |
| 16 CPU threads, ¼ widths: peak | 5,453 at 16,384 |
| 16 CPU threads, ⅛ widths: peak | 10,505 at 16,384 |
| GPU (GTX 1080), Prosit: peak | 15,979 at 2,048 |
| GPU (GTX 1080), Prosit: bottom edge | out of memory at 8,192 |
| GPU (GTX 1080), Prosit: bottom edge | out of memory at 16,384 |
| GPU (GTX 1080), ½ widths: peak | 41,564 at 2,048 |
| GPU (GTX 1080), ½ widths: bottom edge | out of memory at 16,384 |
| GPU (GTX 1080), ¼ widths: peak | 85,348 at 2,048 |
| GPU (GTX 1080), ¼ widths: bottom edge | out of memory at 65,536 |
| GPU (GTX 1080), ⅛ widths: peak | 128,087 at 2,048 |
| GPU (GTX 1080), ⅛ widths: bottom edge | out of memory at 65,536 |
| ring | each line's peak |
| × at the bottom edge | out of memory |

Plotted values (not printed; for checking the text):

| setting | model | batch size | spectra/s | peak GPU MB | status |
|---|---|---|---|---|---|
| 1 CPU thread | Prosit | 64 | 252.852 | nan | ok |
| 1 CPU thread | Prosit | 256 | 252.185 | nan | ok |
| 1 CPU thread | Prosit | 1,024 | 280.933 | nan | ok |
| 1 CPU thread | Prosit | 4,096 | 258.818 | nan | ok |
| 1 CPU thread | Prosit | 16,384 | 202.200 | nan | ok |
| 1 CPU thread | ½ widths | 64 | 908.743 | nan | ok |
| 1 CPU thread | ½ widths | 256 | 904.543 | nan | ok |
| 1 CPU thread | ½ widths | 1,024 | 934.096 | nan | ok |
| 1 CPU thread | ½ widths | 4,096 | 801.562 | nan | ok |
| 1 CPU thread | ½ widths | 16,384 | 622.983 | nan | ok |
| 1 CPU thread | ¼ widths | 64 | 2507.167 | nan | ok |
| 1 CPU thread | ¼ widths | 256 | 2941.333 | nan | ok |
| 1 CPU thread | ¼ widths | 1,024 | 2757.738 | nan | ok |
| 1 CPU thread | ¼ widths | 4,096 | 1995.109 | nan | ok |
| 1 CPU thread | ¼ widths | 16,384 | 1676.102 | nan | ok |
| 1 CPU thread | ⅛ widths | 64 | 4730.103 | nan | ok |
| 1 CPU thread | ⅛ widths | 256 | 6901.063 | nan | ok |
| 1 CPU thread | ⅛ widths | 1,024 | 6638.104 | nan | ok |
| 1 CPU thread | ⅛ widths | 4,096 | 5092.899 | nan | ok |
| 1 CPU thread | ⅛ widths | 16,384 | 3852.655 | nan | ok |
| 16 CPU threads | Prosit | 64 | 465.706 | nan | ok |
| 16 CPU threads | Prosit | 256 | 818.544 | nan | ok |
| 16 CPU threads | Prosit | 1,024 | 1184.206 | nan | ok |
| 16 CPU threads | Prosit | 4,096 | 1249.370 | nan | ok |
| 16 CPU threads | Prosit | 16,384 | 833.347 | nan | ok |
| 16 CPU threads | ½ widths | 64 | 901.779 | nan | ok |
| 16 CPU threads | ½ widths | 256 | 1470.504 | nan | ok |
| 16 CPU threads | ½ widths | 1,024 | 2434.731 | nan | ok |
| 16 CPU threads | ½ widths | 4,096 | 2507.558 | nan | ok |
| 16 CPU threads | ½ widths | 16,384 | 2492.341 | nan | ok |
| 16 CPU threads | ¼ widths | 64 | 1865.716 | nan | ok |
| 16 CPU threads | ¼ widths | 256 | 2493.280 | nan | ok |
| 16 CPU threads | ¼ widths | 1,024 | 4623.696 | nan | ok |
| 16 CPU threads | ¼ widths | 4,096 | 5027.106 | nan | ok |
| 16 CPU threads | ¼ widths | 16,384 | 5453.088 | nan | ok |
| 16 CPU threads | ⅛ widths | 64 | 4339.329 | nan | ok |
| 16 CPU threads | ⅛ widths | 256 | 6322.126 | nan | ok |
| 16 CPU threads | ⅛ widths | 1,024 | 7302.503 | nan | ok |
| 16 CPU threads | ⅛ widths | 4,096 | 10265.115 | nan | ok |
| 16 CPU threads | ⅛ widths | 16,384 | 10504.750 | nan | ok |
| GPU (GTX 1080) | Prosit | 64 | 5563.390 | 118.015 | ok |
| GPU (GTX 1080) | Prosit | 256 | 9874.733 | 286.138 | ok |
| GPU (GTX 1080) | Prosit | 1,024 | 14490.333 | 1003.307 | ok |
| GPU (GTX 1080) | Prosit | 2,048 | 15978.556 | 1949.410 | ok |
| GPU (GTX 1080) | Prosit | 4,096 | 15431.393 | 3706.875 | ok |
| GPU (GTX 1080) | Prosit | 8,192 | nan | 4291.243 | oom |
| GPU (GTX 1080) | Prosit | 16,384 | nan | 6537.655 | oom |
| GPU (GTX 1080) | Prosit | 65,536 | nan | nan | skipped |
| GPU (GTX 1080) | ½ widths | 64 | 7101.485 | 46.763 | ok |
| GPU (GTX 1080) | ½ widths | 256 | 16802.019 | 136.008 | ok |
| GPU (GTX 1080) | ½ widths | 1,024 | 32025.004 | 494.232 | ok |
| GPU (GTX 1080) | ½ widths | 2,048 | 41563.824 | 963.896 | ok |
| GPU (GTX 1080) | ½ widths | 4,096 | 40617.655 | 1923.137 | ok |
| GPU (GTX 1080) | ½ widths | 8,192 | 39629.421 | 3671.648 | ok |
| GPU (GTX 1080) | ½ widths | 16,384 | nan | 4247.977 | oom |
| GPU (GTX 1080) | ½ widths | 65,536 | nan | nan | skipped |
| GPU (GTX 1080) | ¼ widths | 64 | 7336.939 | 24.678 | ok |
| GPU (GTX 1080) | ¼ widths | 256 | 21915.533 | 67.531 | ok |
| GPU (GTX 1080) | ¼ widths | 1,024 | 53778.972 | 238.979 | ok |
| GPU (GTX 1080) | ¼ widths | 2,048 | 85347.765 | 484.258 | ok |
| GPU (GTX 1080) | ¼ widths | 4,096 | 80286.012 | 972.598 | ok |
| GPU (GTX 1080) | ¼ widths | 8,192 | 79217.224 | 1965.065 | ok |
| GPU (GTX 1080) | ¼ widths | 16,384 | 67886.297 | 3663.064 | ok |
| GPU (GTX 1080) | ¼ widths | 65,536 | nan | 7087.988 | oom |
| GPU (GTX 1080) | ⅛ widths | 64 | 7414.885 | 28.275 | ok |
| GPU (GTX 1080) | ⅛ widths | 256 | 22567.302 | 49.808 | ok |
| GPU (GTX 1080) | ⅛ widths | 1,024 | 77090.160 | 135.337 | ok |
| GPU (GTX 1080) | ⅛ widths | 2,048 | 128086.851 | 249.770 | ok |
| GPU (GTX 1080) | ⅛ widths | 4,096 | 123896.017 | 494.605 | ok |
| GPU (GTX 1080) | ⅛ widths | 8,192 | 120541.840 | 969.524 | ok |
| GPU (GTX 1080) | ⅛ widths | 16,384 | 96602.027 | 1916.828 | ok |
| GPU (GTX 1080) | ⅛ widths | 65,536 | nan | 4263.471 | oom |

Left out: peak GPU memory (in speed_by_batch.csv); the other grid configurations

## figureS9

Files: `figureS9b.pdf`, `figureS9b.png`; 7 x 2.6 in.

Labels only (manuscript v2.7, item 4): figureS9 drawn as before, then text `(½|¼|⅛) widths\)` → `\1 sizes)`. figureS9 stays.

### A: median SA by peptide length: Koina and six grid models

Reads: `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina); `runs/01d_prosit_grid/<run>/predictions.parquet` (position, spectral_angle (same row order)).

Counts: all 423,519 CID test spectra, the same rows for every model; one run per model (seed 42)

Printed in the panel:

| where | value |
|---|---|
| x labels: spectra per group | 7-9: 103,295; 10-12: 137,767; 13-15: 98,318; 16-18: 53,107; 19-21: 22,501; 22-24: 6,290; 25-30: 2,241 |
| B: band | rerun noise ±0.001 |

Plotted values (not printed; for checking the text):

| group | spectra | Koina | 32/256/512/512 (reference, Prosit size) | 32/256/512/512, bidirectional 2nd layer | 32/128/256/256 (½ widths) | 64/128/256/256 | 32/64/128/128 (¼ widths) | 32/32/64/64 (⅛ widths) |
|---|---|---|---|---|---|---|---|---|
| 7-9 | 103,295 | 0.924 | 0.925 | 0.927 | 0.926 | 0.925 | 0.917 | 0.898 |
| 10-12 | 137,767 | 0.901 | 0.903 | 0.903 | 0.903 | 0.903 | 0.892 | 0.871 |
| 13-15 | 98,318 | 0.874 | 0.875 | 0.876 | 0.876 | 0.876 | 0.864 | 0.838 |
| 16-18 | 53,107 | 0.843 | 0.843 | 0.844 | 0.845 | 0.845 | 0.832 | 0.798 |
| 19-21 | 22,501 | 0.786 | 0.785 | 0.784 | 0.786 | 0.787 | 0.769 | 0.723 |
| 22-24 | 6,290 | 0.730 | 0.725 | 0.720 | 0.719 | 0.715 | 0.691 | 0.628 |
| 25-30 | 2,241 | 0.640 | 0.640 | 0.624 | 0.624 | 0.629 | 0.589 | 0.516 |

Left out: the other grid configurations (Figure 5 has them all, overall)

### B: median SA by peptide length minus the reference's, per group

Reads: `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina); `runs/01d_prosit_grid/<run>/predictions.parquet` (position, spectral_angle (same row order)).

Counts: all 423,519 CID test spectra, the same rows for every model; one run per model (seed 42)

Printed in the panel: no numbers (axes only).

Left out: the reference itself (zero by construction)

## figureS10

Files: `figureS10b.pdf`, `figureS10b.png`; 7 x 2.6 in.

Labels only (manuscript v2.7, item 4): figureS10 drawn as before, then text `(½|¼|⅛) widths\)` → `\1 sizes)`. figureS10 stays.

### A: median SA by precursor charge: Koina and six grid models

Reads: `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina); `runs/01d_prosit_grid/<run>/predictions.parquet` (position, spectral_angle (same row order)).

Counts: all 423,519 CID test spectra, the same rows for every model; one run per model (seed 42)

Printed in the panel:

| where | value |
|---|---|
| x labels: spectra per group | 1: 23,755; 2: 264,912; 3: 119,498; 4: 14,712; 5+: 642 |
| B: band | rerun noise ±0.001 |

Plotted values (not printed; for checking the text):

| group | spectra | Koina | 32/256/512/512 (reference, Prosit size) | 32/256/512/512, bidirectional 2nd layer | 32/128/256/256 (½ widths) | 64/128/256/256 | 32/64/128/128 (¼ widths) | 32/32/64/64 (⅛ widths) |
|---|---|---|---|---|---|---|---|---|
| 1 | 23,755 | 0.926 | 0.929 | 0.931 | 0.926 | 0.925 | 0.918 | 0.894 |
| 2 | 264,912 | 0.910 | 0.911 | 0.911 | 0.912 | 0.912 | 0.901 | 0.879 |
| 3 | 119,498 | 0.824 | 0.825 | 0.825 | 0.824 | 0.825 | 0.813 | 0.779 |
| 4 | 14,712 | 0.649 | 0.650 | 0.650 | 0.635 | 0.638 | 0.617 | 0.564 |
| 5+ | 642 | 0.476 | 0.470 | 0.469 | 0.454 | 0.457 | 0.426 | 0.415 |

Left out: the other grid configurations (Figure 5 has them all, overall)

### B: median SA by precursor charge minus the reference's, per group

Reads: `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina); `runs/01d_prosit_grid/<run>/predictions.parquet` (position, spectral_angle (same row order)).

Counts: all 423,519 CID test spectra, the same rows for every model; one run per model (seed 42)

Printed in the panel: no numbers (axes only).

Left out: the reference itself (zero by construction)
