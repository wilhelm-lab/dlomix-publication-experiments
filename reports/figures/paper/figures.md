# Paper figures: sources and numbers

Built 2026-12-08 17:47 UTC by `python tools/plot_paper_figures.py` from the dlomix 0.4.0 results in `./reports/` and `./runs/` (never `archive/`). Font DejaVu Sans, 7 pt (panel letters 8 pt bold), width 7 in. Numbers are printed to three decimals as in the CSVs; a value here is the CSV's, rounded.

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

## figure2

Files: `figure2.pdf`, `figure2.png`; 7 x 2.55 in.

Split violins: Gaussian kernel density of all spectra (tools/plot_base_models.py's outline); bar = quartiles, white dot = median. Same y range in A and B.

### A: DLOmix single models against the published Prosit 2020 models (Koina)

Reads: `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py); `reports/figures/01_base_models/summary.csv` (figure == sa: median, checked equal).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians from all spectra, violin outlines from all spectra.

Printed in the panel:

| where | value |
|---|---|
| HCD, DLOmix, single model, median above the violin | 0.918 |
| HCD, published Prosit 2020 (Koina), median above the violin | 0.909 |
| CID, DLOmix, single model, median above the violin | 0.889 |
| CID, published Prosit 2020 (Koina), median above the violin | 0.888 |
| x axis, n per method | HCD 1,419,705; CID 423,519 |

Left out: the y axis starts at 0.5 in both panels: 1.4% of all plotted spectra lie below it (say so in the caption)

### B: the DLOmix combined model against the single models

Reads: `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py); `reports/figures/01_base_models/summary.csv` (figure == sa: median, checked equal).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians from all spectra, violin outlines from all spectra.

Printed in the panel:

| where | value |
|---|---|
| HCD, DLOmix, single model, median above the violin | 0.918 |
| HCD, DLOmix, combined model, median above the violin | 0.919 |
| CID, DLOmix, single model, median above the violin | 0.889 |
| CID, DLOmix, combined model, median above the violin | 0.890 |
| x axis, n per method | HCD 1,419,705; CID 423,519 |

Left out: the y axis starts at 0.5 in both panels: 1.4% of all plotted spectra lie below it (say so in the caption)

## figure3

Files: `figure3.pdf`, `figure3.png`; 7 x 7.1 in.

3A as small multiples (2 x 3). The one-panel alternative is figure3_alt-3A-one-panel (the small multiples read better: 18 crossing lines in one panel hide which dataset a line is).

### A: median SA by labelled spectra, six datasets, three strategies

Reads: `reports/figures/02_finetune_all/sa_by_size.csv` (dataset, strategy, n_train, folder, sa_median, base).

Counts: 126 fine-tuned runs (6 datasets x 3 strategies x 7 sizes, the selected run at 1e-4); the diamond is 'all' at the dataset's true training size; each median SA over the dataset's test spectra

Printed in the panel:

| where | value |
|---|---|
| citrullination: base model, below the axis | 0.321 |
| citrullination: size of 'all' (bottom right) | 47,870 |
| phosphorylation: size of 'all' (bottom right) | 874,327 |
| pyro-glu from E: size of 'all' (bottom right) | 29,115 |
| pyro-glu from Q: size of 'all' (bottom right) | 204,442 |
| O-GalNAc: size of 'all' (bottom right) | 75,576 |
| O-GlcNAc: size of 'all' (bottom right) | 12,620 |

Plotted values (not printed; for checking the text):

| dataset | n_train | best-fit | mean | random |
|---|---|---|---|---|
| cit-noq | 100 | 0.805 | 0.758 | 0.781 |
| cit-noq | 500 | 0.839 | 0.825 | 0.831 |
| cit-noq | 1,000 | 0.854 | 0.845 | 0.848 |
| cit-noq | 5,000 | 0.873 | 0.872 | 0.871 |
| cit-noq | 10,000 | 0.880 | 0.878 | 0.876 |
| cit-noq | 20,000 | 0.883 | 0.880 | 0.879 |
| cit-noq | 47,870 | 0.883 | 0.882 | 0.881 |
| phospho | 100 | 0.776 | 0.760 | 0.759 |
| phospho | 500 | 0.829 | 0.817 | 0.823 |
| phospho | 1,000 | 0.855 | 0.843 | 0.842 |
| phospho | 5,000 | 0.885 | 0.882 | 0.878 |
| phospho | 10,000 | 0.892 | 0.891 | 0.889 |
| phospho | 20,000 | 0.900 | 0.899 | 0.897 |
| phospho | 874,327 | 0.914 | 0.915 | 0.915 |
| pyroglu-e | 100 | 0.849 | 0.840 | 0.833 |
| pyroglu-e | 500 | 0.877 | 0.874 | 0.872 |
| pyroglu-e | 1,000 | 0.883 | 0.879 | 0.877 |
| pyroglu-e | 5,000 | 0.896 | 0.895 | 0.893 |
| pyroglu-e | 10,000 | 0.897 | 0.895 | 0.893 |
| pyroglu-e | 20,000 | 0.899 | 0.899 | 0.896 |
| pyroglu-e | 29,115 | 0.899 | 0.898 | 0.897 |
| pyroglu-q | 100 | 0.830 | 0.822 | 0.827 |
| pyroglu-q | 500 | 0.870 | 0.865 | 0.865 |
| pyroglu-q | 1,000 | 0.877 | 0.877 | 0.875 |
| pyroglu-q | 5,000 | 0.893 | 0.893 | 0.891 |
| pyroglu-q | 10,000 | 0.897 | 0.897 | 0.896 |
| pyroglu-q | 20,000 | 0.900 | 0.900 | 0.899 |
| pyroglu-q | 204,442 | 0.903 | 0.903 | 0.903 |
| ogalnac | 100 | 0.658 | 0.654 | 0.664 |
| ogalnac | 500 | 0.747 | 0.733 | 0.745 |
| ogalnac | 1,000 | 0.782 | 0.773 | 0.777 |
| ogalnac | 5,000 | 0.812 | 0.811 | 0.810 |
| ogalnac | 10,000 | 0.822 | 0.821 | 0.821 |
| ogalnac | 20,000 | 0.822 | 0.824 | 0.824 |
| ogalnac | 75,576 | 0.829 | 0.827 | 0.828 |
| oglcnac | 100 | 0.661 | 0.650 | 0.678 |
| oglcnac | 500 | 0.710 | 0.659 | 0.716 |
| oglcnac | 1,000 | 0.739 | 0.720 | 0.745 |
| oglcnac | 5,000 | 0.764 | 0.764 | 0.763 |
| oglcnac | 10,000 | 0.766 | 0.760 | 0.768 |
| oglcnac | 12,620 | 0.768 | 0.760 | 0.769 |

Left out: size 0 (the strategies' starting models before training: 12 rows for mean and random; best-fit's is `initial_sa_median` in the per-dataset summary.csv, not in sa_by_size.csv): a log axis has no 0; figure 3C and S7 show starting points; y axis 0.55-0.95: no fine-tuned value outside it (lowest 0.650); the citrullination base model (0.321) is a marker on the bottom edge

### B: mean and random minus best-fit, by dataset and size

Reads: `reports/figures/02_finetune_all/gap_to_best_fit.csv` (dataset, n_train, gap, strategy).

Counts: 84 differences (6 datasets x 7 sizes x 2 strategies); thin lines: one dataset each, ending at its 'all' size; thick: the median over the six datasets at the sizes all share (100, 500, 1,000, 5,000, 10,000)

Printed in the panel:

| where | value |
|---|---|
| shaded region label | ≤ 1,000 spectra |

Plotted values (not printed; for checking the text):

| dataset | n_train | mean | random |
|---|---|---|---|
| cit-noq | 100 | -0.047 | -0.024 |
| cit-noq | 500 | -0.013 | -0.007 |
| cit-noq | 1,000 | -0.009 | -0.006 |
| cit-noq | 5,000 | -0.002 | -0.002 |
| cit-noq | 10,000 | -0.002 | -0.004 |
| cit-noq | 20,000 | -0.003 | -0.004 |
| cit-noq | 47,870 | -0.002 | -0.002 |
| phospho | 100 | -0.016 | -0.017 |
| phospho | 500 | -0.012 | -0.006 |
| phospho | 1,000 | -0.012 | -0.014 |
| phospho | 5,000 | -0.002 | -0.006 |
| phospho | 10,000 | -0.001 | -0.004 |
| phospho | 20,000 | -0.001 | -0.002 |
| phospho | 874,327 | 0.000 | 0.000 |
| pyroglu-e | 100 | -0.008 | -0.016 |
| pyroglu-e | 500 | -0.003 | -0.005 |
| pyroglu-e | 1,000 | -0.003 | -0.006 |
| pyroglu-e | 5,000 | -0.001 | -0.003 |
| pyroglu-e | 10,000 | -0.002 | -0.004 |
| pyroglu-e | 20,000 | -0.001 | -0.003 |
| pyroglu-e | 29,115 | -0.002 | -0.003 |
| pyroglu-q | 100 | -0.009 | -0.004 |
| pyroglu-q | 500 | -0.005 | -0.004 |
| pyroglu-q | 1,000 | -0.001 | -0.002 |
| pyroglu-q | 5,000 | -0.000 | -0.002 |
| pyroglu-q | 10,000 | -0.000 | -0.001 |
| pyroglu-q | 20,000 | 0.000 | -0.001 |
| pyroglu-q | 204,442 | -0.000 | -0.000 |
| ogalnac | 100 | -0.004 | 0.006 |
| ogalnac | 500 | -0.014 | -0.002 |
| ogalnac | 1,000 | -0.009 | -0.005 |
| ogalnac | 5,000 | -0.001 | -0.002 |
| ogalnac | 10,000 | -0.001 | -0.001 |
| ogalnac | 20,000 | 0.001 | 0.001 |
| ogalnac | 75,576 | -0.001 | -0.001 |
| oglcnac | 100 | -0.012 | 0.017 |
| oglcnac | 500 | -0.051 | 0.006 |
| oglcnac | 1,000 | -0.019 | 0.006 |
| oglcnac | 5,000 | 0.000 | -0.001 |
| oglcnac | 10,000 | -0.006 | 0.002 |
| oglcnac | 12,620 | -0.008 | 0.002 |
| median of datasets | 100 | -0.010 | -0.010 |
| median of datasets | 500 | -0.013 | -0.005 |
| median of datasets | 1,000 | -0.009 | -0.005 |
| median of datasets | 5,000 | -0.001 | -0.002 |
| median of datasets | 10,000 | -0.002 | -0.003 |

Left out: the median line leaves out the 'all' sizes (each dataset's own size); the datasets' thin lines are not named: the values are below

### C: 20 PTM groups: base model, after the vocabulary extension (best-fit), after fine-tuning all weights

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy == best-fit: ptm, sa_median_base, sa_median_before, sa_median); `reports/figures/finetune_options/comparison.csv` (best-fit columns: checked equal).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]), one fine-tuned model each (best-fit start, learning rate 1e-4); each value a median over the group's test spectra; rows ordered by the base model's median SA, highest at the top

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| token | group | UNIMOD | base model | after extension | all weights |
|---|---|---|---|---|---|
| P[UNIMOD:35] | hydroxy-P | UNIMOD:35 (Oxidation) | 0.927 | 0.927 | 0.933 |
| R[UNIMOD:34] | methyl-R | UNIMOD:34 (Methyl) | 0.890 | 0.890 | 0.899 |
| R[UNIMOD:36] | dimethyl-R | UNIMOD:36 (Dimethyl) | 0.874 | 0.874 | 0.902 |
| Y[UNIMOD:354] | nitro-Y | UNIMOD:354 (Nitro) | 0.827 | 0.903 | 0.912 |
| K[UNIMOD:34] | methyl-K | UNIMOD:34 (Methyl) | 0.796 | 0.864 | 0.903 |
| Y[UNIMOD:21] | phospho-Y | UNIMOD:21 (Phospho) | 0.768 | 0.812 | 0.874 |
| K[UNIMOD:36] | dimethyl-K | UNIMOD:36 (Dimethyl) | 0.764 | 0.885 | 0.905 |
| K[UNIMOD:64] | succinyl-K | UNIMOD:64 (Succinyl) | 0.736 | 0.871 | 0.918 |
| K[UNIMOD:122] | formyl-K | UNIMOD:122 (Formyl) | 0.735 | 0.905 | 0.923 |
| K[UNIMOD:121] | GG-K | UNIMOD:121 (GG) | 0.733 | 0.759 | 0.888 |
| K[UNIMOD:1] | acetyl-K | UNIMOD:1 (Acetyl) | 0.729 | 0.871 | 0.902 |
| K[UNIMOD:58] | propionyl-K | UNIMOD:58 (Propionyl) | 0.716 | 0.873 | 0.911 |
| K[UNIMOD:37] | trimethyl-K | UNIMOD:37 (Trimethyl) | 0.716 | 0.848 | 0.920 |
| K[UNIMOD:1363] | crotonyl-K | UNIMOD:1363 (Crotonyl) | 0.712 | 0.854 | 0.904 |
| K[UNIMOD:1848] | glutaryl-K | UNIMOD:1848 (Gluratylation) | 0.712 | 0.846 | 0.912 |
| K[UNIMOD:1849] | hydroxyisobutyryl-K | UNIMOD:1849 (hydroxyisobutyryl) | 0.709 | 0.873 | 0.920 |
| K[UNIMOD:1289] | butyryl-K | UNIMOD:1289 (Butyryl) | 0.694 | 0.864 | 0.906 |
| K[UNIMOD:3] | biotin-K | UNIMOD:3 (Biotin) | 0.650 | 0.735 | 0.895 |
| K[UNIMOD:747] | malonyl-K | UNIMOD:747 (Malonyl) | 0.461 | 0.575 | 0.811 |
| R[UNIMOD:7] | citrulline | UNIMOD:7 (Deamidated) | 0.452 | 0.843 | 0.899 |

Left out: mean and random starts (Supporting Information: figure S7, and the per-group summary.csv); the learning rate 1e-3 runs (03_finetune_ptms-lr1e-3)

### D: new token only against all weights: on the PTM's test spectra, and the drop on unmodified spectra

Reads: `reports/figures/finetune_options/comparison.csv` (ptm, 'best-fit: full fine-tuning, 1e-4', 'best-fit: new token only, 1e-2'); `reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv` (strategy == best-fit: sa_median (checked equal)); `reports/forgetting/03_finetune_ptms.csv` (strategy == best-fit: ptm, sa_median_drop); `reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv` (sa_median_drop: checked 0 for every group).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]), best-fit start; the drop on 50,000 unmodified Prosit-2020 test spectra (seed 42, base model median 0.914)

Printed in the panel:

| where | value |
|---|---|
| bottom right note | 0 (new token only: no change on the unmodified spectra) |

Plotted values (not printed; for checking the text):

| group | new token only | all weights | new minus all (PTM test) | drop of all weights (unmodified) |
|---|---|---|---|---|
| hydroxy-P | 0.936 | 0.933 | 0.002 | 0.012 |
| methyl-R | 0.893 | 0.899 | -0.006 | 0.006 |
| dimethyl-R | 0.895 | 0.902 | -0.007 | 0.014 |
| nitro-Y | 0.922 | 0.912 | 0.010 | 0.020 |
| methyl-K | 0.878 | 0.903 | -0.026 | 0.024 |
| phospho-Y | 0.859 | 0.874 | -0.015 | 0.059 |
| dimethyl-K | 0.891 | 0.905 | -0.014 | 0.019 |
| succinyl-K | 0.919 | 0.918 | 0.001 | 0.024 |
| formyl-K | 0.925 | 0.923 | 0.002 | 0.016 |
| GG-K | 0.818 | 0.888 | -0.070 | 0.059 |
| acetyl-K | 0.905 | 0.902 | 0.002 | 0.020 |
| propionyl-K | 0.910 | 0.911 | -0.001 | 0.017 |
| trimethyl-K | 0.900 | 0.920 | -0.020 | 0.040 |
| crotonyl-K | 0.907 | 0.904 | 0.003 | 0.020 |
| glutaryl-K | 0.906 | 0.912 | -0.005 | 0.030 |
| hydroxyisobutyryl-K | 0.918 | 0.920 | -0.002 | 0.019 |
| butyryl-K | 0.906 | 0.906 | -0.000 | 0.020 |
| biotin-K | 0.865 | 0.895 | -0.030 | 0.056 |
| malonyl-K | 0.737 | 0.811 | -0.074 | 0.197 |
| citrulline | 0.892 | 0.899 | -0.007 | 0.029 |

Left out: mean and random starts; all weights better on the PTM's test spectra in 14 of 20 groups (not printed in the panel; for the text)

## figure3_alt-3A-one-panel

Files: `figure3_alt-3A-one-panel.pdf`, `figure3_alt-3A-one-panel.png`; 7 x 3 in.

Alternative to 3A only (not composed): the same values in one panel; datasets named at the right edge at their best-fit 'all' value (nudged apart); base models not drawn (six more lines).

## figureS1

Files: `figureS1.pdf`, `figureS1.png`; 7 x 2.4 in.

### A: per-spectrum SA difference to the published Prosit 2020 models

Reads: `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (spectral_angle, spectral_angle_koina); `reports/figures/01_base_models/summary.csv` (figure == difference_to_koina: median, checked).

Counts: all test spectra (HCD 1,419,705, CID 423,519)

Printed in the panel:

| where | value |
|---|---|
| HCD, DLOmix, single model, median | +0.007 |
| HCD, DLOmix, combined model, median | +0.007 |
| CID, DLOmix, single model, median | +0.001 |
| CID, DLOmix, combined model, median | +0.001 |

Left out: y axis symmetric at ±0.092 (the 1st and 99th percentiles): 1.6% of differences outside it

## figureS2

Files: `figureS2.pdf`, `figureS2.png`; 7 x 2.4 in.

### A: agreement between two models' predictions of the same spectrum (HCD left, CID right)

Reads: `reports/figures/01_base_models/prediction_agreement.parquet` (split, single_koina, combined_koina, combined_single); `runs/01_base_models/{hcd,cid}/predictions.parquet` (spectral_angle_koina (the dashed line)); `reports/figures/01_base_models/summary.csv` (figure == prediction_agreement: median, checked).

Counts: all test spectra (HCD 1,419,705, CID 423,519)

Printed in the panel:

| where | value |
|---|---|
| HCD, header: the dashed line's value | 0.909 |
| HCD, single vs published, median | 0.949 |
| HCD, combined vs published, median | 0.948 |
| HCD, combined vs single, median | 0.957 |
| CID, header: the dashed line's value | 0.888 |
| CID, single vs published, median | 0.943 |
| CID, combined vs published, median | 0.939 |
| CID, combined vs single, median | 0.939 |

Left out: y axis from 0.8: 1.7% of the pairs below it

## figureS3

Files: `figureS3.pdf`, `figureS3.png`; 7 x 2.3 in.

### A: median SA by precursor charge: published, single and combined model

Reads: `reports/figures/01_base_models/summary.csv` (figure == charge: split, group, model, n, median).

Counts: all test spectra of each subgroup (n under each label)

Printed in the panel:

| where | value |
|---|---|
| HCD, x labels: spectra per group | 1: 63,279; 2: 794,827; 3: 450,363; 4: 99,201; 5–6: 12,035 |
| CID, x labels: spectra per group | 1: 23,755; 2: 264,912; 3: 119,498; 4: 14,712; 5–6: 642 |

Plotted values (not printed; for checking the text):

| split | group | koina | single | combined |
|---|---|---|---|---|
| HCD | 1 | 0.913 | 0.920 | 0.922 |
| HCD | 2 | 0.922 | 0.930 | 0.931 |
| HCD | 3 | 0.898 | 0.908 | 0.909 |
| HCD | 4 | 0.850 | 0.858 | 0.859 |
| HCD | 5–6 | 0.770 | 0.774 | 0.769 |
| CID | 1 | 0.926 | 0.930 | 0.933 |
| CID | 2 | 0.910 | 0.911 | 0.909 |
| CID | 3 | 0.824 | 0.825 | 0.833 |
| CID | 4 | 0.649 | 0.655 | 0.687 |
| CID | 5–6 | 0.476 | 0.477 | 0.575 |

Left out: the per-spectrum distributions (tools/plot_base_models.py figures 6-8 draw violins); medians only here

## figureS4

Files: `figureS4.pdf`, `figureS4.png`; 7 x 2.3 in.

### A: median SA by peptide length: published, single and combined model

Reads: `reports/figures/01_base_models/summary.csv` (figure == length: split, group, model, n, median).

Counts: all test spectra of each subgroup (n under each label)

Printed in the panel:

| where | value |
|---|---|
| HCD, x labels: spectra per group | 7–9: 322,981; 10–12: 417,938; 13–15: 310,663; 16–18: 173,975; 19–21: 104,647; 22–24: 48,005; 25–30: 41,496 |
| CID, x labels: spectra per group | 7–9: 103,295; 10–12: 137,767; 13–15: 98,318; 16–18: 53,107; 19–21: 22,501; 22–24: 6,290; 25–30: 2,241 |

Plotted values (not printed; for checking the text):

| split | group | koina | single | combined |
|---|---|---|---|---|
| HCD | 7–9 | 0.931 | 0.940 | 0.941 |
| HCD | 10–12 | 0.920 | 0.929 | 0.930 |
| HCD | 13–15 | 0.907 | 0.916 | 0.917 |
| HCD | 16–18 | 0.890 | 0.899 | 0.900 |
| HCD | 19–21 | 0.870 | 0.879 | 0.880 |
| HCD | 22–24 | 0.850 | 0.859 | 0.859 |
| HCD | 25–30 | 0.820 | 0.829 | 0.827 |
| CID | 7–9 | 0.924 | 0.925 | 0.924 |
| CID | 10–12 | 0.901 | 0.902 | 0.901 |
| CID | 13–15 | 0.874 | 0.876 | 0.876 |
| CID | 16–18 | 0.843 | 0.845 | 0.849 |
| CID | 19–21 | 0.786 | 0.788 | 0.796 |
| CID | 22–24 | 0.730 | 0.729 | 0.746 |
| CID | 25–30 | 0.640 | 0.643 | 0.677 |

Left out: the per-spectrum distributions (tools/plot_base_models.py figures 6-8 draw violins); medians only here

## figureS5

Files: `figureS5.pdf`, `figureS5.png`; 7 x 2.3 in.

### A: median SA by collision energy: published, single and combined model

Reads: `reports/figures/01_base_models/summary.csv` (figure == energy: split, group, model, n, median).

Counts: all test spectra of each subgroup (n under each label)

Printed in the panel:

| where | value |
|---|---|
| HCD, x labels: spectra per group | <22: 81,911; 22–25: 216,295; 25–28: 323,240; 28–31: 155,048; 31–34: 378,945; 34–37: 101,714; ≥37: 162,552 |

Plotted values (not printed; for checking the text):

| split | group | koina | single | combined |
|---|---|---|---|---|
| HCD | <22 | 0.910 | 0.923 | 0.926 |
| HCD | 22–25 | 0.911 | 0.923 | 0.925 |
| HCD | 25–28 | 0.914 | 0.925 | 0.926 |
| HCD | 28–31 | 0.899 | 0.909 | 0.909 |
| HCD | 31–34 | 0.909 | 0.917 | 0.917 |
| HCD | 34–37 | 0.905 | 0.911 | 0.910 |
| HCD | ≥37 | 0.905 | 0.912 | 0.911 |

Left out: CID: the CID split has no aligned collision energy in the summary; the per-spectrum distributions (tools/plot_base_models.py figures 6-8 draw violins); medians only here

## figureS6

Files: `figureS6.pdf`, `figureS6.png`; 7 x 8.6 in.

On the peptide axis since 2026-12-04 (exchange/request_figures_v2.2.md item 4; decision 38): figure 3P's x axis and four starts per new token, A all weights and B new token only. The earlier version (experiment 2, labelled spectra, three strategies) is replaced.

### A: all weights: median SA by labelled peptides per new token (the peptide axis, experiment 2A's datasets)

Reads: `reports/figures/peptide_axis/tokens.csv` (dataset, token, K, seed, start, mode, peptides_train, peptides_val, n_test, sa_median, sa_median_base (tools/peptide_axis_cells.py --tokens, from each run's predictions.parquet)); `reports/figures/peptide_axis/cells.csv` (the runs, checked one row per token).

Counts: 11 new tokens in 6 datasets, 504 token rows (1e-4); each value the median SA over the test spectra whose only new token it is (spectra with several new tokens are in no token's subset); x = the dataset's labelled peptides K (training plus validation), not the token's; at K = 25 and 50 the mean of seeds 42, 43, 44 and their range, elsewhere seed 42; the diamond is 'all'; the base model is the unmodified start's size 0 on the same spectra

Printed in the panel:

| where | value |
|---|---|
| citrulline, citrullination: test spectra | 5,786 |
| acetyl-N-term, citrullination: test spectra | 45 |
| phospho-S, phosphorylation: test spectra | 42,137 |
| phospho-T, phosphorylation: test spectra | 13,923 |
| phospho-Y, phosphorylation: test spectra | 69,176 |
| pyro-glu from E, pyro-glu from E: test spectra | 3,305 |
| pyro-glu from Q, pyro-glu from Q: test spectra | 27,679 |
| HexNAc-S, O-GalNAc: test spectra | 4,222 |
| HexNAc-T, O-GalNAc: test spectra | 6,255 |
| HexNAc-S, O-GlcNAc: test spectra | 554 |
| HexNAc-T, O-GlcNAc: test spectra | 683 |

Plotted values (not printed; for checking the text):

| dataset | token | group | K | best-fit | mean | random | unmodified |
|---|---|---|---|---|---|---|---|
| cit-noq | R[UNIMOD:7] | citrulline | 25 | nan | 0.766 | 0.759 | 0.710 |
| cit-noq | R[UNIMOD:7] | citrulline | 50 | 0.820 | 0.770 | 0.796 | 0.761 |
| cit-noq | R[UNIMOD:7] | citrulline | 100 | 0.848 | 0.798 | 0.824 | 0.810 |
| cit-noq | R[UNIMOD:7] | citrulline | 250 | 0.858 | 0.845 | 0.849 | 0.836 |
| cit-noq | R[UNIMOD:7] | citrulline | 500 | 0.869 | 0.864 | 0.863 | 0.858 |
| cit-noq | R[UNIMOD:7] | citrulline | 1000 | 0.883 | 0.878 | 0.877 | 0.874 |
| cit-noq | R[UNIMOD:7] | citrulline | all | 0.889 | 0.889 | 0.887 | 0.887 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 25 | nan | 0.712 | 0.498 | 0.664 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 50 | 0.746 | 0.745 | 0.550 | 0.670 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 100 | 0.736 | 0.776 | 0.728 | 0.646 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 250 | 0.685 | 0.729 | 0.663 | 0.643 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 500 | 0.675 | 0.659 | 0.620 | 0.689 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 1000 | 0.684 | 0.698 | 0.666 | 0.708 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | all | 0.844 | 0.844 | 0.840 | 0.842 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 25 | 0.676 | 0.664 | 0.637 | 0.663 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 50 | 0.680 | 0.664 | 0.675 | 0.662 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 100 | 0.666 | 0.669 | 0.690 | 0.675 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 250 | 0.737 | 0.729 | 0.743 | 0.738 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 500 | 0.783 | 0.782 | 0.784 | 0.787 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 1000 | 0.810 | 0.807 | 0.805 | 0.811 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | all | 0.825 | 0.823 | 0.821 | 0.823 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 25 | 0.661 | 0.653 | 0.653 | 0.661 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 50 | 0.671 | 0.661 | 0.687 | 0.667 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 100 | 0.680 | 0.685 | 0.726 | 0.696 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 250 | 0.736 | 0.733 | 0.764 | 0.742 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 500 | 0.794 | 0.795 | 0.803 | 0.793 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 1000 | 0.820 | 0.819 | 0.820 | 0.818 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | all | 0.831 | 0.831 | 0.832 | 0.830 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 25 | 0.686 | 0.689 | 0.678 | 0.682 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 50 | 0.689 | 0.681 | 0.683 | 0.676 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 100 | 0.718 | 0.714 | 0.716 | 0.703 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 250 | 0.746 | 0.743 | 0.751 | 0.746 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | all | 0.768 | 0.760 | 0.777 | 0.771 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 25 | 0.635 | 0.615 | 0.640 | 0.611 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 50 | 0.657 | 0.627 | 0.651 | 0.635 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 100 | 0.707 | 0.689 | 0.718 | 0.703 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 250 | 0.760 | 0.751 | 0.768 | 0.753 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | all | 0.771 | 0.763 | 0.769 | 0.778 |
| phospho | S[UNIMOD:21] | phospho-S | 25 | 0.718 | 0.674 | 0.589 | 0.707 |
| phospho | S[UNIMOD:21] | phospho-S | 50 | 0.759 | 0.688 | 0.732 | 0.712 |
| phospho | S[UNIMOD:21] | phospho-S | 100 | 0.805 | 0.691 | 0.748 | 0.717 |
| phospho | S[UNIMOD:21] | phospho-S | 250 | 0.803 | 0.780 | 0.806 | 0.786 |
| phospho | S[UNIMOD:21] | phospho-S | 500 | 0.836 | 0.830 | 0.831 | 0.834 |
| phospho | S[UNIMOD:21] | phospho-S | 1000 | 0.853 | 0.853 | 0.849 | 0.852 |
| phospho | S[UNIMOD:21] | phospho-S | 2500 | 0.872 | 0.872 | 0.867 | 0.869 |
| phospho | S[UNIMOD:21] | phospho-S | 5000 | 0.884 | 0.883 | 0.883 | 0.883 |
| phospho | S[UNIMOD:21] | phospho-S | 10000 | 0.893 | 0.893 | 0.892 | 0.892 |
| phospho | S[UNIMOD:21] | phospho-S | all | 0.907 | 0.907 | 0.907 | 0.907 |
| phospho | T[UNIMOD:21] | phospho-T | 25 | 0.736 | 0.703 | 0.671 | 0.713 |
| phospho | T[UNIMOD:21] | phospho-T | 50 | 0.743 | 0.710 | 0.708 | 0.719 |
| phospho | T[UNIMOD:21] | phospho-T | 100 | 0.804 | 0.718 | 0.717 | 0.727 |
| phospho | T[UNIMOD:21] | phospho-T | 250 | 0.806 | 0.771 | 0.783 | 0.787 |
| phospho | T[UNIMOD:21] | phospho-T | 500 | 0.827 | 0.817 | 0.810 | 0.828 |
| phospho | T[UNIMOD:21] | phospho-T | 1000 | 0.847 | 0.845 | 0.835 | 0.849 |
| phospho | T[UNIMOD:21] | phospho-T | 2500 | 0.864 | 0.863 | 0.858 | 0.863 |
| phospho | T[UNIMOD:21] | phospho-T | 5000 | 0.879 | 0.876 | 0.873 | 0.877 |
| phospho | T[UNIMOD:21] | phospho-T | 10000 | 0.887 | 0.888 | 0.886 | 0.886 |
| phospho | T[UNIMOD:21] | phospho-T | all | 0.905 | 0.905 | 0.905 | 0.904 |
| phospho | Y[UNIMOD:21] | phospho-Y | 25 | 0.823 | 0.795 | 0.758 | 0.784 |
| phospho | Y[UNIMOD:21] | phospho-Y | 50 | 0.829 | 0.795 | 0.784 | 0.788 |
| phospho | Y[UNIMOD:21] | phospho-Y | 100 | 0.839 | 0.804 | 0.779 | 0.789 |
| phospho | Y[UNIMOD:21] | phospho-Y | 250 | 0.843 | 0.815 | 0.824 | 0.822 |
| phospho | Y[UNIMOD:21] | phospho-Y | 500 | 0.863 | 0.845 | 0.851 | 0.857 |
| phospho | Y[UNIMOD:21] | phospho-Y | 1000 | 0.882 | 0.875 | 0.874 | 0.879 |
| phospho | Y[UNIMOD:21] | phospho-Y | 2500 | 0.898 | 0.894 | 0.891 | 0.895 |
| phospho | Y[UNIMOD:21] | phospho-Y | 5000 | 0.904 | 0.903 | 0.901 | 0.904 |
| phospho | Y[UNIMOD:21] | phospho-Y | 10000 | 0.911 | 0.911 | 0.909 | 0.911 |
| phospho | Y[UNIMOD:21] | phospho-Y | all | 0.921 | 0.921 | 0.921 | 0.921 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 25 | 0.835 | 0.821 | 0.809 | 0.828 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 50 | 0.853 | 0.846 | 0.835 | 0.849 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 100 | 0.868 | 0.864 | 0.858 | 0.865 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 250 | 0.883 | 0.882 | 0.880 | 0.882 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 500 | 0.895 | 0.892 | 0.891 | 0.890 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | all | 0.899 | 0.898 | 0.897 | 0.898 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 25 | 0.825 | 0.808 | 0.800 | 0.801 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 50 | 0.839 | 0.827 | 0.819 | 0.820 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 100 | 0.852 | 0.846 | 0.846 | 0.840 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 250 | 0.870 | 0.867 | 0.866 | 0.862 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 500 | 0.880 | 0.878 | 0.877 | 0.876 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 1000 | 0.889 | 0.888 | 0.888 | 0.887 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 2500 | 0.898 | 0.897 | 0.897 | 0.897 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | all | 0.903 | 0.903 | 0.903 | 0.903 |

Left out: size 0 (the starts before training; figure3P draws them per dataset); base model values below 0.3 (not drawn); best-fit runs that kept their own start (no stored predictions): citrullination citrulline K = 25 (3 of its seeds); citrullination citrulline K = 50 (1 of its seeds); citrullination acetyl-N-term K = 25 (3 of its seeds); citrullination acetyl-N-term K = 50 (1 of its seeds); at K = 25 and 50 the mean is over the remaining seeds

### B: new token only: median SA by labelled peptides per new token (the peptide axis, experiment 2A's datasets)

Reads: `reports/figures/peptide_axis/tokens.csv` (dataset, token, K, seed, start, mode, peptides_train, peptides_val, n_test, sa_median, sa_median_base (tools/peptide_axis_cells.py --tokens, from each run's predictions.parquet)); `reports/figures/peptide_axis/cells.csv` (the runs, checked one row per token).

Counts: 11 new tokens in 6 datasets, 504 token rows (1e-3); each value the median SA over the test spectra whose only new token it is (spectra with several new tokens are in no token's subset); x = the dataset's labelled peptides K (training plus validation), not the token's; at K = 25 and 50 the mean of seeds 42, 43, 44 and their range, elsewhere seed 42; the diamond is 'all'; the base model is the unmodified start's size 0 on the same spectra

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| dataset | token | group | K | best-fit | mean | random | unmodified |
|---|---|---|---|---|---|---|---|
| cit-noq | R[UNIMOD:7] | citrulline | 25 | 0.833 | 0.830 | 0.827 | 0.820 |
| cit-noq | R[UNIMOD:7] | citrulline | 50 | 0.837 | 0.840 | 0.831 | 0.818 |
| cit-noq | R[UNIMOD:7] | citrulline | 100 | 0.846 | 0.846 | 0.840 | 0.846 |
| cit-noq | R[UNIMOD:7] | citrulline | 250 | 0.844 | 0.845 | 0.846 | 0.845 |
| cit-noq | R[UNIMOD:7] | citrulline | 500 | 0.848 | 0.849 | 0.847 | 0.849 |
| cit-noq | R[UNIMOD:7] | citrulline | 1000 | 0.849 | 0.849 | 0.849 | 0.849 |
| cit-noq | R[UNIMOD:7] | citrulline | all | 0.850 | 0.850 | 0.849 | 0.849 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 25 | 0.676 | 0.695 | 0.665 | 0.662 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 50 | 0.668 | 0.677 | 0.680 | 0.672 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 100 | 0.662 | 0.668 | 0.658 | 0.658 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 250 | 0.683 | 0.670 | 0.645 | 0.671 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 500 | 0.714 | 0.676 | 0.689 | 0.672 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | 1000 | 0.709 | 0.750 | 0.722 | 0.719 |
| cit-noq | [UNIMOD:1]- | acetyl-N-term | all | 0.702 | 0.720 | 0.698 | 0.773 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 25 | 0.663 | 0.659 | 0.663 | 0.669 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 50 | 0.668 | 0.669 | 0.663 | 0.670 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 100 | 0.670 | 0.662 | 0.667 | 0.673 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 250 | 0.682 | 0.680 | 0.681 | 0.680 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 500 | 0.692 | 0.694 | 0.692 | 0.692 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | 1000 | 0.695 | 0.698 | 0.697 | 0.696 |
| ogalnac | S[UNIMOD:43] | HexNAc-S | all | 0.692 | 0.705 | 0.700 | 0.708 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 25 | 0.652 | 0.645 | 0.648 | 0.650 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 50 | 0.649 | 0.648 | 0.646 | 0.648 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 100 | 0.662 | 0.665 | 0.671 | 0.666 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 250 | 0.668 | 0.671 | 0.673 | 0.671 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 500 | 0.673 | 0.680 | 0.677 | 0.680 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | 1000 | 0.679 | 0.681 | 0.679 | 0.679 |
| ogalnac | T[UNIMOD:43] | HexNAc-T | all | 0.685 | 0.683 | 0.685 | 0.683 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 25 | 0.644 | 0.642 | 0.642 | 0.636 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 50 | 0.646 | 0.640 | 0.636 | 0.638 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 100 | 0.661 | 0.626 | 0.643 | 0.645 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | 250 | 0.645 | 0.651 | 0.636 | 0.661 |
| oglcnac | S[UNIMOD:43] | HexNAc-S | all | 0.653 | 0.644 | 0.643 | 0.637 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 25 | 0.565 | 0.569 | 0.577 | 0.602 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 50 | 0.595 | 0.621 | 0.613 | 0.612 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 100 | 0.611 | 0.614 | 0.608 | 0.618 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | 250 | 0.605 | 0.622 | 0.618 | 0.617 |
| oglcnac | T[UNIMOD:43] | HexNAc-T | all | 0.588 | 0.601 | 0.622 | 0.624 |
| phospho | S[UNIMOD:21] | phospho-S | 25 | 0.735 | 0.728 | 0.703 | 0.710 |
| phospho | S[UNIMOD:21] | phospho-S | 50 | 0.764 | 0.730 | 0.724 | 0.745 |
| phospho | S[UNIMOD:21] | phospho-S | 100 | 0.778 | 0.784 | 0.686 | 0.690 |
| phospho | S[UNIMOD:21] | phospho-S | 250 | 0.791 | 0.791 | 0.790 | 0.789 |
| phospho | S[UNIMOD:21] | phospho-S | 500 | 0.798 | 0.798 | 0.799 | 0.797 |
| phospho | S[UNIMOD:21] | phospho-S | 1000 | 0.801 | 0.801 | 0.802 | 0.801 |
| phospho | S[UNIMOD:21] | phospho-S | 2500 | 0.800 | 0.801 | 0.801 | 0.800 |
| phospho | S[UNIMOD:21] | phospho-S | 5000 | 0.801 | 0.802 | 0.802 | 0.801 |
| phospho | S[UNIMOD:21] | phospho-S | 10000 | 0.803 | 0.803 | 0.803 | 0.803 |
| phospho | S[UNIMOD:21] | phospho-S | all | 0.803 | 0.804 | 0.803 | 0.804 |
| phospho | T[UNIMOD:21] | phospho-T | 25 | 0.729 | 0.709 | 0.690 | 0.708 |
| phospho | T[UNIMOD:21] | phospho-T | 50 | 0.737 | 0.725 | 0.698 | 0.729 |
| phospho | T[UNIMOD:21] | phospho-T | 100 | 0.768 | 0.757 | 0.696 | 0.721 |
| phospho | T[UNIMOD:21] | phospho-T | 250 | 0.790 | 0.788 | 0.789 | 0.786 |
| phospho | T[UNIMOD:21] | phospho-T | 500 | 0.794 | 0.793 | 0.794 | 0.794 |
| phospho | T[UNIMOD:21] | phospho-T | 1000 | 0.796 | 0.795 | 0.795 | 0.795 |
| phospho | T[UNIMOD:21] | phospho-T | 2500 | 0.795 | 0.798 | 0.795 | 0.796 |
| phospho | T[UNIMOD:21] | phospho-T | 5000 | 0.795 | 0.797 | 0.795 | 0.795 |
| phospho | T[UNIMOD:21] | phospho-T | 10000 | 0.801 | 0.802 | 0.801 | 0.801 |
| phospho | T[UNIMOD:21] | phospho-T | all | 0.801 | 0.801 | 0.800 | 0.799 |
| phospho | Y[UNIMOD:21] | phospho-Y | 25 | 0.845 | 0.841 | 0.826 | 0.833 |
| phospho | Y[UNIMOD:21] | phospho-Y | 50 | 0.852 | 0.844 | 0.823 | 0.848 |
| phospho | Y[UNIMOD:21] | phospho-Y | 100 | 0.857 | 0.851 | 0.806 | 0.842 |
| phospho | Y[UNIMOD:21] | phospho-Y | 250 | 0.866 | 0.866 | 0.865 | 0.866 |
| phospho | Y[UNIMOD:21] | phospho-Y | 500 | 0.866 | 0.866 | 0.866 | 0.866 |
| phospho | Y[UNIMOD:21] | phospho-Y | 1000 | 0.869 | 0.868 | 0.868 | 0.869 |
| phospho | Y[UNIMOD:21] | phospho-Y | 2500 | 0.869 | 0.869 | 0.869 | 0.870 |
| phospho | Y[UNIMOD:21] | phospho-Y | 5000 | 0.870 | 0.869 | 0.870 | 0.870 |
| phospho | Y[UNIMOD:21] | phospho-Y | 10000 | 0.870 | 0.870 | 0.870 | 0.870 |
| phospho | Y[UNIMOD:21] | phospho-Y | all | 0.870 | 0.870 | 0.870 | 0.870 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 25 | 0.803 | 0.803 | 0.798 | 0.807 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 50 | 0.807 | 0.810 | 0.799 | 0.813 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 100 | 0.831 | 0.831 | 0.833 | 0.828 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 250 | 0.831 | 0.831 | 0.831 | 0.831 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | 500 | 0.833 | 0.833 | 0.833 | 0.833 |
| pyroglu-e | E[UNIMOD:27] | pyro-glu from E | all | 0.835 | 0.835 | 0.833 | 0.835 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 25 | 0.809 | 0.796 | 0.800 | 0.797 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 50 | 0.811 | 0.810 | 0.807 | 0.811 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 100 | 0.819 | 0.819 | 0.819 | 0.818 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 250 | 0.825 | 0.825 | 0.825 | 0.825 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 500 | 0.827 | 0.826 | 0.826 | 0.826 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 1000 | 0.828 | 0.827 | 0.827 | 0.827 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | 2500 | 0.828 | 0.828 | 0.828 | 0.828 |
| pyroglu-q | Q[UNIMOD:28] | pyro-glu from Q | all | 0.828 | 0.828 | 0.828 | 0.828 |

Left out: size 0 (the starts before training; figure3P draws them per dataset); base model values below 0.3 (not drawn); best-fit runs that kept their own start (no stored predictions): none in this mode; at K = 25 and 50 the mean is over the remaining seeds

## figureS7

Files: `figureS7.pdf`, `figureS7.png`; 7 x 3.8 in.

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

## figureS8

Files: `figureS8.pdf`, `figureS8.png`; 7 x 3.3 in.

### A: best-fit's pick per group (the token the new one is copied from)

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy == best-fit: ptm, best_fit, best_fit_median_sa, sa_median_before, sa_median_base).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]); the pick's score is over the spectra best-fit searched, the start and base over the test spectra

Printed in the panel:

| where | value |
|---|---|
| row labels | group ← picked token, for all 20 groups |

Plotted values (not printed; for checking the text):

| group | ptm | best_fit | best_fit_median_sa | sa_median_before | base |
|---|---|---|---|---|---|
| hydroxy-P | P[UNIMOD:35] | P | 0.913 | 0.927 | 0.927 |
| formyl-K | K[UNIMOD:122] | Q | 0.902 | 0.905 | 0.735 |
| methyl-R | R[UNIMOD:34] | R | 0.900 | 0.890 | 0.890 |
| nitro-Y | Y[UNIMOD:354] | D | 0.898 | 0.903 | 0.827 |
| dimethyl-K | K[UNIMOD:36] | R | 0.892 | 0.885 | 0.764 |
| acetyl-K | K[UNIMOD:1] | Q | 0.884 | 0.871 | 0.729 |
| propionyl-K | K[UNIMOD:58] | Q | 0.877 | 0.873 | 0.716 |
| hydroxyisobutyryl-K | K[UNIMOD:1849] | Q | 0.876 | 0.873 | 0.709 |
| butyryl-K | K[UNIMOD:1289] | Q | 0.872 | 0.864 | 0.694 |
| methyl-K | K[UNIMOD:34] | R | 0.870 | 0.864 | 0.796 |
| crotonyl-K | K[UNIMOD:1363] | Q | 0.869 | 0.854 | 0.712 |
| glutaryl-K | K[UNIMOD:1848] | Q | 0.864 | 0.846 | 0.712 |
| trimethyl-K | K[UNIMOD:37] | R | 0.864 | 0.848 | 0.716 |
| dimethyl-R | R[UNIMOD:36] | R | 0.861 | 0.874 | 0.874 |
| succinyl-K | K[UNIMOD:64] | Q | 0.860 | 0.871 | 0.736 |
| citrulline | R[UNIMOD:7] | Q | 0.843 | 0.843 | 0.452 |
| phospho-Y | Y[UNIMOD:21] | C[UNIMOD:4] | 0.819 | 0.812 | 0.768 |
| GG-K | K[UNIMOD:121] | H | 0.764 | 0.759 | 0.733 |
| biotin-K | K[UNIMOD:3] | M[UNIMOD:35] | 0.752 | 0.735 | 0.650 |
| malonyl-K | K[UNIMOD:747] | I | 0.549 | 0.575 | 0.461 |

Left out: nothing the sources hold.

## figureS17

Files: `figureS17.pdf`, `figureS17.png`; 7 x 3.6 in.

The manuscript's Figure S9 (v2.2). Figure 3D's panel (figure3.D) with the group names; rows ordered by the base model's median SA, as figure3P's D. Numbers for the text, from the plotted values (best-fit start, the reported groups):

| quantity | value |
|---|---|
| Spearman: new token only minus all weights (PTM test) against the start (best-fit, after the extension) | +0.63 |
| Spearman: all weights' drop on unmodified spectra against its gain (sa_median - sa_median_before) | +0.90 |
| Spearman: all weights' drop against the start | -0.93 |
| median SA: base / after the extension / all weights / new token only | 0.731 / 0.868 / 0.905 / 0.902 |
| groups within ±0.01 (new token only minus all weights) / all weights higher / new token only higher | 13 / 14 / 6 |

### A: new token only against all weights: on the PTM's test spectra, and the drop on unmodified spectra

Reads: `reports/figures/finetune_options/comparison.csv` (ptm, 'best-fit: full fine-tuning, 1e-4', 'best-fit: new token only, 1e-2'); `reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv` (strategy == best-fit: sa_median (checked equal)); `reports/forgetting/03_finetune_ptms.csv` (strategy == best-fit: ptm, sa_median_drop); `reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv` (sa_median_drop: checked 0 for every group); `reports/figures/03_finetune_ptms/summary.csv` (strategy == best-fit: gain (for the correlation below)).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]), best-fit start; the drop on 50,000 unmodified Prosit-2020 test spectra (seed 42, base model median 0.914)

Printed in the panel:

| where | value |
|---|---|
| bottom right note | 0 (new token only: no change on the unmodified spectra) |

Plotted values (not printed; for checking the text):

| group | new token only | all weights | new minus all (PTM test) | drop of all weights (unmodified) |
|---|---|---|---|---|
| hydroxy-P | 0.936 | 0.933 | 0.002 | 0.012 |
| methyl-R | 0.893 | 0.899 | -0.006 | 0.006 |
| dimethyl-R | 0.895 | 0.902 | -0.007 | 0.014 |
| nitro-Y | 0.922 | 0.912 | 0.010 | 0.020 |
| methyl-K | 0.878 | 0.903 | -0.026 | 0.024 |
| phospho-Y | 0.859 | 0.874 | -0.015 | 0.059 |
| dimethyl-K | 0.891 | 0.905 | -0.014 | 0.019 |
| succinyl-K | 0.919 | 0.918 | 0.001 | 0.024 |
| formyl-K | 0.925 | 0.923 | 0.002 | 0.016 |
| GG-K | 0.818 | 0.888 | -0.070 | 0.059 |
| acetyl-K | 0.905 | 0.902 | 0.002 | 0.020 |
| propionyl-K | 0.910 | 0.911 | -0.001 | 0.017 |
| trimethyl-K | 0.900 | 0.920 | -0.020 | 0.040 |
| crotonyl-K | 0.907 | 0.904 | 0.003 | 0.020 |
| glutaryl-K | 0.906 | 0.912 | -0.005 | 0.030 |
| hydroxyisobutyryl-K | 0.918 | 0.920 | -0.002 | 0.019 |
| butyryl-K | 0.906 | 0.906 | -0.000 | 0.020 |
| biotin-K | 0.865 | 0.895 | -0.030 | 0.056 |
| malonyl-K | 0.737 | 0.811 | -0.074 | 0.197 |
| citrulline | 0.892 | 0.899 | -0.007 | 0.029 |

Left out: mean and random starts; all weights better on the PTM's test spectra in 14 of 20 groups (not printed in the panel; for the text)

## figure5

Files: `figure5.pdf`, `figure5.png`; 7 x 2.7 in.

Built only when 1D is final. The reference is the grid's own Prosit-size run, `e32_b256_g512_d512_p3`; the highlighted path scales the three recurrent widths, the embedding stays at 32. 5A's HCD path (pink) is the same four configurations trained on HCD, against its own Prosit run (decision 32).

### A: median SA minus Prosit's against how many times fewer parameters

Reads: `reports/prosit_grid/runs.csv` (run, configuration, weights, median SA, difference); `runs/01d_prosit_grid/<run>/config.json` (series (to leave out the dropout runs)); `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (row count (the CID test spectra)); `runs/01d_prosit_grid_hcd/<run>/metrics.json` (sa_median_hcd, weights (the HCD path)); `runs/01d_prosit_grid_hcd/e32_b256_g512_d512_p3/predictions.parquet` (row count (the HCD test spectra)).

Counts: 26 configurations, one run each (seed 42; the _long run where there is one); each median over the 423,519 CID test spectra; the HCD path: the 4 scaled configurations trained and tested on HCD (at most 60 epochs, seed 42), each median over the 1,419,705 HCD test spectra, against the HCD Prosit run

Printed in the panel:

| where | value |
|---|---|
| header | layer widths: embedding / BiGRU / second GRU / decoder |
| marker on the edge, its value in the legend (OS, 2026-11-26) | 32/16/32/64: −0.068 |
| label at 1.0× | Prosit, 3.6 M parameters, 32/256/512/512 |
| label at 3.9× | ½ widths, 32/128/256/256 |
| label at 15.1× | ¼ widths, 32/64/128/128 |
| label at 55.3× | ⅛ widths, 32/32/64/64 |
| HCD value at 3.9× | −0.002 |
| HCD value at 15.1× | −0.017 |
| HCD value at 55.3× | −0.050 |
| upper right | CID: Prosit SA 0.889 |
| upper right | HCD: Prosit SA 0.917 |
| grey band | rerun noise ±0.001 (not labelled) |

Plotted values (not printed; for checking the text):

| configuration | weights | fold | median SA | difference | data |
|---|---|---|---|---|---|
| 64/256/512/512 | 3,656,652 | 0.986 | 0.889 | -0.000 | CID |
| 32/256/512/512 | 3,606,700 | 1.000 | 0.889 | 0.000 | CID |
| 16/256/512/512 | 3,581,724 | 1.007 | 0.889 | 0.000 | CID |
| 8/256/512/512 | 3,569,236 | 1.010 | 0.887 | -0.003 | CID |
| 32/256/512/512 bibi | 3,213,484 | 1.122 | 0.890 | 0.001 | CID |
| 32/128/512/512 | 2,892,460 | 1.247 | 0.889 | -0.001 | CID |
| 32/256/512/256 | 2,620,588 | 1.376 | 0.887 | -0.002 | CID |
| 32/64/512/512 | 2,609,068 | 1.382 | 0.886 | -0.003 | CID |
| 32/256/512/512 mlpdec | 2,570,924 | 1.403 | 0.887 | -0.002 | CID |
| 32/256/512/128 | 2,274,988 | 1.585 | 0.885 | -0.004 | CID |
| 32/256/256/512 | 2,226,604 | 1.620 | 0.890 | 0.000 | CID |
| 64/128/256/512 | 1,734,348 | 2.080 | 0.888 | -0.001 | CID |
| 32/256/128/512 | 1,684,012 | 2.142 | 0.885 | -0.005 | CID |
| 64/128/256/256 | 944,844 | 3.817 | 0.890 | 0.000 | CID |
| 32/128/256/256 | 919,468 | 3.923 | 0.890 | 0.001 | CID |
| 64/128/256/256 bibi | 846,540 | 4.261 | 0.889 | -0.000 | CID |
| 32/128/256/256 bibi | 821,164 | 4.392 | 0.888 | -0.001 | CID |
| 32/256/128/128 | 794,668 | 4.539 | 0.877 | -0.012 | CID |
| 64/128/128/256 | 598,860 | 6.023 | 0.886 | -0.003 | CID |
| 32/64/128/256 | 437,548 | 8.243 | 0.879 | -0.010 | CID |
| 32/64/128/128 | 239,404 | 15.065 | 0.878 | -0.011 | CID |
| 16/64/128/128 | 232,860 | 15.489 | 0.874 | -0.016 | CID |
| 32/64/128/128 mlpdec | 177,068 | 20.369 | 0.878 | -0.012 | CID |
| 64/32/64/128 | 122,124 | 29.533 | 0.861 | -0.028 | CID |
| 32/32/64/64 | 65,260 | 55.267 | 0.854 | -0.035 | CID |
| 32/16/32/64 | 32,332 | 111.552 | 0.821 | -0.068 | CID |
| 32/256/512/512 | 3,606,700 | 1.000 | 0.917 | 0.000 | HCD |
| 32/128/256/256 | 919,468 | 3.923 | 0.915 | -0.002 | HCD |
| 32/64/128/128 | 239,404 | 15.065 | 0.901 | -0.017 | HCD |
| 32/32/64/64 | 65,260 | 55.267 | 0.867 | -0.050 | HCD |

Left out: the dropout runs (series recipe), at OS's call; markers for runs at the epoch cap (¼ and ⅛ widths are, on CID and on HCD; OS's call: not marked); names of the grey configurations (the legend says what they are); the Koina line (CID only; both Prosit SAs are printed; OS, 2026-11-26); the second HCD Prosit seed (in reports/prosit_grid/hcd.md)

### B: peak spectra per second on the GPU and on 1 and 16 CPU threads, each point labelled with its speed-up over Prosit in the same setting

Reads: `reports/prosit_grid/runs.csv` (run, weights, CPU1 peak spectra/s, CPU16 peak spectra/s, GPU peak spectra/s, CPU1 peak batch, CPU16 peak batch, GPU peak batch); `reports/inference_benchmark.csv` (the sweep's rows behind runs.csv's peaks (the latest per model, setting and batch size)).

Counts: the 4 scaled models; Keras, in-memory test spectra, each model and setting at its best batch size of the sweep (decision 33); measured 2026-11-26 08:48 (latest row); host gpu-server, Intel(R) Xeon(R) CPU E5-2640 v4 @ 2.40GHz, NVIDIA GeForce GTX 1080

Printed in the panel:

| where | value |
|---|---|
| 1 CPU thread, Prosit | 281 |
| 1 CPU thread at 3.9× | 3.3× |
| 1 CPU thread at 15.1× | 10× |
| line end | 1 CPU thread, 6,901 · 25× |
| 16 CPU threads, Prosit | 1,249 |
| 16 CPU threads at 3.9× | 2.0× |
| 16 CPU threads at 15.1× | 4.4× |
| line end | 16 CPU threads, 10,505 · 8.4× |
| GPU, Prosit | 15,979 |
| GPU at 3.9× | 2.6× |
| GPU at 15.1× | 5.3× |
| line end | GPU, 128,087 · 8.0× |

Plotted values (not printed; for checking the text):

| run | configuration | fold | 1 CPU thread | 16 CPU threads | GPU | 1 CPU thread, spectra/s | 16 CPU threads, spectra/s | GPU, spectra/s | 1 CPU thread, batch | 16 CPU threads, batch | GPU, batch |
|---|---|---|---|---|---|---|---|---|---|---|---|
| e32_b256_g512_d512_p3 | 32/256/512/512 | 1.000 | 1.000 | 1.000 | 1.000 | 280.933 | 1249.370 | 15978.556 | 1,024 | 4,096 | 2,048 |
| e32_b128_g256_d256_p3_long | 32/128/256/256 | 3.923 | 3.325 | 2.007 | 2.601 | 934.096 | 2507.558 | 41563.824 | 1,024 | 4,096 | 2,048 |
| e32_b64_g128_d128_p3_long | 32/64/128/128 | 15.065 | 10.470 | 4.365 | 5.341 | 2941.333 | 5453.088 | 85347.765 | 256 | 16,384 | 2,048 |
| e32_b32_g64_d64_p3_long | 32/32/64/64 | 55.267 | 24.565 | 8.408 | 8.016 | 6901.063 | 10504.750 | 128086.851 | 256 | 16,384 | 2,048 |

Left out: the grey configurations' CPU speeds (in runs.csv); 4 and 8 threads (in runs.csv's benchmark); the peaks' batch sizes (in runs.csv and the plotted table); the diagonal (speed-up equal to fewer parameters: no meaning on an absolute axis; OS, 2026-11-26)

## figureS9

Files: `figureS9.pdf`, `figureS9.png`; 7 x 2.6 in.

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

Files: `figureS10.pdf`, `figureS10.png`; 7 x 2.6 in.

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

## figureS16

Files: `figureS16.pdf`, `figureS16.png`; 7 x 2.5 in.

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
