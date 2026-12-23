# Paper figures: sources and numbers

Built 2026-12-19 13:16 UTC by `python tools/plot_paper_figures.py` from the dlomix 0.4.0 results in `./reports/` and `./runs/` (never `archive/`). Font DejaVu Sans, 7 pt (panel letters 8 pt bold), width 7 in. Numbers are printed to three decimals as in the CSVs; a value here is the CSV's, rounded.

Colours, one per concept in every figure: best-fit `#0072B2`, mean `#E69F00`, random `#009E73`, published `#9A6324`, single `#56B4E9`, combined `#6A51A3`, all weights `#AA3377`, new token only `#D55E00`, base model (unmodified residue) `#8c8c8c`.

## File names and the manuscript's numbers

File names stay as they are; the manuscript numbers the figures. Manuscript v2.8: the SI as the paper session states it in `exchange/request_si_figures_v2.8.md` (18 Dec 2026; tables S1 modules, S2 backends, S3 datasets, S4 the 20 groups, S5 hyperparameters, S6 size configurations; the rescoring table per model left the SI, `reports/results/04r_rescoring/meta.tsv` is cited instead); the main figures as last stated (Figures 2 and 4: `exchange/request_figure2_reload_v2.4.md`, Figure 3: OS's choice in `exchange/request_figure3_replicates_v2.6.md`). Figure 5 as in manuscript v2.4's mapping, not restated in v2.8.

| file | in the manuscript |
|---|---|
| `figure2C` | Figure 2 |
| `figure3R2c` | Figure 3 (OS's choice, 17 Dec) |
| `figure4_e3b` | Figure 4 |
| `figure4_e3` | the 21-pool build of Figure 4 (stays; figure4_e3b is the 20-pool one) |
| `figure5` | Figure 5 |
| `figureS3_5` | Figure S1 |
| `figureS7b` | Figure S2 |
| `figureS17b` | Figure S3 |
| `04r_rescoring/figure4_supp_scatterb` | Figure S4 |
| `04r_rescoring/figure4_supp_per_ptmb` | Figure S5 |
| `04r_rescoring/figure4_backup_new_token_vs_allb` | Figure S6 |
| `figureS9_10` | Figure S7 |
| `figureS16b` | Figure S8 |
| `figureS9b, figureS10b` | not in SI v2.8 (merged into figureS9_10; were S7, S8 of v2.7) |
| `every other file` | not in manuscript v2.8 (drafts, earlier versions, figures left out of the SI) |

## figure4_e3b

Files: `figure4_e3b.pdf`, `figure4_e3b.png`; 7 x 6.8 in.

Figure 4 on 20 pools (exchange/request_main_v2.8_pools_replay.md, request 1, D1): the build of `figure4_e3`, with panel C from the 20-pool tables (the two dimethylarginine pools merged: counts summed, SA the median over both pools' PSMs). A and B read the same files as `figure4_e3` and are unchanged; `figure4_e3` stays. Built only with `--only 4E20`.

### A: the 20 modified residues (figure 3P's D), the three examples bold

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy == best-fit: ptm, sa_median_base, sa_median_before, sa_median); `reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv` (strategy == best-fit: sa_median (same start, checked)); `reports/figures/finetune_options/comparison.csv` (best-fit columns: checked equal).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]), two fine-tuned models each from the same best-fit start (all weights 1e-4, new token only 1e-2); each value a median over the group's test spectra; rows ordered by the base model's median SA, highest at the top; x: median spectral angle on the group's test split (not the searched PSMs of B and C)

Printed in the panel:

| where | value |
|---|---|
| hydroxy-P | bold |
| citrulline | bold |
| malonyl-K | bold |

Plotted values (not printed; for checking the text):

| group | UNIMOD | base model | after extension | all weights | new token only |
|---|---|---|---|---|---|
| hydroxy-P | UNIMOD:35 (Oxidation) | 0.927 | 0.927 | 0.933 | 0.936 |
| methyl-R | UNIMOD:34 (Methyl) | 0.890 | 0.890 | 0.899 | 0.893 |
| dimethyl-R | UNIMOD:36 (Dimethyl) | 0.874 | 0.874 | 0.902 | 0.895 |
| nitro-Y | UNIMOD:354 (Nitro) | 0.827 | 0.903 | 0.912 | 0.922 |
| methyl-K | UNIMOD:34 (Methyl) | 0.796 | 0.864 | 0.903 | 0.878 |
| phospho-Y | UNIMOD:21 (Phospho) | 0.768 | 0.812 | 0.874 | 0.859 |
| dimethyl-K | UNIMOD:36 (Dimethyl) | 0.764 | 0.885 | 0.905 | 0.891 |
| succinyl-K | UNIMOD:64 (Succinyl) | 0.736 | 0.871 | 0.918 | 0.919 |
| formyl-K | UNIMOD:122 (Formyl) | 0.735 | 0.905 | 0.923 | 0.925 |
| GG-K | UNIMOD:121 (GG) | 0.733 | 0.759 | 0.888 | 0.818 |
| acetyl-K | UNIMOD:1 (Acetyl) | 0.729 | 0.871 | 0.902 | 0.905 |
| propionyl-K | UNIMOD:58 (Propionyl) | 0.716 | 0.873 | 0.911 | 0.910 |
| trimethyl-K | UNIMOD:37 (Trimethyl) | 0.716 | 0.848 | 0.920 | 0.900 |
| crotonyl-K | UNIMOD:1363 (Crotonyl) | 0.712 | 0.854 | 0.904 | 0.907 |
| glutaryl-K | UNIMOD:1848 (Gluratylation) | 0.712 | 0.846 | 0.912 | 0.906 |
| hydroxyisobutyryl-K | UNIMOD:1849 (hydroxyisobutyryl) | 0.709 | 0.873 | 0.920 | 0.918 |
| butyryl-K | UNIMOD:1289 (Butyryl) | 0.694 | 0.864 | 0.906 | 0.906 |
| biotin-K | UNIMOD:3 (Biotin) | 0.650 | 0.735 | 0.895 | 0.865 |
| malonyl-K | UNIMOD:747 (Malonyl) | 0.461 | 0.575 | 0.811 | 0.737 |
| citrulline | UNIMOD:7 (Deamidated) | 0.452 | 0.843 | 0.899 | 0.892 |

Left out: S[UNIMOD:21], T[UNIMOD:21] (decision 39; trained, in the CSVs); the forgetting per group (figureS17); mean and random starts (figure S7); the learning rate 1e-3 runs (03_finetune_ptms-lr1e-3)

### B: identified PSMs (OT + IT summed) by q-value cutoff for the three rescored examples, one sub-panel each, named in the panel (lower right), one line per model; one legend with A

Reads: `reports/figures/04r_rescoring/figure4_data/abc_examples_new_tokens.csv` (ptm, line, q, psms, sa_ot_it (figure4_main.py --new-tokens; the curves of figure4_main_new_tokens a-c)).

Counts: q from 0.1% to 5% (axis in %); dotted line at 1% FDR; the sub-panels on one y range; the SA of each model (median on the searched PSMs, OT / IT) in the table below, not in the figure

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| pool | model | SA OT / IT (searched PSMs) |
|---|---|---|
| Pmod_Hydroxyproline | Oktoberfest without predictions | - |
| Pmod_Hydroxyproline | base model (unmodified residue) | 0.90 / 0.89 |
| Pmod_Hydroxyproline | after the vocabulary extension (best-fit) | 0.90 / 0.89 |
| Pmod_Hydroxyproline | after fine-tuning all weights | 0.94 / 0.91 |
| Pmod_Hydroxyproline | after fine-tuning new token only | 0.92 / 0.90 |
| Rmod_Citrullin | Oktoberfest without predictions | - |
| Rmod_Citrullin | base model (unmodified residue) | 0.34 / 0.42 |
| Rmod_Citrullin | after the vocabulary extension (best-fit) | 0.81 / 0.79 |
| Rmod_Citrullin | after fine-tuning all weights | 0.92 / 0.87 |
| Rmod_Citrullin | after fine-tuning new token only | 0.86 / 0.83 |
| Kmod_Malonyl | Oktoberfest without predictions | - |
| Kmod_Malonyl | base model (unmodified residue) | 0.42 / 0.42 |
| Kmod_Malonyl | after the vocabulary extension (best-fit) | 0.52 / 0.52 |
| Kmod_Malonyl | after fine-tuning all weights | 0.86 / 0.83 |
| Kmod_Malonyl | after fine-tuning new token only | 0.72 / 0.69 |

Left out: the other 18 pools (figure4_supp_per_ptm)

### C: PSMs gained by fine-tuning (best-fit, all weights) per box of SA before fine-tuning, with the SA limit

Reads: `reports/figures/04r_rescoring/20pools/figure4_data/d_models.csv` (box, added, outlier); `reports/figures/04r_rescoring/20pools/figure4_data/d_boxes.csv` (box, n, n_outliers, above_limit, sa_gain_median, sa_limit, noise).

Counts: 154 models before fine-tuning (decision 41: identical base models counted once), OT and IT pooled, 1% FDR; box from quartile to quartile, whiskers to the extremes of the counted models, x the outliers (Tukey, not counted); grey band ±0.5 (noise); x: Oktoberfest's median SA on the searched PSMs (not the test split of A)

Printed in the panel:

| where | value |
|---|---|
| above each box | n (all models in the box) and the median SA gain |
| <0.60 | n = 30, ΔSA +0.45 |
| 0.60–0.70 | n = 29, ΔSA +0.21 |
| 0.70–0.80 | n = 43, ΔSA +0.12 |
| ≥0.80 | n = 52, ΔSA +0.06 |
| limit | SA limit 0.80 |
| band | noise ±0.5 |

Plotted values (not printed; for checking the text):

| box | n | n_outliers | within_noise_pct | added_median | sa_gain_median |
|---|---|---|---|---|---|
| <0.60 | 30 | 0 | 0.000 | 5.563 | 0.449 |
| 0.60–0.70 | 24 | 5 | 4.167 | 0.904 | 0.214 |
| 0.70–0.80 | 39 | 4 | 56.410 | 0.434 | 0.122 |
| ≥0.80 | 51 | 1 | 96.078 | 0.159 | 0.060 |

Left out: nothing the sources hold.
