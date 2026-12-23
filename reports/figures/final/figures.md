# The final figures of manuscript v2.11

Built 2026-12-19 22:19 UTC by `python tools/plot_paper_figures.py --only FINAL` (exchange/request_figures_wp11.md) from the same inputs as the source builds, with the request's wording and layout items only. Font Arial (`Arial.ttf`, on Darwin), 7 pt, panel letters 8 pt bold, embedded as TrueType (`pdf.fonttype` 42); PDF and PNG at 300 dpi; white background. The build stops if a label is clipped or overlaps another, a text is set in another font or lacks a glyph, a text is under 4.5 pt, an old word of the request is left, a figure is wider than 7 in, or a plotted value differs from its source build.

| file | manuscript v2.11 | source build | size (in) | plotted values against the source build |
|---|---|---|---|---|
| `figure2.pdf`, `.png` | Figure 2 | `figure2C` | 7 x 2.55 | equal: 2 plotted rows in 4 panel(s) (A, B, C, numbers) against `figures-2C.md`, section `figure2C`; the printed numbers equal |
| `figure3.pdf`, `.png` | Figure 3 | `figure3R2c` | 7 x 5.85 | equal: 145 plotted rows in 3 panel(s) (A, B, C) against `figures-3R2.md`, section `figure3R2c`; the printed numbers equal |
| `figure4.pdf`, `.png` | Figure 4 | `figure4_e3b` | 7 x 6.4 | equal: 39 plotted rows in 3 panel(s) (A, B, C) against `figures-4E20.md`, section `figure4_e3b`; the printed numbers equal |
| `figure5.pdf`, `.png` | Figure 5 | `figure5` | 7 x 2.7 | equal: 34 plotted rows in 2 panel(s) (A, B) against `figures.md`, section `figure5`; the printed numbers equal |
| `figureS1.pdf`, `.png` | Figure S1 | `figureS3_5` | 5.8 x 6.4 | equal: 31 plotted rows in 1 panel(s) (A-C) against `figures-SI27.md`, section `figureS3_5`; the printed numbers equal |
| `figureS2.pdf`, `.png` | Figure S2 | `figureS7b` | 7 x 3.8 | equal: 20 plotted rows in 1 panel(s) (A) against `figures-SI27.md`, section `figureS7`; the printed numbers equal; A: the same rows in the new order |
| `figureS3.pdf`, `.png` | Figure S3 | `figureS17b` | 5.8 x 4.6 | equal: 20 plotted rows in 1 panel(s) (A) against `figures-SI27.md`, section `figureS17b`; the printed numbers equal |
| `figureS4.pdf`, `.png` | Figure S4 | `04r_rescoring/figure4_supp_scatterc` | 7 x 3.6 | value check: the plotted rows equal the stored 20-pool cd_models.csv (308 rows), the data figure4_supp_scatterc drew (relabel_figure4_supp.py checked them equal at its build) |
| `figureS5.pdf`, `.png` | Figure S5 | `04r_rescoring/figure4_backup_new_token_vs_allc` | 7 x 3.6 | value check: the plotted rows equal the stored 20-pool backup_new_token_vs_all.csv (80 rows), the data figure4_backup_new_token_vs_allc drew (checked equal at its build) |
| `figureS6.pdf`, `.png` | Figure S6 | `figureS9_10` | 7 x 2.72 | equal: 12 plotted rows in 1 panel(s) (A-B) against `figures-SI28.md`, section `figureS9_10`; the printed numbers equal |
| `figureS7.pdf`, `.png` | Figure S7 | `figureS16b` | 7 x 2.5 | equal: 72 plotted rows in 1 panel(s) (A-C) against `figures-SI27.md`, section `figureS16`; the printed numbers equal |

**figure3:** 3.4, A and B (one shared x axis): ticks at 25, 100, 1k, 10k; the label 25 does not fit at 7 pt in panels 0.95 in wide (25 and 100: -0.8 pt apart; 25 and 0: 0.2 pt apart), so its tick is unlabelled; 3.4, C: ticks at 25, 100, 1k, 10k; the label 25 does not fit at 7 pt in panels 0.94 in wide (25 and 100: 0.1 pt apart), so its tick is unlabelled

**figure5:** B: 1 CPU thread at 15.1×: the factor label below its point (no room above)

**figureS4:** S4.3, the legend's counts (all models of the group, outliers included, as the source legend's shares): PSMs, 1% FDR: SA < 0.80: 23 of 102 within ±0.5 percentage points; PSMs, 1% FDR: SA ≥ 0.80: 49 of 52 within ±0.5 percentage points; peptides with at least two PSMs, 1% FDR: SA < 0.83: 63 of 130 within ±4 percentage points; peptides with at least two PSMs, 1% FDR: SA ≥ 0.83: 23 of 24 within ±4 percentage points; value check: the plotted rows equal the stored 20-pool cd_models.csv (308 rows), the data figure4_supp_scatterc drew (relabel_figure4_supp.py checked them equal at its build)

**figureS5:** value check: the plotted rows equal the stored 20-pool backup_new_token_vs_all.csv (80 rows), the data figure4_backup_new_token_vs_allc drew (checked equal at its build)

**figureS6:** S6.2: the CID test split's charges from 5 up: 5 (625 spectra), 6 (17 spectra)

## figure2

Files: `figure2.pdf`, `figure2.png`; 7 x 2.55 in.

Source build `figure2C`. A, B as figure2 (split violins; single model left, published right in A, combined right in B); C full violins, left to right: DLOmix single vs measured, published vs measured, DLOmix single vs published (the SA between the two predicted spectra), in HCD and CID. One y range in A-C. Bar = quartiles (white in C's grey violin), white dot = median. All medians to three decimals; n under every split's label; the letters A-C level.

### A: as figure2 A, narrower

Reads: `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py); `reports/figures/01_base_models/summary.csv` (figure == sa: median, checked equal).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians and outlines from all spectra.

Printed in the panel:

| where | value |
|---|---|
| HCD, DLOmix, single model, median above the violin | 0.918 |
| HCD, published Prosit 2020 (Koina), median above the violin | 0.909 |
| CID, DLOmix, single model, median above the violin | 0.889 |
| CID, published Prosit 2020 (Koina), median above the violin | 0.888 |
| x axis, n per method | HCD 1,419,705; CID 423,519 |

Left out: y axis from 0.5 in A, B and C: 1.4% of A's and B's plotted spectra lie below it

### B: as figure2 B, narrower

Reads: `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py); `reports/figures/01_base_models/summary.csv` (figure == sa: median, checked equal).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians and outlines from all spectra.

Printed in the panel:

| where | value |
|---|---|
| HCD, DLOmix, single model, median above the violin | 0.918 |
| HCD, DLOmix, combined model, median above the violin | 0.919 |
| CID, DLOmix, single model, median above the violin | 0.889 |
| CID, DLOmix, combined model, median above the violin | 0.890 |
| x axis, n per method | HCD 1,419,705; CID 423,519 |

Left out: y axis from 0.5 in A, B and C: 1.4% of A's and B's plotted spectra lie below it

### C: per test split, three SAs per spectrum: DLOmix single model vs measured, published model vs measured, and between the two predicted spectra

Reads: `reports/figures/01_base_models/prediction_agreement.parquet` (split, position, single_koina (tools/plot_base_models.py's `agreement`, cached 2026-11-20)); `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py); `reports/figures/01_base_models/summary.csv` (figure == prediction_agreement: median, checked).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians and outlines from all spectra.

Printed in the panel:

| where | value |
|---|---|
| HCD, DLOmix single vs measured, median above the violin | 0.918 |
| HCD, published vs measured, median above the violin | 0.909 |
| HCD, DLOmix single vs published (two predictions), median above the violin | 0.949 |
| CID, DLOmix single vs measured, median above the violin | 0.889 |
| CID, published vs measured, median above the violin | 0.888 |
| CID, DLOmix single vs published (two predictions), median above the violin | 0.943 |

Left out: y axis from 0.5 (as A and B): 1.0% of C's values lie below it

### numbers: the numbers behind C, the final build and both drafts (also `figure2C_numbers.csv`)

Reads: `reports/figures/01_base_models/prediction_agreement.parquet` (split, position, single_koina (tools/plot_base_models.py's `agreement`, cached 2026-11-20)); `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py); `reports/figures/01_base_models/summary.csv` (figure == prediction_agreement: median, checked).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians and outlines from all spectra.

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| split | spectra | median SA single vs measured | median SA published vs measured | median SA single vs published (predictions) | share |single - published| <= 0.05 | share single above published | share prediction pair above both |
|---|---|---|---|---|---|---|---|
| HCD | 1,419,705 | 0.918 | 0.909 | 0.949 | 0.940 | 0.669 | 0.766 |
| CID | 423,519 | 0.889 | 0.888 | 0.943 | 0.896 | 0.526 | 0.805 |

Left out: nothing the sources hold.

## figure3

Files: `figure3.pdf`, `figure3.png`; 7 x 5.85 in.

Source build `figure3R2c`. Figure 3 without the 20 modified residues (they move to figure4_e3), with replay as an overlay in C (exchange/request_figures_v2.4.md, D1 and D2): A, B and C are figure3P's A, C and B, same data, axes and styles. figure3R rebuilt from the stage-1 replicates (exchange/request_figure3_replicates_v2.6.md, item 3): the marker is the median of seeds 42, 43, 44 at K = 25, 50, 100 and 250 (seed 42 alone above), with the range of the three seeds as a band in A and B, none in C (variant c, OS's choice of 17 Dec), and the legend follows the manuscript's wording. figure3R itself is unchanged. All three variants are built with `--only 3R2`.

### A: all weights: median SA by labelled peptides, six datasets, four starts

Reads: `reports/figures/peptide_axis/replicates/cells.csv` (dataset, K, seed, start, mode, peptides_train, peptides_val, sa_median_start, sa_median); `reports/figures/02_finetune_all/sa_by_size.csv` (base (checked equal to the unmodified start, within 1e-5)).

Counts: 364 runs (340 on the peptide axis, 24 'all'; 1e-4); x = labelled peptides K (training plus validation); the diamond is 'all' at the dataset's peptides; at K = 25, 50, 100, 250 the marker is the median of seeds 42, 43, 44 (K = 25 to 250) and the shaded band their range, minimum to maximum of the three seeds, in the line's colour at 0.18 opacity and nowhere above K = 250, elsewhere seed 42; the four starts are drawn side by side (0.03 decades apart) so the bands and lines stay apart; the hollow marker at 0 is the start before training (mean, random, unmodified: size 0; best-fit: its start at K = 25, seed 42), joined to K = 25 by a dotted line; the unmodified start is drawn in the base model's grey: it is the base model's reading, now trainable

Printed in the panel:

| where | value |
|---|---|
| citrullination: base model (= the unmodified start), below the axis | 0.321 |

Plotted values (not printed; for checking the text):

| dataset | K (25, 50, 100, 250: median of 3 seeds) | best-fit | mean | random | unmodified | best-fit (seeds 42, 43, 44; band; best epochs) | mean (seeds 42, 43, 44; band; best epochs) | random (seeds 42, 43, 44; band; best epochs) | unmodified (seeds 42, 43, 44; band; best epochs) |
|---|---|---|---|---|---|---|---|---|---|
| cit-noq | 25 | 0.787 | 0.751 | 0.748 | 0.719 | 0.777, 0.787, 0.789 (band 0.777 to 0.789; best epochs 1, 1, 1) | 0.754, 0.748, 0.751 (band 0.748 to 0.754; best epochs 1, 1, 1) | 0.748, 0.697, 0.785 (band 0.697 to 0.785; best epochs 1, 10, 23) | 0.719, 0.639, 0.742 (band 0.639 to 0.742; best epochs 71, 30, 30) |
| cit-noq | 50 | 0.802 | 0.757 | 0.790 | 0.754 | 0.817, 0.787, 0.802 (band 0.787 to 0.817; best epochs 12, 10, 20) | 0.775, 0.748, 0.757 (band 0.748 to 0.775; best epochs 18, 1, 22) | 0.790, 0.763, 0.797 (band 0.763 to 0.797; best epochs 18, 28, 30) | 0.760, 0.738, 0.754 (band 0.738 to 0.760; best epochs 47, 17, 23) |
| cit-noq | 100 | 0.823 | 0.791 | 0.813 | 0.796 | 0.837, 0.823, 0.822 (band 0.822 to 0.837; best epochs 10, 8, 11) | 0.790, 0.802, 0.791 (band 0.790 to 0.802; best epochs 20, 36, 27) | 0.813, 0.805, 0.825 (band 0.805 to 0.825; best epochs 22, 16, 18) | 0.798, 0.796, 0.788 (band 0.788 to 0.798; best epochs 33, 23, 27) |
| cit-noq | 250 | 0.848 | 0.834 | 0.838 | 0.826 | 0.848, 0.853, 0.840 (band 0.840 to 0.853; best epochs 16, 18, 23) | 0.834, 0.840, 0.827 (band 0.827 to 0.840; best epochs 19, 23, 12) | 0.838, 0.834, 0.846 (band 0.834 to 0.846; best epochs 18, 13, 15) | 0.823, 0.835, 0.826 (band 0.823 to 0.835; best epochs 19, 16, 20) |
| cit-noq | 500 | 0.860 | 0.854 | 0.854 | 0.848 | nan | nan | nan | nan |
| cit-noq | 1000 | 0.876 | 0.871 | 0.868 | 0.867 | nan | nan | nan | nan |
| cit-noq | all | 0.883 | 0.882 | 0.881 | 0.880 | nan | nan | nan | nan |
| ogalnac | 25 | 0.664 | 0.656 | 0.661 | 0.661 | 0.659, 0.664, 0.677 (band 0.659 to 0.677; best epochs 3, 12, 67) | 0.655, 0.656, 0.662 (band 0.655 to 0.662; best epochs 2, 4, 46) | 0.661, 0.609, 0.672 (band 0.609 to 0.672; best epochs 4, 3, 31) | 0.657, 0.661, 0.666 (band 0.657 to 0.666; best epochs 3, 12, 46) |
| ogalnac | 50 | 0.682 | 0.662 | 0.682 | 0.666 | 0.660, 0.682, 0.683 (band 0.660 to 0.683; best epochs 4, 32, 6) | 0.662, 0.654, 0.669 (band 0.654 to 0.669; best epochs 3, 2, 6) | 0.682, 0.670, 0.697 (band 0.670 to 0.697; best epochs 17, 32, 13) | 0.666, 0.651, 0.677 (band 0.651 to 0.677; best epochs 4, 2, 14) |
| ogalnac | 100 | 0.700 | 0.686 | 0.717 | 0.688 | 0.674, 0.700, 0.709 (band 0.674 to 0.709; best epochs 16, 23, 25) | 0.678, 0.687, 0.686 (band 0.678 to 0.687; best epochs 42, 23, 18) | 0.710, 0.717, 0.727 (band 0.710 to 0.727; best epochs 16, 37, 18) | 0.688, 0.687, 0.693 (band 0.687 to 0.693; best epochs 57, 11, 18) |
| ogalnac | 250 | 0.764 | 0.753 | 0.764 | 0.758 | 0.737, 0.769, 0.764 (band 0.737 to 0.769; best epochs 29, 32, 24) | 0.731, 0.761, 0.753 (band 0.731 to 0.761; best epochs 26, 32, 30) | 0.756, 0.764, 0.767 (band 0.756 to 0.767; best epochs 35, 32, 14) | 0.740, 0.767, 0.758 (band 0.740 to 0.767; best epochs 26, 32, 14) |
| ogalnac | 500 | 0.788 | 0.790 | 0.795 | 0.791 | nan | nan | nan | nan |
| ogalnac | 1000 | 0.815 | 0.815 | 0.814 | 0.815 | nan | nan | nan | nan |
| ogalnac | all | 0.829 | 0.827 | 0.828 | 0.827 | nan | nan | nan | nan |
| oglcnac | 25 | 0.649 | 0.632 | 0.652 | 0.606 | 0.646, 0.658, 0.649 (band 0.646 to 0.658; best epochs 4, 21, 16) | 0.618, 0.648, 0.632 (band 0.618 to 0.648; best epochs 4, 21, 22) | 0.656, 0.636, 0.652 (band 0.636 to 0.656; best epochs 13, 21, 23) | 0.606, 0.654, 0.603 (band 0.603 to 0.654; best epochs 4, 21, 5) |
| oglcnac | 50 | 0.671 | 0.639 | 0.657 | 0.640 | 0.671, 0.644, 0.675 (band 0.644 to 0.675; best epochs 18, 12, 12) | 0.640, 0.632, 0.639 (band 0.632 to 0.640; best epochs 4, 7, 12) | 0.657, 0.653, 0.661 (band 0.653 to 0.661; best epochs 18, 16, 14) | 0.631, 0.649, 0.640 (band 0.631 to 0.649; best epochs 4, 11, 21) |
| oglcnac | 100 | 0.706 | 0.671 | 0.683 | 0.679 | 0.707, 0.703, 0.706 (band 0.703 to 0.707; best epochs 27, 24, 19) | 0.696, 0.671, 0.660 (band 0.660 to 0.696; best epochs 46, 28, 10) | 0.714, 0.683, 0.683 (band 0.683 to 0.714; best epochs 21, 14, 6) | 0.701, 0.679, 0.656 (band 0.656 to 0.701; best epochs 54, 24, 10) |
| oglcnac | 250 | 0.751 | 0.744 | 0.752 | 0.748 | 0.751, 0.768, 0.732 (band 0.732 to 0.768; best epochs 48, 57, 22) | 0.744, 0.746, 0.734 (band 0.734 to 0.746; best epochs 33, 55, 21) | 0.757, 0.752, 0.748 (band 0.748 to 0.757; best epochs 25, 38, 24) | 0.748, 0.756, 0.748 (band 0.748 to 0.756; best epochs 25, 38, 24) |
| oglcnac | all | 0.768 | 0.759 | 0.770 | 0.772 | nan | nan | nan | nan |
| phospho | 25 | 0.784 | 0.749 | 0.700 | 0.756 | 0.784, 0.795, 0.778 (band 0.778 to 0.795; best epochs 8, 37, 2) | 0.749, 0.745, 0.765 (band 0.745 to 0.765; best epochs 15, 1, 3) | 0.726, 0.700, 0.693 (band 0.693 to 0.726; best epochs 13, 1, 1) | 0.747, 0.756, 0.762 (band 0.747 to 0.762; best epochs 24, 7, 21) |
| phospho | 50 | 0.797 | 0.758 | 0.764 | 0.760 | 0.795, 0.810, 0.797 (band 0.795 to 0.810; best epochs 6, 25, 15) | 0.758, 0.765, 0.745 (band 0.745 to 0.765; best epochs 6, 35, 1) | 0.753, 0.766, 0.764 (band 0.753 to 0.766; best epochs 16, 51, 16) | 0.755, 0.765, 0.760 (band 0.755 to 0.765; best epochs 6, 13, 1) |
| phospho | 100 | 0.820 | 0.771 | 0.788 | 0.775 | 0.825, 0.820, 0.815 (band 0.815 to 0.825; best epochs 34, 8, 37) | 0.763, 0.772, 0.771 (band 0.763 to 0.772; best epochs 2, 3, 2) | 0.763, 0.788, 0.790 (band 0.763 to 0.790; best epochs 8, 29, 37) | 0.762, 0.775, 0.778 (band 0.762 to 0.778; best epochs 4, 4, 10) |
| phospho | 250 | 0.829 | 0.816 | 0.822 | 0.819 | 0.827, 0.843, 0.829 (band 0.827 to 0.843; best epochs 24, 13, 17) | 0.799, 0.816, 0.817 (band 0.799 to 0.817; best epochs 24, 39, 57) | 0.814, 0.822, 0.824 (band 0.814 to 0.824; best epochs 24, 28, 41) | 0.807, 0.821, 0.819 (band 0.807 to 0.821; best epochs 24, 50, 17) |
| phospho | 500 | 0.851 | 0.838 | 0.841 | 0.847 | nan | nan | nan | nan |
| phospho | 1000 | 0.870 | 0.865 | 0.862 | 0.868 | nan | nan | nan | nan |
| phospho | 2500 | 0.886 | 0.884 | 0.880 | 0.884 | nan | nan | nan | nan |
| phospho | 5000 | 0.895 | 0.894 | 0.892 | 0.894 | nan | nan | nan | nan |
| phospho | 10000 | 0.903 | 0.902 | 0.901 | 0.902 | nan | nan | nan | nan |
| phospho | all | 0.914 | 0.915 | 0.915 | 0.915 | nan | nan | nan | nan |
| pyroglu-e | 25 | 0.835 | 0.822 | 0.807 | 0.829 | 0.835, 0.831, 0.839 (band 0.831 to 0.839; best epochs 7, 26, 11) | 0.825, 0.816, 0.822 (band 0.816 to 0.825; best epochs 21, 43, 11) | 0.818, 0.801, 0.807 (band 0.801 to 0.818; best epochs 21, 43, 23) | 0.832, 0.824, 0.829 (band 0.824 to 0.832; best epochs 21, 20, 11) |
| pyroglu-e | 50 | 0.853 | 0.846 | 0.835 | 0.851 | 0.854, 0.851, 0.853 (band 0.851 to 0.854; best epochs 8, 15, 12) | 0.849, 0.842, 0.846 (band 0.842 to 0.849; best epochs 15, 16, 12) | 0.843, 0.829, 0.835 (band 0.829 to 0.843; best epochs 25, 21, 22) | 0.852, 0.845, 0.851 (band 0.845 to 0.852; best epochs 15, 18, 11) |
| pyroglu-e | 100 | 0.867 | 0.863 | 0.853 | 0.865 | 0.868, 0.867, 0.864 (band 0.864 to 0.868; best epochs 9, 8, 9) | 0.864, 0.863, 0.860 (band 0.860 to 0.864; best epochs 11, 12, 13) | 0.858, 0.853, 0.847 (band 0.847 to 0.858; best epochs 16, 14, 22) | 0.865, 0.865, 0.864 (band 0.864 to 0.865; best epochs 13, 8, 13) |
| pyroglu-e | 250 | 0.882 | 0.879 | 0.875 | 0.879 | 0.883, 0.882, 0.879 (band 0.879 to 0.883; best epochs 11, 5, 11) | 0.882, 0.879, 0.877 (band 0.877 to 0.882; best epochs 11, 5, 11) | 0.880, 0.875, 0.873 (band 0.873 to 0.880; best epochs 11, 9, 13) | 0.882, 0.878, 0.879 (band 0.878 to 0.882; best epochs 11, 5, 9) |
| pyroglu-e | 500 | 0.895 | 0.892 | 0.891 | 0.890 | nan | nan | nan | nan |
| pyroglu-e | all | 0.899 | 0.898 | 0.897 | 0.898 | nan | nan | nan | nan |
| pyroglu-q | 25 | 0.825 | 0.808 | 0.796 | 0.800 | 0.825, 0.826, 0.824 (band 0.824 to 0.826; best epochs 17, 21, 8) | 0.808, 0.808, 0.807 (band 0.807 to 0.808; best epochs 17, 29, 8) | 0.809, 0.794, 0.796 (band 0.794 to 0.809; best epochs 29, 28, 16) | 0.800, 0.800, 0.802 (band 0.800 to 0.802; best epochs 17, 19, 16) |
| pyroglu-q | 50 | 0.837 | 0.824 | 0.821 | 0.820 | 0.836, 0.837, 0.845 (band 0.836 to 0.845; best epochs 7, 10, 5) | 0.823, 0.824, 0.833 (band 0.823 to 0.833; best epochs 14, 10, 5) | 0.823, 0.814, 0.821 (band 0.814 to 0.823; best epochs 14, 10, 15) | 0.814, 0.820, 0.824 (band 0.814 to 0.824; best epochs 14, 18, 5) |
| pyroglu-q | 100 | 0.855 | 0.847 | 0.842 | 0.841 | 0.852, 0.855, 0.859 (band 0.852 to 0.859; best epochs 7, 7, 5) | 0.846, 0.847, 0.853 (band 0.846 to 0.853; best epochs 9, 7, 5) | 0.846, 0.842, 0.842 (band 0.842 to 0.846; best epochs 9, 8, 8) | 0.840, 0.841, 0.846 (band 0.840 to 0.846; best epochs 14, 16, 8) |
| pyroglu-q | 250 | 0.873 | 0.871 | 0.866 | 0.867 | 0.870, 0.874, 0.873 (band 0.870 to 0.874; best epochs 5, 5, 3) | 0.867, 0.872, 0.871 (band 0.867 to 0.872; best epochs 5, 5, 4) | 0.866, 0.867, 0.865 (band 0.865 to 0.867; best epochs 5, 12, 6) | 0.862, 0.867, 0.867 (band 0.862 to 0.867; best epochs 7, 12, 5) |
| pyroglu-q | 500 | 0.880 | 0.878 | 0.877 | 0.876 | nan | nan | nan | nan |
| pyroglu-q | 1000 | 0.889 | 0.888 | 0.888 | 0.887 | nan | nan | nan | nan |
| pyroglu-q | 2500 | 0.898 | 0.897 | 0.897 | 0.897 | nan | nan | nan | nan |
| pyroglu-q | all | 0.903 | 0.903 | 0.903 | 0.903 | nan | nan | nan | nan |

Left out: best-fit's start per size and seed: it searches the training spectra, so it changes with K, by at most 0.013 at seed 42 (per dataset: citrullination 0.012, O-GalNAc 0.007, O-GlcNAc 0.013, phosphorylation 0.001, pyro-glu from E 0.000, pyro-glu from Q 0.000); the single seeds at K = 25, 50 (in cells.csv); the best epoch (in cells.csv)

### B: new token only: median SA by labelled peptides, six datasets, four starts

Reads: `reports/figures/peptide_axis/replicates/cells.csv` (dataset, K, seed, start, mode, peptides_train, peptides_val, sa_median_start, sa_median); `reports/figures/02_finetune_all/sa_by_size.csv` (base (checked equal to the unmodified start, within 1e-5)).

Counts: 364 runs (340 on the peptide axis, 24 'all'; 1e-3, from the all-weights starts (decision 35)); x = labelled peptides K (training plus validation); the diamond is 'all' at the dataset's peptides; at K = 25, 50, 100, 250 the marker is the median of seeds 42, 43, 44 (K = 25 to 250) and the shaded band their range, minimum to maximum of the three seeds, in the line's colour at 0.18 opacity and nowhere above K = 250, elsewhere seed 42; the four starts are drawn side by side (0.03 decades apart) so the bands and lines stay apart; the hollow marker at 0 is the start before training (mean, random, unmodified: size 0; best-fit: its start at K = 25, seed 42), joined to K = 25 by a dotted line; the unmodified start is drawn in the base model's grey: it is the base model's reading, now trainable

Printed in the panel:

| where | value |
|---|---|
| citrullination: base model (= the unmodified start), below the axis | 0.321 |

Plotted values (not printed; for checking the text):

| dataset | K (25, 50, 100, 250: median of 3 seeds) | best-fit | mean | random | unmodified | best-fit (seeds 42, 43, 44; band; best epochs) | mean (seeds 42, 43, 44; band; best epochs) | random (seeds 42, 43, 44; band; best epochs) | unmodified (seeds 42, 43, 44; band; best epochs) |
|---|---|---|---|---|---|---|---|---|---|
| cit-noq | 25 | 0.819 | 0.819 | 0.815 | 0.800 | 0.814, 0.819, 0.827 (band 0.814 to 0.827; best epochs 8, 8, 12) | 0.825, 0.819, 0.807 (band 0.807 to 0.825; best epochs 45, 11, 3) | 0.815, 0.811, 0.817 (band 0.811 to 0.817; best epochs 84, 30, 11) | 0.798, 0.822, 0.800 (band 0.798 to 0.822; best epochs 12, 38, 10) |
| cit-noq | 50 | 0.824 | 0.828 | 0.821 | 0.804 | 0.823, 0.824, 0.830 (band 0.823 to 0.830; best epochs 8, 13, 14) | 0.827, 0.828, 0.828 (band 0.827 to 0.828; best epochs 8, 29, 18) | 0.821, 0.808, 0.828 (band 0.808 to 0.828; best epochs 23, 14, 33) | 0.804, 0.822, 0.792 (band 0.792 to 0.822; best epochs 6, 20, 5) |
| cit-noq | 100 | 0.833 | 0.834 | 0.832 | 0.833 | 0.834, 0.827, 0.833 (band 0.827 to 0.834; best epochs 20, 5, 41) | 0.834, 0.822, 0.834 (band 0.822 to 0.834; best epochs 28, 5, 28) | 0.827, 0.832, 0.834 (band 0.827 to 0.834; best epochs 24, 34, 18) | 0.834, 0.827, 0.833 (band 0.827 to 0.834; best epochs 28, 12, 20) |
| cit-noq | 250 | 0.834 | 0.833 | 0.833 | 0.834 | 0.834, 0.833, 0.835 (band 0.833 to 0.835; best epochs 7, 18, 20) | 0.833, 0.833, 0.836 (band 0.833 to 0.836; best epochs 7, 18, 24) | 0.833, 0.833, 0.837 (band 0.833 to 0.837; best epochs 17, 25, 20) | 0.834, 0.833, 0.835 (band 0.833 to 0.835; best epochs 12, 18, 30) |
| cit-noq | 500 | 0.838 | 0.838 | 0.836 | 0.839 | nan | nan | nan | nan |
| cit-noq | 1000 | 0.837 | 0.838 | 0.838 | 0.838 | nan | nan | nan | nan |
| cit-noq | all | 0.838 | 0.840 | 0.838 | 0.838 | nan | nan | nan | nan |
| ogalnac | 25 | 0.657 | 0.651 | 0.656 | 0.658 | 0.653, 0.657, 0.661 (band 0.653 to 0.661; best epochs 24, 27, 18) | 0.651, 0.657, 0.645 (band 0.645 to 0.657; best epochs 32, 34, 55) | 0.651, 0.656, 0.657 (band 0.651 to 0.657; best epochs 15, 76, 10) | 0.653, 0.664, 0.658 (band 0.653 to 0.664; best epochs 28, 26, 25) |
| ogalnac | 50 | 0.660 | 0.657 | 0.658 | 0.658 | 0.648, 0.660, 0.662 (band 0.648 to 0.662; best epochs 3, 19, 24) | 0.649, 0.657, 0.661 (band 0.649 to 0.661; best epochs 3, 26, 53) | 0.644, 0.659, 0.658 (band 0.644 to 0.659; best epochs 5, 47, 53) | 0.652, 0.658, 0.661 (band 0.652 to 0.661; best epochs 3, 38, 37) |
| ogalnac | 100 | 0.671 | 0.673 | 0.670 | 0.669 | 0.666, 0.672, 0.671 (band 0.666 to 0.672; best epochs 22, 21, 15) | 0.664, 0.673, 0.673 (band 0.664 to 0.673; best epochs 34, 20, 32) | 0.670, 0.669, 0.674 (band 0.669 to 0.674; best epochs 16, 18, 45) | 0.669, 0.668, 0.673 (band 0.668 to 0.673; best epochs 25, 17, 20) |
| ogalnac | 250 | 0.673 | 0.678 | 0.678 | 0.675 | 0.673, 0.687, 0.671 (band 0.671 to 0.687; best epochs 5, 21, 3) | 0.674, 0.687, 0.678 (band 0.674 to 0.687; best epochs 5, 25, 15) | 0.678, 0.681, 0.678 (band 0.678 to 0.681; best epochs 10, 22, 21) | 0.675, 0.682, 0.673 (band 0.673 to 0.682; best epochs 5, 18, 5) |
| ogalnac | 500 | 0.683 | 0.686 | 0.684 | 0.685 | nan | nan | nan | nan |
| ogalnac | 1000 | 0.685 | 0.688 | 0.686 | 0.686 | nan | nan | nan | nan |
| ogalnac | all | 0.687 | 0.692 | 0.691 | 0.693 | nan | nan | nan | nan |
| oglcnac | 25 | 0.583 | 0.589 | 0.596 | 0.608 | 0.619, 0.583, 0.577 (band 0.577 to 0.619; best epochs 20, 1, 2) | 0.621, 0.572, 0.589 (band 0.572 to 0.621; best epochs 15, 1, 7) | 0.627, 0.575, 0.596 (band 0.575 to 0.627; best epochs 18, 4, 8) | 0.621, 0.608, 0.588 (band 0.588 to 0.621; best epochs 21, 5, 7) |
| oglcnac | 50 | 0.619 | 0.629 | 0.615 | 0.616 | 0.619, 0.636, 0.600 (band 0.600 to 0.636; best epochs 9, 26, 16) | 0.611, 0.635, 0.629 (band 0.611 to 0.635; best epochs 19, 29, 36) | 0.615, 0.620, 0.601 (band 0.601 to 0.620; best epochs 20, 32, 6) | 0.614, 0.632, 0.616 (band 0.614 to 0.632; best epochs 11, 10, 25) |
| oglcnac | 100 | 0.639 | 0.624 | 0.617 | 0.632 | 0.639, 0.647, 0.625 (band 0.625 to 0.647; best epochs 32, 11, 15) | 0.618, 0.645, 0.624 (band 0.618 to 0.645; best epochs 10, 16, 10) | 0.617, 0.623, 0.617 (band 0.617 to 0.623; best epochs 4, 12, 5) | 0.632, 0.632, 0.634 (band 0.632 to 0.634; best epochs 7, 7, 8) |
| oglcnac | 250 | 0.628 | 0.630 | 0.617 | 0.631 | 0.627, 0.644, 0.628 (band 0.627 to 0.644; best epochs 3, 10, 6) | 0.639, 0.630, 0.627 (band 0.627 to 0.639; best epochs 7, 5, 16) | 0.613, 0.617, 0.638 (band 0.613 to 0.638; best epochs 1, 3, 6) | 0.631, 0.641, 0.630 (band 0.630 to 0.641; best epochs 8, 6, 18) |
| oglcnac | all | 0.629 | 0.619 | 0.615 | 0.629 | nan | nan | nan | nan |
| phospho | 25 | 0.807 | 0.800 | 0.781 | 0.792 | 0.791, 0.814, 0.807 (band 0.791 to 0.814; best epochs 13, 15, 42) | 0.785, 0.800, 0.809 (band 0.785 to 0.809; best epochs 21, 7, 42) | 0.749, 0.781, 0.813 (band 0.749 to 0.813; best epochs 25, 16, 60) | 0.770, 0.792, 0.809 (band 0.770 to 0.809; best epochs 14, 5, 40) |
| phospho | 50 | 0.817 | 0.804 | 0.768 | 0.807 | 0.817, 0.824, 0.813 (band 0.813 to 0.824; best epochs 41, 13, 26) | 0.778, 0.825, 0.804 (band 0.778 to 0.825; best epochs 4, 38, 20) | 0.763, 0.818, 0.768 (band 0.763 to 0.818; best epochs 10, 130, 11) | 0.807, 0.820, 0.802 (band 0.802 to 0.820; best epochs 34, 13, 11) |
| phospho | 100 | 0.828 | 0.826 | 0.821 | 0.829 | 0.826, 0.830, 0.828 (band 0.826 to 0.830; best epochs 20, 44, 51) | 0.823, 0.832, 0.826 (band 0.823 to 0.832; best epochs 38, 35, 55) | 0.761, 0.827, 0.821 (band 0.761 to 0.827; best epochs 4, 66, 55) | 0.793, 0.831, 0.829 (band 0.793 to 0.831; best epochs 3, 39, 55) |
| phospho | 250 | 0.834 | 0.835 | 0.835 | 0.835 | 0.837, 0.834, 0.834 (band 0.834 to 0.837; best epochs 20, 24, 41) | 0.837, 0.835, 0.833 (band 0.833 to 0.837; best epochs 20, 24, 34) | 0.837, 0.833, 0.835 (band 0.833 to 0.837; best epochs 45, 43, 41) | 0.837, 0.834, 0.835 (band 0.834 to 0.837; best epochs 15, 24, 41) |
| phospho | 500 | 0.839 | 0.839 | 0.839 | 0.839 | nan | nan | nan | nan |
| phospho | 1000 | 0.842 | 0.842 | 0.842 | 0.842 | nan | nan | nan | nan |
| phospho | 2500 | 0.842 | 0.842 | 0.842 | 0.842 | nan | nan | nan | nan |
| phospho | 5000 | 0.842 | 0.843 | 0.843 | 0.842 | nan | nan | nan | nan |
| phospho | 10000 | 0.844 | 0.844 | 0.844 | 0.844 | nan | nan | nan | nan |
| phospho | all | 0.844 | 0.844 | 0.844 | 0.844 | nan | nan | nan | nan |
| pyroglu-e | 25 | 0.798 | 0.801 | 0.792 | 0.806 | 0.787, 0.798, 0.824 (band 0.787 to 0.824; best epochs 3, 6, 25) | 0.801, 0.808, 0.800 (band 0.800 to 0.808; best epochs 13, 44, 10) | 0.792, 0.790, 0.811 (band 0.790 to 0.811; best epochs 16, 33, 46) | 0.805, 0.809, 0.806 (band 0.805 to 0.809; best epochs 13, 28, 11) |
| pyroglu-e | 50 | 0.813 | 0.811 | 0.793 | 0.815 | 0.795, 0.813, 0.814 (band 0.795 to 0.814; best epochs 2, 22, 14) | 0.803, 0.815, 0.811 (band 0.803 to 0.815; best epochs 9, 33, 25) | 0.793, 0.792, 0.811 (band 0.792 to 0.811; best epochs 8, 14, 54) | 0.806, 0.815, 0.818 (band 0.806 to 0.818; best epochs 9, 23, 14) |
| pyroglu-e | 100 | 0.830 | 0.830 | 0.816 | 0.828 | 0.831, 0.820, 0.830 (band 0.820 to 0.831; best epochs 61, 12, 37) | 0.831, 0.813, 0.830 (band 0.813 to 0.831; best epochs 75, 6, 68) | 0.833, 0.814, 0.816 (band 0.814 to 0.833; best epochs 150, 42, 34) | 0.828, 0.816, 0.831 (band 0.816 to 0.831; best epochs 35, 6, 57) |
| pyroglu-e | 250 | 0.831 | 0.831 | 0.830 | 0.831 | 0.831, 0.831, 0.829 (band 0.829 to 0.831; best epochs 47, 23, 13) | 0.831, 0.832, 0.830 (band 0.830 to 0.832; best epochs 58, 35, 26) | 0.831, 0.823, 0.830 (band 0.823 to 0.831; best epochs 22, 56, 27) | 0.831, 0.832, 0.831 (band 0.831 to 0.832; best epochs 58, 35, 26) |
| pyroglu-e | 500 | 0.833 | 0.833 | 0.833 | 0.833 | nan | nan | nan | nan |
| pyroglu-e | all | 0.835 | 0.835 | 0.833 | 0.835 | nan | nan | nan | nan |
| pyroglu-q | 25 | 0.811 | 0.793 | 0.798 | 0.800 | 0.814, 0.811, 0.801 (band 0.801 to 0.814; best epochs 59, 51, 7) | 0.812, 0.793, 0.784 (band 0.784 to 0.812; best epochs 47, 6, 7) | 0.807, 0.795, 0.798 (band 0.795 to 0.807; best epochs 63, 43, 26) | 0.813, 0.777, 0.800 (band 0.777 to 0.813; best epochs 58, 6, 10) |
| pyroglu-q | 50 | 0.813 | 0.809 | 0.809 | 0.811 | 0.816, 0.803, 0.813 (band 0.803 to 0.816; best epochs 56, 5, 22) | 0.814, 0.809, 0.805 (band 0.805 to 0.814; best epochs 56, 19, 7) | 0.812, 0.800, 0.809 (band 0.800 to 0.812; best epochs 71, 17, 46) | 0.813, 0.811, 0.809 (band 0.809 to 0.813; best epochs 61, 19, 13) |
| pyroglu-q | 100 | 0.816 | 0.818 | 0.818 | 0.815 | 0.819, 0.809, 0.816 (band 0.809 to 0.819; best epochs 35, 5, 14) | 0.819, 0.816, 0.818 (band 0.816 to 0.819; best epochs 43, 25, 47) | 0.819, 0.815, 0.818 (band 0.815 to 0.819; best epochs 52, 107, 47) | 0.818, 0.812, 0.815 (band 0.812 to 0.818; best epochs 35, 12, 14) |
| pyroglu-q | 250 | 0.826 | 0.826 | 0.826 | 0.826 | 0.825, 0.826, 0.827 (band 0.825 to 0.827; best epochs 22, 18, 13) | 0.825, 0.827, 0.826 (band 0.825 to 0.827; best epochs 22, 24, 13) | 0.825, 0.827, 0.826 (band 0.825 to 0.827; best epochs 25, 16, 16) | 0.825, 0.827, 0.826 (band 0.825 to 0.827; best epochs 22, 24, 13) |
| pyroglu-q | 500 | 0.827 | 0.826 | 0.826 | 0.826 | nan | nan | nan | nan |
| pyroglu-q | 1000 | 0.828 | 0.827 | 0.827 | 0.827 | nan | nan | nan | nan |
| pyroglu-q | 2500 | 0.828 | 0.828 | 0.828 | 0.828 | nan | nan | nan | nan |
| pyroglu-q | all | 0.828 | 0.828 | 0.828 | 0.828 | nan | nan | nan | nan |

Left out: best-fit's start per size and seed: it searches the training spectra, so it changes with K, by at most 0.013 at seed 42 (per dataset: citrullination 0.012, O-GalNAc 0.007, O-GlcNAc 0.013, phosphorylation 0.001, pyro-glu from E 0.000, pyro-glu from Q 0.000); the single seeds at K = 25, 50 (in cells.csv); the best epoch (in cells.csv)

### C: forgetting of all weights by labelled peptides, six datasets, four starts, with best-fit's replay at 1:1 (open squares)

Reads: `reports/figures/peptide_axis/replicates/cells.csv` (mode == all weights: dataset, K, seed, start, forgetting (new token only: checked 0 in all 364 rows)); `reports/replay/results.csv` (ratio == 1:1 (and 0:1, checked equal to cells.csv's best-fit runs): data, K, ratio, forget, sa).

Counts: 364 all-weights runs; drawn as the change from the base model's median SA (minus the drop: a loss is below 0) on 50,000 unmodified Prosit-2020 test spectra (seed 42); the line at 0 is new token only (all 364 runs); the diamond is 'all'; at K = 25, 50, 100, 250 the median of seeds 42, 43, 44 (K = 25 to 250), as in A; replay (decision 36): 16 open squares, best-fit, all weights at 1e-4, one run each, at K = 100, 500, all, joined by a thin line; drawn as minus the forgetting on the same 50,000 spectra (every replay run's forgetting file records the same rows, seed, processed set and base model as the panel's; the 0:1 arm equals the panel's best-fit run to 1e-12)

Printed in the panel:

| where | value |
|---|---|
| legend (not in the panel) | training only the new embeddings: no forgetting (C's legend) |
| pyro-glu from Q, K = all: the replay ratio (1:1 not run) | 1:2 |

Plotted values (not printed; for checking the text):

| dataset | K (25, 50, 100, 250: median of 3 seeds) | best-fit | mean | random | unmodified | best-fit (seeds 42, 43, 44; band; best epochs) | mean (seeds 42, 43, 44; band; best epochs) | random (seeds 42, 43, 44; band; best epochs) | unmodified (seeds 42, 43, 44; band; best epochs) |
|---|---|---|---|---|---|---|---|---|---|
| cit-noq | 25 | 0.000 | 0.007 | 0.042 | 0.103 | 0.000, 0.000, 0.000 (band 0.000 to 0.000; best epochs 1, 1, 1) | 0.007, 0.000, 0.015 (band 0.000 to 0.015; best epochs 1, 1, 1) | 0.006, 0.042, 0.062 (band 0.006 to 0.062; best epochs 1, 10, 23) | 0.103, 0.063, 0.108 (band 0.063 to 0.108; best epochs 71, 30, 30) |
| cit-noq | 50 | 0.028 | 0.057 | 0.069 | 0.089 | 0.028, 0.000, 0.058 (band 0.000 to 0.058; best epochs 12, 10, 20) | 0.057, 0.000, 0.075 (band 0.000 to 0.075; best epochs 18, 1, 22) | 0.054, 0.072, 0.069 (band 0.054 to 0.072; best epochs 18, 28, 30) | 0.087, 0.089, 0.105 (band 0.087 to 0.105; best epochs 47, 17, 23) |
| cit-noq | 100 | 0.040 | 0.068 | 0.061 | 0.088 | 0.036, 0.040, 0.055 (band 0.036 to 0.055; best epochs 10, 8, 11) | 0.067, 0.073, 0.068 (band 0.067 to 0.073; best epochs 20, 36, 27) | 0.058, 0.062, 0.061 (band 0.058 to 0.062; best epochs 22, 16, 18) | 0.088, 0.081, 0.092 (band 0.081 to 0.092; best epochs 33, 23, 27) |
| cit-noq | 250 | 0.046 | 0.058 | 0.050 | 0.076 | 0.046, 0.045, 0.053 (band 0.045 to 0.053; best epochs 16, 18, 23) | 0.057, 0.059, 0.058 (band 0.057 to 0.059; best epochs 19, 23, 12) | 0.050, 0.053, 0.049 (band 0.049 to 0.053; best epochs 18, 13, 15) | 0.081, 0.075, 0.076 (band 0.075 to 0.081; best epochs 19, 16, 20) |
| cit-noq | 500 | 0.045 | 0.053 | 0.047 | 0.071 | nan | nan | nan | nan |
| cit-noq | 1000 | 0.040 | 0.048 | 0.040 | 0.057 | nan | nan | nan | nan |
| cit-noq | all | 0.037 | 0.039 | 0.036 | 0.041 | nan | nan | nan | nan |
| ogalnac | 25 | 0.064 | 0.046 | 0.061 | 0.067 | 0.047, 0.064, 0.116 (band 0.047 to 0.116; best epochs 3, 12, 67) | 0.039, 0.046, 0.115 (band 0.039 to 0.115; best epochs 2, 4, 46) | 0.061, 0.032, 0.112 (band 0.032 to 0.112; best epochs 4, 3, 31) | 0.049, 0.067, 0.116 (band 0.049 to 0.116; best epochs 3, 12, 46) |
| ogalnac | 50 | 0.109 | 0.078 | 0.101 | 0.088 | 0.083, 0.116, 0.109 (band 0.083 to 0.116; best epochs 4, 32, 6) | 0.078, 0.056, 0.118 (band 0.056 to 0.118; best epochs 3, 2, 6) | 0.101, 0.095, 0.123 (band 0.095 to 0.123; best epochs 17, 32, 13) | 0.088, 0.059, 0.134 (band 0.059 to 0.134; best epochs 4, 2, 14) |
| ogalnac | 100 | 0.125 | 0.137 | 0.123 | 0.139 | 0.124, 0.125, 0.131 (band 0.124 to 0.131; best epochs 16, 23, 25) | 0.137, 0.128, 0.145 (band 0.128 to 0.145; best epochs 42, 23, 18) | 0.100, 0.123, 0.132 (band 0.100 to 0.132; best epochs 16, 37, 18) | 0.139, 0.127, 0.144 (band 0.127 to 0.144; best epochs 57, 11, 18) |
| ogalnac | 250 | 0.134 | 0.146 | 0.137 | 0.144 | 0.143, 0.133, 0.134 (band 0.133 to 0.143; best epochs 29, 32, 24) | 0.147, 0.133, 0.146 (band 0.133 to 0.147; best epochs 26, 32, 30) | 0.131, 0.137, 0.145 (band 0.131 to 0.145; best epochs 35, 32, 14) | 0.148, 0.136, 0.144 (band 0.136 to 0.148; best epochs 26, 32, 14) |
| ogalnac | 500 | 0.138 | 0.141 | 0.133 | 0.141 | nan | nan | nan | nan |
| ogalnac | 1000 | 0.129 | 0.129 | 0.121 | 0.137 | nan | nan | nan | nan |
| ogalnac | all | 0.127 | 0.132 | 0.132 | 0.141 | nan | nan | nan | nan |
| oglcnac | 25 | 0.102 | 0.133 | 0.132 | 0.106 | 0.110, 0.101, 0.102 (band 0.101 to 0.110; best epochs 4, 21, 16) | 0.133, 0.118, 0.141 (band 0.118 to 0.141; best epochs 4, 21, 22) | 0.138, 0.097, 0.132 (band 0.097 to 0.138; best epochs 13, 21, 23) | 0.130, 0.106, 0.106 (band 0.106 to 0.130; best epochs 4, 21, 5) |
| oglcnac | 50 | 0.138 | 0.149 | 0.145 | 0.150 | 0.163, 0.114, 0.138 (band 0.114 to 0.163; best epochs 18, 12, 12) | 0.149, 0.106, 0.161 (band 0.106 to 0.161; best epochs 4, 7, 12) | 0.145, 0.102, 0.145 (band 0.102 to 0.145; best epochs 18, 16, 14) | 0.150, 0.126, 0.169 (band 0.126 to 0.169; best epochs 4, 11, 21) |
| oglcnac | 100 | 0.126 | 0.172 | 0.153 | 0.168 | 0.162, 0.126, 0.125 (band 0.125 to 0.162; best epochs 27, 24, 19) | 0.193, 0.151, 0.172 (band 0.151 to 0.193; best epochs 46, 28, 10) | 0.154, 0.122, 0.153 (band 0.122 to 0.154; best epochs 21, 14, 6) | 0.181, 0.150, 0.168 (band 0.150 to 0.181; best epochs 54, 24, 10) |
| oglcnac | 250 | 0.161 | 0.160 | 0.157 | 0.155 | 0.161, 0.162, 0.151 (band 0.151 to 0.162; best epochs 48, 57, 22) | 0.160, 0.160, 0.160 (band 0.160 to 0.160; best epochs 33, 55, 21) | 0.139, 0.157, 0.160 (band 0.139 to 0.160; best epochs 25, 38, 24) | 0.153, 0.163, 0.155 (band 0.153 to 0.163; best epochs 25, 38, 24) |
| oglcnac | all | 0.149 | 0.152 | 0.138 | 0.149 | nan | nan | nan | nan |
| phospho | 25 | 0.047 | 0.044 | 0.000 | 0.071 | 0.048, 0.047, 0.020 (band 0.020 to 0.048; best epochs 8, 37, 2) | 0.072, 0.000, 0.044 (band 0.000 to 0.072; best epochs 15, 1, 3) | 0.061, 0.000, 0.000 (band 0.000 to 0.061; best epochs 13, 1, 1) | 0.080, 0.062, 0.071 (band 0.062 to 0.080; best epochs 24, 7, 21) |
| phospho | 50 | 0.054 | 0.069 | 0.068 | 0.068 | 0.054, 0.050, 0.055 (band 0.050 to 0.055; best epochs 6, 25, 15) | 0.069, 0.087, 0.000 (band 0.000 to 0.087; best epochs 6, 35, 1) | 0.068, 0.074, 0.065 (band 0.065 to 0.074; best epochs 16, 51, 16) | 0.068, 0.080, 0.025 (band 0.025 to 0.080; best epochs 6, 13, 1) |
| phospho | 100 | 0.062 | 0.056 | 0.072 | 0.072 | 0.062, 0.046, 0.063 (band 0.046 to 0.063; best epochs 34, 8, 37) | 0.056, 0.069, 0.045 (band 0.045 to 0.069; best epochs 2, 3, 2) | 0.072, 0.076, 0.069 (band 0.069 to 0.076; best epochs 8, 29, 37) | 0.072, 0.075, 0.066 (band 0.066 to 0.075; best epochs 4, 4, 10) |
| phospho | 250 | 0.068 | 0.086 | 0.073 | 0.089 | 0.078, 0.051, 0.068 (band 0.051 to 0.078; best epochs 24, 13, 17) | 0.092, 0.086, 0.084 (band 0.084 to 0.092; best epochs 24, 39, 57) | 0.078, 0.072, 0.073 (band 0.072 to 0.078; best epochs 24, 28, 41) | 0.089, 0.089, 0.077 (band 0.077 to 0.089; best epochs 24, 50, 17) |
| phospho | 500 | 0.068 | 0.074 | 0.067 | 0.074 | nan | nan | nan | nan |
| phospho | 1000 | 0.056 | 0.063 | 0.058 | 0.066 | nan | nan | nan | nan |
| phospho | 2500 | 0.045 | 0.054 | 0.054 | 0.054 | nan | nan | nan | nan |
| phospho | 5000 | 0.045 | 0.048 | 0.048 | 0.048 | nan | nan | nan | nan |
| phospho | 10000 | 0.044 | 0.045 | 0.043 | 0.046 | nan | nan | nan | nan |
| phospho | all | 0.051 | 0.049 | 0.044 | 0.048 | nan | nan | nan | nan |
| pyroglu-e | 25 | 0.081 | 0.144 | 0.114 | 0.102 | 0.074, 0.082, 0.081 (band 0.074 to 0.082; best epochs 7, 26, 11) | 0.144, 0.148, 0.137 (band 0.137 to 0.148; best epochs 21, 43, 11) | 0.114, 0.151, 0.106 (band 0.106 to 0.151; best epochs 21, 43, 23) | 0.102, 0.099, 0.105 (band 0.099 to 0.105; best epochs 21, 20, 11) |
| pyroglu-e | 50 | 0.100 | 0.164 | 0.136 | 0.126 | 0.091, 0.102, 0.100 (band 0.091 to 0.102; best epochs 8, 15, 12) | 0.164, 0.168, 0.163 (band 0.163 to 0.168; best epochs 15, 16, 12) | 0.136, 0.168, 0.136 (band 0.136 to 0.168; best epochs 25, 21, 22) | 0.119, 0.126, 0.129 (band 0.119 to 0.129; best epochs 15, 18, 11) |
| pyroglu-e | 100 | 0.107 | 0.175 | 0.150 | 0.137 | 0.107, 0.112, 0.106 (band 0.106 to 0.112; best epochs 9, 8, 9) | 0.175, 0.185, 0.173 (band 0.173 to 0.185; best epochs 11, 12, 13) | 0.148, 0.181, 0.150 (band 0.148 to 0.181; best epochs 16, 14, 22) | 0.137, 0.138, 0.137 (band 0.137 to 0.138; best epochs 13, 8, 13) |
| pyroglu-e | 250 | 0.121 | 0.190 | 0.161 | 0.146 | 0.121, 0.121, 0.129 (band 0.121 to 0.129; best epochs 11, 5, 11) | 0.185, 0.190, 0.191 (band 0.185 to 0.191; best epochs 11, 5, 11) | 0.158, 0.184, 0.161 (band 0.158 to 0.184; best epochs 11, 9, 13) | 0.146, 0.145, 0.152 (band 0.145 to 0.152; best epochs 11, 5, 9) |
| pyroglu-e | 500 | 0.126 | 0.195 | 0.170 | 0.153 | nan | nan | nan | nan |
| pyroglu-e | all | 0.138 | 0.197 | 0.171 | 0.167 | nan | nan | nan | nan |
| pyroglu-q | 25 | 0.084 | 0.140 | 0.122 | 0.132 | 0.084, 0.089, 0.081 (band 0.081 to 0.089; best epochs 17, 21, 8) | 0.137, 0.147, 0.140 (band 0.137 to 0.147; best epochs 17, 29, 8) | 0.120, 0.143, 0.122 (band 0.120 to 0.143; best epochs 29, 28, 16) | 0.122, 0.134, 0.132 (band 0.122 to 0.134; best epochs 17, 19, 16) |
| pyroglu-q | 50 | 0.093 | 0.159 | 0.139 | 0.143 | 0.089, 0.098, 0.093 (band 0.089 to 0.098; best epochs 7, 10, 5) | 0.153, 0.159, 0.159 (band 0.153 to 0.159; best epochs 14, 10, 5) | 0.133, 0.153, 0.139 (band 0.133 to 0.153; best epochs 14, 10, 15) | 0.143, 0.152, 0.141 (band 0.141 to 0.152; best epochs 14, 18, 5) |
| pyroglu-q | 100 | 0.111 | 0.178 | 0.148 | 0.162 | 0.106, 0.115, 0.111 (band 0.106 to 0.115; best epochs 7, 7, 5) | 0.174, 0.178, 0.180 (band 0.174 to 0.180; best epochs 9, 7, 5) | 0.148, 0.171, 0.144 (band 0.144 to 0.171; best epochs 9, 8, 8) | 0.162, 0.168, 0.161 (band 0.161 to 0.168; best epochs 14, 16, 8) |
| pyroglu-q | 250 | 0.121 | 0.186 | 0.161 | 0.171 | 0.121, 0.122, 0.116 (band 0.116 to 0.122; best epochs 5, 5, 3) | 0.189, 0.185, 0.186 (band 0.185 to 0.189; best epochs 5, 5, 4) | 0.161, 0.189, 0.153 (band 0.153 to 0.189; best epochs 5, 12, 6) | 0.171, 0.186, 0.169 (band 0.169 to 0.186; best epochs 7, 12, 5) |
| pyroglu-q | 500 | 0.133 | 0.192 | 0.174 | 0.179 | nan | nan | nan | nan |
| pyroglu-q | 1000 | 0.142 | 0.195 | 0.177 | 0.183 | nan | nan | nan | nan |
| pyroglu-q | 2500 | 0.148 | 0.200 | 0.177 | 0.187 | nan | nan | nan | nan |
| pyroglu-q | all | 0.167 | 0.210 | 0.191 | 0.200 | nan | nan | nan | nan |

Replay, plotted values (forgetting as the drop, positive; drawn as its negative), next to the same cell without replay:

| dataset  | K | ratio | forgetting without replay | forgetting with replay | reduction | SA without replay | SA with replay |
|---|---|---|---|---|---|---|---|
| citrullination | 100 | 1:1 | 0.036 | 0.013 | 0.648 | 0.837 | 0.845 |
| citrullination | 500 | 1:1 | 0.045 | 0.010 | 0.790 | 0.860 | 0.871 |
| citrullination | all | 1:1 | 0.037 | 0.009 | 0.765 | 0.883 | 0.888 |
| phosphorylation | 100 | 1:1 | 0.062 | 0.015 | 0.758 | 0.825 | 0.834 |
| phosphorylation | 500 | 1:1 | 0.068 | 0.011 | 0.840 | 0.851 | 0.865 |
| pyro-glu from E | 100 | 1:1 | 0.107 | 0.010 | 0.904 | 0.868 | 0.857 |
| pyro-glu from E | 500 | 1:1 | 0.126 | 0.009 | 0.931 | 0.895 | 0.893 |
| pyro-glu from E | all | 1:1 | 0.138 | 0.008 | 0.940 | 0.899 | 0.901 |
| pyro-glu from Q | 100 | 1:1 | 0.106 | 0.010 | 0.908 | 0.852 | 0.843 |
| pyro-glu from Q | 500 | 1:1 | 0.133 | 0.008 | 0.943 | 0.880 | 0.878 |
| pyro-glu from Q | all | 1:2 | 0.167 | 0.008 | 0.952 | 0.903 | 0.905 |
| O-GalNAc | 100 | 1:1 | 0.124 | 0.020 | 0.838 | 0.674 | 0.697 |
| O-GalNAc | 500 | 1:1 | 0.138 | 0.014 | 0.897 | 0.788 | 0.808 |
| O-GalNAc | all | 1:1 | 0.127 | 0.011 | 0.910 | 0.829 | 0.833 |
| O-GlcNAc | 100 | 1:1 | 0.162 | 0.019 | 0.885 | 0.707 | 0.696 |
| O-GlcNAc | all | 1:1 | 0.149 | 0.015 | 0.898 | 0.768 | 0.765 |

Left out: size 0 (no training, no forgetting); replay where the cell was not run: phosphorylation with all peptides, O-GlcNAc at K = 500 (390 peptides); the other replay ratios (1:8, 1:4, 1:2, 2:1; in results.csv); replay's SA on the modification (not drawn in A: it barely changes; plotted values below)

## figure4

Files: `figure4.pdf`, `figure4.png`; 7 x 6.4 in.

Source build `figure4_e3b`. Figure 4 on 20 pools (exchange/request_main_v2.8_pools_replay.md, request 1, D1): the build of `figure4_e3`, with panel C from the 20-pool tables (the two dimethylarginine pools merged: counts summed, SA the median over both pools' PSMs). A and B read the same files as `figure4_e3` and are unchanged; `figure4_e3` stays. Built only with `--only 4E20`.

### A: the 20 modified residues (figure 3P's D), the three examples bold

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy == best-fit: ptm, sa_median_base, sa_median_before, sa_median); `reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv` (strategy == best-fit: sa_median (same start, checked)); `reports/figures/finetune_options/comparison.csv` (best-fit columns: checked equal).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]), two fine-tuned models each from the same best-fit start (all weights 1e-4, new token only 1e-2); each value a median over the group's test spectra; rows ordered by the base model's median SA, highest at the top; x: median SA on the test split of each group (not the searched PSMs of B and C)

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
| Pmod_Hydroxyproline | rescoring without predicted intensities | - |
| Pmod_Hydroxyproline | base model (unmodified residue) | 0.90 / 0.89 |
| Pmod_Hydroxyproline | after the vocabulary extension (best-fit) | 0.90 / 0.89 |
| Pmod_Hydroxyproline | after fine-tuning all weights | 0.94 / 0.91 |
| Pmod_Hydroxyproline | after training only the new embedding | 0.92 / 0.90 |
| Rmod_Citrullin | rescoring without predicted intensities | - |
| Rmod_Citrullin | base model (unmodified residue) | 0.34 / 0.42 |
| Rmod_Citrullin | after the vocabulary extension (best-fit) | 0.81 / 0.79 |
| Rmod_Citrullin | after fine-tuning all weights | 0.92 / 0.87 |
| Rmod_Citrullin | after training only the new embedding | 0.86 / 0.83 |
| Kmod_Malonyl | rescoring without predicted intensities | - |
| Kmod_Malonyl | base model (unmodified residue) | 0.42 / 0.42 |
| Kmod_Malonyl | after the vocabulary extension (best-fit) | 0.52 / 0.52 |
| Kmod_Malonyl | after fine-tuning all weights | 0.86 / 0.83 |
| Kmod_Malonyl | after training only the new embedding | 0.72 / 0.69 |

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

## figure5

Files: `figure5.pdf`, `figure5.png`; 7 x 2.7 in.

Source build `figure5`. Built only when 1D is final. The reference is the grid's own Prosit-size run, `e32_b256_g512_d512_p3`; the highlighted path scales the three recurrent widths, the embedding stays at 32. 5A's HCD path (pink) is the same four configurations trained on HCD, against its own Prosit run (decision 32).

### A: median SA minus Prosit's against how many times fewer parameters

Reads: `reports/prosit_grid/runs.csv` (run, configuration, weights, median SA, difference); `runs/01d_prosit_grid/<run>/config.json` (series (to leave out the dropout runs)); `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (row count (the CID test spectra)); `runs/01d_prosit_grid_hcd/<run>/metrics.json` (sa_median_hcd, weights (the HCD path)); `runs/01d_prosit_grid_hcd/e32_b256_g512_d512_p3/predictions.parquet` (row count (the HCD test spectra)).

Counts: 26 configurations, one run each (seed 42; the _long run where there is one); each median over the 423,519 CID test spectra; the HCD path: the 4 scaled configurations trained and tested on HCD (at most 60 epochs, seed 42), each median over the 1,419,705 HCD test spectra, against the HCD Prosit run

Printed in the panel:

| where | value |
|---|---|
| marker on the edge, its value in the legend (OS, 2026-11-26) | 32/16/32/64: −0.068 |
| label at 1.0× | reference, 3.6 M weights, 32/256/512/512 |
| label at 3.9× | ½ sizes, 32/128/256/256 |
| label at 15.1× | ¼ sizes, 32/64/128/128 |
| label at 55.3× | ⅛ sizes, 32/32/64/64 |
| HCD value at 3.9× | −0.002 |
| HCD value at 15.1× | −0.017 |
| HCD value at 55.3× | −0.050 |
| lower left | CID: reference SA 0.889 |
| lower left | HCD: reference SA 0.917 |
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

## figureS1

Files: `figureS1.pdf`, `figureS1.png`; 5.8 x 6.4 in.

Source build `figureS3_5`. 5.8 in wide. figureS3, S4, S5 merged (manuscript v2.7, item 3), the same plotted values (the rows of summary.csv that figureS3, S4, S5 draw); the three files stay.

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

## figureS2

Files: `figureS2.pdf`, `figureS2.png`; 7 x 3.8 in.

Source build `figureS7b`. 

### A: starting points per PTM group, before any fine-tuning

Reads: `reports/figures/03_finetune_ptms/summary.csv` (strategy, ptm, sa_median_base, sa_median_before, best_fit).

Counts: 20 groups (decision 39: without S[UNIMOD:21], T[UNIMOD:21]) x 3 strategies; medians over each group's test spectra; ordered by best-fit's jump over the base model; best-fit's pick in brackets

Printed in the panel: no numbers (axes only).

Plotted values (not printed; for checking the text):

| group | ptm | base model | best-fit | mean | random |
|---|---|---|---|---|---|
| hydroxy-P | P[UNIMOD:35] | 0.927 | 0.927 | 0.725 | 0.686 |
| methyl-R | R[UNIMOD:34] | 0.890 | 0.890 | 0.440 | 0.511 |
| dimethyl-R | R[UNIMOD:36] | 0.874 | 0.874 | 0.453 | 0.530 |
| nitro-Y | Y[UNIMOD:354] | 0.827 | 0.903 | 0.860 | 0.807 |
| methyl-K | K[UNIMOD:34] | 0.796 | 0.864 | 0.389 | 0.469 |
| phospho-Y | Y[UNIMOD:21] | 0.768 | 0.812 | 0.783 | 0.741 |
| dimethyl-K | K[UNIMOD:36] | 0.764 | 0.885 | 0.309 | 0.365 |
| succinyl-K | K[UNIMOD:64] | 0.736 | 0.871 | 0.831 | 0.807 |
| formyl-K | K[UNIMOD:122] | 0.735 | 0.905 | 0.883 | 0.856 |
| GG-K | K[UNIMOD:121] | 0.733 | 0.759 | 0.638 | 0.692 |
| acetyl-K | K[UNIMOD:1] | 0.729 | 0.871 | 0.854 | 0.843 |
| propionyl-K | K[UNIMOD:58] | 0.716 | 0.873 | 0.856 | 0.835 |
| trimethyl-K | K[UNIMOD:37] | 0.716 | 0.848 | 0.325 | 0.389 |
| crotonyl-K | K[UNIMOD:1363] | 0.712 | 0.854 | 0.814 | 0.795 |
| glutaryl-K | K[UNIMOD:1848] | 0.712 | 0.846 | 0.808 | 0.788 |
| hydroxyisobutyryl-K | K[UNIMOD:1849] | 0.709 | 0.873 | 0.838 | 0.820 |
| butyryl-K | K[UNIMOD:1289] | 0.694 | 0.864 | 0.830 | 0.811 |
| biotin-K | K[UNIMOD:3] | 0.650 | 0.735 | 0.704 | 0.695 |
| malonyl-K | K[UNIMOD:747] | 0.461 | 0.575 | 0.536 | 0.541 |
| citrulline | R[UNIMOD:7] | 0.452 | 0.843 | 0.791 | 0.777 |

Left out: nothing the sources hold.

## figureS3

Files: `figureS3.pdf`, `figureS3.png`; 5.8 x 4.6 in.

Source build `figureS17b`. 5.8 in wide (the SI's width). Replaces figureS17's layout (manuscript v2.7, item 2); figureS17 stays. Checks:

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

## figureS4

Files: `figureS4.pdf`, `figureS4.png`; 7 x 3.6 in.

Source build `04r_rescoring/figure4_supp_scatterc`. Redrawn in the paper's style from figure4_supp_scatterc's data (items S4.1-S4.3).

### A-B: gain before (x) against after (y) fine-tuning, per model before fine-tuning; A PSMs, B peptides with at least two PSMs; 1% FDR

Reads: `reports/figures/04r_rescoring/20pools/meta.tsv, meta_min2psm.tsv` (sa_limit.compute, as figure4_supp_scatterc); `reports/figures/04r_rescoring/20pools/figure4_data/cd_models.csv` (checked equal (308 rows)).

Counts: 308 rows (154 models per level, decision 41); the SA limit and the noise band per level from sa_limit.compute

Printed in the panel:

| where | value |
|---|---|
| legend | PSMs, 1% FDR: SA < 0.80: 23 of 102 within ±0.5 percentage points |
| legend | PSMs, 1% FDR: SA ≥ 0.80: 49 of 52 within ±0.5 percentage points |
| legend | peptides with at least two PSMs, 1% FDR: SA < 0.83: 63 of 130 within ±4 percentage points |
| legend | peptides with at least two PSMs, 1% FDR: SA ≥ 0.83: 23 of 24 within ±4 percentage points |

Plotted values (not printed; for checking the text):

| level | analyzer | ptm | strategy | gain_before | gain_after | above_limit | within_noise |
|---|---|---|---|---|---|---|---|
| psms | OT | Kmod_Biotinyl | initial-best-fit | 6.234 | 6.753 | 0 | 0 |
| psms | OT | Kmod_Biotinyl | base | 5.426 | 6.753 | 0 | 0 |
| psms | OT | Kmod_Biotinyl | initial-mean | 5.567 | 6.753 | 0 | 0 |
| psms | OT | Kmod_Biotinyl | initial-random | 5.822 | 6.753 | 0 | 0 |
| psms | OT | Kmod_Acetyl | initial-best-fit | 2.833 | 2.813 | 1 | 1 |
| psms | OT | Kmod_Acetyl | initial-mean | 2.850 | 2.813 | 1 | 1 |
| psms | OT | Kmod_Acetyl | initial-random | 2.808 | 2.813 | 1 | 1 |
| psms | OT | Kmod_Acetyl | base | 2.394 | 2.813 | 0 | 1 |
| psms | OT | Kmod_Hydroxyisobutyryl | initial-best-fit | 3.074 | 3.307 | 1 | 1 |
| psms | OT | Kmod_Hydroxyisobutyryl | initial-mean | 3.148 | 3.307 | 1 | 1 |
| psms | OT | Kmod_Hydroxyisobutyryl | initial-random | 3.091 | 3.307 | 1 | 1 |
| psms | OT | Kmod_Hydroxyisobutyryl | base | 2.800 | 3.307 | 0 | 0 |
| psms | OT | Ymod_Nitrotyr | initial-best-fit | 4.842 | 5.193 | 1 | 1 |
| psms | OT | Ymod_Nitrotyr | initial-mean | 5.109 | 5.193 | 1 | 1 |
| psms | OT | Ymod_Nitrotyr | initial-random | 4.949 | 5.193 | 0 | 1 |
| psms | OT | Ymod_Nitrotyr | base | 5.028 | 5.193 | 0 | 1 |
| psms | OT | Kmod_Crotonyl | initial-best-fit | 3.613 | 3.662 | 1 | 1 |
| psms | OT | Kmod_Crotonyl | initial-mean | 3.660 | 3.662 | 1 | 1 |
| psms | OT | Kmod_Crotonyl | initial-random | 3.403 | 3.662 | 1 | 1 |
| psms | OT | Kmod_Crotonyl | base | 3.027 | 3.662 | 0 | 0 |
| psms | OT | Kmod_Butyryl | initial-best-fit | 5.172 | 5.444 | 1 | 1 |
| psms | OT | Kmod_Butyryl | initial-mean | 5.103 | 5.444 | 1 | 1 |
| psms | OT | Kmod_Butyryl | initial-random | 4.999 | 5.444 | 1 | 1 |
| psms | OT | Kmod_Butyryl | base | 4.554 | 5.444 | 0 | 0 |
| psms | OT | Kmod_Dimethyl | initial-best-fit | 12.007 | 12.119 | 1 | 1 |
| psms | OT | Kmod_Dimethyl | initial-mean | 7.635 | 12.119 | 0 | 0 |
| psms | OT | Kmod_Dimethyl | initial-random | 7.564 | 12.119 | 0 | 0 |
| psms | OT | Kmod_Dimethyl | base | 10.615 | 12.119 | 0 | 0 |
| psms | OT | Kmod_Formyl | initial-best-fit | 2.644 | 2.629 | 1 | 1 |
| psms | OT | Kmod_Formyl | initial-mean | 2.675 | 2.629 | 1 | 1 |
| psms | OT | Kmod_Formyl | initial-random | 2.711 | 2.629 | 1 | 1 |
| psms | OT | Kmod_Formyl | base | 2.513 | 2.629 | 0 | 1 |
| psms | OT | Kmod_Glutaryl | initial-best-fit | 3.747 | 3.962 | 1 | 1 |
| psms | OT | Kmod_Glutaryl | initial-mean | 3.742 | 3.962 | 0 | 1 |
| psms | OT | Kmod_Glutaryl | initial-random | 3.739 | 3.962 | 0 | 1 |
| psms | OT | Kmod_Glutaryl | base | 3.461 | 3.962 | 0 | 0 |
| psms | OT | Kmod_Malonyl | initial-best-fit | 8.159 | 17.030 | 0 | 0 |
| psms | OT | Kmod_Malonyl | initial-mean | 7.877 | 17.030 | 0 | 0 |
| psms | OT | Kmod_Malonyl | initial-random | 7.994 | 17.030 | 0 | 0 |
| psms | OT | Kmod_Malonyl | base | 8.054 | 17.030 | 0 | 0 |
| psms | OT | Kmod_Methyl | initial-best-fit | 10.202 | 10.527 | 1 | 1 |
| psms | OT | Kmod_Methyl | initial-mean | 7.357 | 10.527 | 0 | 0 |
| psms | OT | Kmod_Methyl | initial-random | 7.366 | 10.527 | 0 | 0 |
| psms | OT | Kmod_Methyl | base | 9.922 | 10.527 | 0 | 0 |
| psms | OT | Kmod_Propionyl | initial-best-fit | 3.038 | 3.115 | 1 | 1 |
| psms | OT | Kmod_Propionyl | initial-mean | 2.919 | 3.115 | 1 | 1 |
| psms | OT | Kmod_Propionyl | initial-random | 2.890 | 3.115 | 1 | 1 |
| psms | OT | Kmod_Propionyl | base | 2.529 | 3.115 | 0 | 0 |
| psms | OT | Kmod_Succinyl | initial-best-fit | 3.400 | 3.528 | 1 | 1 |
| psms | OT | Kmod_Succinyl | initial-mean | 3.382 | 3.528 | 1 | 1 |
| psms | OT | Kmod_Succinyl | initial-random | 3.324 | 3.528 | 1 | 1 |
| psms | OT | Kmod_Succinyl | base | 2.971 | 3.528 | 0 | 0 |
| psms | OT | Kmod_Trimethyl | initial-best-fit | 17.547 | 17.587 | 1 | 1 |
| psms | OT | Kmod_Trimethyl | initial-mean | 11.261 | 17.587 | 0 | 0 |
| psms | OT | Kmod_Trimethyl | initial-random | 11.221 | 17.587 | 0 | 0 |
| psms | OT | Kmod_Trimethyl | base | 14.384 | 17.587 | 0 | 0 |
| psms | OT | Kmod_Ubiquitinyl | initial-best-fit | 4.272 | 4.854 | 0 | 0 |
| psms | OT | Kmod_Ubiquitinyl | initial-mean | 4.338 | 4.854 | 0 | 0 |
| psms | OT | Kmod_Ubiquitinyl | initial-random | 4.361 | 4.854 | 0 | 1 |
| psms | OT | Kmod_Ubiquitinyl | base | 4.045 | 4.854 | 0 | 0 |
| psms | OT | Rmod_Citrullin | initial-best-fit | 8.500 | 8.626 | 1 | 1 |
| psms | OT | Rmod_Citrullin | initial-mean | 8.504 | 8.626 | 0 | 1 |
| psms | OT | Rmod_Citrullin | initial-random | 8.583 | 8.626 | 0 | 1 |
| psms | OT | Rmod_Citrullin | base | 7.978 | 8.626 | 0 | 0 |
| psms | OT | Pmod_Hydroxyproline | initial-best-fit | 15.090 | 14.889 | 1 | 1 |
| psms | OT | Pmod_Hydroxyproline | initial-mean | 14.086 | 14.889 | 0 | 0 |
| psms | OT | Pmod_Hydroxyproline | initial-random | 14.203 | 14.889 | 0 | 0 |
| psms | OT | Ymod_Phospho | initial-best-fit | 0.657 | 0.665 | 1 | 1 |
| psms | OT | Ymod_Phospho | initial-mean | 0.643 | 0.665 | 0 | 1 |
| psms | OT | Ymod_Phospho | initial-random | 0.638 | 0.665 | 0 | 1 |
| psms | OT | Ymod_Phospho | base | 0.625 | 0.665 | 0 | 1 |
| psms | OT | Rmod_Methyl | initial-best-fit | 9.419 | 9.440 | 1 | 1 |
| psms | OT | Rmod_Methyl | initial-mean | 5.416 | 9.440 | 0 | 0 |
| psms | OT | Rmod_Methyl | initial-random | 5.770 | 9.440 | 0 | 0 |
| psms | IT | Kmod_Biotinyl | initial-best-fit | 4.041 | 5.641 | 0 | 0 |
| psms | IT | Kmod_Biotinyl | initial-mean | 3.034 | 5.641 | 0 | 0 |
| psms | IT | Kmod_Biotinyl | initial-random | 2.512 | 5.641 | 0 | 0 |
| psms | IT | Kmod_Biotinyl | base | 2.832 | 5.641 | 0 | 0 |
| psms | IT | Kmod_Acetyl | initial-best-fit | 5.167 | 5.318 | 1 | 1 |
| psms | IT | Kmod_Acetyl | initial-mean | 5.183 | 5.318 | 1 | 1 |
| psms | IT | Kmod_Acetyl | initial-random | 4.816 | 5.318 | 0 | 0 |
| psms | IT | Kmod_Acetyl | base | 4.083 | 5.318 | 0 | 0 |
| psms | IT | Kmod_Crotonyl | initial-best-fit | 4.191 | 4.593 | 1 | 1 |
| psms | IT | Kmod_Crotonyl | initial-mean | 4.071 | 4.593 | 0 | 0 |
| psms | IT | Kmod_Crotonyl | initial-random | 3.883 | 4.593 | 0 | 0 |
| psms | IT | Kmod_Crotonyl | base | 3.554 | 4.593 | 0 | 0 |
| psms | IT | Kmod_Dimethyl | initial-best-fit | 6.053 | 6.451 | 1 | 1 |
| psms | IT | Kmod_Dimethyl | initial-mean | -0.058 | 6.451 | 0 | 0 |
| psms | IT | Kmod_Dimethyl | initial-random | 1.318 | 6.451 | 0 | 0 |
| psms | IT | Kmod_Dimethyl | base | 4.693 | 6.451 | 0 | 0 |
| psms | IT | Kmod_Butyryl | initial-best-fit | 4.844 | 5.346 | 1 | 0 |
| psms | IT | Kmod_Butyryl | initial-mean | 4.810 | 5.346 | 0 | 0 |
| psms | IT | Kmod_Butyryl | initial-random | 4.456 | 5.346 | 0 | 0 |
| psms | IT | Kmod_Butyryl | base | 4.024 | 5.346 | 0 | 0 |
| psms | IT | Kmod_Formyl | initial-best-fit | 4.785 | 5.098 | 1 | 1 |
| psms | IT | Kmod_Formyl | initial-mean | 4.853 | 5.098 | 1 | 1 |
| psms | IT | Kmod_Formyl | initial-random | 4.369 | 5.098 | 1 | 0 |
| psms | IT | Kmod_Formyl | base | 4.363 | 5.098 | 0 | 0 |
| psms | IT | Kmod_Glutaryl | initial-best-fit | 5.023 | 5.713 | 0 | 0 |
| psms | IT | Kmod_Glutaryl | initial-mean | 5.011 | 5.713 | 0 | 0 |
| psms | IT | Kmod_Glutaryl | initial-random | 4.687 | 5.713 | 0 | 0 |
| psms | IT | Kmod_Glutaryl | base | 4.576 | 5.713 | 0 | 0 |
| psms | IT | Kmod_Hydroxyisobutyryl | initial-best-fit | 3.867 | 4.266 | 1 | 1 |
| psms | IT | Kmod_Hydroxyisobutyryl | initial-mean | 3.949 | 4.266 | 1 | 1 |
| psms | IT | Kmod_Hydroxyisobutyryl | initial-random | 3.768 | 4.266 | 0 | 1 |
| psms | IT | Kmod_Hydroxyisobutyryl | base | 3.041 | 4.266 | 0 | 0 |
| psms | IT | Kmod_Methyl | initial-best-fit | 2.751 | 3.002 | 1 | 1 |
| psms | IT | Kmod_Methyl | initial-mean | -1.675 | 3.002 | 0 | 0 |
| psms | IT | Kmod_Methyl | initial-random | -1.089 | 3.002 | 0 | 0 |
| psms | IT | Kmod_Methyl | base | 2.854 | 3.002 | 0 | 1 |
| psms | IT | Kmod_Malonyl | initial-best-fit | 0.811 | 5.277 | 0 | 0 |
| psms | IT | Kmod_Malonyl | initial-mean | 0.548 | 5.277 | 0 | 0 |
| psms | IT | Kmod_Malonyl | initial-random | -0.548 | 5.277 | 0 | 0 |
| psms | IT | Kmod_Malonyl | base | -1.323 | 5.277 | 0 | 0 |
| psms | IT | Kmod_Propionyl | initial-best-fit | 4.077 | 4.299 | 1 | 1 |
| psms | IT | Kmod_Propionyl | initial-mean | 4.062 | 4.299 | 0 | 1 |
| psms | IT | Kmod_Propionyl | initial-random | 3.865 | 4.299 | 0 | 1 |
| psms | IT | Kmod_Propionyl | base | 3.456 | 4.299 | 0 | 0 |
| psms | IT | Kmod_Succinyl | initial-best-fit | 4.764 | 5.037 | 1 | 1 |
| psms | IT | Kmod_Succinyl | initial-mean | 4.776 | 5.037 | 0 | 1 |
| psms | IT | Kmod_Succinyl | initial-random | 4.424 | 5.037 | 0 | 0 |
| psms | IT | Kmod_Succinyl | base | 4.118 | 5.037 | 0 | 0 |
| psms | IT | Kmod_Trimethyl | initial-best-fit | 6.341 | 6.936 | 1 | 0 |
| psms | IT | Kmod_Trimethyl | initial-mean | -4.490 | 6.936 | 0 | 0 |
| psms | IT | Kmod_Trimethyl | initial-random | -3.799 | 6.936 | 0 | 0 |
| psms | IT | Kmod_Trimethyl | base | 3.674 | 6.936 | 0 | 0 |
| psms | IT | Kmod_Ubiquitinyl | initial-best-fit | 2.804 | 3.661 | 0 | 0 |
| psms | IT | Kmod_Ubiquitinyl | initial-mean | 1.976 | 3.661 | 0 | 0 |
| psms | IT | Kmod_Ubiquitinyl | initial-random | 2.506 | 3.661 | 0 | 0 |
| psms | IT | Kmod_Ubiquitinyl | base | 2.887 | 3.661 | 0 | 0 |
| psms | IT | Pmod_Hydroxyproline | initial-best-fit | 15.979 | 15.970 | 1 | 1 |
| psms | IT | Pmod_Hydroxyproline | initial-mean | 12.841 | 15.970 | 0 | 0 |
| psms | IT | Pmod_Hydroxyproline | initial-random | 14.046 | 15.970 | 0 | 0 |
| psms | IT | Rmod_Citrullin | initial-best-fit | 11.045 | 11.476 | 0 | 1 |
| psms | IT | Rmod_Citrullin | initial-mean | 10.247 | 11.476 | 0 | 0 |
| psms | IT | Rmod_Citrullin | initial-random | 10.458 | 11.476 | 0 | 0 |
| psms | IT | Rmod_Citrullin | base | 6.176 | 11.476 | 0 | 0 |
| psms | IT | Rmod_Methyl | initial-best-fit | 6.509 | 6.766 | 1 | 1 |
| psms | IT | Rmod_Methyl | initial-mean | -3.636 | 6.766 | 0 | 0 |
| psms | IT | Rmod_Methyl | initial-random | -2.733 | 6.766 | 0 | 0 |
| psms | IT | Ymod_Nitrotyr | initial-best-fit | 5.300 | 5.288 | 1 | 1 |
| psms | IT | Ymod_Nitrotyr | initial-mean | 5.443 | 5.288 | 1 | 1 |
| psms | IT | Ymod_Nitrotyr | initial-random | 5.222 | 5.288 | 0 | 1 |
| psms | IT | Ymod_Nitrotyr | base | 5.270 | 5.288 | 0 | 1 |
| psms | IT | Ymod_Phospho | initial-best-fit | 2.844 | 2.980 | 1 | 1 |
| psms | IT | Ymod_Phospho | initial-mean | 2.733 | 2.980 | 0 | 1 |
| psms | IT | Ymod_Phospho | initial-random | 2.673 | 2.980 | 0 | 1 |
| psms | IT | Ymod_Phospho | base | 2.623 | 2.980 | 0 | 1 |
| psms | IT | Rmod_Dimethyl | initial-best-fit | 8.361 | 8.806 | 1 | 1 |
| psms | IT | Rmod_Dimethyl | initial-mean | -4.273 | 8.806 | 0 | 0 |
| psms | IT | Rmod_Dimethyl | initial-random | -2.961 | 8.806 | 0 | 0 |
| psms | OT | Rmod_Dimethyl | initial-best-fit | 2.669 | 2.739 | 1 | 1 |
| psms | OT | Rmod_Dimethyl | initial-mean | -1.227 | 2.739 | 0 | 0 |
| psms | OT | Rmod_Dimethyl | initial-random | -1.488 | 2.739 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Acetyl | base | 12.586 | 16.247 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Acetyl | initial-best-fit | 16.476 | 16.247 | 1 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Acetyl | initial-mean | 17.620 | 16.247 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Acetyl | initial-random | 16.705 | 16.247 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Biotinyl | base | 0.697 | 4.530 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Biotinyl | initial-best-fit | 3.484 | 4.530 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Biotinyl | initial-mean | -1.045 | 4.530 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Biotinyl | initial-random | -1.394 | 4.530 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Butyryl | base | 9.691 | 15.670 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Butyryl | initial-best-fit | 8.866 | 15.670 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Butyryl | initial-mean | 10.103 | 15.670 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Butyryl | initial-random | 10.103 | 15.670 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Crotonyl | base | 9.740 | 14.935 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Crotonyl | initial-best-fit | 10.173 | 14.935 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Crotonyl | initial-mean | 9.091 | 14.935 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Crotonyl | initial-random | 11.039 | 14.935 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Dimethyl | base | 9.236 | 16.879 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Dimethyl | initial-best-fit | 13.694 | 16.879 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Dimethyl | initial-mean | 0.318 | 16.879 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Dimethyl | initial-random | 2.229 | 16.879 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Formyl | base | 8.545 | 14.319 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Formyl | initial-best-fit | 13.626 | 14.319 | 1 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Formyl | initial-mean | 12.471 | 14.319 | 1 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Formyl | initial-random | 8.083 | 14.319 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Glutaryl | base | 7.159 | 11.633 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Glutaryl | initial-best-fit | 4.474 | 11.633 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Glutaryl | initial-mean | 6.711 | 11.633 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Glutaryl | initial-random | 7.830 | 11.633 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Hydroxyisobutyryl | base | 6.881 | 9.862 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Hydroxyisobutyryl | initial-best-fit | 8.945 | 9.862 | 1 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Hydroxyisobutyryl | initial-mean | 9.404 | 9.862 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Hydroxyisobutyryl | initial-random | 7.798 | 9.862 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Malonyl | base | -7.324 | 9.577 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Malonyl | initial-best-fit | -0.845 | 9.577 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Malonyl | initial-mean | 1.127 | 9.577 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Malonyl | initial-random | -3.662 | 9.577 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Methyl | base | 12.104 | 12.392 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Methyl | initial-best-fit | 10.375 | 12.392 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Methyl | initial-mean | 0.000 | 12.392 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Methyl | initial-random | 0.288 | 12.392 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Propionyl | base | 7.456 | 17.544 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Propionyl | initial-best-fit | 12.719 | 17.544 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Propionyl | initial-mean | 13.158 | 17.544 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Propionyl | initial-random | 12.719 | 17.544 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Succinyl | base | 12.598 | 16.798 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Succinyl | initial-best-fit | 16.010 | 16.798 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Succinyl | initial-mean | 14.436 | 16.798 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Succinyl | initial-random | 12.336 | 16.798 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Trimethyl | base | 4.082 | 12.653 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Trimethyl | initial-best-fit | 10.612 | 12.653 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Trimethyl | initial-mean | -9.796 | 12.653 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Trimethyl | initial-random | -4.898 | 12.653 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Ubiquitinyl | base | 10.750 | 12.250 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Ubiquitinyl | initial-best-fit | 10.750 | 12.250 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Kmod_Ubiquitinyl | initial-mean | 4.750 | 12.250 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Kmod_Ubiquitinyl | initial-random | 5.750 | 12.250 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Pmod_Hydroxyproline | initial-best-fit | 42.857 | 43.842 | 1 | 1 |
| peptides (>=2 PSMs) | IT | Pmod_Hydroxyproline | initial-mean | 21.182 | 43.842 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Pmod_Hydroxyproline | initial-random | 35.468 | 43.842 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Rmod_Citrullin | base | -0.357 | 24.643 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Rmod_Citrullin | initial-best-fit | 23.571 | 24.643 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Rmod_Citrullin | initial-mean | 20.000 | 24.643 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Rmod_Citrullin | initial-random | 20.714 | 24.643 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Rmod_Methyl | initial-best-fit | 28.571 | 27.679 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Rmod_Methyl | initial-mean | 5.357 | 27.679 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Rmod_Methyl | initial-random | 4.018 | 27.679 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Ymod_Nitrotyr | base | 19.291 | 25.591 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Ymod_Nitrotyr | initial-best-fit | 25.197 | 25.591 | 1 | 1 |
| peptides (>=2 PSMs) | IT | Ymod_Nitrotyr | initial-mean | 17.323 | 25.591 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Ymod_Nitrotyr | initial-random | 20.472 | 25.591 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Ymod_Phospho | base | 8.333 | 12.302 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Ymod_Phospho | initial-best-fit | 9.921 | 12.302 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Ymod_Phospho | initial-mean | 7.540 | 12.302 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Ymod_Phospho | initial-random | 6.746 | 12.302 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Acetyl | base | 3.313 | 6.832 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Acetyl | initial-best-fit | 8.489 | 6.832 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Acetyl | initial-mean | 6.625 | 6.832 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Acetyl | initial-random | 7.453 | 6.832 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Biotinyl | base | 1.656 | 3.642 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Biotinyl | initial-best-fit | 3.311 | 3.642 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Biotinyl | initial-mean | 4.305 | 3.642 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Biotinyl | initial-random | 2.318 | 3.642 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Butyryl | base | 7.116 | 13.109 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Butyryl | initial-best-fit | 8.801 | 13.109 | 1 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Butyryl | initial-mean | 11.236 | 13.109 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Butyryl | initial-random | 6.929 | 13.109 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Crotonyl | base | 9.293 | 11.313 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Crotonyl | initial-best-fit | 10.707 | 11.313 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Crotonyl | initial-mean | 10.505 | 11.313 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Crotonyl | initial-random | 10.505 | 11.313 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Dimethyl | base | 5.030 | 7.988 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Dimethyl | initial-best-fit | 6.509 | 7.988 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Dimethyl | initial-mean | 3.254 | 7.988 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Dimethyl | initial-random | -0.592 | 7.988 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Formyl | base | 6.972 | 7.407 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Formyl | initial-best-fit | 6.100 | 7.407 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Formyl | initial-mean | 6.972 | 7.407 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Formyl | initial-random | 8.279 | 7.407 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Glutaryl | base | 2.761 | 4.931 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Glutaryl | initial-best-fit | 5.720 | 4.931 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Glutaryl | initial-mean | 4.734 | 4.931 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Glutaryl | initial-random | 5.720 | 4.931 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Hydroxyisobutyryl | base | 6.780 | 9.927 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Hydroxyisobutyryl | initial-best-fit | 8.232 | 9.927 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Hydroxyisobutyryl | initial-mean | 9.927 | 9.927 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Hydroxyisobutyryl | initial-random | 10.169 | 9.927 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Malonyl | base | -2.557 | 10.511 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Malonyl | initial-best-fit | -3.409 | 10.511 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Malonyl | initial-mean | -4.261 | 10.511 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Malonyl | initial-random | -4.261 | 10.511 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Methyl | base | 5.910 | 6.383 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Methyl | initial-best-fit | 5.910 | 6.383 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Methyl | initial-mean | 1.182 | 6.383 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Methyl | initial-random | 1.418 | 6.383 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Propionyl | base | 5.939 | 8.621 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Propionyl | initial-best-fit | 6.705 | 8.621 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Propionyl | initial-mean | 6.705 | 8.621 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Propionyl | initial-random | 6.322 | 8.621 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Succinyl | base | 5.783 | 8.916 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Succinyl | initial-best-fit | 6.747 | 8.916 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Succinyl | initial-mean | 7.470 | 8.916 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Succinyl | initial-random | 6.747 | 8.916 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Trimethyl | base | 8.696 | 14.229 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Trimethyl | initial-best-fit | 13.043 | 14.229 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Trimethyl | initial-mean | 6.324 | 14.229 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Trimethyl | initial-random | 5.138 | 14.229 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Kmod_Ubiquitinyl | base | 1.790 | 4.698 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Ubiquitinyl | initial-best-fit | 3.356 | 4.698 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Ubiquitinyl | initial-mean | 4.922 | 4.698 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Kmod_Ubiquitinyl | initial-random | 4.922 | 4.698 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Pmod_Hydroxyproline | initial-best-fit | 44.082 | 40.000 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Pmod_Hydroxyproline | initial-mean | 23.673 | 40.000 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Pmod_Hydroxyproline | initial-random | 26.531 | 40.000 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Rmod_Citrullin | base | 3.072 | 9.898 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Rmod_Citrullin | initial-best-fit | 7.167 | 9.898 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Rmod_Citrullin | initial-mean | 7.850 | 9.898 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Rmod_Citrullin | initial-random | 9.556 | 9.898 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Rmod_Methyl | initial-best-fit | 12.721 | 13.781 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Rmod_Methyl | initial-mean | 4.947 | 13.781 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Rmod_Methyl | initial-random | 7.420 | 13.781 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Ymod_Nitrotyr | base | 9.294 | 7.435 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Nitrotyr | initial-best-fit | 10.409 | 7.435 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Nitrotyr | initial-mean | 7.435 | 7.435 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Nitrotyr | initial-random | 8.550 | 7.435 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Phospho | base | 0.352 | 2.113 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Phospho | initial-best-fit | 3.169 | 2.113 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Phospho | initial-mean | 2.113 | 2.113 | 0 | 1 |
| peptides (>=2 PSMs) | OT | Ymod_Phospho | initial-random | 1.408 | 2.113 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Rmod_Dimethyl | initial-best-fit | 22.877 | 22.170 | 0 | 1 |
| peptides (>=2 PSMs) | IT | Rmod_Dimethyl | initial-mean | -0.943 | 22.170 | 0 | 0 |
| peptides (>=2 PSMs) | IT | Rmod_Dimethyl | initial-random | 0.708 | 22.170 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Rmod_Dimethyl | initial-best-fit | 18.016 | 16.802 | 1 | 1 |
| peptides (>=2 PSMs) | OT | Rmod_Dimethyl | initial-mean | -10.526 | 16.802 | 0 | 0 |
| peptides (>=2 PSMs) | OT | Rmod_Dimethyl | initial-random | -1.619 | 16.802 | 0 | 0 |

Left out: nothing the sources hold.

## figureS5

Files: `figureS5.pdf`, `figureS5.png`; 7 x 3.6 in.

Source build `04r_rescoring/figure4_backup_new_token_vs_allc`. Redrawn in the paper's style from figure4_backup_new_token_vs_allc's data (items S4.1, S4.4).

### A-B: per pool and analyzer, the PSM gain of best-fit training only the new embedding (y) against fine-tuning all weights (x); A 1% FDR, B 0.1% FDR

Reads: `reports/figures/04r_rescoring/20pools/meta.tsv` (figure4_main.panel_new_token_vs_all, as figure4_backup_new_token_vs_allc); `reports/figures/04r_rescoring/20pools/figure4_data/backup_new_token_vs_all.csv` (checked equal (80 rows)).

Counts: 40 points per panel (20 pools x OT, IT); the four largest differences labelled, as the source

Printed in the panel:

| where | value |
|---|---|
| point labels | A: malonyl-K (OT); A: malonyl-K (IT); A: trimethyl-K (IT); A: GG-K (IT); B: malonyl-K (OT); B: malonyl-K (IT); B: trimethyl-K (IT); B: GG-K (IT) |

Plotted values (not printed; for checking the text):

| fdr | analyzer | ptm | all | new_token | difference |
|---|---|---|---|---|---|
| 0.010 | OT | Kmod_Biotinyl | 6.753 | 6.544 | -0.209 |
| 0.010 | OT | Kmod_Acetyl | 2.813 | 2.902 | 0.088 |
| 0.010 | OT | Kmod_Hydroxyisobutyryl | 3.307 | 3.318 | 0.011 |
| 0.010 | OT | Ymod_Nitrotyr | 5.193 | 5.137 | -0.056 |
| 0.010 | OT | Kmod_Crotonyl | 3.662 | 3.691 | 0.028 |
| 0.010 | OT | Kmod_Butyryl | 5.444 | 5.317 | -0.127 |
| 0.010 | OT | Kmod_Dimethyl | 12.119 | 12.100 | -0.019 |
| 0.010 | OT | Kmod_Formyl | 2.629 | 2.622 | -0.007 |
| 0.010 | OT | Kmod_Glutaryl | 3.962 | 4.005 | 0.043 |
| 0.010 | OT | Kmod_Malonyl | 17.030 | 14.390 | -2.640 |
| 0.010 | OT | Kmod_Methyl | 10.527 | 10.424 | -0.103 |
| 0.010 | OT | Kmod_Propionyl | 3.115 | 3.140 | 0.024 |
| 0.010 | OT | Kmod_Succinyl | 3.528 | 3.502 | -0.026 |
| 0.010 | OT | Kmod_Trimethyl | 17.587 | 17.463 | -0.124 |
| 0.010 | OT | Kmod_Ubiquitinyl | 4.854 | 4.574 | -0.280 |
| 0.010 | OT | Rmod_Citrullin | 8.626 | 8.626 | 0.000 |
| 0.010 | OT | Pmod_Hydroxyproline | 14.889 | 14.696 | -0.193 |
| 0.010 | OT | Ymod_Phospho | 0.665 | 0.649 | -0.015 |
| 0.010 | OT | Rmod_Methyl | 9.440 | 9.422 | -0.018 |
| 0.010 | IT | Kmod_Biotinyl | 5.641 | 5.475 | -0.166 |
| 0.010 | IT | Kmod_Acetyl | 5.318 | 5.501 | 0.183 |
| 0.010 | IT | Kmod_Crotonyl | 4.593 | 4.442 | -0.151 |
| 0.010 | IT | Kmod_Dimethyl | 6.451 | 6.211 | -0.240 |
| 0.010 | IT | Kmod_Butyryl | 5.346 | 5.321 | -0.025 |
| 0.010 | IT | Kmod_Formyl | 5.098 | 5.066 | -0.031 |
| 0.010 | IT | Kmod_Glutaryl | 5.713 | 5.626 | -0.087 |
| 0.010 | IT | Kmod_Hydroxyisobutyryl | 4.266 | 4.295 | 0.029 |
| 0.010 | IT | Kmod_Methyl | 3.002 | 2.944 | -0.058 |
| 0.010 | IT | Kmod_Malonyl | 5.277 | 4.188 | -1.089 |
| 0.010 | IT | Kmod_Propionyl | 4.299 | 4.299 | 0.000 |
| 0.010 | IT | Kmod_Succinyl | 5.037 | 5.048 | 0.011 |
| 0.010 | IT | Kmod_Trimethyl | 6.936 | 6.408 | -0.528 |
| 0.010 | IT | Kmod_Ubiquitinyl | 3.661 | 3.155 | -0.506 |
| 0.010 | IT | Pmod_Hydroxyproline | 15.970 | 15.869 | -0.101 |
| 0.010 | IT | Rmod_Citrullin | 11.476 | 11.491 | 0.016 |
| 0.010 | IT | Rmod_Methyl | 6.766 | 6.700 | -0.066 |
| 0.010 | IT | Ymod_Nitrotyr | 5.288 | 5.431 | 0.143 |
| 0.010 | IT | Ymod_Phospho | 2.980 | 2.945 | -0.035 |
| 0.010 | IT | Rmod_Dimethyl | 8.806 | 8.405 | -0.402 |
| 0.010 | OT | Rmod_Dimethyl | 2.739 | 2.702 | -0.037 |
| 0.001 | OT | Kmod_Biotinyl | 11.112 | 9.414 | -1.699 |
| 0.001 | OT | Kmod_Acetyl | 7.719 | 7.743 | 0.024 |
| 0.001 | OT | Kmod_Hydroxyisobutyryl | 9.820 | 9.660 | -0.160 |
| 0.001 | OT | Ymod_Nitrotyr | 23.745 | 25.064 | 1.318 |
| 0.001 | OT | Kmod_Crotonyl | 9.951 | 9.341 | -0.611 |
| 0.001 | OT | Kmod_Butyryl | 11.734 | 10.672 | -1.062 |
| 0.001 | OT | Kmod_Dimethyl | 28.233 | 26.940 | -1.293 |
| 0.001 | OT | Kmod_Formyl | 7.127 | 6.753 | -0.374 |
| 0.001 | OT | Kmod_Glutaryl | 11.030 | 11.432 | 0.402 |
| 0.001 | OT | Kmod_Malonyl | 24.591 | 14.511 | -10.080 |
| 0.001 | OT | Kmod_Methyl | 20.452 | 19.375 | -1.078 |
| 0.001 | OT | Kmod_Propionyl | 8.699 | 8.317 | -0.382 |
| 0.001 | OT | Kmod_Succinyl | 9.913 | 9.964 | 0.051 |
| 0.001 | OT | Kmod_Trimethyl | 43.580 | 42.432 | -1.148 |
| 0.001 | OT | Kmod_Ubiquitinyl | 8.936 | 7.997 | -0.939 |
| 0.001 | OT | Rmod_Citrullin | 26.234 | 25.514 | -0.720 |
| 0.001 | OT | Pmod_Hydroxyproline | 53.309 | 57.362 | 4.053 |
| 0.001 | OT | Ymod_Phospho | 7.023 | 6.718 | -0.305 |
| 0.001 | OT | Rmod_Methyl | 25.310 | 25.504 | 0.194 |
| 0.001 | IT | Kmod_Biotinyl | 12.929 | 13.041 | 0.112 |
| 0.001 | IT | Kmod_Acetyl | 14.574 | 15.513 | 0.939 |
| 0.001 | IT | Kmod_Crotonyl | 11.707 | 11.447 | -0.260 |
| 0.001 | IT | Kmod_Dimethyl | 23.981 | 22.736 | -1.245 |
| 0.001 | IT | Kmod_Butyryl | 14.088 | 13.879 | -0.209 |
| 0.001 | IT | Kmod_Formyl | 17.484 | 16.422 | -1.062 |
| 0.001 | IT | Kmod_Glutaryl | 14.736 | 13.961 | -0.774 |
| 0.001 | IT | Kmod_Hydroxyisobutyryl | 12.531 | 13.193 | 0.662 |
| 0.001 | IT | Kmod_Methyl | 17.021 | 16.681 | -0.340 |
| 0.001 | IT | Kmod_Malonyl | 21.356 | 11.851 | -9.504 |
| 0.001 | IT | Kmod_Propionyl | 13.618 | 13.795 | 0.178 |
| 0.001 | IT | Kmod_Succinyl | 13.481 | 13.962 | 0.482 |
| 0.001 | IT | Kmod_Trimethyl | 26.403 | 20.324 | -6.079 |
| 0.001 | IT | Kmod_Ubiquitinyl | 13.664 | 9.517 | -4.147 |
| 0.001 | IT | Pmod_Hydroxyproline | 55.161 | 53.828 | -1.333 |
| 0.001 | IT | Rmod_Citrullin | 37.007 | 34.392 | -2.615 |
| 0.001 | IT | Rmod_Methyl | 28.976 | 28.474 | -0.502 |
| 0.001 | IT | Ymod_Nitrotyr | 3.123 | 3.123 | 0.000 |
| 0.001 | IT | Ymod_Phospho | 22.443 | 21.017 | -1.426 |
| 0.001 | IT | Rmod_Dimethyl | 20.289 | 18.322 | -1.966 |
| 0.001 | OT | Rmod_Dimethyl | 19.246 | 19.117 | -0.129 |

Left out: nothing the sources hold.

## figureS6

Files: `figureS6.pdf`, `figureS6.png`; 7 x 2.72 in.

Source build `figureS9_10`. figureS9b's and figureS10b's panel B as one figure (manuscript v2.8, D1); both files stay. Same models, colours, markers and plotted values; each panel its own y range, every point with its whole marker inside the panel (the build stops otherwise). Markers closer than one marker size (3.5 pt) on the page, as measured, not offset:

| panel | group | series | difference (SA) | apart on the page (pt) |
|---|---|---|---|---|
| A | 7–9 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0029 | 2.0 |
| A | 7–9 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0018 | 1.2 |
| A | 7–9 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0010 | 0.7 |
| A | 7–9 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0016 | 1.1 |
| A | 7–9 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0011 | 0.8 |
| A | 7–9 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0019 | 1.3 |
| A | 7–9 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0013 | 0.9 |
| A | 7–9 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0008 | 0.5 |
| A | 7–9 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0002 | 0.1 |
| A | 7–9 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0006 | 0.4 |
| A | 10–12 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0027 | 1.8 |
| A | 10–12 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0025 | 1.6 |
| A | 10–12 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0023 | 1.5 |
| A | 10–12 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0020 | 1.3 |
| A | 10–12 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0002 | 0.1 |
| A | 10–12 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0004 | 0.3 |
| A | 10–12 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0007 | 0.5 |
| A | 10–12 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0002 | 0.1 |
| A | 10–12 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0005 | 0.3 |
| A | 10–12 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0003 | 0.2 |
| A | 13–15 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0016 | 1.0 |
| A | 13–15 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0017 | 1.2 |
| A | 13–15 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0018 | 1.2 |
| A | 13–15 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0010 | 0.6 |
| A | 13–15 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0002 | 0.1 |
| A | 13–15 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0003 | 0.2 |
| A | 13–15 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0006 | 0.4 |
| A | 13–15 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0001 | 0.1 |
| A | 13–15 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0008 | 0.5 |
| A | 13–15 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0009 | 0.6 |
| A | 16–18 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0004 | 0.3 |
| A | 16–18 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0016 | 1.1 |
| A | 16–18 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0019 | 1.3 |
| A | 16–18 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0002 | 0.2 |
| A | 16–18 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0012 | 0.8 |
| A | 16–18 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0015 | 1.0 |
| A | 16–18 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0007 | 0.4 |
| A | 16–18 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0003 | 0.2 |
| A | 16–18 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0019 | 1.3 |
| A | 16–18 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0021 | 1.4 |
| A | 19–21 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0016 | 1.1 |
| A | 19–21 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0005 | 0.4 |
| A | 19–21 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0011 | 0.7 |
| A | 19–21 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0010 | 0.7 |
| A | 19–21 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0022 | 1.5 |
| A | 19–21 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0027 | 1.8 |
| A | 19–21 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0006 | 0.4 |
| A | 19–21 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0005 | 0.3 |
| A | 19–21 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0016 | 1.1 |
| A | 19–21 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0021 | 1.4 |
| A | 22–24 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0050 | 3.3 |
| A | 22–24 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0011 | 0.7 |
| A | 22–24 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0050 | 3.3 |
| A | 22–24 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0042 | 2.8 |
| A | 25–30 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0005 | 0.3 |
| A | 25–30 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0007 | 0.4 |
| A | 25–30 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0049 | 3.3 |
| A | 25–30 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0043 | 2.8 |
| B | 1 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0000 | 0.0 |
| B | 1 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0009 | 0.8 |
| B | 1 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0028 | 2.6 |
| B | 1 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0021 | 1.9 |
| B | 1 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0008 | 0.8 |
| B | 1 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0028 | 2.6 |
| B | 1 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0036 | 3.4 |
| B | 2 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0015 | 1.3 |
| B | 2 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0024 | 2.2 |
| B | 2 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0019 | 1.7 |
| B | 2 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0011 | 1.0 |
| B | 2 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0009 | 0.8 |
| B | 2 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0004 | 0.4 |
| B | 2 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0004 | 0.3 |
| B | 2 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0005 | 0.5 |
| B | 2 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0013 | 1.2 |
| B | 2 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0008 | 0.7 |
| B | 3 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0018 | 1.7 |
| B | 3 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0004 | 0.4 |
| B | 3 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0017 | 1.6 |
| B | 3 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0017 | 1.6 |
| B | 3 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0014 | 1.3 |
| B | 3 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0001 | 0.1 |
| B | 3 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0001 | 0.1 |
| B | 3 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0013 | 1.2 |
| B | 3 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference) (zero line) | 0.0013 | 1.2 |
| B | 3 | 64/128/256/256 / 32/256/512/512 (reference) (zero line) | 0.0000 | 0.0 |
| B | 4 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0007 | 0.6 |
| B | 4 | published Prosit 2020 (Koina) / 32/256/512/512 (reference) (zero line) | 0.0009 | 0.8 |
| B | 4 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0002 | 0.2 |
| B | 4 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0029 | 2.7 |
| B | 5–6 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference) (zero line) | 0.0009 | 0.8 |
| B | 5–6 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0032 | 3.0 |

### A-B: median SA minus the reference's, per group: A by peptide length (figureS9b's B), B by precursor charge (figureS10b's B); the published model and five grid models

Reads: `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina); `runs/01d_prosit_grid/<run>/predictions.parquet` (position, spectral_angle (same row order)).

Counts: all 423,519 CID test spectra, the same rows for every model; one run per model (seed 42)

Printed in the panel:

| where | value |
|---|---|
| x labels: spectra per group | 7–9: 103,295; 10–12: 137,767; 13–15: 98,318; 16–18: 53,107; 19–21: 22,501; 22–24: 6,290; 25–30: 2,241; 1: 23,755; 2: 264,912; 3: 119,498; 4: 14,712; 5–6: 642 |
| band | rerun noise ±0.001 |
| A: y range | -0.1340 to +0.0153 |
| B: y range | -0.0934 to +0.0136 |

Plotted values (not printed; for checking the text):

| panel | group | spectra | published Prosit 2020 (Koina) | 32/256/512/512, bidirectional 2nd layer | 32/128/256/256 (½ sizes) | 64/128/256/256 | 32/64/128/128 (¼ sizes) | 32/32/64/64 (⅛ sizes) |
|---|---|---|---|---|---|---|---|---|
| A | 7–9 | 103,295 | -0.0016 | +0.0013 | +0.0002 | -0.0006 | -0.0084 | -0.0279 |
| A | 10–12 | 137,767 | -0.0020 | +0.0007 | +0.0005 | +0.0003 | -0.0106 | -0.0320 |
| A | 13–15 | 98,318 | -0.0010 | +0.0006 | +0.0008 | +0.0009 | -0.0113 | -0.0368 |
| A | 16–18 | 53,107 | +0.0002 | +0.0007 | +0.0019 | +0.0021 | -0.0112 | -0.0449 |
| A | 19–21 | 22,501 | +0.0010 | -0.0006 | +0.0016 | +0.0021 | -0.0156 | -0.0615 |
| A | 22–24 | 6,290 | +0.0050 | -0.0050 | -0.0061 | -0.0103 | -0.0342 | -0.0977 |
| A | 25–30 | 2,241 | -0.0005 | -0.0163 | -0.0157 | -0.0114 | -0.0515 | -0.1237 |
| B | 1 | 23,755 | -0.0028 | +0.0021 | -0.0028 | -0.0036 | -0.0109 | -0.0355 |
| B | 2 | 264,912 | -0.0011 | +0.0004 | +0.0013 | +0.0008 | -0.0098 | -0.0314 |
| B | 3 | 119,498 | -0.0017 | +0.0001 | -0.0013 | +0.0000 | -0.0119 | -0.0464 |
| B | 4 | 14,712 | -0.0009 | -0.0002 | -0.0145 | -0.0116 | -0.0325 | -0.0860 |
| B | 5–6 | 642 | +0.0063 | -0.0009 | -0.0160 | -0.0128 | -0.0431 | -0.0550 |

Left out: the absolute median SA (figureS9b's and figureS10b's panel A; D1); the reference itself (zero by construction: the zero line)

## figureS7

Files: `figureS7.pdf`, `figureS7.png`; 7 x 2.5 in.

Source build `figureS16b`. 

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
