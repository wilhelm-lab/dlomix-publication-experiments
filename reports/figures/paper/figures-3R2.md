# Paper figures: sources and numbers

Built 2026-12-17 09:32 UTC by `python tools/plot_paper_figures.py` from the dlomix 0.4.0 results in `./reports/` and `./runs/` (never `archive/`). Font DejaVu Sans, 7 pt (panel letters 8 pt bold), width 7 in. Numbers are printed to three decimals as in the CSVs; a value here is the CSV's, rounded.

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

## figure3R2

Files: `figure3R2.pdf`, `figure3R2.png`; 7 x 5.6 in.

Figure 3 without the 20 modified residues (they move to figure4_e3), with replay as an overlay in C (exchange/request_figures_v2.4.md, D1 and D2): A, B and C are figure3P's A, C and B, same data, axes and styles. figure3R rebuilt from the stage-1 replicates (exchange/request_figure3_replicates_v2.6.md, item 3): the marker is the median of seeds 42, 43, 44 at K = 25, 50, 100 and 250 (seed 42 alone above), the seeds are not drawn (D4, variant a), and the legend follows the manuscript's wording. figure3R itself is unchanged. All three variants are built with `--only 3R2`.

### A: all weights: median SA by labelled peptides, six datasets, four starts

Reads: `reports/figures/peptide_axis/replicates/cells.csv` (dataset, K, seed, start, mode, peptides_train, peptides_val, sa_median_start, sa_median); `reports/figures/02_finetune_all/sa_by_size.csv` (base (checked equal to the unmodified start, within 1e-5)).

Counts: 364 runs (340 on the peptide axis, 24 'all'; 1e-4); x = labelled peptides K (training plus validation); the diamond is 'all' at the dataset's peptides; at K = 25, 50, 100, 250 the marker is the median of seeds 42, 43, 44 (K = 25 to 250), elsewhere seed 42; the four starts are drawn side by side (0.03 decades apart); the hollow marker at 0 is the start before training (mean, random, unmodified: size 0; best-fit: its start at K = 25, seed 42), joined to K = 25 by a dotted line; the unmodified start is drawn in the base model's grey: it is the base model's reading, now trainable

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

Counts: 364 runs (340 on the peptide axis, 24 'all'; 1e-3, from the all-weights starts (decision 35)); x = labelled peptides K (training plus validation); the diamond is 'all' at the dataset's peptides; at K = 25, 50, 100, 250 the marker is the median of seeds 42, 43, 44 (K = 25 to 250), elsewhere seed 42; the four starts are drawn side by side (0.03 decades apart); the hollow marker at 0 is the start before training (mean, random, unmodified: size 0; best-fit: its start at K = 25, seed 42), joined to K = 25 by a dotted line; the unmodified start is drawn in the base model's grey: it is the base model's reading, now trainable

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
| legend (not in the panel) | new token only: no forgetting (C) |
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

## figure3R2b

Files: `figure3R2b.pdf`, `figure3R2b.png`; 7 x 5.6 in.

Figure 3 without the 20 modified residues (they move to figure4_e3), with replay as an overlay in C (exchange/request_figures_v2.4.md, D1 and D2): A, B and C are figure3P's A, C and B, same data, axes and styles. figure3R rebuilt from the stage-1 replicates (exchange/request_figure3_replicates_v2.6.md, item 3): the marker is the median of seeds 42, 43, 44 at K = 25, 50, 100 and 250 (seed 42 alone above), with the range of the three seeds as a band in every panel (variant b), and the legend follows the manuscript's wording. figure3R itself is unchanged. All three variants are built with `--only 3R2`.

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

Counts: 364 all-weights runs; drawn as the change from the base model's median SA (minus the drop: a loss is below 0) on 50,000 unmodified Prosit-2020 test spectra (seed 42); the line at 0 is new token only (all 364 runs); the diamond is 'all'; at K = 25, 50, 100, 250 the median of seeds 42, 43, 44 (K = 25 to 250) and the band their range, as in A; replay (decision 36): 16 open squares, best-fit, all weights at 1e-4, one run each, at K = 100, 500, all, joined by a thin line; drawn as minus the forgetting on the same 50,000 spectra (every replay run's forgetting file records the same rows, seed, processed set and base model as the panel's; the 0:1 arm equals the panel's best-fit run to 1e-12)

Printed in the panel:

| where | value |
|---|---|
| legend (not in the panel) | new token only: no forgetting (C) |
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

## figure3R2c

Files: `figure3R2c.pdf`, `figure3R2c.png`; 7 x 5.6 in.

Figure 3 without the 20 modified residues (they move to figure4_e3), with replay as an overlay in C (exchange/request_figures_v2.4.md, D1 and D2): A, B and C are figure3P's A, C and B, same data, axes and styles. figure3R rebuilt from the stage-1 replicates (exchange/request_figure3_replicates_v2.6.md, item 3): the marker is the median of seeds 42, 43, 44 at K = 25, 50, 100 and 250 (seed 42 alone above), with the range of the three seeds as a band in A and B, none in C (variant c, OS's choice of 17 Dec), and the legend follows the manuscript's wording. figure3R itself is unchanged. All three variants are built with `--only 3R2`.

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
| legend (not in the panel) | new token only: no forgetting (C) |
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
