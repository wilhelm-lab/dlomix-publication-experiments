# Paper figures: sources and numbers

Built 2026-12-08 17:46 UTC by `python tools/plot_paper_figures.py` from the dlomix 0.4.0 results in `./reports/` and `./runs/` (never `archive/`). Font DejaVu Sans, 7 pt (panel letters 8 pt bold), width 7 in. Numbers are printed to three decimals as in the CSVs; a value here is the CSV's, rounded.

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

## figure2C

Files: `figure2C.pdf`, `figure2C.png`; 7 x 2.55 in.

A, B as figure2 (split violins; single model left, published right in A, combined right in B); C full violins, left to right: DLOmix single vs measured, published vs measured, DLOmix single vs published (the SA between the two predicted spectra), in HCD and CID. One y range in A-C. Bar = quartiles (white in C's grey violin), white dot = median. All medians to three decimals; n under every split's label; the letters A-C level.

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

## figure2C_draft1

Files: `figure2C_draft1.pdf`, `figure2C_draft1.png`; 7 x 2.55 in.

A, B as figure2 (split violins; single model left, published right in A, combined right in B); C full violins, left to right: DLOmix single vs measured, published vs measured, DLOmix single vs published (the SA between the two predicted spectra), in HCD and CID. One y range in A-C. Bar = quartiles (white in C's grey violin), white dot = median. C's medians: two decimals for the prediction pair (as the manuscript), three for the SAs against the measurement.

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
| HCD, DLOmix single vs published (two predictions), median above the violin | 0.95 (to three decimals 0.949) |
| CID, DLOmix single vs measured, median above the violin | 0.889 |
| CID, published vs measured, median above the violin | 0.888 |
| CID, DLOmix single vs published (two predictions), median above the violin | 0.94 (to three decimals 0.943) |

Left out: y axis from 0.5 (as A and B): 1.0% of C's values lie below it

## figure2C_draft2

Files: `figure2C_draft2.pdf`, `figure2C_draft2.png`; 7 x 2.55 in.

A, B as figure2; C a 2D histogram (80 x 80 bins from 0.5 to 1, log colour scale, grey) of each spectrum's SA by the published model (x) and by the DLOmix single model (y), both against the measurement; diagonal solid, ±0.05 dashed.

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

Left out: y axis from 0.5 in A, B: 1.4% of A's and B's plotted spectra lie below it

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

Left out: y axis from 0.5 in A, B: 1.4% of A's and B's plotted spectra lie below it

### C: per spectrum, the DLOmix single model's SA against the published model's SA (both against the measured spectrum), a 2D histogram per test split

Reads: `runs/01_base_models/{hcd,cid,combined}/predictions.parquet` (position, source, spectral_angle, spectral_angle_koina; joined by position as tools/plot_base_models.py).

Counts: all test spectra: HCD 1,419,705, CID 423,519 (the complete Prosit-2020 test splits, TMT pools included); medians and outlines from all spectra.

Printed in the panel:

| where | value |
|---|---|
| HCD, share of spectra within ±0.05 of the diagonal | 94% (0.940) |
| CID, share of spectra within ±0.05 of the diagonal | 90% (0.896) |

Left out: axes from 0.5: spectra with either SA below it are not drawn (HCD 0.6%, CID 4.6%) but are counted in the shares
