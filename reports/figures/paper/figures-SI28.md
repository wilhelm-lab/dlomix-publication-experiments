# Paper figures: sources and numbers

Built 2026-12-18 22:08 UTC by `python tools/plot_paper_figures.py` from the dlomix 0.4.0 results in `/cmnfs/proj/DLOmix/dlomix-publication/reports/` and `/cmnfs/proj/DLOmix/dlomix-publication/runs/` (never `archive/`). Font DejaVu Sans, 7 pt (panel letters 8 pt bold), width 7 in. Numbers are printed to three decimals as in the CSVs; a value here is the CSV's, rounded.

Colours, one per concept in every figure: best-fit `#0072B2`, mean `#E69F00`, random `#009E73`, published `#9A6324`, single `#56B4E9`, combined `#6A51A3`, all weights `#AA3377`, new token only `#D55E00`, base model (unmodified residue) `#8c8c8c`.

## File names and the manuscript's numbers

File names stay as they are; the manuscript numbers the figures. Manuscript v2.8: the SI as the paper session states it in `exchange/request_si_figures_v2.8.md` (18 Dec 2026; tables S1 modules, S2 backends, S3 datasets, S4 the 20 groups, S5 hyperparameters, S6 size configurations; the rescoring table per model left the SI, `reports/results/04r_rescoring/meta.tsv` is cited instead); the main figures as last stated (Figures 2 and 4: `exchange/request_figure2_reload_v2.4.md`, Figure 3: OS's choice in `exchange/request_figure3_replicates_v2.6.md`). Figure 5 as in manuscript v2.4's mapping, not restated in v2.8.

| file | in the manuscript |
|---|---|
| `figure2C` | Figure 2 |
| `figure3R2c` | Figure 3 (OS's choice, 17 Dec) |
| `figure4_e3` | Figure 4 |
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

## figureS9_10

Files: `figureS9_10.pdf`, `figureS9_10.png`; 7 x 2.6 in.

figureS9b's and figureS10b's panel B as one figure (manuscript v2.8, D1); both files stay. Same models, colours, markers and plotted values; each panel its own y range, every point with its whole marker inside the panel (the build stops otherwise). Markers closer than one marker size (3.5 pt) on the page, as measured, not offset:

| panel | group | series | difference (SA) | apart on the page (pt) |
|---|---|---|---|---|
| A | 7-9 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0029 | 2.0 |
| A | 7-9 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0018 | 1.2 |
| A | 7-9 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0010 | 0.7 |
| A | 7-9 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0016 | 1.1 |
| A | 7-9 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0011 | 0.8 |
| A | 7-9 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0019 | 1.3 |
| A | 7-9 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0013 | 0.9 |
| A | 7-9 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0008 | 0.5 |
| A | 7-9 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0002 | 0.1 |
| A | 7-9 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0006 | 0.4 |
| A | 10-12 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0027 | 1.8 |
| A | 10-12 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0025 | 1.6 |
| A | 10-12 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0023 | 1.5 |
| A | 10-12 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0020 | 1.3 |
| A | 10-12 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0002 | 0.1 |
| A | 10-12 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0004 | 0.3 |
| A | 10-12 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0007 | 0.5 |
| A | 10-12 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0002 | 0.1 |
| A | 10-12 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0005 | 0.3 |
| A | 10-12 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0003 | 0.2 |
| A | 13-15 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0016 | 1.0 |
| A | 13-15 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0017 | 1.2 |
| A | 13-15 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0018 | 1.2 |
| A | 13-15 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0010 | 0.6 |
| A | 13-15 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0002 | 0.1 |
| A | 13-15 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0003 | 0.2 |
| A | 13-15 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0006 | 0.4 |
| A | 13-15 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0001 | 0.1 |
| A | 13-15 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0008 | 0.5 |
| A | 13-15 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0009 | 0.6 |
| A | 16-18 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0004 | 0.3 |
| A | 16-18 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0016 | 1.1 |
| A | 16-18 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0019 | 1.3 |
| A | 16-18 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0002 | 0.2 |
| A | 16-18 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0012 | 0.8 |
| A | 16-18 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0015 | 1.0 |
| A | 16-18 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0007 | 0.4 |
| A | 16-18 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0003 | 0.2 |
| A | 16-18 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0019 | 1.3 |
| A | 16-18 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0021 | 1.4 |
| A | 19-21 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0016 | 1.1 |
| A | 19-21 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0005 | 0.4 |
| A | 19-21 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0011 | 0.7 |
| A | 19-21 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0010 | 0.7 |
| A | 19-21 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0022 | 1.5 |
| A | 19-21 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0027 | 1.8 |
| A | 19-21 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0006 | 0.4 |
| A | 19-21 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0005 | 0.3 |
| A | 19-21 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0016 | 1.1 |
| A | 19-21 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0021 | 1.4 |
| A | 22-24 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0050 | 3.3 |
| A | 22-24 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0011 | 0.7 |
| A | 22-24 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0050 | 3.3 |
| A | 22-24 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0042 | 2.8 |
| A | 25-30 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0005 | 0.3 |
| A | 25-30 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0007 | 0.4 |
| A | 25-30 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0049 | 3.3 |
| A | 25-30 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0043 | 2.8 |
| B | 1 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0000 | 0.0 |
| B | 1 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0009 | 0.8 |
| B | 1 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0028 | 2.6 |
| B | 1 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0021 | 1.9 |
| B | 1 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0008 | 0.8 |
| B | 1 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0028 | 2.6 |
| B | 1 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0036 | 3.4 |
| B | 2 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0015 | 1.3 |
| B | 2 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0024 | 2.2 |
| B | 2 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0019 | 1.7 |
| B | 2 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0011 | 1.0 |
| B | 2 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0009 | 0.8 |
| B | 2 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0004 | 0.4 |
| B | 2 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0004 | 0.3 |
| B | 2 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0005 | 0.5 |
| B | 2 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0013 | 1.2 |
| B | 2 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0008 | 0.7 |
| B | 3 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0018 | 1.7 |
| B | 3 | published Prosit 2020 (Koina) / 32/128/256/256 (½ sizes) | 0.0004 | 0.4 |
| B | 3 | published Prosit 2020 (Koina) / 64/128/256/256 | 0.0017 | 1.6 |
| B | 3 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0017 | 1.6 |
| B | 3 | 32/256/512/512, bidirectional 2nd layer / 32/128/256/256 (½ sizes) | 0.0014 | 1.3 |
| B | 3 | 32/256/512/512, bidirectional 2nd layer / 64/128/256/256 | 0.0001 | 0.1 |
| B | 3 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0001 | 0.1 |
| B | 3 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0013 | 1.2 |
| B | 3 | 32/128/256/256 (½ sizes) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0013 | 1.2 |
| B | 3 | 64/128/256/256 / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0000 | 0.0 |
| B | 4 | published Prosit 2020 (Koina) / 32/256/512/512, bidirectional 2nd layer | 0.0007 | 0.6 |
| B | 4 | published Prosit 2020 (Koina) / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0009 | 0.8 |
| B | 4 | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0002 | 0.2 |
| B | 4 | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0029 | 2.7 |
| B | 5+ | 32/256/512/512, bidirectional 2nd layer / 32/256/512/512 (reference, Prosit size) (zero line) | 0.0009 | 0.8 |
| B | 5+ | 32/128/256/256 (½ sizes) / 64/128/256/256 | 0.0032 | 3.0 |

### A-B: median SA minus the reference's, per group: A by peptide length (figureS9b's B), B by precursor charge (figureS10b's B); the published model and five grid models

Reads: `runs/01d_prosit_grid/e32_b256_g512_d512_p3/predictions.parquet` (position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina); `runs/01d_prosit_grid/<run>/predictions.parquet` (position, spectral_angle (same row order)).

Counts: all 423,519 CID test spectra, the same rows for every model; one run per model (seed 42)

Printed in the panel:

| where | value |
|---|---|
| x labels: spectra per group | 7-9: 103,295; 10-12: 137,767; 13-15: 98,318; 16-18: 53,107; 19-21: 22,501; 22-24: 6,290; 25-30: 2,241; 1: 23,755; 2: 264,912; 3: 119,498; 4: 14,712; 5+: 642 |
| band | rerun noise ±0.001 |
| A: y range | -0.1340 to +0.0153 |
| B: y range | -0.0934 to +0.0136 |

Plotted values (not printed; for checking the text):

| panel | group | spectra | published Prosit 2020 (Koina) | 32/256/512/512, bidirectional 2nd layer | 32/128/256/256 (½ sizes) | 64/128/256/256 | 32/64/128/128 (¼ sizes) | 32/32/64/64 (⅛ sizes) |
|---|---|---|---|---|---|---|---|---|
| A | 7-9 | 103,295 | -0.0016 | +0.0013 | +0.0002 | -0.0006 | -0.0084 | -0.0279 |
| A | 10-12 | 137,767 | -0.0020 | +0.0007 | +0.0005 | +0.0003 | -0.0106 | -0.0320 |
| A | 13-15 | 98,318 | -0.0010 | +0.0006 | +0.0008 | +0.0009 | -0.0113 | -0.0368 |
| A | 16-18 | 53,107 | +0.0002 | +0.0007 | +0.0019 | +0.0021 | -0.0112 | -0.0449 |
| A | 19-21 | 22,501 | +0.0010 | -0.0006 | +0.0016 | +0.0021 | -0.0156 | -0.0615 |
| A | 22-24 | 6,290 | +0.0050 | -0.0050 | -0.0061 | -0.0103 | -0.0342 | -0.0977 |
| A | 25-30 | 2,241 | -0.0005 | -0.0163 | -0.0157 | -0.0114 | -0.0515 | -0.1237 |
| B | 1 | 23,755 | -0.0028 | +0.0021 | -0.0028 | -0.0036 | -0.0109 | -0.0355 |
| B | 2 | 264,912 | -0.0011 | +0.0004 | +0.0013 | +0.0008 | -0.0098 | -0.0314 |
| B | 3 | 119,498 | -0.0017 | +0.0001 | -0.0013 | +0.0000 | -0.0119 | -0.0464 |
| B | 4 | 14,712 | -0.0009 | -0.0002 | -0.0145 | -0.0116 | -0.0325 | -0.0860 |
| B | 5+ | 642 | +0.0063 | -0.0009 | -0.0160 | -0.0128 | -0.0431 | -0.0550 |

Left out: the absolute median SA (figureS9b's and figureS10b's panel A; D1); the reference itself (zero by construction: the zero line)
