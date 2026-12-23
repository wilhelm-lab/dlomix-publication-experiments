# Result tables

The per-run and per-group tables the manuscript (v2.7) cites in place of Supplementary Tables S6, S7, S8 and S11
(`exchange/request_si_figures_v2.7.md`, item 6). Each file is a byte-identical copy of the table the analysis wrote
(source below, with its SHA-256 prefix); nothing is recomputed here, and the sources stay where they are. These copies
are tracked in git; the sources (`reports/figures/`, `reports/replay/`, `reports/forgetting/`) are not.

SA: spectral angle, 0 to 1 (1: identical spectra). "Median SA" is over the test spectra of the dataset, group or
split named. dlomix 0.4.0 throughout.

| file | replaces | source | SHA-256 |
|---|---|---|---|
| `peptide_axis/cells.csv` | Table S6, the data-size experiment | `reports/figures/peptide_axis/replicates/cells.csv` (`tools/peptide_axis_cells.py --out`) | `2859f63e6d27` |
| `replay/results.csv` | Table S7, replay | `reports/replay/results.csv` | `afa26bc398c8` |
| `replay/pool.json` | Table S7, how the replay pool was drawn | `reports/replay/pool.json` (`tools/replay_pool.py`) | `4cb8e035b5a6` |
| `ptm_groups/summary.csv` | Table S8, per PTM group | `reports/figures/03_finetune_ptms/summary.csv` (`tools/plot_finetune_ptms.py`) | `32a71724d370` |
| `ptm_groups/comparison.csv` | Table S8, both approaches | `reports/figures/finetune_options/comparison.csv` (`tools/plot_finetune_options.py`) | `2bf0ed34cc98` |
| `ptm_groups/forgetting.csv` | Table S8, forgetting | `reports/forgetting/03_finetune_ptms.csv` (`tools/score_forgetting.py`) | `5d8651c97e52` |
| `04r_rescoring/meta.tsv` | Table S11, rescoring per PTM and analyzer | `rescoring/meta/meta.tsv` on the server, its copy `reports/figures/04r_rescoring/meta.tsv` (`experiments/04r_rescoring/scripts/meta_analysis.py`) | `ddf64c029783` |
| `04r_rescoring/meta_20pools.tsv` | the same on the 20 pools the paper reports (manuscript v2.8) | `reports/figures/04r_rescoring/20pools/meta.tsv` (`experiments/04r_rescoring/scripts/merge_pools.py tables`, from the file above) | `0ff6390c3fea` |

## `peptide_axis/cells.csv`: the data-size experiment (728 design runs)

One row per run: six datasets, labeled peptides K, seed, initialization, what is trained. Design runs only: the
diagnostic runs (patience 20, the patience-5 reruns, the fixed-epoch curves) are not in this table.

| column | meaning |
|---|---|
| `dataset` | `cit-noq` (citrullination), `phospho`, `pyroglu-e`, `pyroglu-q`, `ogalnac`, `oglcnac` |
| `K` | labeled peptides drawn (training plus validation): 25 to 10,000, or `all` |
| `seed` | the draw: 42 at every K; 43 and 44 at K = 25, 50, 100, 250 |
| `start` | initialization of the new token: `best-fit`, `mean`, `random`, `unmodified` (the unmodified residue's row) |
| `mode` | `all weights` (fine-tuning all weights, rate 1e-4) or `new token only` (training only the new embedding, 1e-3) |
| `spectra_train`, `spectra_val` | spectra in the training and validation parts |
| `peptides_train`, `peptides_val` | distinct modified sequences in them |
| `sa_median_start` | median SA on the test split of the model before training (the extended model with this initialization) |
| `sa_median` | median SA on the test split of the selected model |
| `selected` | the model kept: `initial` (training did not improve the validation loss: the start is kept), else the trained one (`lr1e-04`, `lr1e-03`) |
| `forgetting` | drop in median SA on 50,000 test spectra of unmodified peptides (Prosit 2020) against the base model; 0 for `new token only` by design |
| `best_epoch`, `epochs` | the selected epoch and the epochs run (early stopping, patience 5) |
| `steps_to_best` | optimizer steps to the selected epoch |
| `cap_reached` | whether training hit the epoch cap (1,000) |
| `run` | the run folder (`runs/`, in the bucket) |

## `replay/results.csv`, `replay/pool.json`: replay

One row per replay run and per plain run (ratio `0:1`) of the same cell; all weights, rate 1e-4, best-fit
initialization. `pool.json` records how the pool of old spectra was drawn (sources and commits, seed, size, the
spectra dropped because their peptide is in the forgetting set).

| column | meaning |
|---|---|
| `data` | dataset, as above |
| `K` | labeled peptides, or `all` |
| `ratio` | old : new spectra in the fine-tuning data; `0:1` is plain fine-tuning |
| `n_fit` | new training spectra |
| `n_replay` | old (Prosit 2020) training spectra mixed in |
| `sa` | median SA on the dataset's test split |
| `forget` | forgetting, as `forgetting` above |
| `best`, `epochs`, `steps` | selected epoch, epochs run, optimizer steps to the selected epoch |

## `ptm_groups/`: per PTM group (experiment 3)

All 22 groups trained are in the files; the paper reports 20 (decision 39: without `S[UNIMOD:21]` and
`T[UNIMOD:21]`).

`summary.csv`, fine-tuning all weights (rate 1e-4), one row per initialization and group:

| column | meaning |
|---|---|
| `strategy` | initialization: `best-fit`, `mean`, `random` |
| `ptm` | the group's token, e.g. `K[UNIMOD:1]` |
| `n_train`, `n_peptides_train` | training spectra, distinct modified sequences |
| `selected` | the model kept (`finetuned`, or `initial`) |
| `sa_median_base` | median SA on the group's test spectra, base model (the modification read as its unmodified residue) |
| `sa_median_before` | the same, extended model before training (this initialization) |
| `sa_median` | the same, after fine-tuning all weights |
| `gain` | `sa_median - sa_median_before` |
| `best_epoch`, `epochs` | selected epoch, epochs run |
| `initial_val_loss`, `val_loss` | validation loss before training and at the selected epoch |
| `best_fit` | best-fit's pick: the token whose row initializes the new one (best-fit rows only) |
| `best_fit_median_sa` | the pick's median SA on the spectra best-fit searched |

`comparison.csv`, one row per group: median SA on the group's test spectra for each initialization before training
(`<initialization>: before`), after fine-tuning all weights (`full fine-tuning, 1e-4`) and after training only the
new embedding (`new token only, 1e-2`); `best`: the highest of these, named.

`forgetting.csv`, one row per initialization and group, plus the base model (`ptm` = `base`): median SA on the 50,000
test spectra of unmodified peptides (`sa_median`, and by method `sa_median_cid`, `sa_median_hcd`) and its drop against
the base model (`sa_median_drop`), for the models fine-tuned on all weights. Training only the new embedding leaves
these spectra unchanged (drop 0, `reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv`).

## `04r_rescoring/meta.tsv`: rescoring per PTM and analyzer (experiment 4r)

One row per rescored pool (`ptm`, 21 pools), analyzer (`OT`, `IT`), model (`strategy`), q-value cutoff (`fdr`: 0.01,
0.001), level (`psms`, `peptides`), comparison (`baseline`, `rescoring`) and identification set (`set`). Table S11
(PSMs at 0.1% FDR) is the rows `level == psms`, `fdr == 0.001`, `set == expected`,
`baseline == Oktoberfest original (no predictions)`, `rescoring == Oktoberfest`
(`experiments/04r_rescoring/scripts/results_tables.py`, section 5).

| column | meaning |
|---|---|
| `strategy` | the model whose predictions rescore: `base` (base model), `initial-<init>` (extended model before training), `<init>` (after fine-tuning all weights), `new-tokens-best-fit` (after training only the new embedding); `<init>`: `best-fit`, `mean`, `random` |
| `shared`, `gained`, `lost` | identifications in both, only after rescoring, only in the baseline |
| `baseline_n`, `rescored_n` | identifications of the baseline and after rescoring |
| `gain_pct` | `100 * (rescored_n - baseline_n) / baseline_n`, percent |
| `sa_median_data` | the model's median SA on the pool's PTM-carrying target PSMs at 1% FDR of the search without predictions (the same PSMs for every model of a pool and analyzer) |
| `n_sa_psms` | PSMs that median is over |
| `sa_median_train`, `sa_median_train_before`, `sa_gain_train`, `n_train` | the matching experiment-3 model on its group's test spectra: its median SA, the median SA before fine-tuning, their difference, and the group's training spectra; for `initial-*` rows the model is the one before training (difference 0); empty where there is no such model |

## `04r_rescoring/meta_20pools.tsv`: the same on 20 pools

The columns and rows of `04r_rescoring/meta.tsv`, with the two dimethylarginine pools (`Rmod_Dimethyl_asymm`,
`Rmod_Dimethyl_symm`) merged into one, `Rmod_Dimethyl` (dimethyl-R): they carry the same token `R[UNIMOD:36]` and were
rescored with one model, so the paper reports 20 pools, one per fine-tuned model (manuscript v2.8,
`exchange/request_main_v2.8_pools_replay.md`, D1). Nothing was rescored or trained again:

| column | how the two pools are merged |
|---|---|
| `shared`, `gained`, `lost`, `baseline_n`, `rescored_n` | summed; each pool keeps its own search and its own Percolator run |
| `gain_pct` | recomputed from the summed counts |
| `sa_median_data` | the median over the PSMs of **both** pools, not the mean of the two medians (`merge_pools.py sa`, on the server; each pool's own median was checked against the stored `spectral_angle.tsv`) |
| `n_sa_psms` | summed |
| `sa_median_train`, `sa_median_train_before`, `sa_gain_train`, `n_train` | one model for both pools, so the value is carried unchanged (checked equal) |

The other 19 pools' rows are the rows of `meta.tsv`, unchanged. The 21-pool table stays and is not superseded.
