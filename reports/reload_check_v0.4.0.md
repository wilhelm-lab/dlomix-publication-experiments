# Reload check: the stored bundles reproduce their stored test predictions (dlomix 0.4.0)

2026-12-08. Answer to `exchange/request_figure2_reload_v2.4.md` item 2 (queue row FIG2-v2.4-2). Inference only: nothing
was trained. Tool: `tools/reload_check.py`. Per-run results with environment and timings: `reports/reload_check/*.json`.
This table as CSV: `reports/reload_check_v0.4.0.csv`.

## What was done

- **Bundles.** `InferencePipeline.from_pretrained` loaded the three base models from the Hub at the tag `v0.4.0`:
  `Wilhelmlab/dlomix-prosit-intensity-cid` (commit `81e8745`), `-hcd` (`5b819ff`) and `-combined` (`44eacfc`). The tag is
  `main`'s commit in all three repos. For experiment 3 the check used one fine-tuned bundle, best-fit with all weights
  trained for citrullination (`R[UNIMOD:7]`, `runs/03_finetune_ptms/best-fit/R_UNIMOD_7/pipeline`). It was loaded with
  `InferencePipeline.load`. Experiment 3's bundles are not on the Hub; they are in the bucket under the same path.
- **Environment.**
  - Server: a new virtual environment with only `pip install "dlomix[tf-cuda]==0.4.0"` from PyPI. That installed
    TensorFlow 2.21.0, Keras 3.16.0, datasets 5.2.0 and huggingface_hub 2.6.0. The training environment had Keras
    3.15.1. The Hugging Face cache was new and empty (`HF_HOME`, 0 files at the first run) and `PROCESSED_DIR` was unset.
    Nothing of this repository was imported except the tool itself.
  - Mac: a second new environment, `pip install "dlomix[tf]==0.4.0"` (TensorFlow 2.19.1, CPU), with its own empty cache.
- **Inputs.** The raw test rows of the Hub split each run recorded (dataset and commit from its `config.json`), selected
  at the stored `position`s. `raw_file` and `scan_number` were checked equal. The bundle's own preprocessing encoded the
  sequences (`pipeline.predict` on the rows). The one column added by hand is `method_onehot` ([CID, HCD] from
  `method_nbr`), which the combined and fine-tuned bundles require and the Hub rows lack.
- **Scoring.** `dlomix.reports.score_intensity_predictions` ran on a test-only `FragmentIonIntensityDataset` built from
  the same rows with the bundle's settings. This is the post-processing and SA the run's `evaluate_intensity` applied.
- **Compared** with the run's `predictions.parquet`, row by row:
  - the largest absolute difference of a post-processed predicted intensity (all 174 entries of every spectrum);
  - the largest absolute difference of the SA per spectrum, and the number of spectra where it exceeds 1e-6;
  - the median SA, reloaded and stored;
  - `same_mask`: whether the -1 entries (ions that cannot exist) are the same.
- **Devices.**
  - GPU 0 of the server (GTX 1080) for the full test splits, plus the first 50,000 HCD rows.
  - CPU (all GPUs hidden) for the first 50,000 rows of each test split, in the stored order; the combined model per
    source. Experiment 3's 1,083 test spectra ran in full on both devices.
  - The Mac's CPU (Apple M1 Max) for the same sample.

## Result

Every reload reproduces the stored predictions to within single-precision rounding:
- the largest intensity difference is 1.6e-5 (on a base-peak scale of 1);
- the largest SA difference is 4.3e-6;
- the median SA is equal to six decimals in every row;
- the -1 masks are identical everywhere.

The Mac's column, with TensorFlow 2.19.1 on arm64, falls within the same bounds (at most 1.4e-5 and 4.1e-6).

The check also counted where the post-processed prediction is -1 (the ions dlomix's post-processing rules out by
peptide length and precursor charge) against where the measured label is -1. They agree in every entry of every row
checked (`entries_masks_differ` 0 in the CSV). So in these test splits, the masking against the measurement is the same
as the masking of the prediction (relevant to Figure 2C).

The GPU is closer to the stored values (at most 3.6e-6 and 1.5e-6) than the CPU (at most 1.6e-5 and 4.3e-6). The
experiment-3 bundle on the GPU reproduces exactly. On the same 50,000 HCD rows, the GPU differs from the stored values by
at most 1.0e-6 (intensity) and 2.0e-7 (SA), the server's CPU by 6.2e-6 and 2.1e-6.

Proposed sentence: *Reloading the published bundles from the Hub in a fresh environment (dlomix 0.4.0 from PyPI, empty
cache) and predicting from the raw test sequences reproduced the stored test predictions within 2 × 10⁻⁵ per fragment
intensity and 5 × 10⁻⁶ per spectral angle, on GPU and CPU; median spectral angles were identical to six decimals.*

## What a reader hits

1. **cuDNN.** A plain `pip install "dlomix[tf-cuda]==0.4.0"` pulls the newest cuDNN, 9.29.0.40. With it, every bundle
   fails on this GPU in the GRU (`Failed to call DoRnnForward`, cuDNN status 5003); an excerpt of the log is
   `reports/reload_check/cudnn-9.29-gpu-failure.txt`. The installed packages, with and without the pin, are in
   `reports/reload_check/pip-freeze-*.txt`. Pinning `nvidia-cudnn-cu12==9.3.0.75`, as this repository's
   `requirements.txt` does, fixes it. CPU is unaffected. This was seen on a GTX 1080 (driver 570); other GPUs were not
   tried. dlomix's `tf-cuda` extra does not pin cuDNN.
2. **Token.** The Hub repos are private: loading needs `HF_TOKEN` (or `token=`), nothing else. `from_pretrained(repo,
   revision="v0.4.0")` worked as documented.
3. **`method_onehot`.** The combined and fine-tuned bundles need `method_onehot`, which no Hub dataset holds. The model
   card lists it as a required column but does not say what it is: [CID, HCD], one-hot from `method_nbr` (1 = CID,
   2 = HCD).
4. **Post-processing.** `pipeline.predict` returns raw model output. To get the stored (Prosit-style) spectra, dlomix
   0.4.0 exports only `score_intensity_predictions`, which needs a `FragmentIonIntensityDataset` with labels.
   `normalize_intensity_predictions` exists in `dlomix.reports.postprocessing` but is not exported from
   `dlomix.reports`. A reader with sequences but no measured spectra has no exported function for it.
5. **File hashes.** The Hub's `model.keras` is not byte-identical to the run's `pipeline/model.keras`: `push_to_hub`
   saves the model again. So the SHA-256 that experiment 3's `config.json` records for its base (`61ceb6…`, the local
   file) differs from the Hub file's (`5df76e…`). The predictions are identical, so the weights are the same.
6. **Disk.** Scoring the full test splits filled the new cache with 36 GB of `datasets` processing files (the Hub
   parquet files themselves are 0.7 GB). Prediction alone needs far less.
7. **Warnings, harmless.** dlomix warns "Only a test split was provided" when a test-only dataset is built for scoring.

## Table

<!-- table -->

| bundle | split | device | host | rows | max_abs_intensity | max_abs_sa | rows_sa_over_1e-6 | median_sa_reloaded | median_sa_stored | same_mask |
|---|---|---|---|---|---|---|---|---|---|---|
| cid | Prosit-2020-CID | cpu | macbook-pro | 50,000 | 1.39e-05 | 3.42e-06 | 57 | 0.888513 | 0.888513 | True |
| cid | Prosit-2020-CID | cpu | gpu-server | 50,000 | 1.56e-05 | 4.26e-06 | 66 | 0.888513 | 0.888513 | True |
| cid | Prosit-2020-CID | gpu | gpu-server | 423,519 | 3.64e-06 | 1.54e-06 | 1 | 0.889372 | 0.889372 | True |
| hcd | Prosit-2020-HCD | cpu | macbook-pro | 50,000 | 7.81e-06 | 1.11e-06 | 4 | 0.918409 | 0.918409 | True |
| hcd | Prosit-2020-HCD | cpu | gpu-server | 50,000 | 6.17e-06 | 2.12e-06 | 5 | 0.918409 | 0.918409 | True |
| hcd | Prosit-2020-HCD | gpu | gpu-server | 50,000 | 1.01e-06 | 1.98e-07 | 0 | 0.918409 | 0.918409 | True |
| hcd | Prosit-2020-HCD | gpu | gpu-server | 1,419,705 | 3.43e-06 | 4.95e-07 | 0 | 0.918092 | 0.918092 | True |
| combined | Prosit-2020-CID | cpu | macbook-pro | 50,000 | 1.11e-05 | 4.05e-06 | 5 | 0.888912 | 0.888912 | True |
| combined | Prosit-2020-CID | cpu | gpu-server | 50,000 | 8.76e-06 | 3.05e-06 | 8 | 0.888912 | 0.888912 | True |
| combined | Prosit-2020-CID | gpu | gpu-server | 423,519 | 1.67e-06 | 4.05e-07 | 0 | 0.889598 | 0.889598 | True |
| combined | Prosit-2020-HCD | cpu | macbook-pro | 50,000 | 4.95e-06 | 1.06e-06 | 1 | 0.919180 | 0.919180 | True |
| combined | Prosit-2020-HCD | cpu | gpu-server | 50,000 | 6.26e-06 | 1.36e-06 | 1 | 0.919180 | 0.919180 | True |
| combined | Prosit-2020-HCD | gpu | gpu-server | 1,419,705 | 3.49e-06 | 5.38e-07 | 0 | 0.918917 | 0.918917 | True |
| e3 | prospect-ptm-groups-ms2/R_UNIMOD_7 | cpu | macbook-pro | 1,083 | 1.85e-06 | 3.72e-07 | 0 | 0.899092 | 0.899092 | True |
| e3 | prospect-ptm-groups-ms2/R_UNIMOD_7 | cpu | gpu-server | 1,083 | 1.25e-06 | 2.83e-07 | 0 | 0.899092 | 0.899092 | True |
| e3 | prospect-ptm-groups-ms2/R_UNIMOD_7 | gpu | gpu-server | 1,083 | 0.00e+00 | 0.00e+00 | 0 | 0.899092 | 0.899092 | True |
