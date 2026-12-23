"""Experiment 4r: the models before fine-tuning as inference pipelines, for the initial-* arms.

Each experiment-3 run keeps its starting model (initial.keras: the base model with the vocabulary extended by the
PTM token, its row set by the strategy) next to the fine-tuned pipeline/. This wraps initial.keras with that
pipeline's preprocessor through dlomix's public interface (InferencePipeline, which checks that model and
preprocessor agree) and saves a copy, no symlink, to <out>/initial_models/<strategy>/<group>/pipeline/. Each saved
pipeline is loaded back once. Replaces the colleague's hand-made symlinks (plan, 4R-I).

usage: python make_initial_models.py --out rescoring [--groups K_UNIMOD_3,...] [--strategies best-fit,mean,random]
"""
import argparse
import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""  # CPU only (experiment 4r)
import keras  # noqa: E402
from dlomix.pipelines.predictor import InferencePipeline  # noqa: E402

REPO = Path(__file__).resolve().parents[3]
RUNS = REPO / "runs" / "03_finetune_ptms"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="the rerun's output root (rescoring/)")
    ap.add_argument("--runs", default=str(RUNS), help="experiment 3's runs (all weights, 1e-4)")
    ap.add_argument("--strategies", default="best-fit,mean,random")
    ap.add_argument("--groups", default=None, help="comma-separated groups (default: all in --runs)")
    ap.add_argument("--force", action="store_true", help="rebuild existing pipelines")
    a = ap.parse_args()
    for strategy in a.strategies.split(","):
        runs = Path(a.runs) / strategy
        groups = a.groups.split(",") if a.groups else sorted(p.name for p in runs.iterdir() if p.is_dir())
        for group in groups:
            run, out = runs / group, Path(a.out) / "initial_models" / strategy / group / "pipeline"
            if (out / "model.keras").exists() and not a.force:
                print(f"{out}: exists")
                continue
            tuned = InferencePipeline.load(str(run / "pipeline"))
            InferencePipeline(keras.models.load_model(run / "initial.keras"), tuned.preprocessor).save(
                str(out), overwrite=True)
            InferencePipeline.load(str(out))
            print(f"{out}: from {run / 'initial.keras'}")


if __name__ == "__main__":
    main()
