"""Per PTM 'base' model: the base intensity model with its vocabulary expanded by the PTM token, the new token's
embedding a copy of the unmodified residue's (e.g. K[UNIMOD:1] <- K); no fine-tuning.

Built from the mean-initialized initial.keras of 03_finetune_ptms (base weights everywhere, vocabulary already
expanded) by overwriting the new token's embedding row with the residue's row; the other weights are unchanged.
writes <out>/initial_models/base/<site>_UNIMOD_<id>/pipeline/ (InferencePipeline, with the mean run's preprocessor)

usage: python make_base_models.py --out rescoring [--groups K_UNIMOD_3,...]
"""
import argparse
import os
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
import keras  # noqa: E402
from dlomix.pipelines.predictor import InferencePipeline  # noqa: E402

RUNS = Path(__file__).resolve().parents[3] / "runs" / "03_finetune_ptms" / "mean"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="the rerun's output root (rescoring/)")
    ap.add_argument("--runs", default=str(RUNS), help="experiment 3's mean runs")
    ap.add_argument("--groups", default=None, help="comma-separated groups (default: all in --runs)")
    a = ap.parse_args()
    groups = a.groups.split(",") if a.groups else sorted(p.name for p in Path(a.runs).iterdir() if p.is_dir())
    for name in groups:
        run = Path(a.runs) / name
        preprocessor = InferencePipeline.load(str(run / "pipeline")).preprocessor
        model = keras.models.load_model(run / "initial.keras")
        site, uid = name.split("_UNIMOD_")
        token = f"{site}[UNIMOD:{uid}]"
        alphabet = model.alphabet
        emb = [layer for layer in model.layers if isinstance(layer, keras.layers.Embedding)]
        assert len(emb) == 1, [layer.name for layer in model.layers]
        w = emb[0].get_weights()[0].copy()
        w[alphabet[token]] = w[alphabet[site]]
        emb[0].set_weights([w])
        out = Path(a.out) / "initial_models" / "base" / name / "pipeline"
        InferencePipeline(model, preprocessor).save(str(out), overwrite=True)
        InferencePipeline.load(str(out))
        print(name, token, "<-", site, "row", alphabet[token], "<-", alphabet[site])


if __name__ == "__main__":
    main()
