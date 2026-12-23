"""Create the PTM-group dataset of experiment 3 from the prospect-ptms-ms2 holdout: one config per group.

    python tools/create_ptm_groups.py            # dry run: group, split and report, no upload
    python tools/create_ptm_groups.py --push     # create the private repo, push, then verify
    python tools/create_ptm_groups.py --verify   # verify the Hub against a fresh build

Source: the holdout config (test split) of Wilhelmlab/prospect-ptms-ms2 at a pinned commit, without the
TMT and combPTM pools (decision 1). A peptide joins the group of its single token
unseen by the base model (decision 13: residues, termini, C[UNIMOD:4], M[UNIMOD:35]); peptides with
nothing unseen are dropped, peptides with several unseen tokens would be set aside (none are). Each group
is split sequence-unique by dlomix, 70/10/20 by peptide, seed 42 (decision 15), and becomes one config
(named like experiment 3's run folders, e.g. R_UNIMOD_36) with train/val/test. Rows keep the holdout's
columns, unchanged and in holdout order, plus `holdout_position` (the row in the holdout).

Writes reports/ptm_groups.md. --verify checks on the Hub, for each config: the configs, the row count
and `holdout_position` per split, a hash of every column in row order against a fresh build, that every
row's only unseen token is the group's, and that no peptide is in two splits.
"""

import argparse
import hashlib
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path


def load_env(path=".env"):
    """KEY=VALUE lines of .env into the environment; variables already set win."""
    if os.path.exists(path):
        for line in open(path):
            key, sep, value = line.strip().partition("=")
            if sep and not key.startswith("#"):
                os.environ.setdefault(key.strip(), value.strip().strip("'\""))


load_env()  # HF_TOKEN (write access to Wilhelmlab), HF_HOME

import numpy as np  # noqa: E402
import pyarrow as pa  # noqa: E402
from datasets import Dataset, DatasetDict, Features, Value, get_dataset_config_names, load_dataset  # noqa: E402
from huggingface_hub import DatasetCard, HfApi  # noqa: E402

from dlomix.data.dataset_splitter import SplitConfig, create_splitter  # noqa: E402
from dlomix.data import sequence_tokens  # noqa: E402

UPSTREAM, REVISION = "Wilhelmlab/prospect-ptms-ms2", "68f263aadc410d84c30527f78000cbecd66428d6"  # biotin added, glutaryl relabelled (docs/data.md)
REPO = "Wilhelmlab/prospect-ptm-groups-ms2"  # private until reviewed, like the modification datasets
EXCLUDE_RAW_FILES = ("TMT", "combPTM")  # decision 1
KNOWN = {*"ACDEFGHIKLMNPQRSTVWY", "C[UNIMOD:4]", "M[UNIMOD:35]", "[]-", "-[]"}  # the combined base model's tokens
SPLIT = {"val_ratio": 0.1, "test_ratio": 0.2}
SEED, MIN_PEPTIDES = 42, 10
NAMES = {"1": "acetyl", "3": "biotin", "7": "citrullination", "21": "phospho", "34": "methyl", "35": "hydroxyproline",
         "36": "dimethyl", "37": "trimethyl", "58": "propionyl", "64": "succinyl", "121": "GG (ubiquitin remnant)",
         "122": "formyl", "354": "nitro", "747": "malonyl", "1289": "butyryl", "1363": "crotonyl",
         "1848": "glutaryl", "1849": "hydroxyisobutyryl"}
SEQ = "modified_sequence"
SPLITS = ("train", "val", "test")
REPORT = Path("reports/ptm_groups.md")
API = HfApi()


def new_tokens(sequence):
    return sorted(set(sequence_tokens(sequence)) - KNOWN)


def config_name(ptm):
    return re.sub(r"[^A-Za-z0-9]+", "_", ptm).strip("_")


def column_hash(column):
    """Hash of a column's values in row order, independent of chunking and buffers."""
    arr = column.combine_chunks() if isinstance(column, pa.ChunkedArray) else column
    h = hashlib.sha256()
    h.update(str(arr.null_count).encode())
    while pa.types.is_list(arr.type) or pa.types.is_large_list(arr.type):
        offsets = np.asarray(arr.offsets)
        h.update((offsets - offsets[0]).astype(np.int64).tobytes())
        arr = arr.flatten()
    if pa.types.is_string(arr.type) or pa.types.is_large_string(arr.type):
        h.update("\x00".join(arr.to_pylist()).encode())
    else:
        h.update(np.ascontiguousarray(arr.to_numpy(zero_copy_only=False)).tobytes())
    return h.hexdigest()


def build():
    """{ptm: DatasetDict} from the pinned holdout, largest group first, and the counts of what was dropped."""
    holdout = load_dataset(UPSTREAM, "holdout", split="test", revision=REVISION)
    df = holdout.add_column("holdout_position", np.arange(len(holdout))).to_pandas()
    counts = {"holdout": len(df)}
    df = df[~df["raw_file"].str.contains("|".join(EXCLUDE_RAW_FILES))]
    counts["after_exclusions"] = len(df)
    tokens = df[SEQ].map(new_tokens)
    counts["no_unseen_token"] = int((tokens.map(len) == 0).sum())
    counts["several_unseen_tokens"] = int((tokens.map(len) > 1).sum())
    df = df.assign(ptm=tokens.map(lambda u: u[0] if len(u) == 1 else None)).dropna(subset=["ptm"])
    features = Features({**holdout.features, "holdout_position": Value("int64")})  # pandas and the splitter make large strings
    splitter = create_splitter(SplitConfig(strategy="sequence_unique", sequence_column=SEQ, seed=SEED, **SPLIT))
    groups = {}
    for ptm in df["ptm"].value_counts().index:
        rows = df[df["ptm"] == ptm].drop(columns="ptm")
        if rows[SEQ].nunique() < MIN_PEPTIDES:
            print(f"{ptm}: fewer than {MIN_PEPTIDES} peptides, left out")
            continue
        splits = splitter.split(Dataset.from_pandas(rows, preserve_index=False))
        groups[ptm] = DatasetDict({s: splits[s].sort("holdout_position").flatten_indices().cast(features)
                                   for s in SPLITS})
    return groups, counts, holdout.features


def describe(ptm, dd):
    """Spectra, peptides and CID/HCD per split, and peptides in two splits."""
    peptides = {s: set(dd[s][SEQ]) for s in SPLITS}
    methods = np.concatenate([dd[s]["method_nbr"] for s in SPLITS])
    return {"splits": {s: {"spectra": len(dd[s]), "peptides": len(peptides[s])} for s in SPLITS},
            "cid": int((methods == 1).sum()), "hcd": int((methods == 2).sum()),
            "in_two_splits": sum(len(peptides[a] & peptides[b])
                                 for a, b in (("train", "val"), ("train", "test"), ("val", "test")))}


def table(stats):
    rows = []
    for ptm, st in stats.items():
        unimod = re.search(r"UNIMOD:(\d+)", ptm).group(1)
        sp = st["splits"]
        rows.append(f"| `{config_name(ptm)}` | `{ptm}` | {NAMES.get(unimod, '')} | "
                    + " | ".join(f"{sp[s]['spectra']:,}" for s in SPLITS) + " | "
                    + " / ".join(f"{sp[s]['peptides']}" for s in SPLITS) + f" | {st['cid']:,} / {st['hcd']:,} |")
    return ("| config | token | modification | train | val | test | peptides (train/val/test) | CID / HCD |\n"
            "|---|---|---|---|---|---|---|---|\n" + "\n".join(rows))


def card(stats, counts):
    return f"""# PROSPECT PTM groups - Fragment Ion Intensity Prediction (MS2)

The holdout of [{UPSTREAM}](https://huggingface.co/datasets/{UPSTREAM}) (config `holdout`, commit
`{REVISION[:8]}`), grouped by modification for fine-tuning fragment ion intensity models: one config per
modification, each with its own train, val and test split.

## Selection

Raw files of TMT and combPTM pools are left out. A spectrum belongs to the group of the one token its peptide carries that a base
model trained on Prosit-2020 does not know (the 20 residues, `C[UNIMOD:4]`, `M[UNIMOD:35]` and the
termini); peptides with no such token are left out ({counts['no_unseen_token']:,} spectra), peptides with
several would be ({counts['several_unseen_tokens']:,}). Each group is split by peptide (no peptide in two
splits) into 70/10/20% of its peptides with dlomix's `sequence_unique` splitter, seed {SEED}. Rows keep the
holdout's columns unchanged, in holdout order, plus `holdout_position` (the row in the holdout).

{table(stats)}

"Peptides" counts distinct modified sequences. `method_nbr`: 1 = CID, 2 = HCD.

Load one group: `load_dataset("{REPO}", "R_UNIMOD_36")`.

Created with `tools/create_ptm_groups.py` (dlomix-rehearsal). Sources, annotation and references: see the
upstream dataset card.
"""


def verify(groups, features):
    sha = API.dataset_info(REPO).sha
    problems = []
    configs = get_dataset_config_names(REPO, revision=sha)
    if sorted(configs) != sorted(config_name(p) for p in groups):
        problems.append(f"configs {sorted(configs)} differ from the build")
    want_schema = pa.schema([*features.arrow_schema, pa.field("holdout_position", pa.int64())])
    for ptm, want in groups.items():
        name = config_name(ptm)
        if name not in configs:
            continue
        hub = load_dataset(REPO, name, revision=sha)
        peptides = {}
        for s in SPLITS:
            got, exp = hub[s].data.table, want[s].data.table
            if not got.schema.remove_metadata().equals(want_schema):
                problems.append(f"{name}/{s}: schema differs")
            if got.num_rows != exp.num_rows:
                problems.append(f"{name}/{s}: {got.num_rows:,} rows, expected {exp.num_rows:,}")
                continue
            for c in exp.column_names:
                if column_hash(got.column(c)) != column_hash(exp.column(c)):
                    problems.append(f"{name}/{s}: column {c} differs (values or row order)")
            seqs = got.column(SEQ).to_pylist()
            if any(new_tokens(q) != [ptm] for q in set(seqs)):
                problems.append(f"{name}/{s}: rows whose only unseen token is not {ptm}")
            peptides[s] = set(seqs)
        if sum(len(peptides.get(a, set()) & peptides.get(b, set()))
               for a, b in (("train", "val"), ("train", "test"), ("val", "test"))):
            problems.append(f"{name}: peptides in two splits")
    print(f"{REPO} @ {sha[:8]}: " + (f"verified {len(groups)} configs: rows, row order, every column, rule, splits"
                                     if not problems else "VERIFY FAILED\n  - " + "\n  - ".join(problems)))
    return not problems


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--push", action="store_true", help="create the private repo and push, then verify")
    args.add_argument("--verify", action="store_true", help="verify the Hub dataset against a fresh build")
    args = args.parse_args()

    groups, counts, features = build()
    if args.verify:
        sys.exit(0 if verify(groups, features) else 1)

    stats = {ptm: describe(ptm, dd) for ptm, dd in groups.items()}
    if any(st["in_two_splits"] for st in stats.values()):
        sys.exit("a peptide is in two splits")
    print(f"{counts['holdout']:,} holdout spectra; {counts['after_exclusions']:,} after excluding "
          f"{list(EXCLUDE_RAW_FILES)}; no unseen token: {counts['no_unseen_token']:,}; several: "
          f"{counts['several_unseen_tokens']:,}\n")
    print(table(stats))
    text = card(stats, counts)
    REPORT.write_text(f"# PTM groups from {UPSTREAM} (holdout)\n\nMade by `tools/create_ptm_groups.py` on "
                      f"{datetime.now(timezone.utc):%Y-%m-%d}, from commit `{REVISION[:8]}`, for `{REPO}`.\n\n"
                      + text.split("## Selection", 1)[1].split("Load one group")[0].strip() + "\n")
    print(f"\nreport: {REPORT}")
    if not args.push:
        print("dry run; pass --push to create the private repo")
        return
    API.create_repo(REPO, repo_type="dataset", private=True, exist_ok=True)
    for ptm, dd in groups.items():
        dd.push_to_hub(REPO, config_name=config_name(ptm), private=True,
                       commit_message=f"{ptm} from {UPSTREAM}@{REVISION[:8]} (holdout)")
    readme = DatasetCard.load(REPO, repo_type="dataset")  # keeps the configs push_to_hub wrote
    readme.data.license = "cc-by-4.0"
    readme.data.tags = ["proteomics", "mass-spectrometry", "fragment-ion-intensity"]
    readme.text = text
    readme.push_to_hub(REPO, repo_type="dataset", commit_message="dataset card")
    print(f"pushed (private): https://huggingface.co/datasets/{REPO}")
    sys.exit(0 if verify(groups, features) else 1)


if __name__ == "__main__":
    main()
