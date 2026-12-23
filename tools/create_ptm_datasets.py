"""Create modification datasets from prospect-ptms-ms2, like prospect-cit-ms2: phospho, pyro-glu, HexNAc.

    python tools/create_ptm_datasets.py               # dry run: filter and report, no upload
    python tools/create_ptm_datasets.py --rehearsal   # the same on one shard per split (minutes)
    python tools/create_ptm_datasets.py --push        # create the private repos, push, then verify
    python tools/create_ptm_datasets.py --verify      # verify the Hub against the upstream filter
    python tools/create_ptm_datasets.py --datasets pyroglu-e pyroglu-q --push   # the two forms apart
    python tools/create_ptm_datasets.py --datasets ogalnac oglcnac --push       # HexNAc by sugar

Source: the default config (train/val/test) of Wilhelmlab/prospect-ptms-ms2 at a pinned commit.
A spectrum goes to the dataset of modification M when M is the only modification of its peptide
besides the base model's known C[UNIMOD:4] and M[UNIMOD:35], and its raw file is not a TMT or
combPTM pool (decision 1). The pyro-glu dataset holds both forms, from E (UNIMOD 27) and from Q (28),
each its own token; both sit on the first residue, so no peptide carries the two. HexNAc (UNIMOD 43) is
two modifications with one UNIMOD id, O-GalNAc and O-GlcNAc: ogalnac and oglcnac split it by the sugar
named in the raw file (RAW_FILE; the package disagrees for 75 train spectra, docs/data.md), and the two
together are exactly hexnac's rows (checked). The splits stay as upstream (they are peptide-disjoint), rows keep the
upstream order and every column, unchanged. prospect-cit-ms2 was made differently, from the
citrullination raw files: 44% of it is peptides without citrulline (docs/data.md).

Writes reports/ptm_datasets.md. --verify checks on the Hub, for each dataset: the schema, the row
count per split, a hash of every column in row order against the upstream filter, that every row
satisfies the rule, and that no peptide is in two splits. Needs the upstream data locally (3.7 GB of
parquet, in HF_HOME), so run it where that fits.
"""

import argparse
import hashlib
import json
import os
import re
import sys
from collections import Counter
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
from datasets import load_dataset  # noqa: E402
from huggingface_hub import DatasetCard, HfApi  # noqa: E402

UPSTREAM, REVISION = "Wilhelmlab/prospect-ptms-ms2", "87e258bf6cd6649db1a86f704376ee5d92a5f293"
DATASETS = {  # name -> (Hub repo, description, UNIMOD ids)
    "phospho": ("Wilhelmlab/prospect-phospho-ms2", "phosphorylation", {"21"}),
    "pyroglu": ("Wilhelmlab/prospect-pyroglu-ms2", "pyro-glutamate, from E (Glu->pyro-Glu) and from Q (Gln->pyro-Glu)",
                {"27", "28"}),
    "hexnac": ("Wilhelmlab/prospect-hexnac-ms2", "HexNAc (O-GalNAc pools)", {"43"}),
    # the two pyro-glu forms apart, built only on request (--datasets)
    "pyroglu-e": ("Wilhelmlab/prospect-pyroglu-e-ms2", "pyro-glutamate from E (Glu->pyro-Glu)", {"27"}),
    "pyroglu-q": ("Wilhelmlab/prospect-pyroglu-q-ms2", "pyro-glutamate from Q (Gln->pyro-Glu)", {"28"}),
    # HexNAc by sugar, built only on request (--datasets): the raw file names it (RAW_FILE)
    "ogalnac": ("Wilhelmlab/prospect-ogalnac-ms2", "O-GalNAc (HexNAc, O-GalNAc raw files)", {"43"}),
    "oglcnac": ("Wilhelmlab/prospect-oglcnac-ms2", "O-GlcNAc (HexNAc, O-GlcNAc raw files)", {"43"}),
}
RAW_FILE = {"ogalnac": "OGalNAc", "oglcnac": "OGlcNAc"}  # dataset -> what its raw files must contain
DEFAULT = ["phospho", "pyroglu", "hexnac"]
TARGET_IDS = set().union(*(ids for _, _, ids in DATASETS.values()))
KNOWN = {"4", "35"}  # carbamidomethyl C, oxidised M: in the base model's alphabet
EXCLUDE_RAW_FILES = ("TMT", "combPTM")  # docs/decisions.md, decision 1
SPLITS = ("train", "val", "test")
SEQ = "modified_sequence"
REPORT = Path("reports/ptm_datasets.md")
API = HfApi()


def target(batch):
    """A spectrum's only target modification (UNIMOD id), or "" when it qualifies for no dataset."""
    out = []
    for seq, raw in zip(batch[SEQ], batch["raw_file"]):
        ids = set(re.findall(r"\[UNIMOD:(\d+)\]", seq))
        mods = ids & TARGET_IDS
        keep = len(mods) == 1 and ids - mods <= KNOWN and not any(p in raw for p in EXCLUDE_RAW_FILES)
        out.append(mods.pop() if keep else "")
    return {"_target": out}


def selected(t, targets, raw_files):
    """Whether each spectrum belongs to dataset t: its target modification, and for ogalnac/oglcnac the sugar
    in its raw file."""
    return [x in DATASETS[t][2] and RAW_FILE.get(t, "") in raw for x, raw in zip(targets, raw_files)]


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


def build(rehearsal, names):
    """The filtered datasets, {unimod id: DatasetDict}, from the pinned upstream commit."""
    files = {s: f"data/{s}-00000-*.parquet" for s in SPLITS} if rehearsal else None
    up = load_dataset(UPSTREAM, revision=REVISION, data_files=files,
                      verification_mode="no_checks" if rehearsal else None)
    tagged = up.map(target, batched=True, num_proc=min(16, os.cpu_count()), desc="assigning modifications")
    out = {t: tagged.filter(lambda b: selected(t, b["_target"], b["raw_file"]), batched=True,
                            num_proc=min(16, os.cpu_count()), desc=t).remove_columns("_target")
           for t in names}
    if set(RAW_FILE) <= set(names):  # the two sugars together: exactly hexnac's rows
        for s in SPLITS:
            hexnac = [i for i, x in enumerate(tagged[s]["_target"]) if x == "43"]
            raws = tagged[s].select(hexnac)["raw_file"]
            sugars = [[r for r in RAW_FILE.values() if r in raw] for raw in raws]
            if any(len(x) != 1 for x in sugars) or sum(len(out[t][s]) for t in RAW_FILE) != len(hexnac):
                sys.exit(f"{s}: the HexNAc spectra do not split into exactly one of {list(RAW_FILE.values())}")
    return out, up


def describe(t, dd):
    stats = {"splits": {}, "sites": Counter(), "methods": Counter()}
    peptides = {}
    for s in SPLITS:
        seqs = dd[s][SEQ]
        peptides[s] = set(seqs)
        stats["splits"][s] = {"spectra": len(seqs), "peptides": len(peptides[s])}
        ids = "|".join(DATASETS[t][2])
        stats["sites"].update(m for q in seqs for m in re.findall(rf"[A-Z]?\[UNIMOD:(?:{ids})\]", q))
        stats["methods"].update(dd[s]["method_nbr"])
    stats["peptides_in_two_splits"] = sum(len(peptides[a] & peptides[b])
                                          for a, b in (("train", "val"), ("train", "test"), ("val", "test")))
    return stats, peptides


def card(t, stats, holdout_overlap):
    repo, name, ids = DATASETS[t]
    tokens = " or ".join(f"`[UNIMOD:{i}]`" for i in sorted(ids, key=int))
    rows = "\n".join(f"| {s} | {v['spectra']:,} | {v['peptides']:,} |" for s, v in stats["splits"].items())
    sites = ", ".join(f"`{token}` {n:,}" for token, n in stats["sites"].most_common())
    methods = ", ".join(f"{'CID' if m == 1 else 'HCD'} {n:,}" for m, n in sorted(stats["methods"].items()))
    return f"""# PROSPECT {name} - Fragment Ion Intensity Prediction (MS2)

Spectra of peptides carrying {tokens} ({name}), taken from
[{UPSTREAM}](https://huggingface.co/datasets/{UPSTREAM}) (default config, commit `{REVISION[:8]}`), for
fine-tuning fragment ion intensity models on this modification.

## Selection

A spectrum is included when {tokens} is the only modification of its peptide besides
carbamidomethylated cysteine (`C[UNIMOD:4]`) and oxidised methionine (`M[UNIMOD:35]`), and its raw file is
not a TMT or combPTM pool{f", and its raw file is an {RAW_FILE[t]} pool (the sugar named by the raw file, which the package column contradicts for a few spectra)" if t in RAW_FILE else ""}. The train, val and test splits are the upstream ones (peptide-disjoint); rows keep
the upstream order and all columns unchanged.

| split | spectra | peptides |
|---|---|---|
{rows}

- Modified sites (token: count): {sites}
- Fragmentation (`method_nbr`, 1 = CID, 2 = HCD): {methods}
- Peptides in two splits: {stats['peptides_in_two_splits']}
- Identical peptides in the upstream `holdout` config: {holdout_overlap}

Created with `tools/create_ptm_datasets.py` (dlomix-rehearsal). Sources, annotation and references: see the
upstream dataset card.
"""


def verify(t, expected, upstream_schema):
    repo = DATASETS[t][0]
    sha = API.dataset_info(repo).sha
    hub = load_dataset(repo, revision=sha)
    problems = []
    peptides = {}
    for s in SPLITS:
        got = hub[s].data.table
        want = expected[s].flatten_indices().data.table  # a filtered Dataset keeps the full table below
        if not got.schema.remove_metadata().equals(upstream_schema):
            problems.append(f"{s}: schema differs from upstream")
        if got.num_rows != want.num_rows:
            problems.append(f"{s}: {got.num_rows:,} rows, expected {want.num_rows:,}")
            continue
        for c in want.column_names:
            if column_hash(got.column(c)) != column_hash(want.column(c)):
                problems.append(f"{s}: column {c} differs (values or row order)")
        raw_files = got.column("raw_file").to_pylist()
        rule = selected(t, target({SEQ: got.column(SEQ).to_pylist(), "raw_file": raw_files})["_target"], raw_files)
        if not all(rule):
            problems.append(f"{s}: {rule.count(False)} rows break the selection rule")
        peptides[s] = set(got.column(SEQ).to_pylist())
    overlap = sum(len(peptides.get(a, set()) & peptides.get(b, set()))
                  for a, b in (("train", "val"), ("train", "test"), ("val", "test")))
    if overlap:
        problems.append(f"{overlap} peptides in two splits")
    print(f"{repo} @ {sha[:8]}: " + ("verified: rows, row order, every column, rule, splits" if not problems
                                       else "VERIFY FAILED\n  - " + "\n  - ".join(problems)))
    return not problems


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--push", action="store_true", help="create the private repos and push, then verify")
    args.add_argument("--verify", action="store_true", help="verify the Hub datasets against the upstream filter")
    args.add_argument("--rehearsal", action="store_true", help="one shard per split; never pushes")
    args.add_argument("--datasets", nargs="+", choices=list(DATASETS), default=DEFAULT)
    args = args.parse_args()
    if args.rehearsal and (args.push or args.verify):
        sys.exit("--rehearsal only reports")

    datasets, upstream = build(args.rehearsal, args.datasets)
    report = REPORT if args.datasets == DEFAULT else REPORT.with_name(f"ptm_datasets_{'_'.join(args.datasets)}.md")
    upstream_schema = upstream["train"].data.table.schema.remove_metadata()
    holdout = set(load_dataset(UPSTREAM, "holdout", split="test", revision=REVISION)[SEQ])

    if args.verify:
        sys.exit(0 if all([verify(t, datasets[t], upstream_schema) for t in datasets]) else 1)  # check all

    lines = [f"# Modification datasets from {UPSTREAM}", "",
             f"Made by `tools/create_ptm_datasets.py` on {datetime.now(timezone.utc):%Y-%m-%d}, from commit "
             f"`{REVISION[:8]}`{' (rehearsal: one shard per split)' if args.rehearsal else ''}.", ""]
    for t, dd in datasets.items():
        stats, peptides = describe(t, dd)
        overlap = len(set().union(*peptides.values()) & holdout)
        repo = DATASETS[t][0]
        print(f"\n{repo}: " + ", ".join(f"{s} {v['spectra']:,} spectra / {v['peptides']:,} peptides"
                                        for s, v in stats["splits"].items()))
        print(f"  sites {dict(stats['sites'].most_common())}, methods {dict(stats['methods'])}, "
              f"peptides in two splits {stats['peptides_in_two_splits']}, identical in the holdout {overlap}")
        text = card(t, stats, overlap)
        lines += [f"## {repo}", "", text.split("## Selection", 1)[1].split("Created with")[0].strip(), ""]
        if args.push:
            API.create_repo(repo, repo_type="dataset", private=True, exist_ok=True)
            dd.push_to_hub(repo, private=True,
                           commit_message=f"{t} spectra from {UPSTREAM}@{REVISION[:8]}")
            readme = DatasetCard.load(repo, repo_type="dataset")
            readme.data.license = "cc-by-4.0"
            readme.data.tags = ["proteomics", "mass-spectrometry", "fragment-ion-intensity"]
            readme.text = text
            readme.push_to_hub(repo, repo_type="dataset", commit_message="dataset card")
            print(f"  pushed (private): https://huggingface.co/datasets/{repo}")
    if not args.rehearsal:
        report.write_text("\n".join(lines))
        print(f"\nreport: {report}")
    if args.push:
        sys.exit(0 if all([verify(t, datasets[t], upstream_schema) for t in datasets]) else 1)  # check all
    print("\ndry run; pass --push to create the private repos" if not args.rehearsal else "")


if __name__ == "__main__":
    main()
