"""Cells of the manuscript's datasets table (Table S3, v2.7) that docs/data.md did not have yet.

    python tools/dataset_table_counts.py      # on the server, from the repository root; CPU only

At the commits the runs pin, rows as the experiments read them:
- Prosit 2020 HCD and CID (experiment 1, every row of each Hub split, decision 24): spectra and distinct modified
  sequences per split (checked against the run's config.json), and modified sequences shared between splits.
- Citrullination, cit-noq (experiment 2): the rows with a token the base model has not seen, filtered as
  tools/compare_finetune_data.py and experiments/02_finetune.py do (checked against the run's config.json): spectra,
  distinct modified sequences per split (Hub splits train / val / test), CID and HCD spectra per split and summed.
"Distinct modified sequences" are distinct values of `modified_sequence`, as docs/data.md counts peptides: another
modification site or an oxidized M is another peptide. Writes reports/dataset_table_counts.md and .csv.
"""

import json
import os
import re
from pathlib import Path


def load_env(path=".env"):
    """KEY=VALUE lines of .env into the environment; variables already set win."""
    if os.path.exists(path):
        for line in open(path):
            key, sep, value = line.strip().partition("=")
            if sep and not key.startswith("#"):
                os.environ.setdefault(key.strip(), value.strip().strip("'\""))


load_env()  # HF_HOME, HF_TOKEN
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import pandas as pd  # noqa: E402
from datasets import load_dataset  # noqa: E402

SEQ = "modified_sequence"
SPLITS = ("train", "val", "test")
SEEN = {"C[UNIMOD:4]", "M[UNIMOD:35]"}  # the base alphabet's modified residues; termini []- and -[] are known
METHOD = {1: "CID", 2: "HCD"}  # method_nbr


def unseen(s):
    """The modifications the base model has not seen, as tools/compare_finetune_data.py's mods()."""
    found = re.findall(r"([A-Z]?)\[(UNIMOD:\d+)\](-?)", s)
    return [f"{a}[{m}]{t}" for a, m, t in found if f"{a}[{m}]" not in SEEN]


def frame(d):
    return d.select_columns([SEQ, "raw_file", "method_nbr"]).to_pandas()


rows, lines = [], ["# Datasets table: spectra, distinct modified sequences, CID / HCD", "",
                   "`tools/dataset_table_counts.py`, for the manuscript's Table S3 (v2.7, "
                   "`exchange/request_si_figures_v2.7.md` item 5). Distinct modified sequences: distinct "
                   "`modified_sequence` values, as `docs/data.md` counts peptides.", ""]

# Prosit 2020: every row of each Hub split (decision 24: no pool excluded in experiment 1)
for data in ("hcd", "cid"):
    cfg = json.loads(Path(f"runs/01_base_models/{data}/config.json").read_text())["data"]
    (repo, rev), = cfg["sources"].items()
    assert not cfg["exclude_raw_files"], f"{data}: experiment 1 reads every row (decision 24)"
    raw = load_dataset(repo, revision=rev)
    seqs = {}
    for s in SPLITS:
        df = frame(raw[s])
        assert len(df) == cfg["rows"][s], f"{data} {s}: {len(df)} rows, the run recorded {cfg['rows'][s]}"
        seqs[s] = set(df[SEQ])
        n = df["method_nbr"].map(METHOD).value_counts()
        rows.append({"dataset": f"Prosit 2020 {data.upper()}", "source": f"{repo}@{rev[:8]}", "split": s,
                     "spectra": len(df), "modified_sequences": len(seqs[s]), "CID": int(n.get("CID", 0)),
                     "HCD": int(n.get("HCD", 0))})
        print(rows[-1])
    shared = {f"{a}/{b}": len(seqs[a] & seqs[b]) for a, b in (("train", "val"), ("train", "test"), ("val", "test"))}
    rows[-1]["note"] = "modified sequences in two splits: " + ", ".join(f"{k} {v:,}" for k, v in shared.items())

# citrullination, cit-noq: experiment 2's rows (raw-file and token exclusions, a token the base model has not seen)
cfg = json.loads(Path("runs/02_finetune_cit-noq/mean/n1000/config.json").read_text())["data"]
(repo, rev), = cfg["source"].items()
raw = load_dataset(repo, revision=rev)
for s in SPLITS:
    df = frame(raw[s])
    df = df[~df["raw_file"].str.contains("|".join(cfg["exclude_raw_files"]))]
    df = df[[not set(cfg["exclude_tokens"]) & set(re.findall(r"[A-Z]?\[UNIMOD:\d+\]", q)) for q in df[SEQ]]]
    df = df[[bool(unseen(q)) for q in df[SEQ]]]
    want = cfg["rows"][s]["with_unseen_token"]
    assert len(df) == want, f"cit-noq {s}: {len(df)} rows, the runs recorded {want}"
    n = df["method_nbr"].map(METHOD).value_counts()
    assert n.sum() == len(df), f"cit-noq {s}: a method_nbr other than 1 or 2"
    rows.append({"dataset": "Citrullination (cit-noq, a token unknown to the base model)",
                 "source": f"{repo}@{rev[:8]}", "split": s, "spectra": len(df),
                 "modified_sequences": df[SEQ].nunique(), "CID": int(n.get("CID", 0)), "HCD": int(n.get("HCD", 0))})
    print(rows[-1])

t = pd.DataFrame(rows)
t.to_csv("reports/dataset_table_counts.csv", index=False)
lines += ["| dataset | source | split | spectra | distinct modified sequences | CID | HCD |",
          "|---|---|---|---:|---:|---:|---:|"]
lines += [f"| {r.dataset} | `{r.source}` | {r.split} | {r.spectra:,} | {r.modified_sequences:,} | {r.CID:,} | {r.HCD:,} |"
          for r in t.itertuples()]
lines += ["", "Summed over the three splits:", "", "| dataset | spectra | CID | HCD |", "|---|---:|---:|---:|"]
for d, g in t.groupby("dataset", sort=False):
    lines.append(f"| {d} | {g['spectra'].sum():,} | {g['CID'].sum():,} | {g['HCD'].sum():,} |")
lines += [""] + [f"- {r.dataset}: {r.note}" for r in t.itertuples() if isinstance(r.note, str)]
lines += ["", "Rows checked against `runs/01_base_models/{hcd,cid}/config.json` (`data.rows`) and "
          "`runs/02_finetune_cit-noq/mean/n1000/config.json` (`data.rows.*.with_unseen_token`); the splits are the "
          "Hub splits train / val / test."]
Path("reports/dataset_table_counts.md").write_text("\n".join(lines) + "\n")
print("reports/dataset_table_counts.md")
