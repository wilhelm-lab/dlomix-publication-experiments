"""Where Prosit-2020 rows go between the Hub splits and experiment 1's processed datasets.

    python tools/prosit_row_counts.py      # on the server, from the repository root; CPU only

For CID and HCD, per split: the rows on the Hub (at the commit experiment 1's config.json pins), the rows
the raw-file exclusion removes (TMT, combPTM: docs/decisions.md), and the rows left after dlomix's
processing (config.json, data.rows), and the tokens (terminal and modified residues) of the excluded and
the kept rows. Then whether the Koina predictions (KOINA_DIR) cover each test split row by row: same raw
file, scan, peptide, charge and labels, and a prediction on every row. Writes reports/prosit_row_counts.md.
"""

import json
import os


def load_env(path=".env"):
    """KEY=VALUE lines of .env into the environment; variables already set win."""
    if os.path.exists(path):
        for line in open(path):
            key, sep, value = line.strip().partition("=")
            if sep and not key.startswith("#"):
                os.environ.setdefault(key.strip(), value.strip().strip("'\""))


load_env()  # HF_HOME, HF_TOKEN, KOINA_DIR
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
from datasets import load_dataset  # noqa: E402

KOINA = {"cid": "koina_preds_cid.parquet", "hcd": "koina_preds_hcd_ce_updated.parquet"}  # as experiment 1

TOKEN = r"(\[[^\]]*\]-|-\[[^\]]*\]|[A-Z]\[[^\]]*\])"  # terminal tokens and modified residues
EXCLUDE = ["TMT", "combPTM"]  # experiment 1's CONFIG, data.exclude_raw_files
lines = ["# Prosit-2020 rows: Hub, exclusion, processing", "",
         "`tools/prosit_row_counts.py`. Processed rows: each run's `config.json` (`data.rows`).", "",
         "| data | split | Hub | raw file TMT | raw file combPTM | excluded | after exclusion | processed | "
         "lost in processing | tokens excluded | tokens kept |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|"]
for name in ("cid", "hcd"):
    cfg = json.load(open(f"runs/01_base_models/{name}/config.json"))
    (repo, sha), = cfg["data"]["sources"].items()
    ds = load_dataset(repo, revision=sha, columns=["raw_file", "modified_sequence"])
    for split in ("train", "val", "test"):
        frame = ds[split].to_pandas()
        files = frame.raw_file
        hits = {p: files.str.contains(p, regex=False) for p in EXCLUDE}
        excluded = int((hits["TMT"] | hits["combPTM"]).sum())
        kept, processed = len(files) - excluded, cfg["data"]["rows"][split]
        out = hits["TMT"] | hits["combPTM"]
        tokens = [", ".join(f"`{t}`" for t in sorted(set(frame.modified_sequence[rows].str.findall(TOKEN).explode().dropna())))
                  for rows in (out, ~out)]
        lines.append(f"| {name} | {split} | {len(files):,} | {int(hits['TMT'].sum()):,} | "
                     f"{int(hits['combPTM'].sum()):,} | {100 * excluded / len(files):.2f}% | {kept:,} | "
                     f"{processed:,} | {kept - processed:,} | {tokens[0]} | {tokens[1]} |")
        print(lines[-1], flush=True)
lines += ["", "## Koina predictions against the test splits", "",
          "| data | test rows | Koina rows | same raw file, scan, peptide, charge, labels | of them in TMT pools | "
          "rows without a prediction |", "|---|---:|---:|---:|---:|---:|"]
for name, file in KOINA.items():
    cfg = json.load(open(f"runs/01_base_models/{name}/config.json"))
    (repo, sha), = cfg["data"]["sources"].items()
    hub = load_dataset(repo, revision=sha, split="test", columns=[
        "raw_file", "scan_number", "modified_sequence", "precursor_charge_onehot", "intensities_raw"]).to_pandas()
    k = pq.read_table(os.path.join(os.environ["KOINA_DIR"], file), columns=[
        "raw_file", "scan_number", "peptide_sequences", "precursor_charges", "intensities_raw", "koina_preds"]).to_pandas()
    n = min(len(hub), len(k))
    hub, k = hub.iloc[:n], k.iloc[:n]
    same = ((hub.raw_file.to_numpy() == k.raw_file.to_numpy()) & (hub.scan_number.to_numpy() == k.scan_number.to_numpy())
            & (hub.modified_sequence.str.replace(r"^\[\]-|-\[\]$", "", regex=True).to_numpy() == k.peptide_sequences.to_numpy())
            & (np.array([int(np.argmax(o)) + 1 for o in hub.precursor_charge_onehot]) == k.precursor_charges.to_numpy().astype(int))
            & np.array([np.allclose(a, b) for a, b in zip(hub.intensities_raw, k.intensities_raw)]))
    empty = np.array([p is None or len(p) == 0 or max(p) <= 0 for p in k.koina_preds])
    tmt = hub.raw_file.str.contains("TMT").to_numpy()
    lines.append(f"| {name} | {len(hub):,} | {len(k):,} | {int(same.sum()):,} | {int(same[tmt].sum()):,} of "
                 f"{int(tmt.sum()):,} | {int(empty.sum()):,} |")
    print(lines[-1], flush=True)
lines += ["", f"Pinned commits: see `runs/01_base_models/{{cid,hcd}}/config.json` (`data.sources`)."]
open("reports/prosit_row_counts.md", "w").write("\n".join(lines) + "\n")
