"""Dataset cards of the nine datasets the DLOmix paper cites (WP23 step 4, exchange/request_artifacts_wp23.md).

    python tools/dataset_cards.py            # recompute, check, write artifacts_stage/dataset_cards/*.md
    python tools/dataset_cards.py --apply    # commit each README.md to main (README only, nothing else)

Run from the repository root on the server. Only README.md is committed: the data files and the cited commits stay
as they are (a card commit moves main, not the pinned commit). The YAML header of each card is kept.

Numbers: Prosit 2020 from reports/dataset_table_counts.csv (tools/dataset_table_counts.py) and docs/data.md;
PTM groups from the card's own table (tools/create_ptm_groups.py), reports/fix_holdout_ptms.md and docs/data.md;
the seven PROSPECT-derived datasets recomputed here from the Hub at the pinned commit (spectra, distinct modified
sequences, CID / HCD per split; citrullination also the rows the experiments use) and checked against
docs/data.md and reports/dataset_table_counts.csv, which this tool stops on if they differ.
"""
import argparse, json, os, re
from pathlib import Path

import pandas as pd

for line in Path(".env").read_text().splitlines() if Path(".env").exists() else []:
    k, _, v = line.strip().partition("=")
    if k in ("HF_TOKEN", "HF_HOME") and v and k not in os.environ:
        os.environ[k] = v.strip().strip("'\"")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "-1")
from datasets import load_dataset  # noqa: E402
from huggingface_hub import HfApi, hf_hub_download  # noqa: E402

OUT = Path("artifacts_stage/dataset_cards")
PINS = {"Prosit-2020-HCD": "24036b50e4b87ee408c1135b91fd800d614fa3c3",
        "Prosit-2020-CID": "d67c4c466fe649300c8561dcaabbb71970e483fe",
        "prospect-cit-ms2": "e4beccd30ab8aa386f12aecf4ff1464826f958ae",
        "prospect-phospho-ms2": "fbb89b6bb265e392b31374743fe0eda15b5ce8a2",
        "prospect-pyroglu-e-ms2": "026d1add7ed96dd27c20d30143917f6becd1f84a",
        "prospect-pyroglu-q-ms2": "61a5582f48d750652055789c3d72db713916987f",
        "prospect-ogalnac-ms2": "eb3d69d5071f3e1d7e628098e8b0544a1139f2a1",
        "prospect-oglcnac-ms2": "12ec59b98356c5e4e0430ad23332b7676357ca3a",
        "prospect-ptm-groups-ms2": "a542643ab074b2868d8466646339d080dccaae8a"}
# docs/data.md, "Modification datasets": spectra per split, peptides per split, CID / HCD (all splits)
DATA_MD = {"prospect-phospho-ms2": ((874327, 250856, 125236), (41224, 11851, 5911), (337522, 912897)),
           "prospect-pyroglu-e-ms2": ((29115, 8215, 3305), (989, 283, 125), (10297, 30338)),
           "prospect-pyroglu-q-ms2": ((204442, 62925, 27679), (4573, 1411, 647), (75757, 219289)),
           "prospect-ogalnac-ms2": ((75576, 22226, 10477), (2110, 627, 303), (21429, 86850)),
           "prospect-oglcnac-ms2": ((12620, 3847, 1369), (390, 130, 46), (3742, 14094))}
UPSTREAM = "[`Wilhelmlab/prospect-ptms-ms2`](https://huggingface.co/datasets/Wilhelmlab/prospect-ptms-ms2)"
PAPER = "Used in the DLOmix paper; the experiments read this dataset at commit"


def fmt(n):
    return f"{n:,}"


def split_counts(repo, commit):
    rows = []
    for split in ("train", "val", "test"):
        d = load_dataset(repo, revision=commit, split=split).select_columns(["modified_sequence", "method_nbr", "raw_file"])
        t = d.to_pandas()
        rows.append({"split": split, "spectra": len(t), "peptides": t.modified_sequence.nunique(),
                     "CID": int((t.method_nbr == 1).sum()), "HCD": int((t.method_nbr == 2).sum()), "table": t})
    return rows


def table(rows, cols=("split", "spectra", "peptides", "CID", "HCD")):
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" + "---:|" * (len(cols) - 1)]
    for r in rows:
        out.append("| " + " | ".join(fmt(r[c]) if isinstance(r[c], int) else str(r[c]) for c in cols) + " |")
    return "\n".join(out)


def card_parts(name):
    text = Path(hf_hub_download(f"Wilhelmlab/{name}", "README.md", repo_type="dataset")).read_text()
    m = re.match(r"^---\n.*?\n---\n", text, re.S)
    return (m.group(0) if m else ""), text[m.end() if m else 0:].strip()


def prosit(name, method):
    counts = pd.read_csv("reports/dataset_table_counts.csv")
    c = counts[counts.source.str.startswith(f"Wilhelmlab/{name}@")]
    rows = [{"split": r.split, "spectra": int(r.spectra), "peptides": int(r["modified_sequences"]),
             "CID": int(r.CID), "HCD": int(r.HCD)} for _, r in c.iterrows()]
    assert len(rows) == 3
    note = ""
    if method == "CID":
        note = ("\n- One modified sequence is in both the validation and the test split: `[]-EGHVYWTDDEVWAIR-[]` "
                "(1 validation and 10 test spectra, all from the pool `TUM_second_addon_34`). No other pair of splits "
                "shares a sequence. Left as it is.")
    else:
        note = "\n- No modified sequence is in two splits."
    return f"""# Prosit 2020 {method} - Fragment Ion Intensity Prediction (MS2)

{method} spectra of synthetic peptides from ProteomeTools, the {method} training data of Prosit 2020 intensity
models, in DLOmix's format: `modified_sequence` (`[N-term]-SEQUENCE-[C-term]`, UNIMOD notation), `intensities_raw`
(174 values; -1 for ions that cannot exist), `precursor_charge_onehot`, `collision_energy_aligned_normed`,
`method_nbr` (1 = CID, 2 = HCD), `raw_file`, `scan_number`.

## Statistics (commit `{PINS[name]}`)

"Peptides": distinct `modified_sequence` values (another site or an oxidized methionine is another peptide).

{table(rows)}
{note}
- Peptides are 7 to 30 residues long; tokens: the 20 residues, `C[UNIMOD:4]`, `M[UNIMOD:35]`, and the termini.

{PAPER} `{PINS[name][:8]}` (base models; the model-size experiment; the forgetting set and replay pool of
[`Wilhelmlab/dlomix-finetuning-subsets`](https://huggingface.co/datasets/Wilhelmlab/dlomix-finetuning-subsets)).
Counts by `tools/dataset_table_counts.py` of the paper's code repository.
"""


def cit():
    from dlomix.data import find_new_tokens
    from dlomix.pipelines import InferencePipeline
    from huggingface_hub import snapshot_download
    base = dict(InferencePipeline.from_pretrained("Wilhelmlab/dlomix-prosit-intensity-combined", revision="v0.4.0")
                .model.alphabet)
    rows = split_counts("Wilhelmlab/prospect-cit-ms2", PINS["prospect-cit-ms2"])
    used = []
    for r in rows:
        t = r["table"]
        t = t[~t.raw_file.str.contains("TMT|combPTM")]
        t = t[~t.modified_sequence.str.contains(r"Q\[UNIMOD:28\]", regex=True)]
        t = t[[bool(find_new_tokens([s], base)) for s in t.modified_sequence]]
        used.append({"split": r["split"], "spectra": len(t), "peptides": t.modified_sequence.nunique(),
                     "CID": int((t.method_nbr == 1).sum()), "HCD": int((t.method_nbr == 2).sum())})
    ref = pd.read_csv("reports/dataset_table_counts.csv")
    ref = ref[ref.source.str.startswith("Wilhelmlab/prospect-cit-ms2@")]
    for u, (_, r) in zip(used, ref.iterrows()):
        assert (u["spectra"], u["peptides"], u["CID"], u["HCD"]) == (r.spectra, r["modified_sequences"], r.CID, r.HCD), (u, r.to_dict())
    assert [r["spectra"] for r in rows] == [85666, 23074, 11881]  # docs/data.md
    cit_spectra = [int(r["table"].modified_sequence.str.contains(r"R\[UNIMOD:7\]", regex=True).sum()) for r in rows]
    for r in rows:
        r.pop("table")
    return f"""# PROSPECT citrullination - Fragment Ion Intensity Prediction (MS2)

Spectra from the citrullination raw files of PROSPECT (synthetic peptides of ProteomeTools), in DLOmix's format:
`modified_sequence` (`[N-term]-SEQUENCE-[C-term]`, UNIMOD notation), `intensities_raw`, `precursor_charge_onehot`,
`collision_energy_aligned_normed`, `method_nbr` (1 = CID, 2 = HCD), `raw_file`, `scan_number`, `package`. The
dataset holds every spectrum of those raw files, so part of it carries no citrulline (`R[UNIMOD:7]`): spectra with
citrulline per split {' / '.join(fmt(n) for n in cit_spectra)} (train / val / test).

## Statistics (commit `{PINS['prospect-cit-ms2']}`)

All rows. "Peptides": distinct `modified_sequence` values.

{table(rows)}

## The rows the DLOmix paper's experiments use

The fine-tuning experiments keep the spectra whose peptide carries a token the base model has not seen (unknown to
a model trained on Prosit 2020: here `R[UNIMOD:7]` and the acetylated N-terminus `[UNIMOD:1]-`) and remove the
spectra of peptides that carry pyro-glutamate from glutamine (`Q[UNIMOD:28]`), which leaves:

{table(used)}

(No raw file of this dataset is a TMT or combPTM pool.) {PAPER} `{PINS['prospect-cit-ms2'][:8]}`; it calls these
rows `cit-noq`. Recomputed by `tools/dataset_cards.py` of the paper's code repository; equal to
`reports/dataset_table_counts.md` there.
"""


def modification(name):
    header, body = card_parts(name)
    rows = split_counts(f"Wilhelmlab/{name}", PINS[name])
    spectra, peptides, (cid, hcd) = DATA_MD[name]
    assert tuple(r["spectra"] for r in rows) == spectra and tuple(r["peptides"] for r in rows) == peptides
    assert (sum(r["CID"] for r in rows), sum(r["HCD"] for r in rows)) == (cid, hcd)
    for r in rows:
        r.pop("table")
    body = body.replace("Created with `tools/create_ptm_datasets.py` (dlomix-rehearsal).",
                        "Created with `tools/create_ptm_datasets.py` of the DLOmix paper's code repository.")
    extra = f"""

## Statistics (commit `{PINS[name]}`)

"Peptides": distinct `modified_sequence` values.

{table(rows)}

## Origin

PROSPECT PTMs (synthetic peptides of ProteomeTools with modifications), from its DLOmix-format release
{UPSTREAM}, default config, commit `87e258bf` (that config is byte-identical at `68f263aa`). {PAPER}
`{PINS[name][:8]}` (the data-size experiment: only spectra with a token the base model has not seen; the validation
split is not used, each draw brings its own). Counts recomputed by `tools/dataset_cards.py`; equal to
`docs/data.md` of the code repository.
"""
    return header, body + extra


def ptm_groups():
    header, body = card_parts("prospect-ptm-groups-ms2")
    body = body.replace('load_dataset("omsh/prospect-ptm-groups-ms2", "R_UNIMOD_36")',
                        'load_dataset("Wilhelmlab/prospect-ptm-groups-ms2", "R_UNIMOD_36", revision="a542643a")')
    body = body.replace("Created with `tools/create_ptm_groups.py` (dlomix-rehearsal).",
                        "Created with `tools/create_ptm_groups.py` of the DLOmix paper's code repository.")
    assert "omsh/" not in body, "omsh/ left in the card"
    return header, body + f"""

## Two corrections of the source, and the two versions

The holdout of {UPSTREAM} was checked against the per-pool files it was built from (by raw file and scan) and
corrected on the Hub on 2026-10-10 (commit `87e258bf` -> `68f263aa`, `tools/fix_holdout_ptms.py`):

- **Biotin added:** none of the 5,935 `K[UNIMOD:3]` spectra of the pool `Kmod_Biotin` were in the holdout, only its
  1,969 unmodified ones; they were appended (783,150 -> 789,085 rows).
- **Glutaryl relabeled:** the 7,204 glutaryl spectra of the pool `Kmod_Glutaryl` were labeled `K[UNIMOD:121]` (GG);
  they were replaced, in the pool's place, by the pool's `K[UNIMOD:1848]` rows.

Commit `2d5b8897` of this dataset holds 20 groups from the uncorrected holdout (the Glutaryl pool left out); commit
`a542643a` (2026-10-11) the 22 groups above from the corrected one, with biotin (5,935 spectra, 230 peptides) and
glutaryl (7,204, 233) new; the other 20 groups are identical in both, row for row.

## Use in the DLOmix paper

{PAPER} `{PINS['prospect-ptm-groups-ms2'][:8]}`. The paper reports 20 of the 22 groups: phosphorylated serine and
threonine (`S_UNIMOD_21`, `T_UNIMOD_21`) are left out of its results. The models are in
[`Wilhelmlab/dlomix-prosit-intensity-finetuning-ptm-groups`](https://huggingface.co/Wilhelmlab/dlomix-prosit-intensity-finetuning-ptm-groups).
Sizes: the table above (`reports/ptm_groups.md` of the code repository); corrections: `reports/fix_holdout_ptms.md`.
"""


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--apply", action="store_true")
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    cards = {}
    for name, method in (("Prosit-2020-HCD", "HCD"), ("Prosit-2020-CID", "CID")):
        cards[name] = (card_parts(name)[0], prosit(name, method))
    cards["prospect-cit-ms2"] = (card_parts("prospect-cit-ms2")[0], cit())
    for name in DATA_MD:
        cards[name] = modification(name)
    cards["prospect-ptm-groups-ms2"] = ptm_groups()
    api, result = HfApi(), {}
    for name, (header, body) in cards.items():
        path = OUT / f"{name}.md"
        path.write_text(header + "\n" + body.strip() + "\n")
        print(f"{path}: {path.stat().st_size} bytes")
        if a.apply:
            repo = f"Wilhelmlab/{name}"
            before = api.dataset_info(repo).sha
            info = api.upload_file(path_or_fileobj=str(path), path_in_repo="README.md", repo_id=repo,
                                   repo_type="dataset", commit_message="Card: statistics, origin, use in the DLOmix paper")
            changed = [f.rfilename for f in api.dataset_info(repo, revision=info.oid).siblings]
            assert api.dataset_info(repo, revision=PINS[name]).sha == PINS[name]  # the cited commit still resolves
            result[repo] = {"before": before, "main": info.oid, "pinned": PINS[name], "files": len(changed)}
            print(result[repo])
    if a.apply:
        (OUT / "applied.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
