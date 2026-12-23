"""Add the biotin spectra to the prospect-ptms-ms2 holdout and relabel glutaryl.

Checked against the per-pool parquet files the holdout was built from
(the folder given with ``--source``):

- ``Kmod_Biotin``: none of its 5,935 ``K[UNIMOD:3]`` spectra are in the holdout,
  only the pool's unmodified spectra. They are appended at the end.
- ``Kmod_Glutaryl``: its 7,204 glutaryl spectra are in the holdout as
  ``K[UNIMOD:121]`` (GlyGly). Those rows are removed and the parquet's
  ``K[UNIMOD:1848]`` rows take their place, as one block at the first removed row.
  The pool is one block of the holdout and the counts are equal, so only the pool's
  own rows move; every other row keeps its position.

Nothing else changes; the pools' unmodified rows stay as they are. The added rows
are the parquet rows as-is, restricted to the holdout's columns.

Usage (from the repository root):

    python tools/fix_holdout_ptms.py --source DIR           # dry run: snapshot, build, check locally
    python tools/fix_holdout_ptms.py --source DIR --push    # the same, then upload and verify the Hub
    python tools/fix_holdout_ptms.py --verify   # verify the Hub against the latest dry run

Every run stores under ``backups/<repo>/<commit>/``: the pre-state (``state.json``:
files with sha256, rows, schema, column hashes; a copy of the holdout parquet) and the
proposed holdout (``proposed/holdout/test.parquet``). The checks run on the proposed
table before any upload and, after ``--push``, the Hub's holdout must equal it row for
row. Report: ``reports/fix_holdout_ptms.md``. To undo a push, upload the backed-up
parquet files (``hf upload <repo> backups/<repo>/<commit>/holdout holdout
--repo-type dataset``) or revert that commit on the Hub.
"""

import hashlib
import json
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from datasets import Dataset
from datasets.table import InMemoryTable
from huggingface_hub import HfApi, hf_hub_download

REPO = "Wilhelmlab/prospect-ptms-ms2"
CONFIG, SPLIT, COLUMN = "holdout", "test", "modified_sequence"
SOURCE = None  # the per-pool parquet files of the 21 PTM pools: --source DIR
BIOTIN = {"file": "Kmod_Biotin.parquet", "token": "K[UNIMOD:3]", "rows": 5935}
GLUTARYL = {"file": "Kmod_Glutaryl.parquet", "token": "K[UNIMOD:1848]", "wrong": "K[UNIMOD:121]",
            "rows": 7204}
BACKUPS = Path("backups")
REPORT = Path("reports/fix_holdout_ptms.md")
CANONICAL_FORM = re.compile(r"^\[[^\]]*\]-.*-\[[^\]]*\]$")
API = HfApi()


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


def table_hashes(table):
    return {c: column_hash(table.column(c)) for c in table.column_names}


def file_sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def repo_files(revision=None):
    info = API.dataset_info(REPO, revision=revision, files_metadata=True)
    files = {
        s.rfilename: {"size": s.size, "sha256": s.lfs.sha256 if s.lfs else s.blob_id}
        for s in info.siblings
    }
    return info.sha, files


def holdout_table(revision):
    files = sorted(
        f
        for f in API.list_repo_files(REPO, repo_type="dataset", revision=revision)
        if f.startswith(f"{CONFIG}/{SPLIT}-")
    )
    paths = [hf_hub_download(REPO, f, repo_type="dataset", revision=revision) for f in files]
    return pa.concat_tables([pq.read_table(p) for p in paths]), dict(zip(files, paths))


def contains(table, token):
    return pc.match_substring(table.column(COLUMN), token)


def source_rows(spec, schema):
    """The parquet's rows carrying the token, in the holdout's columns and types."""
    table = pq.read_table(SOURCE / spec["file"], columns=schema.names)
    table = table.filter(contains(table, spec["token"])).select(schema.names)
    return table.cast(schema), sorted(set(table.column("raw_file").to_pylist()))


def keys(table):
    return set(zip(table.column("raw_file").to_pylist(), table.column("scan_number").to_pylist()))


def build(before):
    schema = before.schema
    biotin, biotin_raw = source_rows(BIOTIN, schema)
    glutaryl, glutaryl_raw = source_rows(GLUTARYL, schema)
    remove = pc.and_(pc.is_in(before.column("raw_file"), pa.array(glutaryl_raw)),
                     contains(before, GLUTARYL["wrong"]))
    removed_at = np.flatnonzero(remove.to_numpy(zero_copy_only=False))
    kept = before.filter(pc.invert(remove))
    first = int(removed_at[0])
    after = pa.concat_tables([kept.slice(0, first), glutaryl, kept.slice(first), biotin])
    plan = {
        "biotin": {"raw_files": biotin_raw, "added": biotin.num_rows},
        "glutaryl": {"raw_files": glutaryl_raw, "removed": len(removed_at),
                     "added": glutaryl.num_rows, "inserted_at": first,
                     "removed_rows_contiguous": bool(removed_at[-1] - removed_at[0] + 1
                                                     == len(removed_at))},
    }
    return after, kept, biotin, glutaryl, removed_at, plan


def token_counts(table, raw_files):
    in_pool = table.filter(pc.is_in(table.column("raw_file"), pa.array(raw_files)))
    counts = {}
    for s in in_pool.column(COLUMN).to_pylist():
        for t in re.findall(r"[A-Z]\[UNIMOD:\d+\]", s):
            counts[t] = counts.get(t, 0) + 1
    return {"rows": in_pool.num_rows, "tokens": dict(sorted(counts.items()))}


def check(before, after, kept, biotin, glutaryl, removed_at, plan):
    """Problems with the proposed table, empty when it is right."""
    problems = []
    g, b = plan["glutaryl"], plan["biotin"]
    if biotin.num_rows != BIOTIN["rows"]:
        problems.append(f"biotin rows {biotin.num_rows:,}, expected {BIOTIN['rows']:,}")
    if glutaryl.num_rows != GLUTARYL["rows"] or len(removed_at) != GLUTARYL["rows"]:
        problems.append(f"glutaryl: {len(removed_at):,} removed, {glutaryl.num_rows:,} added, "
                        f"expected {GLUTARYL['rows']:,}")
    if after.num_rows != before.num_rows - len(removed_at) + glutaryl.num_rows + biotin.num_rows:
        problems.append("row count does not add up")
    if after.schema != before.schema:
        problems.append(f"schema changed:\n{after.schema}\nwas\n{before.schema}")
    # the rows kept, in order, and the added rows exactly as the parquet's
    first, n = g["inserted_at"], glutaryl.num_rows
    parts = {
        "kept rows": (pa.concat_tables([after.slice(0, first),
                                        after.slice(first + n, kept.num_rows - first)]), kept),
        "glutaryl rows": (after.slice(first, n), glutaryl),
        "biotin rows": (after.slice(kept.num_rows + n), biotin),
    }
    for name, (got, want) in parts.items():
        if table_hashes(got) != table_hashes(want):
            problems.append(f"{name} differ from what they should be")
    # labels in the two pools
    if pc.sum(contains(after.filter(pc.is_in(after.column("raw_file"), pa.array(g["raw_files"]))),
                       GLUTARYL["wrong"])).as_py():
        problems.append(f"{GLUTARYL['wrong']} left in the glutaryl pool")
    for spec, pool in ((BIOTIN, b), (GLUTARYL, g)):
        n_token = pc.sum(contains(after, spec["token"])).as_py() or 0
        if n_token != spec["rows"]:
            problems.append(f"{spec['token']} in {n_token:,} rows, expected {spec['rows']:,}")
    # the added spectra are new to the holdout: no raw file + scan already there
    clash = (keys(biotin) | keys(glutaryl)) & keys(kept)
    if clash:
        problems.append(f"{len(clash)} added spectra already in the kept rows, e.g. {sorted(clash)[:3]}")
    added = biotin.column(COLUMN).to_pylist() + glutaryl.column(COLUMN).to_pylist()
    bad = [s for s in set(added) if not CANONICAL_FORM.match(s)]
    if bad:
        problems.append(f"{len(bad)} added sequences not [N-term]-SEQ-[C-term], e.g. {bad[:3]}")
    try:
        from dlomix.data import sequence_tokens
        for s in set(added):
            sequence_tokens(s)
    except ImportError:
        print("  (dlomix not installed: parsing the added sequences skipped)")
    except Exception as e:  # noqa: BLE001
        problems.append(f"dlomix cannot parse an added sequence: {e}")
    lengths = set(pc.list_value_length(after.column("intensities_raw")).to_pylist())
    if lengths != {174}:
        problems.append(f"intensities_raw lengths {lengths}")
    return problems


def run(push):
    sha, files = repo_files()
    folder = BACKUPS / REPO.replace("/", "__") / sha
    print(f"{REPO} @ {sha[:8]}")
    before, paths = holdout_table(sha)
    after, kept, biotin, glutaryl, removed_at, plan = build(before)
    g, b = plan["glutaryl"], plan["biotin"]
    pools = {"biotin": b["raw_files"], "glutaryl": g["raw_files"]}
    counts = {name: {"before": token_counts(before, raw), "after": token_counts(after, raw)}
              for name, raw in pools.items()}

    (folder / CONFIG).mkdir(parents=True, exist_ok=True)
    for name, path in paths.items():  # the pre-state is never overwritten, only reused
        if (folder / name).exists():
            assert file_sha256(folder / name) == file_sha256(path), f"backup {name} differs"
        else:
            shutil.copyfile(path, folder / name)  # not the cache's read-only mode
    proposed = folder / "proposed" / CONFIG / f"{SPLIT}.parquet"
    proposed.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(after, proposed)
    state = {
        "repo": REPO, "commit": sha, "taken_at": datetime.now(timezone.utc).isoformat(),
        "files": files,
        "sources": {s["file"]: file_sha256(SOURCE / s["file"]) for s in (BIOTIN, GLUTARYL)},
        "holdout": {"files": sorted(paths), "rows": before.num_rows,
                    "schema": str(before.schema.remove_metadata()),
                    "column_hashes": table_hashes(before)},
        "proposed": {"path": str(proposed), "rows": after.num_rows,
                     "column_hashes": table_hashes(after)},
        "plan": plan, "pools": counts,
    }
    (folder / "state.json").write_text(json.dumps(state, indent=2))
    (BACKUPS / REPO.replace("/", "__") / "latest").write_text(sha)

    print(f"  pre-state and proposed holdout in {folder}")
    print(f"  holdout/test: {before.num_rows:,} -> {after.num_rows:,} rows")
    print(f"  glutaryl: {g['removed']:,} {GLUTARYL['wrong']} rows removed, {g['added']:,} "
          f"{GLUTARYL['token']} rows inserted at row {g['inserted_at']:,} "
          f"(removed rows contiguous: {g['removed_rows_contiguous']})")
    print(f"  biotin: {b['added']:,} {BIOTIN['token']} rows appended")
    for name, c in counts.items():
        print(f"  {name} pool before: {c['before']}\n  {name} pool after:  {c['after']}")
    problems = check(before, after, kept, biotin, glutaryl, removed_at, plan)
    write_report(state, problems)
    if problems:
        print("  CHECK FAILED")
        for p in problems:
            print(f"  - {p}")
        sys.exit(1)
    print("  checks passed: kept rows unchanged and in order, added rows equal the parquet, "
          "labels right, no clashes")
    if not push:
        print(f"  dry run; report in {REPORT}; pass --push to upload")
        return
    # in memory: from_parquet's on-disk cache cannot be memory-mapped on this NFS
    Dataset(InMemoryTable(pq.read_table(proposed))).push_to_hub(
        REPO, config_name=CONFIG, split=SPLIT,
        commit_message=f"holdout: add {b['added']:,} biotin (K[UNIMOD:3]) spectra; relabel "
                       f"{g['added']:,} glutaryl spectra from K[UNIMOD:121] to K[UNIMOD:1848]",
    )
    print("  pushed; verifying")
    verify()


def verify():
    folder = BACKUPS / REPO.replace("/", "__")
    state = json.loads((folder / (folder / "latest").read_text() / "state.json").read_text())
    sha, files = repo_files()
    problems = []
    if sha == state["commit"]:
        problems.append("the Hub commit is the snapshot's (nothing pushed yet?)")
    for name, meta in state["files"].items():
        if name.startswith(f"{CONFIG}/") or name == "README.md":
            continue
        if files.get(name) != meta:
            problems.append(f"{name} changed or disappeared")
    extra = [n for n in files if n not in state["files"] and not n.startswith(f"{CONFIG}/")]
    if extra:
        problems.append(f"new files outside the holdout: {extra}")
    table, _ = holdout_table(sha)
    if table.num_rows != state["proposed"]["rows"]:
        problems.append(f"rows {table.num_rows:,} != {state['proposed']['rows']:,} proposed")
    if str(table.schema.remove_metadata()) != state["holdout"]["schema"]:
        problems.append(f"schema changed:\n{table.schema.remove_metadata()}")
    for c, digest in state["proposed"]["column_hashes"].items():
        if c not in table.column_names or column_hash(table.column(c)) != digest:
            problems.append(f"column {c} differs from the proposed table")
    if problems:
        print(f"{REPO} @ {sha[:8]}: VERIFY FAILED")
        for p in problems:
            print(f"  - {p}")
        sys.exit(1)
    print(f"{REPO} @ {sha[:8]}: verified: holdout equals the proposed table "
          f"({table.num_rows:,} rows), other configs untouched")


def write_report(state, problems):
    p, c = state["plan"], state["pools"]
    lines = [
        "# Holdout fix: biotin added, glutaryl relabelled",
        "",
        f"`tools/fix_holdout_ptms.py`, {state['taken_at'][:10]}, "
        f"`{REPO}` @ `{state['commit'][:8]}`, config `{CONFIG}`.",
        "",
        f"- Rows: {state['holdout']['rows']:,} -> {state['proposed']['rows']:,}.",
        f"- Glutaryl: {p['glutaryl']['removed']:,} `{GLUTARYL['wrong']}` rows removed, "
        f"{p['glutaryl']['added']:,} `{GLUTARYL['token']}` rows from `{GLUTARYL['file']}` "
        f"inserted at row {p['glutaryl']['inserted_at']:,} (removed rows contiguous: "
        f"{p['glutaryl']['removed_rows_contiguous']}).",
        f"- Biotin: {p['biotin']['added']:,} `{BIOTIN['token']}` rows from `{BIOTIN['file']}` "
        "appended.",
        f"- Sources (sha256): " + ", ".join(f"`{k}` `{v[:12]}`" for k, v in state["sources"].items()),
        "",
        "| pool | | rows | tokens |",
        "|---|---|---|---|",
    ]
    for name, ba in c.items():
        for when in ("before", "after"):
            t = ", ".join(f"`{k}` {v:,}" for k, v in ba[when]["tokens"].items())
            lines.append(f"| {name} | {when} | {ba[when]['rows']:,} | {t} |")
    lines += ["", "Checks: " + ("passed." if not problems else "FAILED:")]
    lines += [f"- {x}" for x in problems]
    REPORT.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    if "--source" in sys.argv[:-1]:
        SOURCE = Path(sys.argv[sys.argv.index("--source") + 1])
    if "--verify" in sys.argv:
        verify()
    else:
        if SOURCE is None:
            sys.exit("usage: python tools/fix_holdout_ptms.py --source DIR [--push]")
        run(push="--push" in sys.argv)
