"""The replay table (Table S7, Figure 3 C): one row per replay run and per plain run (ratio 0:1) of the same cell.

    python tools/replay_results.py [--out reports/replay/results.csv]

Reads, from the repository root, the replay runs `runs/02_finetune_<data>-replay<old>to<new>/best-fit/<cell>/` of
`experiments/02_finetune.py --replay R`, the plain run of each cell (PLAIN; checked against each replay run's
`config.json`, `start_from`), and their forgetting scores
`reports/forgetting/<run folder>.csv` (`tools/score_forgetting.py`). Columns (`reports/results/README.md`):

    data, K, ratio      the dataset, labelled peptides (or `all`), old : new spectra (0:1 = no replay)
    n_fit, n_replay     new and old training spectra
    sa                  median SA on the dataset's test split (metrics.json, sa_median)
    forget              the drop in median SA on the forgetting set (the forgetting file's sa_median_drop)
    best, epochs, steps the selected rate's best epoch, epochs run, optimizer steps to the best epoch

Rows in the stored order: DATASETS, then K (100, 500, all), then RATIOS. Values as stored: integers, and floats in
their shortest round-trip form (Python's repr), as pandas writes them.
"""

import argparse
import csv
import json
from pathlib import Path

DATASETS = ["pyroglu-e", "ogalnac", "oglcnac", "cit-noq", "pyroglu-q", "phospho"]  # the order of the replay report
CELLS = ["p100", "p500", "nall"]
# the plain run (0:1) of each cell: the peptide axis for K = 100 and 500, experiment 2 for "all"; a row also where no
# replay run exists (phospho, "all")
PLAIN = {"p100": "runs/02_finetune_{data}-peptide-axis/best-fit", "p500": "runs/02_finetune_{data}-peptide-axis/best-fit",
         "nall": "runs/02_finetune_{data}/best-fit"}
RATIOS = {"0:1": None, "1:8": "1to8", "1:4": "1to4", "1:2": "1to2", "1:1": "1to1", "2:1": "2to1"}
COLUMNS = ["data", "K", "ratio", "n_fit", "n_replay", "sa", "forget", "best", "epochs", "steps"]


def forgetting(run_folder, model):
    """sa_median_drop of one model in reports/forgetting/<run folder>.csv."""
    with open(f"reports/forgetting/{run_folder}.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["model"] == model]
    assert len(rows) == 1, (run_folder, model, len(rows))
    return float(rows[0]["sa_median_drop"])


def row(data, cell, ratio, cell_dir, n_replay=None):
    m = json.loads((cell_dir / "metrics.json").read_text())
    fit = m["grid"][m["selected"]]
    model = f"{cell_dir}/{m['selected']}/pipeline/model.keras"
    n_fit = m.get("n_fit", m["n_train"] - m["n_val"])
    return {"data": data, "K": "all" if cell == "nall" else cell[1:], "ratio": ratio, "n_fit": n_fit,
            "n_replay": (m.get("n_replay") or 0) if n_replay is None else n_replay, "sa": repr(m["sa_median"]),
            "forget": repr(forgetting(cell_dir.parts[1], model)), "best": fit["best_epoch"], "epochs": fit["epochs"],
            "steps": fit["best_step"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="reports/replay/results.csv")
    out = ap.parse_args().out
    rows = []
    for data in DATASETS:
        for cell in CELLS:
            runs = {r: Path(f"runs/02_finetune_{data}-replay{s}/best-fit/{cell}") for r, s in RATIOS.items() if s}
            runs = {r: d for r, d in runs.items() if (d / "metrics.json").exists()}
            plain = Path(PLAIN[cell].format(data=data)) / cell
            if not (plain / "metrics.json").exists():
                continue
            starts = {json.loads((d / "config.json").read_text())["start_from"] for d in runs.values()}
            assert starts <= {str(plain.parent)}, (data, cell, starts)  # every replay run starts from the plain run
            rows.append(row(data, cell, "0:1", plain, n_replay=0))
            for r, d in runs.items():
                rows.append(row(data, cell, r, d))
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows ({sum(r['ratio'] != '0:1' for r in rows)} replay runs)")


if __name__ == "__main__":
    main()
