"""Experiment 1D on HCD (decision 32): the four points of the scaled path against HCD Prosit, beside CID's.

    python tools/report_prosit_grid_hcd.py [runs/01d_prosit_grid_hcd] [--resamples 500]

Reads the HCD runs (as tools/plot_prosit_grid.py reads 1D's: metrics, configs, test predictions), CID's
reports/prosit_grid/runs.csv, experiment 1's HCD model and Koina. Intervals: 95%, of the paired difference in
median SA from HCD Prosit, resampling peptides (plot_prosit_grid.py's bootstrap, same seed). Applies the reading
fixed in docs/plan_experiment1d_hcd.md before the runs. Writes reports/prosit_grid/hcd.md and hcd.csv.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from plot_prosit_grid import NOISE, REFERENCE, bootstrap, load, spectra

POINTS = [  # (HCD run, CID run of runs.csv, name)
    (REFERENCE, REFERENCE, "Prosit"),
    ("e32_b128_g256_d256_p3", "e32_b128_g256_d256_p3_long", "½ widths"),
    ("e32_b64_g128_d128_p3", "e32_b64_g128_d128_p3_long", "¼ widths"),
    ("e32_b32_g64_d64_p3", "e32_b32_g64_d64_p3_long", "⅛ widths"),
]
SEED2 = REFERENCE + "_s2"


def main():
    args = argparse.ArgumentParser()
    args.add_argument("root", nargs="?", default="runs/01d_prosit_grid_hcd")
    args.add_argument("--resamples", type=int, default=500)
    args = args.parse_args()
    every = load(Path(args.root)).rename(columns={"sa_median_hcd": "sa"})
    missing = ({p[0] for p in POINTS} | {SEED2}) - set(every["name"])
    if missing:
        raise SystemExit(f"not finished: {sorted(missing)}")
    every = every.set_index("name")
    info, sa, koina = spectra(every.reset_index())
    ci = bootstrap(info, sa, args.resamples)
    ref = every.loc[REFERENCE, "sa"]
    cid = pd.read_csv("reports/prosit_grid/runs.csv").set_index("run")
    exp1 = json.loads(Path("runs/01_base_models/hcd/metrics.json").read_text())["sa_median_hcd"]

    rows = []
    for hcd_run, cid_run, name in POINTS:
        r, c = every.loc[hcd_run], cid.loc[cid_run]
        rows.append({"point": name, "configuration": c["configuration"], "weights": int(r["weights"]),
                     "hcd_run": hcd_run, "hcd_median_sa": r["sa"], "hcd_difference": r["sa"] - ref,
                     "hcd_ci_low": ci[hcd_run][0], "hcd_ci_high": ci[hcd_run][1], "hcd_epochs": int(r["epochs"]),
                     "hcd_best_epoch": int(r["best_epoch"]), "hcd_at_cap": bool(r["capped"]), "cid_run": cid_run,
                     "cid_median_sa": c["median SA"], "cid_difference": c["difference"], "cid_ci_low": c["CI low"],
                     "cid_ci_high": c["CI high"], "cid_at_cap": bool(c["at the cap"])})
    t = pd.DataFrame(rows)
    out = Path("reports/prosit_grid")
    t.to_csv(out / "hcd.csv", index=False)

    seed2 = every.loc[SEED2, "sa"]
    half, quarter, eighth = (t.set_index("point").loc[p, "hcd_difference"] for p in ("½ widths", "¼ widths", "⅛ widths"))
    rules = [(f"½ widths within ±{NOISE} of HCD Prosit", abs(half) <= NOISE, f"{half:+.4f}"),
             ("¼ and ⅛ widths both lose, ⅛ more than ¼", quarter < 0 and eighth < quarter,
              f"{quarter:+.4f}, {eighth:+.4f}")]
    holds = all(ok for _, ok, _ in rules)

    def ci_text(lo, hi):
        return "" if lo == hi == 0 else f"{lo:+.4f} to {hi:+.4f}"

    lines = ["# Experiment 1D on HCD: the scaled path (decision 32)", "",
             f"Reference: HCD Prosit trained with the grid's recipe (`{REFERENCE}`, seed 42), median SA {ref:.4f} on "
             f"the {len(info):,} HCD test spectra ({info['peptide'].max() + 1:,} peptides). HCD runs: at most 60 epochs "
             "(step-equivalent to CID's 200), seed 42. Δ: median SA minus the reference's, per source; 95% intervals "
             f"of the paired difference, {args.resamples} peptide resamples. †: stopped at the epoch cap.", "",
             "| point | configuration | weights | HCD median SA | HCD Δ | HCD 95% CI | HCD epochs (best) | CID Δ | CID 95% CI |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in t.itertuples():
        lines.append(f"| {r.point} | {r.configuration} | {r.weights / 1e6:.2f}M | {r.hcd_median_sa:.4f} | "
                     f"{r.hcd_difference:+.4f}{' †' if r.hcd_at_cap else ''} | {ci_text(r.hcd_ci_low, r.hcd_ci_high)} | "
                     f"{r.hcd_epochs} ({r.hcd_best_epoch}) | {r.cid_difference:+.4f}{' †' if r.cid_at_cap else ''} | "
                     f"{ci_text(r.cid_ci_low, r.cid_ci_high)} |")
    lines += ["", "Checks:", "",
              f"- HCD Prosit, seed 2: {seed2:.4f} ({every.loc[SEED2, 'epochs']} epochs, best "
              f"{every.loc[SEED2, 'best_epoch']}); the two seeds differ by {abs(seed2 - ref):.4f} (HCD's run-to-run "
              f"noise from one pair; CID's: {NOISE}).",
              f"- Experiment 1's HCD model (another recipe): {exp1:.4f}, {exp1 - ref:+.4f} from the reference.",
              f"- Koina (published Prosit 2020): {np.median(koina):.4f}, {np.median(koina) - ref:+.4f}.", "",
              "Reading, fixed before the runs (docs/plan_experiment1d_hcd.md):", ""]
    lines += [f"{i}. {text}: **{'yes' if ok else 'no'}** ({value})" for i, (text, ok, value) in enumerate(rules, 1)]
    lines += [f"3. The losses beside CID's (reported, not tested): ¼ widths {quarter:+.4f} (CID "
              f"{t.loc[2, 'cid_difference']:+.4f}), ⅛ widths {eighth:+.4f} (CID {t.loc[3, 'cid_difference']:+.4f}).",
              "", ("Both rules held." if holds else f"Rule 1 {'held' if rules[0][1] else 'missed'}, rule 2 "
                                                 f"{'held' if rules[1][1] else 'missed'}.")
              + " The reading, revised by OS after the result: the CID pattern holds on HCD, at a larger\n"
              "scale (docs/decisions.md, 32)."]
    (out / "hcd.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
