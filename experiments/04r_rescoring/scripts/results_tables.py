"""Experiment 4r: the numbers of the results text (results_rescoring.md), as Markdown tables, from the analysis outputs.

Sections as in the colleague's text: 1 identifications per model (totals, per analyzer), 2 median SA per model,
3 noise, 4 the SA-limit boxes (PSMs as in Figure 4d; peptides with the supplement's shared boxes) and the before-vs-after shares, 5 per-PTM PSMs at 0.1% FDR. Every gain is over
Oktoberfest original (no predictions), expected identifications. The new-token-only arm is listed with the others.

usage: python results_tables.py <meta dir> > tables.md
       (<meta dir>: rescoring/meta on the server, or its copy reports/figures/04r_rescoring)
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_rescoring_config import PTMS, UNIMOD  # noqa: E402

ORIG, OKT = "Oktoberfest original (no predictions)", "Oktoberfest"
ARMS = [("base", "Base (copy of AA)"), ("initial-best-fit", "Best-fit, before"), ("best-fit", "Best-fit, after"),
        ("new-tokens-best-fit", "New token only (best-fit)"), ("initial-mean", "Mean, before"), ("mean", "Mean, after"),
        ("initial-random", "Random, before"), ("random", "Random, after")]
COLS = [("psms", 0.01, "PSMs, 1% FDR"), ("psms", 0.001, "PSMs, 0.1% FDR"),
        ("peptides (>=2 PSMs)", 0.01, "Peptides ≥2 PSMs, 1% FDR"), ("peptides", 0.01, "Peptides, 1% FDR")]


def table(header, rows):
    return "\n".join(["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
                     + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows])


def label(ptm):
    site, name = PTMS[ptm][1], ptm.split("_", 1)[1].replace("_", " ")
    return f"{name} ({site}, UNIMOD:{UNIMOD[ptm]})"


def main(meta_dir):
    m = pd.concat([pd.read_csv(f"{meta_dir}/meta.tsv", sep="\t"), pd.read_csv(f"{meta_dir}/meta_min2psm.tsv", sep="\t")])
    m = m[(m["set"] == "expected") & (m["baseline"] == ORIG) & (m["rescoring"] == OKT)]
    tot = m.groupby(["level", "fdr", "strategy"])[["baseline_n", "rescored_n"]].sum()
    # the baseline has no predictions: the same for every arm of a search
    spread = m.groupby(["level", "fdr", "analyzer", "ptm"])["baseline_n"].nunique().max()
    print(f"<!-- baseline identical across arms: {spread == 1} -->\n")

    print("## 1. Identifications per model, OT + IT\n")
    rows = [["Oktoberfest original"] + [f"{tot.loc[(lv, f, 'best-fit'), 'baseline_n']:,}" for lv, f, _ in COLS]]
    for st, name in ARMS:
        cells = []
        for lv, f, _ in COLS:
            b, r = tot.loc[(lv, f, st)]
            cells.append(f"{r:,} ({100 * (r / b - 1):+.1f}%)")
        rows.append([name] + cells)
    print(table(["Model"] + [c for *_, c in COLS], rows), "\n")

    per = m.groupby(["analyzer", "level", "fdr", "strategy"])[["baseline_n", "rescored_n"]].sum()
    pc = [("OT", "psms", 0.01), ("IT", "psms", 0.01), ("OT", "psms", 0.001), ("IT", "psms", 0.001),
          ("OT", "peptides (>=2 PSMs)", 0.01), ("IT", "peptides (>=2 PSMs)", 0.01)]
    rows = [[name] + [f"{100 * (per.loc[(a, lv, f, st), 'rescored_n'] / per.loc[(a, lv, f, st), 'baseline_n'] - 1):+.1f}"
                      for a, lv, f in pc] for st, name in ARMS]
    print("Per analyzer, % change over Oktoberfest original:\n")
    print(table(["Model", "OT PSMs 1%", "IT PSMs 1%", "OT PSMs 0.1%", "IT PSMs 0.1%", "OT pep. ≥2 PSMs 1%",
                 "IT pep. ≥2 PSMs 1%"], rows), "\n")

    print("## 2. Median spectral angle on the modified PSMs (median over the 21 PTMs, range)\n")
    sa = pd.read_csv(f"{meta_dir}/spectral_angle.tsv", sep="\t")
    rows = []
    for st, name in ARMS:
        cells = []
        for a in ("OT", "IT"):
            v = sa[(sa["strategy"] == st) & (sa["analyzer"] == a)]["sa_median_data"]
            cells.append(f"{v.median():.2f} ({v.min():.2f}–{v.max():.2f})")
        rows.append([name] + cells)
    print(table(["Model", "OT", "IT"], rows), "\n")

    boxes = pd.read_csv(f"{meta_dir}/figure4_data/cd_boxes.csv")  # both levels, shared boxes (supplement)
    d = f"{meta_dir}/figure4_data/d_boxes.csv"  # PSMs with their own boxes, as Figure 4d shows them (since 2026-12-04)
    if os.path.exists(d):
        boxes = pd.concat([pd.read_csv(d), boxes[boxes["level"] != "psms"]])
    models = pd.read_csv(f"{meta_dir}/figure4_data/cd_models.csv")
    print("## 3. Noise (1% FDR)\n")
    print(table(["Level", "Noise (±)"], [[lv, f"{g['noise'].iloc[0]:g}"] for lv, g in boxes.groupby("level", sort=False)]), "\n")

    print("## 4. SA limit (OT and IT pooled, models before fine-tuning, 1% FDR)\n")
    for lv, g in boxes.groupby("level", sort=False):
        print(f"**{lv}: noise ±{g['noise'].iloc[0]:g}, SA limit {g['sa_limit'].iloc[0]:.2f}**\n")
        hdr = ["SA before fine-tuning"] + [f"**{b}**" if a else b for b, a in zip(g["box"], g["above_limit"])]
        print(table(hdr, [["Within noise"] + [f"{v:.0f}%" for v in g["within_noise_pct"]],
                          ["n (outliers)"] + [f"{n + o} ({o})" for n, o in zip(g["n"], g["n_outliers"])],
                          ["Median identifications gained (percentage points)"] + [f"{v:.2f}" for v in g["added_median"]],
                          ["Median ΔSA"] + [f"{v:+.2f}" for v in g["sa_gain_median"]]]), "\n")
    rows = []
    for lv, g in models.groupby("level", sort=False):
        up, lo = g[g["above_limit"]], g[~g["above_limit"]]
        rows.append([lv, f"{up['within_noise'].mean():.0%} of {len(up)}", f"{lo['within_noise'].mean():.0%} of {len(lo)}"])
    print("Before vs after (supplement), share within noise, outliers counted:\n")
    print(table(["Level", "Above the limit", "Below the limit"], rows), "\n")

    print("## 5. Per PTM, PSMs at 0.1% FDR: base / best-fit before / best-fit after / new token only\n")
    t = m[(m["level"] == "psms") & (m["fdr"] == 0.001)].set_index(["analyzer", "ptm", "strategy"])
    four = ["base", "initial-best-fit", "best-fit", "new-tokens-best-fit"]
    order = sorted(PTMS, key=lambda p: ("KPRY".index(PTMS[p][1]), p))
    rows = []
    for ptm in order:
        cells = [label(ptm)]
        for a in ("OT", "IT"):
            cells.append(" / ".join(f"{t.loc[(a, ptm, s), 'sa_median_data']:.2f}" for s in four))
            cells.append(" / ".join(f"{t.loc[(a, ptm, s), 'gain_pct']:+.1f}" for s in four))
        rows.append(cells)
    print(table(["PTM", "OT SA", "OT gain (%)", "IT SA", "IT gain (%)"], rows))


if __name__ == "__main__":
    main(sys.argv[1])
