"""Experiment 4r's three supplementary figures with the manuscript's labels (v2.7, exchange/request_si_figures_v2.7.md
item 4): new files <name>b next to the old ones, which stay.

    python tools/relabel_figure4_supp.py [--meta reports/figures/04r_rescoring] [--out <the same folder>]

Draws each figure with experiments/04r_rescoring/scripts/figure4_main.py's own panel functions (that script is not
changed) from the tables it wrote (meta.tsv, meta_min2psm.tsv, spectral_angle.tsv, figure4_ids_vs_fdr_*.tsv, copied
to reports/ and the bucket), and stops unless the panel data it gets equal the stored figure4_data/*.csv. Then it
changes labels only:
    panel letters a, b -> A, B
    'within noise' -> 'within ±0.5 percentage points' (PSMs), 'within ±4 percentage points' (peptides); the scatter's
        legends move to the lower right (empty there), as the longer entries ran into points at the upper left
    the two approaches: 'fine-tuning all weights', 'training only the new embedding'
"""

import argparse
import io
import os
import re
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.text  # noqa: E402
import pandas as pd  # noqa: E402

SCRIPTS = Path(__file__).resolve().parent.parent / "experiments/04r_rescoring/scripts"
sys.path.insert(0, str(SCRIPTS))
import figure4 as f4  # noqa: E402
import figure4_main as fm  # noqa: E402
import sa_limit as sl  # noqa: E402
from make_rescoring_config import PTMS  # noqa: E402

NOISE = {"psms": 0.5, "peptides (>=2 PSMs)": 4.0}  # the manuscript's values (request item 4); checked against sa_limit
LETTERS = [("^a$", "A"), ("^b$", "B")]
ALL = "fine-tuning all weights"
NEW = "training only the new embedding"


def relabel(texts, rules):
    """Apply (regex, replacement) rules to the text objects; each rule must match at least once."""
    hits = [0] * len(rules)
    for t in texts:
        s = t.get_text()
        for i, (pat, rep) in enumerate(rules):
            s, n = re.subn(pat, rep, s)
            hits[i] += n
        t.set_text(s)
    missed = [r for r, h in zip(rules, hits) if not h]
    if missed:
        raise SystemExit(f"no label matched {missed}")


def texts(artist):
    return [t for t in artist.findobj(matplotlib.text.Text) if t.get_text()]


def check(new, stored, name, keys):
    """The panel data drawn now equal the stored figure4_data/<name>."""
    old = pd.read_csv(stored / name)
    new = pd.read_csv(io.StringIO(new.to_csv(index=False)))[old.columns]  # as stored: the same CSV round trip
    a, b = new.sort_values(keys).reset_index(drop=True), old.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b, check_dtype=False, rtol=1e-9)
    print(f"  {name}: {len(a)} rows equal")


def old_wording(fig, stem):
    left = [t.get_text() for t in texts(fig) if re.search(r"within noise|labelled|colour|new token only|"
                                                          r"fine-tuned\b|^[ab]$", t.get_text())]
    if left:
        raise SystemExit(f"{stem}: old wording left: {left}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", default="reports/figures/04r_rescoring", help="the rescoring's meta/ tables")
    ap.add_argument("--out", help="default: --meta")
    ap.add_argument("--tables", help="the tables the panels are drawn from; default --meta. For the 20-pool figures "
                                     "(request_main_v2.8_pools_replay.md): <meta>/20pools")
    ap.add_argument("--suffix", default="b", help="the new files' suffix: b (v2.7, 21 pools), c (v2.8, 20 pools)")
    ap.add_argument("--only", nargs="+", default=["scatter", "backup", "per-ptm"],
                    choices=["scatter", "backup", "per-ptm"], help="the 20-pool build is scatter and backup only")
    a = ap.parse_args()
    meta = Path(a.tables or a.meta).resolve()  # the panel data
    out = Path(a.out or a.meta)
    sfx = a.suffix
    stored = meta / "figure4_data"
    root = tempfile.mkdtemp()  # figure4_main reads <root>/meta/
    os.symlink(meta, f"{root}/meta")
    formats = ["pdf", "png"]

    res = sl.compute(root, fm.LEVELS)  # both levels, shared boxes; the noise is checked against the manuscript's
    check(pd.concat([r[2] for r in res]), stored, "cd_models.csv", ["level", "analyzer", "ptm", "strategy"])
    for level, *_, noise, _ in res:
        assert noise == NOISE[level], f"{level}: noise {noise}, the manuscript says {NOISE[level]}"
    noise = res[0][4]

    # scatter: gain before vs after fine-tuning, A PSMs, B peptides (figure4_main.main's last figure)
    if "scatter" in a.only:
        print(f"figure4_supp_scatter{sfx}")
        fig, axes = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw=dict(wspace=0.22))
        for ax, (level, title, s_, summary, nz, L), letter in zip(axes, res, "ab"):
            sl.panel_scatter(ax, s_, nz, L, title)
            fm.panel_letter(ax, letter)
            relabel(texts(ax.get_legend()), [(r"within noise$", f"within ±{nz:g} percentage points")])
            ax.get_legend().set_loc("lower right")  # style only: the longer entries ran into points at the upper left
        relabel(texts(fig), LETTERS + [(r"^Gain of best-fit after fine-tuning \(%\)$",
                                        f"Gain of best-fit after {ALL} (%)")])
        old_wording(fig, f"figure4_supp_scatter{sfx}")
        fm.save(fig, f"{out}/figure4_supp_scatter{sfx}", formats)

    # backup: training only the new embedding against fine-tuning all weights, 1% and 0.1% FDR
    if "backup" in a.only:
        print(f"figure4_backup_new_token_vs_all{sfx}")
        m = pd.read_csv(meta / "meta.tsv", sep="\t")
        fig, axes = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw=dict(wspace=0.25))
        t = pd.concat([fm.panel_new_token_vs_all(ax, m, fdr, noise) for ax, fdr in zip(axes, (fm.FDR, 0.001))])
        check(t, stored, "backup_new_token_vs_all.csv", ["fdr", "analyzer", "ptm"])
        for ax, letter in zip(axes, "ab"):
            fm.panel_letter(ax, letter)
        relabel(texts(fig), LETTERS + [
            (rf"within ±{noise:g}$", f"within ±{noise:g} percentage points"),
            (r"^Gain, best-fit, all weights fine-tuned \(%\)$", f"Gain, best-fit, {ALL} (%)"),
            (r"^Gain, best-fit, new token only \(%\)$", f"Gain, best-fit, {NEW} (%)")])
        old_wording(fig, f"figure4_backup_new_token_vs_all{sfx}")
        fm.save(fig, f"{out}/figure4_backup_new_token_vs_all{sfx}", formats)

    if "per-ptm" not in a.only:
        return

    # per PTM: identified PSMs against the q cutoff for every pool, with the new-embedding line (--new-tokens build)
    print(f"figure4_supp_per_ptm{sfx}")
    f4.STAGES.append(("new token only", "new-tokens-{st}", "rescore", fm.NEW_TOKENS_COLOR))
    fm.STAGE_NAMES["new token only"] = "New token only (best-fit)"
    ids = pd.read_csv(meta / "figure4_ids_vs_fdr_best-fit_new_tokens.tsv", sep="\t")
    sa = pd.read_csv(meta / "spectral_angle.tsv", sep="\t")
    order = sorted(PTMS, key=lambda p: ("KPRY".index(PTMS[p][1]), p))
    fig, axes = plt.subplots(7, 3, figsize=(13, 26), gridspec_kw=dict(hspace=0.55, wspace=0.32))
    rows = [fm.panel_example(ax, ids, sa, ptm, f"{ptm.split('_', 1)[1].replace('_', ' ')} ({PTMS[ptm][1]})",
                             "best-fit", small=True) for ax, ptm in zip(axes.flat, order)]
    check(pd.concat(rows), stored, "supp_per_ptm.csv", ["ptm", "line", "q"])
    relabel(texts(fig), [(r"^Best-fit, after fine-tuning \(SA", f"Best-fit, after {ALL} (SA"),
                         (r"^New token only \(best-fit\) \(SA", f"Best-fit, after {NEW} (SA")])
    old_wording(fig, f"figure4_supp_per_ptm{sfx}")
    fm.save(fig, f"{out}/figure4_supp_per_ptm{sfx}", formats)


if __name__ == "__main__":
    main()
