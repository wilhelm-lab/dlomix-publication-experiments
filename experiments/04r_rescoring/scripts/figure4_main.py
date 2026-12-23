"""Manuscript Figure 4 and its supplements, with the data behind every panel as CSV.
Main (OS, 2026-12-04): PSMs only, no pooled curve.
  a-c   identified PSMs vs the q-value cutoff for three PTMs (OT + IT summed), each a different case: Hydroxyproline
        (the base model is already good), Citrullination (copying the unmodified residue fails),
        Malonylation (fine-tuning is needed). Lines: Oktoberfest without predictions, the base model, best-fit before
        and after fine-tuning; each model's SA (OT / IT) in its legend.
  d     PSMs gained by fine-tuning per box of spectral angle before fine-tuning, OT and IT pooled, 1% FDR, with the SA
        limit above which fine-tuning no longer adds PSMs (sa_limit.py, 90% of a box within noise)
Version B (figure4_main_combined, OS, 2026-12-04): a the three PTMs in one panel, as the PSM gain over Oktoberfest
without predictions (%), b the boxes of d, c left free for another figure. Version C (figure4_main_combined_counts):
B with counts on version A's axes. All show q from 0.1% to 5%.
Backup (D2, 2026-12-08): figure4_backup_new_token_vs_all, new token only vs all weights per pool and analyzer.
Supplements: S-per-PTM, panels a-c for all 21 PTMs (built by the --new-tokens run, with its line); S-scatter, gain before vs after fine-tuning (PSMs, peptides with
>= 2 PSMs); the pooled curves stay as data (figure4_data/ab_identifications_vs_fdr.csv).
usage: python figure4_main.py <rescoring root> [--strategy best-fit] [--format pdf,png] [--new-tokens]
--new-tokens: a variant with the new-token-only arm (new-tokens-<strategy>) as one more line in a-c; d unchanged;
  writes figure4_main_new_tokens.<format> and its data, no supplement
needs <root>/meta/meta.tsv, meta_min2psm.tsv, spectral_angle.tsv; reads <root>/meta/figure4_ids_vs_fdr_<strategy>.tsv
if it has every stage, otherwise recomputes it (figure4.ids_vs_fdr, slow)
writes <root>/meta/figure4_main.<format>, figure4_supp_per_ptm.<format>, figure4_supp_scatter.<format> and
<root>/meta/figure4_data/*.csv
"""
import argparse
import os
import sys

import matplotlib
import matplotlib.text
import matplotlib.ticker

matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42  # TrueType: text stays editable in Illustrator
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figure4 as f4  # noqa: E402
import sa_limit as sl  # noqa: E402
from make_rescoring_config import PTMS  # noqa: E402
from figure4 import INK, MUTED, SURFACE, style  # noqa: E402

FDR = 0.01
LEVELS = [("psms", "PSMs Identification with Rescoring 1% FDR"),
          ("peptides (>=2 PSMs)", "Peptides Identification with Rescoring 1% FDR")]
A_TITLES = {"psms": "PSMs Identification vs FDR", "peptides (>=2 PSMs)": "Peptides Identification vs FDR"}
A_YLABEL = {"psms": "Identified PSMs", "peptides (>=2 PSMs)": "Identified peptides"}
STAGE_NAMES = {"Oktoberfest original (no predictions)": "Oktoberfest without predictions",
               "before fine-tuning": "Best-fit before fine-tuning",
               "fine-tuned": "Best-fit after fine-tuning",
               "base (copy of AA, reference)": "Base model"}
NEW_TOKENS_COLOR = "#8a4fd0"  # as in meta_analysis.STRAT_COLORS
Q_SHOWN = 0.001  # the curves of a-c start at 0.1% FDR (OS, 2026-12-04): below it they are few PSMs and steps
PTM_COLORS = {"Pmod_Hydroxyproline": "#2a78d6", "Rmod_Citrullin": "#e8890c", "Kmod_Malonyl": "#1baf7a"}  # version B
EXAMPLES = [("Pmod_Hydroxyproline", "Hydroxyproline (P)", "the base model is already good"),
            ("Rmod_Citrullin", "Citrullination (R)", "copying the unmodified residue fails"),
            ("Kmod_Malonyl", "Malonylation (K)", "fine-tuning is needed")]
EXAMPLE_NAMES = {"Oktoberfest original (no predictions)": "Without predictions", "base (copy of AA, reference)":
                 "Base model", "before fine-tuning": "Best-fit, before fine-tuning",
                 "fine-tuned": "Best-fit, after fine-tuning", "new token only": "New token only (best-fit)"}
STAGE_ARM = {"base (copy of AA, reference)": "base", "before fine-tuning": "initial-{st}", "fine-tuned": "{st}",
             "new token only": "new-tokens-{st}"}  # the arm whose SA a line shows (spectral_angle.tsv)


def ids_summed(ids):
    """Identifications per stage and q cutoff, summed over the PTM x analyzer combinations with every stage."""
    have = ids.groupby(["analyzer", "ptm"])["stage"].nunique()
    full = have[have == ids["stage"].nunique()].index
    t = ids.set_index(["analyzer", "ptm"]).loc[full].reset_index()
    t = t.groupby(["stage", "q"], as_index=False)[["psms", "peptides (>=2 PSMs)"]].sum()
    t["stage"] = t["stage"].map(STAGE_NAMES)
    t.insert(0, "n_ptm_x_analyzer", len(full))
    return t


def panel_ids(ax, t, level, letter):
    style(ax)
    colors = {STAGE_NAMES[label]: color for label, _, _, color in f4.STAGES}
    for name in STAGE_NAMES.values():
        u = t[t["stage"] == name]
        if len(u):
            ax.plot(u["q"], u[level], color=colors[name], linewidth=2, label=name,
                    linestyle="--" if name == "Base model" else "-")
    ax.set_xscale("log")
    ax.axvline(FDR, color=INK, linewidth=1.2, linestyle="--", zorder=1)
    ax.text(FDR, 0.45, f"{FDR:.0%} FDR ", transform=ax.get_xaxis_transform(), fontsize=8, color=INK, va="center",
            ha="right")
    ax.set_xlabel("q-value cutoff (FDR)", fontsize=11, color=MUTED)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.set_ylabel(A_YLABEL[level], fontsize=11, color=MUTED)
    ax.set_title(A_TITLES[level], fontsize=12.5, color=INK, loc="center", pad=30)
    panel_letter(ax, letter)
    ax.legend(frameon=True, facecolor=SURFACE, edgecolor="none", framealpha=1, fontsize=7.5, loc="lower right")


def ptm_curves(ids, ptm):
    """PSMs per stage and q cutoff for one PTM, OT + IT summed."""
    u = ids[(ids["ptm"] == ptm) & (ids["q"] >= Q_SHOWN)]
    return u.groupby(["stage", "q"], as_index=False)["psms"].sum()


def sa_of(sa, ptm, stage, strategy):
    """'OT / IT' median SA of the arm a stage shows, or None (no predictions)."""
    if stage not in STAGE_ARM:
        return None
    arm = STAGE_ARM[stage].format(st=strategy)
    v = sa[(sa["ptm"] == ptm) & (sa["strategy"] == arm)].set_index("analyzer")["sa_median_data"]
    return f"{v.get('OT', float('nan')):.2f} / {v.get('IT', float('nan')):.2f}"


def q_axis(ax, small=False):
    ax.set_xscale("log")
    ax.set_xlim(Q_SHOWN * 0.93, 0.05 * 1.07)
    ax.axvline(FDR, color=INK, linewidth=1 if small else 1.2, linestyle="--", zorder=1)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.001, 0.002, 0.005, 0.01, 0.02, 0.05]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.1%}".replace(".0%", "%")))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def panel_example(ax, ids, sa, ptm, title, strategy, small=False):
    """Identified PSMs vs q cutoff for one PTM (OT + IT), one line per stage, each model's SA in the legend."""
    style(ax)
    t = ptm_curves(ids, ptm)
    colors = {label: color for label, _, _, color in f4.STAGES}
    rows = []
    for stage, name in EXAMPLE_NAMES.items():
        u = t[t["stage"] == stage]
        if not len(u):
            continue
        s = sa_of(sa, ptm, stage, strategy)
        base = stage.startswith("base")  # dashed and on top: it can coincide with best-fit before (Hydroxyproline)
        ax.plot(u["q"], u["psms"], color=colors[stage], linewidth=1.4 if small else 2, linestyle="--" if base else "-",
                zorder=4 if base else 3, label=name + (f" (SA {s})" if s else ""))
        rows.append(u.assign(ptm=ptm, line=name, sa_ot_it=s))
    q_axis(ax, small)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    fs = 7 if small else 10
    ax.set_xlabel("q-value cutoff (FDR)", fontsize=fs + 1, color=MUTED)
    ax.set_ylabel("Identified PSMs (OT + IT)", fontsize=fs + 1, color=MUTED)
    ax.set_title(title, fontsize=fs + 2.5, color=INK, loc="center", pad=8)
    ax.tick_params(labelsize=fs - 1 if small else 8)
    where = dict(loc="lower right") if small else dict(loc="upper center", bbox_to_anchor=(0.5, -0.2))  # main: under it
    ax.legend(frameon=False if not small else True, facecolor=SURFACE, edgecolor="none", framealpha=1,
              fontsize=5.5 if small else 8, title="SA: OT / IT", title_fontsize=5.5 if small else 8, **where)
    return pd.concat(rows)


def panel_examples_together(ax, ids, sa, strategy, counts=False):
    """Versions B and C, a: the three PTMs in one panel per q cutoff, B as the gain over Oktoberfest without
    predictions (%), C as identified PSMs (version A's axes, plus each PTM's without-predictions line, dotted);
    colour = PTM, line = model (base dashed, best-fit before thin and light, after thick)."""
    style(ax)
    style_of = {"Oktoberfest original (no predictions)": dict(linestyle=":", linewidth=1.6, alpha=1),
                "base (copy of AA, reference)": dict(linestyle="--", linewidth=1.6, alpha=1),
                "before fine-tuning": dict(linestyle="-", linewidth=1.4, alpha=0.45),
                "fine-tuned": dict(linestyle="-", linewidth=2.4, alpha=1)}
    if not counts:
        del style_of["Oktoberfest original (no predictions)"]
    short = {"Oktoberfest original (no predictions)": "without predictions", "base (copy of AA, reference)": "base",
             "before fine-tuning": "before", "fine-tuned": "after"}
    rows = []
    for ptm, name, case in EXAMPLES:
        t = ptm_curves(ids, ptm)
        b = t[t["stage"] == "Oktoberfest original (no predictions)"].set_index("q")["psms"]
        for stage, kw in style_of.items():
            u = t[t["stage"] == stage].set_index("q")["psms"]
            gain = 100 * (u / b.reindex(u.index) - 1)
            s = sa_of(sa, ptm, stage, strategy)
            y = u if counts else gain
            ax.plot(y.index, y.values, color=PTM_COLORS[ptm], zorder=4 if stage.startswith("base") else 3,
                    label=f"{name.split(' (')[0]}, {short[stage]}" + (f" (SA {s})" if s else ""), **kw)
            rows.append(pd.DataFrame({"ptm": ptm, "line": EXAMPLE_NAMES[stage], "q": gain.index, "psms": u.values,
                                      "gain_pct": gain.values, "sa_ot_it": sa_of(sa, ptm, stage, strategy)}))
    q_axis(ax)
    ax.set_xlabel("q-value cutoff (FDR)", fontsize=11, color=MUTED)
    ax.set_title("Three PTMs, three cases", fontsize=12.5, color=INK, loc="center", pad=8)
    if counts:
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.set_ylabel("Identified PSMs (OT + IT)", fontsize=11, color=MUTED)
        ax.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3,
                  title="SA: OT / IT", title_fontsize=7.5)
    else:
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.set_ylabel("PSMs gained over Oktoberfest\nwithout predictions (%, OT + IT)", fontsize=11, color=MUTED)
        ax.legend(frameon=True, facecolor=SURFACE, edgecolor="none", framealpha=1, fontsize=7, loc="upper right",
                  title="SA: OT / IT", title_fontsize=7, ncol=1)
    return pd.concat(rows)


def panel_new_token_vs_all(ax, meta, fdr, noise, n_label=4):
    """Backup panel (D2, 2026-12-08): per pool and analyzer, the PSM gain of best-fit with only the new token trained
    (y) against best-fit with all weights fine-tuned (x), over Oktoberfest without predictions."""
    style(ax)
    m = meta[(meta["level"] == "psms") & (meta["fdr"] == fdr) & (meta["set"] == "expected")
             & (meta["baseline"] == "Oktoberfest original (no predictions)") & (meta["rescoring"] == "Oktoberfest")]
    t = (m[m["strategy"] == "best-fit"].set_index(["analyzer", "ptm"])[["gain_pct"]].rename(columns={"gain_pct": "all"})
         .join(m[m["strategy"] == "new-tokens-best-fit"].set_index(["analyzer", "ptm"])["gain_pct"].rename("new_token"))
         .reset_index())
    t["difference"] = t["new_token"] - t["all"]
    t["within_noise"] = (t["difference"].abs() <= noise) if fdr == FDR else pd.NA
    hi = max(t["all"].max(), t["new_token"].max()) * 1.05
    lo = min(0, t["all"].min(), t["new_token"].min()) - 1
    xs = np.array([lo, hi])
    if fdr == FDR:  # the noise was estimated at 1% FDR only
        ax.fill_between(xs, xs - noise, xs + noise, color=sl.GRID, alpha=0.8, linewidth=0, zorder=0)
    ax.plot(xs, xs, color=MUTED, linewidth=0.8, zorder=1)
    for an, mk in sl.MARK.items():
        v = t[t["analyzer"] == an]
        ax.scatter(v["all"], v["new_token"], s=30, marker=mk, color=NEW_TOKENS_COLOR, edgecolor=SURFACE, linewidth=0.5,
                   zorder=3, label=an)
    for r in t.reindex(t["difference"].abs().sort_values(ascending=False).index[:n_label]).itertuples():
        ax.annotate(f"{r.ptm.split('_', 1)[1].replace('_', ' ')} ({r.analyzer})", (r.all, r.new_token), fontsize=8,
                    color=INK, xytext=(6, -10 if r.difference < 0 else 4), textcoords="offset points")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("Gain, best-fit, all weights fine-tuned (%)", fontsize=11, color=MUTED)
    ax.set_ylabel("Gain, best-fit, new token only (%)", fontsize=11, color=MUTED)
    ax.set_title(f"PSMs, {fdr:.1%} FDR".replace(".0%", "%"), fontsize=12.5, color=INK, loc="center")
    ax.legend(frameon=False, fontsize=8, loc="upper left",
              title=f"{int(t['within_noise'].sum())} of {len(t)} within ±{noise:g}" if fdr == FDR else None,
              title_fontsize=8)
    return t.assign(fdr=fdr)


def panel_letter(ax, letter):
    """Panel letter as its own text object, bold, top left of the panel."""
    ax.text(-0.13, 1.1, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", color=INK, ha="left",
            va="bottom")


def no_ligatures(fig):
    """Draw 'fi' etc. as single glyphs: a ligature glyph comes from a separate font subset in the PDF, which splits
    the text into several text objects in Illustrator."""
    for t in fig.findobj(matplotlib.text.Text):
        t.set_fontfeatures(("-liga",))


AXIS_FILL = 0.8  # an axis title (x or y) goes on two lines once it takes more than this share of its panel side
TITLE_FILL = 1.0  # a panel title only when it is longer than the panel


def split_two_lines(text):
    """Break at the space nearest the middle of the text."""
    spaces = [i for i, ch in enumerate(text) if ch == " "]
    if not spaces or "\n" in text:
        return text
    i = min(spaces, key=lambda k: abs(k - len(text) / 2))
    return text[:i] + "\n" + text[i + 1:]


def wrap_long_labels(fig):
    """Axis titles (x, y) that fill most of their panel side, and panel titles longer than their panel, go on two lines."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in fig.axes:
        box = ax.get_window_extent(r)
        for t, size, fill in ((ax.xaxis.label, box.width, AXIS_FILL), (ax.title, box.width, TITLE_FILL),
                              (ax.yaxis.label, box.height, AXIS_FILL)):
            ext = t.get_window_extent(r)
            length = ext.height if t is ax.yaxis.label else ext.width
            if t.get_text() and length > fill * size:
                t.set_text(split_two_lines(t.get_text()))


def save(fig, path, formats):
    no_ligatures(fig)
    wrap_long_labels(fig)
    for ext in formats:
        fig.savefig(f"{path}.{ext}", dpi=200 if ext == "png" else None, facecolor=SURFACE, bbox_inches="tight")
        print("wrote", f"{path}.{ext}")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--strategy", default="best-fit")
    ap.add_argument("--format", default="pdf,png")
    ap.add_argument("--new-tokens", action="store_true", help="variant with the new-token-only arm in a, b")
    a = ap.parse_args()
    suffix = ""
    if a.new_tokens:  # the eighth arm (docs/plan_experiment4r.md, 4R-F): one more stage, its own cache and files
        f4.STAGES.append(("new token only", "new-tokens-{st}", "rescore", NEW_TOKENS_COLOR))
        STAGE_NAMES["new token only"] = "New token only (best-fit)"
        suffix = "_new_tokens"
    out = f"{a.root}/meta"
    data = f"{out}/figure4_data"
    os.makedirs(data, exist_ok=True)
    formats = a.format.split(",")

    cache = f"{out}/figure4_ids_vs_fdr_{a.strategy}{suffix}.tsv"
    ids = pd.read_csv(cache, sep="\t") if os.path.exists(cache) else None
    # recomputed when a stage is missing, or when the cache predates the exact 0.001 / 0.01 cutoffs (2026-11-23)
    if ids is None or not set(s for s, *_ in f4.STAGES) <= set(ids["stage"]) or not (ids["q"] == 0.01).any():
        ids = f4.ids_vs_fdr(a.root, a.strategy)
        ids.to_csv(cache, sep="\t", index=False)
    t = ids_summed(ids)
    t.to_csv(f"{data}/ab_identifications_vs_fdr{suffix}.csv", index=False)

    sa = pd.read_csv(f"{out}/spectral_angle.tsv", sep="\t")
    res = sl.compute(a.root, LEVELS)  # both levels, shared boxes: the scatter supplement and the results tables
    (level, title, s, summary, noise, L), = sl.compute(a.root, LEVELS[:1])  # d: PSMs, its own boxes
    if not a.new_tokens:  # d is the same in both versions; its data is written once
        pd.concat([r[2] for r in res]).to_csv(f"{data}/cd_models.csv", index=False)
        pd.concat([r[3] for r in res]).to_csv(f"{data}/cd_boxes.csv", index=False)
        s.to_csv(f"{data}/d_models.csv", index=False)
        summary.to_csv(f"{data}/d_boxes.csv", index=False)
        sl.sensitivity(a.root, LEVELS).to_csv(f"{data}/d_sensitivity.csv", index=False)  # Note S1

    # main figure: a-c three PTMs, PSMs vs FDR; d PSMs gained by fine-tuning per SA box
    fig = plt.figure(figsize=(16, 12.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.1], hspace=0.75, wspace=0.28)
    ex = []
    for k, (ptm, name, case) in enumerate(EXAMPLES):
        ax = fig.add_subplot(gs[0, k])
        ex.append(panel_example(ax, ids, sa, ptm, f"{name}:\n{case}", a.strategy))
        panel_letter(ax, "abc"[k])
    pd.concat(ex).to_csv(f"{data}/abc_examples{suffix}.csv", index=False)
    top = fig.axes[-3:]  # a-c on one y range, so the curves compare across the three PTMs
    lo, hi = min(x.get_ylim()[0] for x in top), max(x.get_ylim()[1] for x in top)
    for x in top:
        x.set_ylim(lo, hi)
    ax = fig.add_subplot(gs[1, :])
    sl.panel_box(ax, s, summary, noise, L, title)
    panel_letter(ax, "d")
    print(f"{level}: noise ±{noise:g}, SA limit {L:.2f} (90% within noise)")
    fig.suptitle("Fine-tuned prediction models improve Oktoberfest rescoring of PTM identifications", color=INK,
                 y=0.98)
    save(fig, f"{out}/figure4_main{suffix}", formats)
    if a.new_tokens:  # the per-PTM supplement has the new-token-only line, as the paper's Figure 4 (D1, 2026-12-08)
        # supplement: a-c for every PTM
        order = sorted(PTMS, key=lambda p: ("KPRY".index(PTMS[p][1]), p))
        fig, axes = plt.subplots(7, 3, figsize=(13, 26), gridspec_kw=dict(hspace=0.55, wspace=0.32))
        rows = [panel_example(ax, ids, sa, ptm, f"{ptm.split('_', 1)[1].replace('_', ' ')} ({PTMS[ptm][1]})", a.strategy,
                              small=True) for ax, ptm in zip(axes.flat, order)]
        pd.concat(rows).to_csv(f"{data}/supp_per_ptm.csv", index=False)
        save(fig, f"{out}/figure4_supp_per_ptm", formats)
        return

    # backup panel (D2, 2026-12-08): new token only against all weights, per pool and analyzer, 1% and 0.1% FDR
    meta = pd.read_csv(f"{out}/meta.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw=dict(wspace=0.25))
    t = pd.concat([panel_new_token_vs_all(ax, meta, fdr, noise) for ax, fdr in zip(axes, (FDR, 0.001))])
    for ax, letter in zip(axes, "ab"):
        panel_letter(ax, letter)
    t.to_csv(f"{data}/backup_new_token_vs_all.csv", index=False)
    print(f"backup: {int(t[t['fdr'] == FDR]['within_noise'].sum())} of 42 within ±{noise:g} at 1%")
    save(fig, f"{out}/figure4_backup_new_token_vs_all", formats)

    # versions B and C (OS, 2026-12-04): a the three PTMs together (B gain %, C counts on A's axes), b the SA-limit
    # boxes, c left free for another figure
    for name, counts in (("combined", False), ("combined_counts", True)):
        fig = plt.figure(figsize=(19, 7.6 if counts else 6.6))
        gs = fig.add_gridspec(1, 3, wspace=0.3)
        ax = fig.add_subplot(gs[0, 0])
        panel_examples_together(ax, ids, sa, a.strategy, counts).to_csv(
            f"{data}/{'c' if counts else 'b'}_a_examples_together.csv", index=False)
        if counts:  # the y range of version A's a-c
            ax.set_ylim(lo, hi)
        panel_letter(ax, "a")
        ax = fig.add_subplot(gs[0, 1])
        sl.panel_box(ax, s, summary, noise, L, title)
        ax.tick_params(axis="x", labelsize=7)
        panel_letter(ax, "b")
        ax = fig.add_subplot(gs[0, 2])
        ax.set_axis_off()
        ax.text(0.5, 0.5, "c (to come)", transform=ax.transAxes, ha="center", va="center", fontsize=12, color=MUTED)
        panel_letter(ax, "c")
        save(fig, f"{out}/figure4_main_{name}", formats)

    # supplement: gain before vs after fine-tuning (PSMs, peptides with >= 2 PSMs)
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw=dict(wspace=0.22))
    for ax, (level, title, s, summary, noise, L), letter in zip(axes, res, "ab"):
        sl.panel_scatter(ax, s, noise, L, title)
        panel_letter(ax, letter)
        print(f"{level}: noise ±{noise:g}, SA limit {L:.2f} (90% within noise, shared boxes)")
    save(fig, f"{out}/figure4_supp_scatter", formats)


if __name__ == "__main__":
    main()
