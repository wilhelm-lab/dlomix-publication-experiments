"""The paper's figures from the dlomix 0.4.0 results: lettered panels in one style, a PDF (vector) and a PNG (300 dpi).

    python tools/plot_paper_figures.py [--only 2 3 3B 3P 5 S] [--root .] [--out reports/figures/paper]

Reads the top-level reports/ and runs/ only (never archive/) and stops when a file it needs is missing, instead of
drawing from another version. Writes to <out>/ (default reports/figures/paper/):

    figure2   A: DLOmix single models against the published Prosit 2020 models (Koina), HCD and CID test splits.
              B: the combined model against the single models. Split violins, one y range.
    figure2C  figure 2 with a third panel (`--only 2C`, not in the default build; figure2 stays): A, B narrower; C the SA
              between the DLOmix single model's and the published model's predictions next to their SAs against the
              measurement, as violins (figure2C_draft1) or as a 2D density of the two SAs (figure2C_draft2);
              figure2C, the manuscript's Figure 2 (v2.4): draft 1 with all medians to three decimals, n under C's
              labels and the letters level; figure2C_numbers.csv.
    figure3   A: median SA by labelled spectra, six datasets as small multiples, three strategies, the base model as
              a horizontal mark. B: mean and random minus best-fit by dataset and size. C: 20 PTM groups: base model,
              after the vocabulary extension (best-fit), after fine-tuning all weights. D: new token only minus all
              weights, on each group's test spectra and on 50,000 unmodified spectra.
              figure3_alt-3A-one-panel: the same with 3A as one panel (the alternative asked for).
    figure3B  variant B of figure 3 (experiment 2A in place of 2; `--only 3B`, not in the default build): A all weights
              and C new token only (rate 1e-3, decision 35), median SA by labelled spectra on the same axes, starts
              at 0; B all weights' forgetting by labelled spectra; D experiment 3's 20 groups as in 3C (base, start,
              all weights; new token only at 1e-2).
    figure3P  figure 3 on the peptide axis (decision 38; `--only 3P`, not in the default build): 3B's panels with
              x = labelled peptides K, four starts (the unmodified start added), the three seeds' range at K = 25, 50;
              figures-3P.md also gives the 20 reported groups' labelled peptides.
    figure5   one x-axis, how many times fewer parameters than Prosit; the scaled path (½, ¼, ⅛ of the recurrent
              widths) highlighted. A: median SA minus Prosit's, the other configurations grey. B: spectra/s
              relative to Prosit's on the GPU and on 1 and 16 CPU threads. Only when experiment 1D is
              final (every config of `01d_prosit_grid.py --list` finished, reports/prosit_grid/runs.csv and the
              speed benchmark rebuilt from them with dlomix 0.4.0); else skipped, and `--only 5` stops.
    figureS1-S8  supporting figures in the same style (S6 on the peptide axis since 2026-12-04, from
              reports/figures/peptide_axis/tokens.csv; S7, S8 on experiment 3's 20 reported groups, decision 39).
    figureS17  figure 3D on its own with the group names (the manuscript's S9 in v2.2; built with S).
    figureS9, S10  with figure 5: six of the grid's models and Koina by peptide length (S9) and precursor charge
              (S10), CID test split; A median SA, B minus the reference's median in each group.
    SI27      manuscript v2.7's SI (`--only SI27`; exchange/request_si_figures_v2.7.md): figureS3_5 (S3-S5 merged),
              figureS17b (the two approaches' gains and the forgetting per group), and labels only figureS7b, S9b,
              S10b, S16b (SI27_RULES); new files, the old ones stay; notes in figures-SI27.md.
    SI28      manuscript v2.8's SI (`--only SI28`; exchange/request_si_figures_v2.8.md): figureS9_10, figureS9b's and
              S10b's panel B side by side (needs experiment 1D's predictions: the server); notes in figures-SI28.md.
    FINAL     the final figures of manuscript v2.11 (`--only FINAL`, alone; exchange/request_figures_wp11.md; default
              out reports/figures/final/): figure2-figure5 and figureS1-S7 from the source builds the request maps
              (FINAL_FIGURES), in Arial (Liberation Sans if Arial is missing; else it stops), with the request's
              wording and layout items only; S4 and S5 redrawn from experiment 4r's stored tables. It stops if a
              plotted value differs from the source build's notes, a label is clipped or overlaps, a text is in
              another font, lacks a glyph or is under 4.5 pt, an old word is left, or a figure is wider than 7 in.
              Notes in <out>/figures.md. Source builds are not touched.
    figures.md   per panel: the files and columns read, what is counted, every number printed in it, and what the
                 panel leaves out.

--root: the folder holding reports/ and runs/ (default: the repository), e.g. a copy for a rehearsal of the layout.
"""

import argparse
import io
import json
import os
import re
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # a guest on a shared server
    os.environ.setdefault(var, "4")

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from plot_base_models import density  # noqa: E402  (the drafts' violin outline)
from plot_base_models import load as load_base_models  # noqa: E402  (their join of the two runs, with its checks)

# --- one style for every figure

WIDTH = 7.0  # inches: double column
FONT = "DejaVu Sans"  # ships with matplotlib: the same glyphs on the Mac and the server
INK, MUTED, GRID, BAND = "#1a1a1a", "#555555", "#e6e6e6", "#f0f0f0"
BASE = "#8c8c8c"  # the base model, unexpanded (the PTM read as its unmodified residue)
# One colour per concept in every figure (Okabe-Ito and Tol; each figure's set checked for colour-vision deficiency
# with all pairs, scripts/validate_palette.js of the dataviz skill: CVD dE >= 9.6, normal-vision dE >= 15.6).
COLOURS = {
    "best-fit": "#0072B2", "mean": "#E69F00", "random": "#009E73",  # initialization strategies
    "published": "#9A6324", "single": "#56B4E9", "combined": "#6A51A3",  # Prosit 2020 (Koina), DLOmix models
    "all weights": "#AA3377", "new token only": "#D55E00",  # what fine-tuning trains
}
LABELS = {"published": "published Prosit 2020 (Koina)", "single": "DLOmix, single model",
          "combined": "DLOmix, combined model", "best-fit": "best-fit", "mean": "mean", "random": "random"}
STRATEGIES = ["best-fit", "mean", "random"]
DATASETS = {"cit-noq": "citrullination", "phospho": "phosphorylation", "pyroglu-e": "pyro-glu from E",
            "pyroglu-q": "pyro-glu from Q", "ogalnac": "O-GalNAc", "oglcnac": "O-GlcNAc"}
NAMES = {  # token -> (name, UNIMOD accession's name)
    "K[UNIMOD:1]": ("acetyl-K", "Acetyl"), "K[UNIMOD:121]": ("GG-K", "GG"), "K[UNIMOD:122]": ("formyl-K", "Formyl"),
    "K[UNIMOD:1289]": ("butyryl-K", "Butyryl"), "K[UNIMOD:1363]": ("crotonyl-K", "Crotonyl"),
    "K[UNIMOD:1848]": ("glutaryl-K", "Gluratylation"), "K[UNIMOD:1849]": ("hydroxyisobutyryl-K", "hydroxyisobutyryl"),
    "K[UNIMOD:3]": ("biotin-K", "Biotin"), "K[UNIMOD:34]": ("methyl-K", "Methyl"),
    "K[UNIMOD:36]": ("dimethyl-K", "Dimethyl"), "K[UNIMOD:37]": ("trimethyl-K", "Trimethyl"),
    "K[UNIMOD:58]": ("propionyl-K", "Propionyl"), "K[UNIMOD:64]": ("succinyl-K", "Succinyl"),
    "K[UNIMOD:747]": ("malonyl-K", "Malonyl"), "P[UNIMOD:35]": ("hydroxy-P", "Oxidation"),
    "R[UNIMOD:34]": ("methyl-R", "Methyl"), "R[UNIMOD:36]": ("dimethyl-R", "Dimethyl"),
    "R[UNIMOD:7]": ("citrulline", "Deamidated"), "S[UNIMOD:21]": ("phospho-S", "Phospho"),
    "T[UNIMOD:21]": ("phospho-T", "Phospho"), "Y[UNIMOD:21]": ("phospho-Y", "Phospho"),
    "Y[UNIMOD:354]": ("nitro-Y", "Nitro"), "S[UNIMOD:43]": ("HexNAc-S", "HexNAc"),
    "T[UNIMOD:43]": ("HexNAc-T", "HexNAc"), "E[UNIMOD:27]": ("pyro-glu from E", "Glu->pyro-Glu"),
    "Q[UNIMOD:28]": ("pyro-glu from Q", "Gln->pyro-Glu"), "[UNIMOD:1]-": ("acetyl-N-term", "Acetyl"),
}
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT], "font.size": 7, "axes.titlesize": 7,
    "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "pdf.fonttype": 42, "svg.fonttype": "none",  # text stays text in the vector files
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "axes.grid": True, "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "legend.frameon": False, "legend.handlelength": 1.4, "legend.columnspacing": 1.2, "legend.borderaxespad": 0.2,
    "lines.linewidth": 1.2, "savefig.dpi": 300,
})
SA = "median spectral angle (test)"
# `--only FINAL` (final_build; exchange/request_figures_wp11.md): the manuscript's eleven figures in Arial, with the
# request's wording and layout items, into reports/figures/final/. Every change below is made only when FINAL is set,
# so the source builds stay as they were.
FINAL = False


PICKS = {"M[UNIMOD:35]": "oxidized M", "C[UNIMOD:4]": "carbamidomethyl-C"}  # best-fit picks that are tokens
# Decision 39 (2026-12-04): the paper reports experiment 3 on the 20 groups of experiment 4r's rescored pools; all 22
# stay trained and in the CSVs, every experiment-3 panel here leaves these two out.
E3_LEFT_OUT = ("S[UNIMOD:21]", "T[UNIMOD:21]")
E3_GROUPS = 20


def name(token):
    return NAMES.get(token, (token, ""))[0]


def pick(token):
    return PICKS.get(token, token)


def unimod(token):
    m = re.search(r"UNIMOD:(\d+)", token)
    return f"UNIMOD:{m.group(1)} ({NAMES.get(token, ('', '?'))[1]})" if m else ""


def f3(v):
    return f"{v:.3f}"


def letter(fig, ax, text, dx=0.0, dy=0.0, top=None):
    """The panel letter, bold, at the top left of the panel with its tick and axis labels (or at the height `top`)."""
    fig.canvas.draw()
    box = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    top = max(box.y1, ax.get_position().y1) if top is None else top
    fig.text(box.x0 + dx, top + dy, text, fontsize=8, fontweight="bold", ha="left", va="bottom")


def letter_top(fig, axes):
    """The height at which `letter` puts the letters of a row of panels so that all stand level: the highest."""
    fig.canvas.draw()
    inv, renderer = fig.transFigure.inverted(), fig.canvas.get_renderer()
    return max(max(ax.get_tightbbox(renderer).transformed(inv).y1, ax.get_position().y1) for ax in axes)


def log_axis(ax):
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(ticker.LogLocator(numticks=10))
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(
        lambda v, _: f"{v / 1e6:g}M" if v >= 1e6 else f"{v / 1e3:g}k" if v >= 1e3 else f"{v:g}"))
    ax.xaxis.set_minor_formatter(ticker.NullFormatter())


# --- what each panel reads and shows, for figures.md

def markdown(df):
    """A table as Markdown, floats to three decimals (no extra dependency)."""
    cell = lambda v: f"{v:.3f}" if isinstance(v, float) else f"{v:,}" if isinstance(v, (int, np.integer)) else str(v)  # noqa: E731
    head = [str(c) for c in df.columns]
    rows = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    rows += ["| " + " | ".join(cell(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


class Notes:
    def __init__(self):
        self.figures, self.panels = {}, {}

    def figure(self, key, height, files, note="", width=WIDTH):
        self.figures[key] = {"height": height, "files": files, "note": note, "width": width}

    def panel(self, key, what, sources, counts, printed=(), omitted=(), plotted=None):
        self.panels[key] = {"what": what, "sources": sources, "counts": counts, "printed": list(printed),
                            "omitted": list(omitted), "plotted": plotted}

    def write(self, path, root, skipped, head=None):
        """head: lines that replace the title, the style line and the manuscript table (the final build's)."""
        lines = [f"# Paper figures: sources and numbers\n",
                 f"Built {datetime.now(timezone.utc):%Y-%m-%d %H:%M} UTC by `python tools/plot_paper_figures.py` from "
                 f"the dlomix 0.4.0 results in `{root}/reports/` and `{root}/runs/` (never `archive/`). Font {FONT}, "
                 f"7 pt (panel letters 8 pt bold), width {WIDTH:g} in. Numbers are printed to three decimals as in the "
                 "CSVs; a value here is the CSV's, rounded.\n",
                 "Colours, one per concept in every figure: " + ", ".join(f"{k} `{v}`" for k, v in COLOURS.items())
                 + f", base model (unmodified residue) `{BASE}`.\n"]
        if head is not None:
            lines = list(head)
        else:
            lines += ["## File names and the manuscript's numbers\n",
                      "File names stay as they are; the manuscript numbers the figures. " + MANUSCRIPT_NOTE,
                      "| file | in the manuscript |", "|---|---|"]
            lines += [f"| `{k}` | {v or 'not stated'} |" for k, v in MANUSCRIPT.items()] + [""]
        for key, s in skipped.items():
            lines.append(f"**{key} not built:** {s}\n")
        for fig_key, f in self.figures.items():
            lines.append(f"## {fig_key}\n")
            lines.append(f"Files: {', '.join(f'`{x}`' for x in f['files'])}; {f['width']:g} x {f['height']:g} in.")
            if f["note"]:
                lines.append(f"\n{f['note']}")
            lines.append("")
            for key, p in self.panels.items():
                if key.split(".")[0] != fig_key:
                    continue
                lines.append(f"### {key.split('.', 1)[1]}: {p['what']}\n")
                lines.append("Reads: " + "; ".join(f"`{s}` ({c})" for s, c in p["sources"]) + ".\n")
                lines.append(f"Counts: {p['counts']}\n")
                if p["printed"]:
                    lines.append("Printed in the panel:\n")
                    lines.append("| where | value |\n|---|---|")
                    lines += [f"| {a} | {b} |" for a, b in p["printed"]]
                    lines.append("")
                else:
                    lines.append("Printed in the panel: no numbers (axes only).\n")
                if p["plotted"] is not None:
                    lines.append("Plotted values (not printed; for checking the text):\n")
                    lines.append(markdown(p["plotted"]))
                    lines.append("")
                if p.get("plotted_replay") is not None:
                    lines.append("Replay, plotted values (forgetting as the drop, positive; drawn as its negative), next "
                                 "to the same cell without replay:\n")
                    lines.append(markdown(p["plotted_replay"]))
                    lines.append("")
                lines.append("Left out: " + ("; ".join(p["omitted"]) if p["omitted"] else "nothing the sources hold.")
                             + "\n")
        path.write_text("\n".join(lines))


NOTES = Notes()

# File names stay; the manuscript numbers them (OS, 2026-12-04). The SI as the paper session states SI v2.8
# (exchange/request_si_figures_v2.8.md, 18 Dec 2026); the main figures as last stated (Figures 2 and 4 in
# exchange/request_figure2_reload_v2.4.md, Figure 3 OS's choice in exchange/request_figure3_replicates_v2.6.md).
# The 04r_rescoring files are experiment 4r's (figure4_main.py, relabeled by tools/relabel_figure4_supp.py).
MANUSCRIPT = {
    "figure2C": "Figure 2", "figure3R2c": "Figure 3 (OS's choice, 17 Dec)", "figure4_e3b": "Figure 4",
    "figure4_e3": "the 21-pool build of Figure 4 (stays; figure4_e3b is the 20-pool one)",
    "figure5": "Figure 5",
    "figureS3_5": "Figure S1", "figureS7b": "Figure S2", "figureS17b": "Figure S3",
    "04r_rescoring/figure4_supp_scatterb": "Figure S4", "04r_rescoring/figure4_supp_per_ptmb": "Figure S5",
    "04r_rescoring/figure4_backup_new_token_vs_allb": "Figure S6", "figureS9_10": "Figure S7",
    "figureS16b": "Figure S8",
    "figureS9b, figureS10b": "not in SI v2.8 (merged into figureS9_10; were S7, S8 of v2.7)",
    "every other file": "not in manuscript v2.8 (drafts, earlier versions, figures left out of the SI)",
}
MANUSCRIPT_NOTE = ("Manuscript v2.8: the SI as the paper session states it in `exchange/request_si_figures_v2.8.md` "
                   "(18 Dec 2026; tables S1 modules, S2 backends, S3 datasets, S4 the 20 groups, S5 hyperparameters, "
                   "S6 size configurations; the rescoring table per model left the SI, "
                   "`reports/results/04r_rescoring/meta.tsv` is cited instead); the main figures as last stated "
                   "(Figures 2 and 4: `exchange/request_figure2_reload_v2.4.md`, Figure 3: OS's choice in "
                   "`exchange/request_figure3_replicates_v2.6.md`). Figure 5 as in manuscript v2.4's mapping, not restated "
                   "in v2.8.\n")


# --- inputs

class Inputs:
    def __init__(self, root):
        self.root = root.resolve()

    def path(self, rel):
        p = self.root / rel
        if "archive" in Path(rel).parts:
            raise SystemExit(f"{rel}: this tool reads the current version only, never archive/")
        if not p.exists():
            raise SystemExit(f"missing {p}: rebuild it with the 0.4.0 tool (docs/reruns.md, step F); "
                             "nothing is drawn from another version")
        return p

    def csv(self, rel):
        return pd.read_csv(self.path(rel))


RELABEL = {}  # stem -> label rules; set only by `--only SI27` (si_v27): such a figure is saved as <stem>b, relabeled
ONLY = None  # set only by si_v27: the stems written, every other figure drawn is closed unsaved


def relabel(fig, rules):
    """Labels only (manuscript v2.7, item 4): rules are (where, regex, replacement), where is 'text' (every text of
    the figure: titles, axis labels, legends), 'xticks' or 'yticks' (fixed tick labels). Each rule must match."""
    fig.canvas.draw()
    hits = [0] * len(rules)

    def sub(i, s):
        new, n = re.subn(rules[i][1], rules[i][2], s)
        hits[i] += n
        return new

    for i, (where, *_) in enumerate(rules):
        if where == "text":
            for t in fig.findobj(matplotlib.text.Text):
                if t.get_text():
                    t.set_text(sub(i, t.get_text()))
        else:
            for ax in fig.axes:
                axis = ax.xaxis if where == "xticks" else ax.yaxis
                labels = [sub(i, t.get_text()) for t in axis.get_ticklabels()]
                axis.set_ticks(axis.get_ticklocs(), labels)
    missed = [r for r, h in zip(rules, hits) if not h]
    if missed:
        raise SystemExit(f"relabel: no label matched {missed}")
    texts = [t.get_text() for t in fig.findobj(matplotlib.text.Text)]
    texts += [t.get_text() for ax in fig.axes for t in ax.get_xticklabels() + ax.get_yticklabels()]
    old = [t for t in texts if re.search(r"labelled|colour| start\b|\bwidths\b", t)]
    if old:
        raise SystemExit(f"relabel: old wording left: {old}")


def save(fig, out, stem):
    if FINAL:
        return final_save(fig, out, stem)
    if ONLY is not None and stem not in ONLY:  # a v2.7 build draws S6, S8 along with S7: not written
        plt.close(fig)
        return []
    if stem in RELABEL:
        relabel(fig, RELABEL[stem])
        stem += "b"
        inside(fig, stem)
    files = []
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{stem}.{ext}", dpi=300)
        files.append(f"{stem}.{ext}")
    plt.close(fig)
    print(f"  {out / stem}.pdf/.png")
    return files


# --- figure 2: the base models

SPLITS = ("HCD", "CID")


_BASE = {}


def base_models(inp):
    """Per test split, the SA of the published, single and combined model per spectrum (read once)."""
    if not _BASE:
        _BASE.update(load_base_models(inp.path("runs/01_base_models"), {"hcd": "hcd", "cid": "cid",
                                                                         "combined": "combined"}, None))
    return _BASE


def half_violin(ax, values, x, colour, side, width=0.8):
    """One side of a split violin, the outline from all values (as the drafts); a bar over the quartiles and a white
    dot at the median, near the spine."""
    y, dens = density(values, (0, 1))
    half = dens / dens.max() * width / 2
    edge = x + side * half
    ax.fill_betweenx(y, np.minimum(x, edge), np.maximum(x, edge), facecolor=colour, edgecolor=colour, alpha=0.75,
                     linewidth=0.4)
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    xi = x + side * width * 0.06
    ax.vlines(xi, q1, q3, color=INK, lw=1.4, zorder=3)
    ax.scatter([xi], [median], s=7, color="white", edgecolor=INK, lw=0.4, zorder=4)
    return median


def pair_panel(ax, data, ref, left, right, column, fontsize=7, dx=0.2):
    """Figure 2's split violins of two models, HCD and CID; medians above, checked against summary.csv."""
    printed = []
    for i, split in enumerate(SPLITS):
        d = data[split]
        for m, side in ((left, -1), (right, 1)):
            med = half_violin(ax, d[column[m]].to_numpy(), i, COLOURS[m], side)
            expected = ref.loc[(split, column[m] if m != "published" else "koina"), "median"]
            assert f3(med) == f3(expected), f"{split} {m}: median {med} against summary.csv {expected}"
            ax.annotate(f3(med), (i + side * dx, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 2),
                        textcoords="offset points", ha="center", va="bottom", fontsize=fontsize)
            printed.append((f"{split}, {LABELS[m]}, median above the violin", f3(med)))
    return printed


def figure2(inp, out):
    print("figure 2")
    data = base_models(inp)
    summary = inp.csv("reports/figures/01_base_models/summary.csv")
    ref = summary[(summary["figure"] == "sa") & (summary["group"] == "all")].set_index(["split", "model"])
    pairs = {"A": ("single", "published"), "B": ("single", "combined")}
    column = {"single": "single", "published": "koina", "combined": "combined"}
    every = np.concatenate([data[s][column[m]].to_numpy() for s in SPLITS for m in column])
    lo = max(0.0, np.floor(min(np.percentile(data[s][column[m]], 5) for s in SPLITS for m in column) * 10) / 10)
    below = np.mean(every < lo)
    height = 2.55
    fig = plt.figure(figsize=(WIDTH, height))
    gs = GridSpec(1, 2, figure=fig, left=0.085, right=0.99, bottom=0.17, top=0.78, wspace=0.18)
    for k, (key, (left, right)) in enumerate(pairs.items()):
        ax = fig.add_subplot(gs[0, k])
        printed = pair_panel(ax, data, ref, left, right, column)
        ax.set_xticks(range(len(SPLITS)), [f"{s} test\nn = {len(data[s]):,} spectra" for s in SPLITS])
        ax.set_xlim(-0.6, len(SPLITS) - 0.4)
        ax.set_ylim(lo, 1.0)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", length=0)
        if k == 0:
            ax.set_ylabel(f"spectral angle per test spectrum\n(axis from {lo:.1f})")
        else:
            ax.tick_params(labelleft=True)
        what = ("DLOmix single models against the published Prosit 2020 models (Koina)" if key == "A" else
                "the DLOmix combined model against the single models")
        NOTES.panel(f"figure2.{key}", what,
                    [("runs/01_base_models/{hcd,cid,combined}/predictions.parquet",
                      "position, source, spectral_angle, spectral_angle_koina; joined by position as "
                      "tools/plot_base_models.py"),
                     ("reports/figures/01_base_models/summary.csv", "figure == sa: median, checked equal")],
                    f"all test spectra: HCD {len(data['HCD']):,}, CID {len(data['CID']):,} (the complete Prosit-2020 "
                    "test splits, TMT pools included); medians from all spectra, violin outlines from all spectra.",
                    printed + [("x axis, n per method", f"HCD {len(data['HCD']):,}; CID {len(data['CID']):,}")],
                    [f"the y axis starts at {lo:.1f} in both panels: {below:.1%} of all plotted spectra lie below it "
                     "(say so in the caption)"])
        letter(fig, ax, key, dx=-0.005, dy=0.0)
    fig.legend(handles=[Patch(facecolor=COLOURS["single"], alpha=0.75, label=f"{LABELS['single']} (left in A and B)"),
                        Patch(facecolor=COLOURS["published"], alpha=0.75, label=f"{LABELS['published']} (right in A)"),
                        Patch(facecolor=COLOURS["combined"], alpha=0.75, label=f"{LABELS['combined']} (right in B)")],
               loc="upper left", bbox_to_anchor=(0.07, 1.0), ncol=3, handlelength=1.0)
    NOTES.figure("figure2", height, save(fig, out, "figure2"),
                 "Split violins: Gaussian kernel density of all spectra (tools/plot_base_models.py's outline); bar = "
                 "quartiles, white dot = median. Same y range in A and B.")


PAIR = "#4d4d4d"  # SA between two predictions (figure 2C): a neutral, checked against single and published
WITHIN = 0.05  # figure 2C, draft 2: the band around the diagonal


def figure2c(inp, out):
    """Figure 2 with a third panel (exchange/request_figure2_reload_v2.4.md item 1): C the SA between the predictions
    of the DLOmix single model and the published model, next to their SAs against the measurement. Two drafts:
    violins (1) and a 2D density of the two SAs against the measurement (2). figure2 stays as it is."""
    print("figure 2C (final build and two drafts)")
    data = base_models(inp)
    summary = inp.csv("reports/figures/01_base_models/summary.csv")
    ref = summary[(summary["figure"] == "sa") & (summary["group"] == "all")].set_index(["split", "model"])
    agree_ref = summary[summary["figure"] == "prediction_agreement"].set_index(["split", "model"])
    agree = pd.read_parquet(inp.path("reports/figures/01_base_models/prediction_agreement.parquet"),
                            columns=["split", "position", "single_koina"])
    joined = {}
    for split in SPLITS:
        a = agree[agree["split"] == split]
        d = data[split][["position", "single", "koina"]].merge(a[["position", "single_koina"]], on="position",
                                                                validate="1:1")
        assert len(d) == len(data[split]) == len(a), f"{split}: agreement and SAs cover different spectra"
        joined[split] = d
    column = {"single": "single", "published": "koina", "combined": "combined"}
    every = np.concatenate([data[s][column[m]].to_numpy() for s in SPLITS for m in column])
    lo = max(0.0, np.floor(min(np.percentile(data[s][column[m]], 5) for s in SPLITS for m in column) * 10) / 10)
    below_ab = np.mean(every < lo)
    sources_ab = [("runs/01_base_models/{hcd,cid,combined}/predictions.parquet",
                   "position, source, spectral_angle, spectral_angle_koina; joined by position as "
                   "tools/plot_base_models.py"),
                  ("reports/figures/01_base_models/summary.csv", "figure == sa: median, checked equal")]
    counts = (f"all test spectra: HCD {len(data['HCD']):,}, CID {len(data['CID']):,} (the complete Prosit-2020 test "
              "splits, TMT pools included); medians and outlines from all spectra.")
    sources_c = [("reports/figures/01_base_models/prediction_agreement.parquet",
                  "split, position, single_koina (tools/plot_base_models.py's `agreement`, cached 2026-11-20)"),
                 *sources_ab[:1],
                 ("reports/figures/01_base_models/summary.csv", "figure == prediction_agreement: median, checked")]
    stats = []
    for split, d in joined.items():
        diff = d["single"] - d["koina"]
        stats.append({"split": split, "spectra": len(d), "median SA single vs measured": d["single"].median(),
                      "median SA published vs measured": d["koina"].median(),
                      "median SA single vs published (predictions)": d["single_koina"].median(),
                      f"share |single - published| <= {WITHIN}": np.mean(np.abs(diff) <= WITHIN),
                      "share single above published": np.mean(diff > 0),
                      "share prediction pair above both": np.mean(d["single_koina"] > np.maximum(d["single"], d["koina"]))})
    stats = pd.DataFrame(stats)
    if not FINAL:  # the final build writes figures only
        stats.to_csv(out / "figure2C_numbers.csv", index=False)
    for split in SPLITS:
        assert f3(joined[split]["single_koina"].median()) == f3(agree_ref.loc[(split, "single_koina"), "median"])

    for draft in ("final", 1, 2):
        final = draft == "final"  # OS, reply of 2026-12-08 (R1): draft 1 with C's pair medians to three decimals,
        layout = 1 if final else draft  # n under C's labels, and the letters A-C level
        height = 2.55
        fig = plt.figure(figsize=(WIDTH, height))
        ratios = [1, 1, 1.25] if layout == 1 else [1, 1, 1.3]
        gs = GridSpec(1, 3, figure=fig, left=0.09, right=0.985 if layout == 1 else 0.905, bottom=0.17, top=0.78,
                      wspace=0.3, width_ratios=ratios)
        stem = "figure2C" if final else f"figure2C_draft{draft}"
        lettered = []
        for k, (key, (left, right)) in enumerate({"A": ("single", "published"), "B": ("single", "combined")}.items()):
            ax = fig.add_subplot(gs[0, k])
            printed = pair_panel(ax, data, ref, left, right, column, fontsize=6.5, dx=0.25)
            ax.set_xticks(range(len(SPLITS)), [f"{s} test\nn = {len(data[s]):,}" for s in SPLITS],
                          fontsize=7 if layout == 1 else 6)
            ax.set_xlim(-0.6, len(SPLITS) - 0.4)
            ax.set_ylim(lo, 1.0)
            ax.grid(axis="x", visible=False)
            ax.tick_params(axis="x", length=0)
            if k == 0:
                ax.set_ylabel(f"SA per test spectrum\n(axis from {lo:.1f})" if FINAL else  # G2
                              f"spectral angle per test spectrum\n(axis from {lo:.1f})")
            NOTES.panel(f"{stem}.{key}", "as figure2 " + key + ", narrower", sources_ab, counts,
                        printed + [("x axis, n per method", f"HCD {len(data['HCD']):,}; CID {len(data['CID']):,}")],
                        [f"y axis from {lo:.1f} in A, B" + (" and C" if layout == 1 else "") +
                         f": {below_ab:.1%} of A's and B's plotted spectra lie below it"])
            lettered.append((ax, key))
        if layout == 1:
            ax = fig.add_subplot(gs[0, 2])
            printed, offsets = [], {"single": -0.3, "koina": 0.0, "single_koina": 0.3}
            colour = {"single": COLOURS["single"], "koina": COLOURS["published"], "single_koina": PAIR}
            for i, split in enumerate(SPLITS):
                d = joined[split]
                for c, dx in offsets.items():
                    x = i + dx
                    y, dens = density(d[c].to_numpy(), (0, 1))
                    half = dens / dens.max() * 0.13
                    ax.fill_betweenx(y, x - half, x + half, facecolor=colour[c], edgecolor=colour[c], alpha=0.75,
                                     lw=0.4)
                    q1, med, q3 = np.percentile(d[c], [25, 50, 75])
                    ax.vlines(x, q1, q3, color=INK if c != "single_koina" else "white", lw=1.2, zorder=3)
                    ax.scatter([x], [med], s=6, color="white", edgecolor=INK, lw=0.4, zorder=4)
                    two = c == "single_koina" and not final  # the drafts: the pair to two decimals
                    ax.annotate(f"{med:.2f}" if two else f3(med), (x, 1.0),
                                xycoords=("data", "axes fraction"), xytext=(0, 2), textcoords="offset points",
                                ha="center", va="bottom", fontsize=6)
                    what = {"single": "DLOmix single vs measured", "koina": "published vs measured",
                            "single_koina": "DLOmix single vs published (two predictions)"}[c]
                    printed.append((f"{split}, {what}, median above the violin",
                                    f"{med:.2f} (to three decimals {f3(med)})" if two else f3(med)))
            ax.set_xticks(range(len(SPLITS)), [f"{s} test\nn = {len(data[s]):,}" if final else f"{s} test"
                                               for s in SPLITS])
            ax.set_xlim(-0.55, len(SPLITS) - 0.45)
            ax.set_ylim(lo, 1.0)
            ax.grid(axis="x", visible=False)
            ax.tick_params(axis="x", length=0)
            below_c = np.mean(np.concatenate([joined[s][c].to_numpy() for s in SPLITS for c in offsets]) < lo)
            NOTES.panel(f"{stem}.C", "per test split, three SAs per spectrum: DLOmix single model vs measured, "
                        "published model vs measured, and between the two predicted spectra", sources_c, counts,
                        printed, [f"y axis from {lo:.1f} (as A and B): {below_c:.1%} of C's values lie below it"])
            lettered.append((ax, "C"))
            handles = [Patch(facecolor=COLOURS["single"], alpha=0.75, label=f"{LABELS['single']}"),
                       Patch(facecolor=COLOURS["published"], alpha=0.75, label=LABELS["published"]),
                       Patch(facecolor=COLOURS["combined"], alpha=0.75, label=LABELS["combined"]),
                       Patch(facecolor=PAIR, alpha=0.75, label="between the two predictions (C)")]
            fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=4, handlelength=1.0)
            note = ("A, B as figure2 (split violins; single model left, published right in A, combined right in B); C "
                    "full violins, left to right: DLOmix single vs measured, published vs measured, DLOmix single vs "
                    "published (the SA between the two predicted spectra), in HCD and CID. One y range in A-C. Bar = "
                    "quartiles (white in C's grey violin), white dot = median. " +
                    ("All medians to three decimals; n under every split's label; the letters A-C level." if final
                     else "C's medians: two decimals for the prediction pair (as the manuscript), three for the SAs "
                     "against the measurement."))
        else:
            inner = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 2], wspace=0.3)
            edges = np.linspace(lo, 1.0, 81)
            hists = {s: np.histogram2d(joined[s]["koina"], joined[s]["single"], bins=[edges, edges])[0] for s in SPLITS}
            top = max(h.max() for h in hists.values())
            norm = matplotlib.colors.LogNorm(vmin=1, vmax=top)
            printed, axes = [], []
            for j, split in enumerate(SPLITS):
                ax = fig.add_subplot(inner[0, j])
                axes.append(ax)
                d = joined[split]
                h = np.ma.masked_equal(hists[split].T, 0)
                mesh = ax.pcolormesh(edges, edges, h, cmap="Greys", norm=norm, rasterized=True)
                ax.plot([lo, 1], [lo, 1], color=INK, lw=0.6)
                for sign in (-1, 1):
                    ax.plot([lo, 1], [lo + sign * WITHIN, 1 + sign * WITHIN], color=COLOURS["single"], lw=0.6,
                            ls=(0, (3, 2)))
                share = np.mean(np.abs(d["single"] - d["koina"]) <= WITHIN)
                ax.set_title(f"{split} test\n{share:.0%} within ±{WITHIN:g}", fontsize=6.5, pad=3)
                printed.append((f"{split}, share of spectra within ±{WITHIN:g} of the diagonal", f"{share:.0%} "
                                f"({share:.3f})"))
                ax.set_xlim(lo, 1)
                ax.set_ylim(lo, 1)
                ax.set_aspect("equal")
                ax.grid(False)
                ax.set_xticks([lo, (lo + 1) / 2, 1.0], [f"{lo:.1f}", "", "1.0"])
                ax.set_yticks([lo, (lo + 1) / 2, 1.0], [f"{lo:.1f}", "", "1.0"] if j == 0 else ["", "", ""])
                if j == 0:
                    ax.set_ylabel("DLOmix single model's SA", labelpad=1)
            fig.text((axes[0].get_position().x0 + axes[1].get_position().x1) / 2, 0.05,
                     "published model's SA (both against the measured spectrum)", ha="center", va="bottom")
            cax = fig.add_axes([axes[1].get_position().x1 + 0.008, axes[1].get_position().y0, 0.008,
                                axes[1].get_position().height])
            bar = fig.colorbar(mesh, cax=cax)
            bar.set_label("spectra per bin", labelpad=1)
            bar.outline.set_visible(False)
            outside = {s: np.mean((joined[s]["single"] < lo) | (joined[s]["koina"] < lo)) for s in SPLITS}
            NOTES.panel(f"{stem}.C", "per spectrum, the DLOmix single model's SA against the published model's SA "
                        "(both against the measured spectrum), a 2D histogram per test split", sources_c[1:2], counts,
                        printed, [f"axes from {lo:.1f}: spectra with either SA below it are not drawn (HCD "
                                  f"{outside['HCD']:.1%}, CID {outside['CID']:.1%}) but are counted in the shares"])
            lettered.append((axes[0], "C"))
            handles = [Patch(facecolor=COLOURS["single"], alpha=0.75, label=LABELS["single"]),
                       Patch(facecolor=COLOURS["published"], alpha=0.75, label=LABELS["published"]),
                       Patch(facecolor=COLOURS["combined"], alpha=0.75, label=LABELS["combined"]),
                       Line2D([], [], color=COLOURS["single"], lw=0.6, ls=(0, (3, 2)),
                              label=f"C: ±{WITHIN:g} of the diagonal")]
            fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=4, handlelength=1.4)
            note = (f"A, B as figure2; C a 2D histogram ({len(edges) - 1} x {len(edges) - 1} bins from {lo:.1f} to 1, "
                    f"log colour scale, grey) of each spectrum's SA by the published model (x) and by the DLOmix "
                    f"single model (y), both against the measurement; diagonal solid, ±{WITHIN:g} dashed.")
        top = letter_top(fig, [a for a, _ in lettered]) if final else None  # the drafts: each letter on its panel
        for a, key in lettered:
            letter(fig, a, key, dx=-0.005, top=top)
        NOTES.figure(stem, height, save(fig, out, stem), note)
    NOTES.panel("figure2C.numbers", "the numbers behind C, the final build and both drafts (also `figure2C_numbers.csv`)",
                sources_c, counts, (), (), plotted=stats)


def supporting_base(inp, out):
    """S1 per-spectrum difference to the published models, S2 prediction agreement, S3-S5 by charge, length, energy."""
    print("figures S1-S5")
    data = base_models(inp)
    summary = inp.csv("reports/figures/01_base_models/summary.csv")
    # S1
    height = 2.4
    fig, ax = plt.subplots(figsize=(WIDTH * 0.6, height))
    fig.subplots_adjust(left=0.2, right=0.98, bottom=0.17, top=0.76)
    diffs = {(s, m): (data[s][m] - data[s]["koina"]).to_numpy() for s in SPLITS for m in ("single", "combined")}
    edge = max(abs(np.percentile(np.concatenate(list(diffs.values())), [1, 99])))
    ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
    printed = []
    ref = summary[summary["figure"] == "difference_to_koina"].set_index(["split", "model"])
    for i, split in enumerate(SPLITS):
        for m, side in (("single", -1), ("combined", 1)):
            y, dens = density(diffs[(split, m)], (-1, 1))
            half = dens / dens.max() * 0.4
            e = i + side * half
            ax.fill_betweenx(y, np.minimum(i, e), np.maximum(i, e), facecolor=COLOURS[m], edgecolor=COLOURS[m],
                             alpha=0.75, lw=0.4)
            q1, med, q3 = np.percentile(diffs[(split, m)], [25, 50, 75])
            assert f3(med) == f3(ref.loc[(split, m), "median"])
            ax.vlines(i + side * 0.05, q1, q3, color=INK, lw=1.4, zorder=3)
            ax.scatter([i + side * 0.05], [med], s=7, color="white", edgecolor=INK, lw=0.4, zorder=4)
            ax.annotate(f"{med:+.3f}", (i + side * 0.2, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 2),
                        textcoords="offset points", ha="center", va="bottom")
            printed.append((f"{split}, {LABELS[m]}, median", f"{med:+.3f}"))
    ax.set_ylim(-edge, edge)
    ax.set_xticks(range(2), [f"{s} test\nn = {len(data[s]):,}" for s in SPLITS])
    ax.set_xlim(-0.6, 1.6)
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("SA minus the published model's SA,\nsame spectrum (above 0: DLOmix better)")
    ax.legend(handles=[Patch(facecolor=COLOURS[m], alpha=0.75, label=f"{LABELS[m]} ({w})")
                       for m, w in (("single", "left"), ("combined", "right"))],
              loc="lower left", bbox_to_anchor=(0, 1.1), ncol=2, handlelength=1.0)
    out_share = np.mean(np.abs(np.concatenate(list(diffs.values()))) > edge)
    NOTES.panel("figureS1.A", "per-spectrum SA difference to the published Prosit 2020 models",
                [("runs/01_base_models/{hcd,cid,combined}/predictions.parquet", "spectral_angle, spectral_angle_koina"),
                 ("reports/figures/01_base_models/summary.csv", "figure == difference_to_koina: median, checked")],
                f"all test spectra (HCD {len(data['HCD']):,}, CID {len(data['CID']):,})", printed,
                [f"y axis symmetric at ±{edge:.3f} (the 1st and 99th percentiles): {out_share:.1%} of differences "
                 "outside it"])
    NOTES.figure("figureS1", height, save(fig, out, "figureS1"))

    # S2: agreement between predicted spectra
    agree = pd.read_parquet(inp.path("reports/figures/01_base_models/prediction_agreement.parquet"))
    pairs = {"single_koina": "single vs\npublished", "combined_koina": "combined vs\npublished",
             "combined_single": "combined vs\nsingle"}
    height = 2.4
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height), sharey=True)
    fig.subplots_adjust(left=0.1, right=0.99, bottom=0.2, top=0.78, wspace=0.08)
    lo = np.floor(min(np.percentile(agree[c], 5) for c in pairs) * 10) / 10
    ref = summary[summary["figure"] == "prediction_agreement"].set_index(["split", "model"])
    printed = []
    for ax, split in zip(axes, SPLITS):
        a = agree[agree["split"] == split]
        measured = data[split]["koina"].median()
        ax.axhline(measured, color=COLOURS["published"], lw=0.9, ls="--", zorder=1)
        printed.append((f"{split}, header: the dashed line's value", f3(measured)))
        for i, c in enumerate(pairs):
            y, dens = density(a[c].to_numpy(), (0, 1))
            half = dens / dens.max() * 0.35
            ax.fill_betweenx(y, i - half, i + half, facecolor="#b0b0b0", edgecolor="#8c8c8c", alpha=0.8, lw=0.4)
            q1, med, q3 = np.percentile(a[c], [25, 50, 75])
            assert f3(med) == f3(ref.loc[(split, c), "median"])
            ax.vlines(i, q1, q3, color=INK, lw=1.4, zorder=3)
            ax.scatter([i], [med], s=7, color="white", edgecolor=INK, lw=0.4, zorder=4)
            ax.annotate(f3(med), (i, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 2),
                        textcoords="offset points", ha="center", va="bottom")
            printed.append((f"{split}, {pairs[c].replace(chr(10), ' ')}, median", f3(med)))
        ax.set_xticks(range(3), list(pairs.values()))
        ax.set_xlim(-0.55, 2.55)
        ax.set_ylim(lo, 1.0)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", length=0)
        ax.text(0.0, 1.09, f"{split} test, n = {len(a):,}\ndashed: published model against the measured "
                f"spectra, {measured:.3f}", transform=ax.transAxes, va="bottom")
    axes[0].set_ylabel(f"SA between two predicted spectra\n(axis from {lo:.1f})")
    below = np.mean(np.concatenate([agree[c].to_numpy() for c in pairs]) < lo)
    NOTES.panel("figureS2.A", "agreement between two models' predictions of the same spectrum (HCD left, CID right)",
                [("reports/figures/01_base_models/prediction_agreement.parquet",
                  "split, single_koina, combined_koina, combined_single"),
                 ("runs/01_base_models/{hcd,cid}/predictions.parquet", "spectral_angle_koina (the dashed line)"),
                 ("reports/figures/01_base_models/summary.csv", "figure == prediction_agreement: median, checked")],
                f"all test spectra (HCD {len(data['HCD']):,}, CID {len(data['CID']):,})", printed,
                [f"y axis from {lo:.1f}: {below:.1%} of the pairs below it"])
    NOTES.figure("figureS2", height, save(fig, out, "figureS2"))

    # S3-S5: median SA per subgroup, from summary.csv
    subgroups = {"charge": ("S3", "precursor charge", SPLITS), "length": ("S4", "peptide length (residues)", SPLITS),
                 "energy": ("S5", "collision energy (aligned NCE)", ("HCD",))}
    for by, (key, xlabel, splits) in subgroups.items():
        s = summary[summary["figure"] == by]
        height = 2.3
        fig, axes = plt.subplots(1, len(splits), figsize=(WIDTH, height), squeeze=False, sharey=True)
        fig.subplots_adjust(left=0.085, right=0.99, bottom=0.26, top=0.8, wspace=0.08)
        printed = []
        for ax, split in zip(axes[0], splits):
            d = s[s["split"] == split]
            groups = list(dict.fromkeys(d["group"]))
            for k, m in enumerate(("koina", "single", "combined")):
                concept = "published" if m == "koina" else m
                v = d[d["model"] == m].set_index("group").loc[groups, "median"]
                ax.plot(np.arange(len(groups)) + (k - 1) * 0.12, v.to_numpy(), "o", ms=3.5, color=COLOURS[concept],
                        label=LABELS[concept], zorder=3)
            n = d[d["model"] == "koina"].set_index("group").loc[groups, "n"]
            ax.set_xticks(range(len(groups)), [f"{g}\n{int(c):,}" for g, c in zip(groups, n)], fontsize=7)
            for i in range(1, len(groups), 2):
                ax.axvspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
            ax.set_xlim(-0.5, len(groups) - 0.5)
            ax.grid(axis="x", visible=False)
            ax.tick_params(axis="x", length=0)
            ax.text(0.0, 1.03, f"{split} test", transform=ax.transAxes)
            ax.set_xlabel(f"{xlabel}; spectra under the label")
            printed.append((f"{split}, x labels: spectra per group", "; ".join(f"{g}: {int(c):,}" for g, c in
                                                                              zip(groups, n))))
        axes[0, 0].set_ylabel(SA)
        axes[0, 0].legend(loc="lower left", bbox_to_anchor=(0, 1.1), ncol=3)
        NOTES.panel(f"figure{key}.A", f"median SA by {xlabel.split(' (')[0]}: published, single and combined model",
                    [("reports/figures/01_base_models/summary.csv", f"figure == {by}: split, group, model, n, median")],
                    "all test spectra of each subgroup (n under each label)", printed,
                    ([] if by != "energy" else ["CID: the CID split has no aligned collision energy in the summary"])
                    + ["the per-spectrum distributions (tools/plot_base_models.py figures 6-8 draw violins); "
                       "medians only here"],
                    plotted=s.pivot_table(index=["split", "group"], columns="model", values="median", sort=False)
                    .reset_index())
        NOTES.figure(f"figure{key}", height, save(fig, out, f"figure{key}"))


# --- figure 3: fine-tuning

def strategy_handles(extra=()):
    h = [Line2D([], [], color=COLOURS[s], lw=1.4, marker="o", ms=3, label=s) for s in STRATEGIES]
    return h + list(extra)


def panel_sizes(axes, sizes, lo, hi, printed):
    """3A as small multiples: one panel per dataset, one x and y range."""
    most = sizes["n_train"].max()
    for ax, (data, label) in zip(axes, DATASETS.items()):
        d = sizes[sizes["dataset"] == data]
        base = d["base"].iloc[0]
        if base >= lo:
            ax.axhline(base, color=BASE, lw=1.0, ls=(0, (3, 2)), zorder=1)
        else:  # below the range: a marker on the bottom edge with its value
            ax.plot(90, lo, marker="v", ms=4, color=BASE, clip_on=False, zorder=5)
            ax.annotate(f"base model {f3(base)}", (90, lo), xytext=(5, 2), textcoords="offset points", va="bottom",
                        color=MUTED)
            printed.append((f"{label}: base model, below the axis", f3(base)))
        for s in STRATEGIES:
            c = d[(d["strategy"] == s) & (d["n_train"] > 0)].sort_values("n_train")
            ax.plot(c["n_train"], c["sa_median"], color=COLOURS[s], lw=1.2, marker="o", ms=2.6, mew=0.4,
                    mec="white", zorder=3)
            last = c[c["folder"] == "nall"]
            ax.plot(last["n_train"], last["sa_median"], "D", ms=3.4, color=COLOURS[s], mec="white", mew=0.4, zorder=4)
        ax.set_ylim(lo, hi)
        log_axis(ax)
        ax.set_xlim(60, most * 2.2)
        ax.set_xticks([100, 1e4, 1e6])
        ax.set_xticks([1e3, 1e5], minor=True)
        n_all = int(d.loc[d["folder"] == "nall", "n_train"].iloc[0])
        ax.text(0.04, 0.97, label, transform=ax.transAxes, va="top", ha="left")
        ax.text(0.96, 0.03 if base >= lo else 0.14, f"all: {n_all:,}", transform=ax.transAxes, va="bottom",
                ha="right", color=MUTED)
        printed.append((f"{label}: size of 'all' (bottom right)", f"{n_all:,}"))


def e3_groups(inp):
    """Experiment 3's 20 reported groups (decision 39: E3_LEFT_OUT dropped), best-fit start: base, start, both modes,
    all weights' forgetting; cross-checked between the CSVs. Also the forgetting table and its row count (notes)."""
    e3 = inp.csv("reports/figures/03_finetune_ptms/summary.csv")
    e3new = inp.csv("reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv")
    options = inp.csv("reports/figures/finetune_options/comparison.csv")
    forget = inp.csv("reports/forgetting/03_finetune_ptms.csv")
    forget_new = inp.csv("reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv")
    rows_json = json.loads(inp.path("reports/forgetting/03_finetune_ptms.json").read_text())
    bf = e3[e3["strategy"] == "best-fit"].set_index("ptm")
    bf_new = e3new[e3new["strategy"] == "best-fit"].set_index("ptm")
    opt = options.set_index("ptm")
    ft = forget[forget["strategy"] == "best-fit"].set_index("ptm")
    groups = pd.DataFrame({"base": bf["sa_median_base"], "start": bf["sa_median_before"], "all": bf["sa_median"]})
    groups["new"] = bf_new["sa_median"]
    groups["drop_all"] = ft["sa_median_drop"]
    if len(groups) != 22 or not set(E3_LEFT_OUT) <= set(groups.index):
        raise SystemExit(f"experiment 3: {len(groups)} groups; the 22 trained ones expected")
    groups = groups.drop(index=list(E3_LEFT_OUT))
    if len(groups) != E3_GROUPS or groups.isna().any().any():
        raise SystemExit(f"experiment 3: {len(groups)} groups or missing values; {E3_GROUPS} complete expected")
    assert np.allclose(opt.loc[groups.index, "best-fit: full fine-tuning, 1e-4"], groups["all"], atol=1e-12)
    assert np.allclose(opt.loc[groups.index, "best-fit: new token only, 1e-2"], groups["new"], atol=1e-12)
    assert np.allclose(opt.loc[groups.index, "best-fit: before"], groups["start"], atol=1e-12)
    assert np.allclose(bf_new.loc[groups.index, "sa_median_before"], groups["start"], atol=1e-12), \
        "new token only starts from another model than all weights"
    new_drops = forget_new.loc[forget_new["strategy"].notna(), "sa_median_drop"]
    assert (new_drops.abs() < 1e-12).all(), "new token only changes the unmodified spectra's SA"
    groups["d_ptm"] = groups["new"] - groups["all"]
    groups["d_unmod"] = groups["drop_all"]  # new token only: the base model's SA on them, so new - all = the drop
    return groups.sort_values("base", ascending=False), forget, rows_json


def figure3(inp, out):
    print("figure 3")
    sizes = inp.csv("reports/figures/02_finetune_all/sa_by_size.csv")
    gaps = inp.csv("reports/figures/02_finetune_all/gap_to_best_fit.csv")
    missing = set(DATASETS) - set(sizes["dataset"])
    if missing:
        raise SystemExit(f"sa_by_size.csv lacks {sorted(missing)}")
    for s in STRATEGIES:
        for data in DATASETS:
            n = len(sizes[(sizes["dataset"] == data) & (sizes["strategy"] == s) & (sizes["n_train"] > 0)])
            if n != 7:
                raise SystemExit(f"sa_by_size.csv: {data} {s} has {n} trained sizes, 7 expected")
    groups, forget, rows_json = e3_groups(inp)  # 3C, 3D

    height = 7.1
    fig = plt.figure(figsize=(WIDTH, height))
    outer = GridSpec(2, 1, figure=fig, left=0.165, right=0.985, top=0.935, bottom=0.06, height_ratios=[2.9, 3.9],
                     hspace=0.36)
    top = GridSpecFromSubplotSpec(1, 2, outer[0], width_ratios=[1.85, 1.0], wspace=0.22)
    grid_a = GridSpecFromSubplotSpec(2, 3, top[0], wspace=0.08, hspace=0.12)
    axes_a = [fig.add_subplot(grid_a[i, j]) for i in range(2) for j in range(3)]
    for ax in axes_a[1:]:
        ax.sharex(axes_a[0])
        ax.sharey(axes_a[0])
    lo, hi = 0.55, 0.95
    printed_a = []
    panel_sizes(axes_a, sizes, lo, hi, printed_a)
    for i, ax in enumerate(axes_a):
        ax.tick_params(labelleft=i % 3 == 0, labelbottom=i >= 3)
        if i >= 3:
            ax.set_xlabel("labelled spectra" if i == 4 else "")
    axes_a[0].set_ylabel(SA, y=-0.06)
    trained = sizes[sizes["n_train"] > 0]
    NOTES.panel("figure3.A", "median SA by labelled spectra, six datasets, three strategies",
                [("reports/figures/02_finetune_all/sa_by_size.csv", "dataset, strategy, n_train, folder, sa_median, "
                  "base")],
                f"{len(trained)} fine-tuned runs (6 datasets x 3 strategies x 7 sizes, the selected run at 1e-4); "
                "the diamond is 'all' at the dataset's true training size; each median SA over the dataset's test "
                "spectra", printed_a,
                ["size 0 (the strategies' starting models before training: 12 rows for mean and random; best-fit's "
                 "is `initial_sa_median` in the per-dataset summary.csv, not in sa_by_size.csv): a log axis has no 0; "
                 "figure 3C and S7 show starting points",
                 f"y axis {lo}-{hi}: no fine-tuned value outside it (lowest {trained['sa_median'].min():.3f}); the "
                 "citrullination base model (0.321) is a marker on the bottom edge"],
                plotted=trained.pivot_table(index=["dataset", "n_train"], columns="strategy", values="sa_median",
                                            sort=False).reset_index())

    # 3B
    ax_b = fig.add_subplot(top[1])
    ax_b.axvspan(60, 1000, color=BAND, lw=0, zorder=0)
    ax_b.text(75, 1.0, "≤ 1,000\nspectra", transform=ax_b.get_xaxis_transform(), va="top", ha="left", color=MUTED)
    ax_b.axhline(0, color=COLOURS["best-fit"], lw=1.0, zorder=2)
    ax_b.annotate("best-fit", (1.0, 0), xycoords=("axes fraction", "data"), xytext=(0, 2), textcoords="offset points",
                  ha="right", va="bottom", color=INK)
    shared = sorted(set.intersection(*[set(gaps[gaps["dataset"] == d]["n_train"]) for d in DATASETS]))
    for s in ("mean", "random"):
        g = gaps[gaps["strategy"] == s]
        for data in DATASETS:
            line = g[g["dataset"] == data].sort_values("n_train")
            ax_b.plot(line["n_train"], line["gap"], color=COLOURS[s], lw=0.6, alpha=0.45, zorder=2)
        med = g[g["n_train"].isin(shared)].groupby("n_train")["gap"].median()
        ax_b.plot(med.index, med.values, color=COLOURS[s], lw=1.8, marker="o", ms=3, mec="white", mew=0.4, zorder=3)
    log_axis(ax_b)
    ax_b.set_xlim(60, sizes["n_train"].max() * 2.2)
    ax_b.set_xticks([100, 1e3, 1e4, 1e5, 1e6])
    ax_b.set_xlabel("labelled spectra")
    ax_b.set_ylabel("median SA minus best-fit's (test)")
    ax_b.legend(handles=[Line2D([], [], color=COLOURS[s], lw=1.8, marker="o", ms=3, label=f"{s}: median of datasets")
                         for s in ("mean", "random")] +
                [Line2D([], [], color=MUTED, lw=0.6, alpha=0.6, label="one dataset")],
                loc="lower right", handlelength=1.6)
    medians_b = gaps[gaps["n_train"].isin(shared)].pivot_table(index="n_train", columns="strategy", values="gap",
                                                               aggfunc="median").reset_index()
    NOTES.panel("figure3.B", "mean and random minus best-fit, by dataset and size",
                [("reports/figures/02_finetune_all/gap_to_best_fit.csv", "dataset, n_train, gap, strategy")],
                f"{len(gaps)} differences (6 datasets x 7 sizes x 2 strategies); thin lines: one dataset each, ending "
                f"at its 'all' size; thick: the median over the six datasets at the sizes all share "
                f"({', '.join(f'{int(v):,}' for v in shared)})",
                [("shaded region label", "≤ 1,000 spectra")],
                ["the median line leaves out the 'all' sizes (each dataset's own size); the datasets' thin lines are "
                 "not named: the values are below"],
                plotted=pd.concat([gaps.pivot_table(index=["dataset", "n_train"], columns="strategy", values="gap",
                                                    sort=False).reset_index(),
                                   medians_b.assign(dataset="median of datasets")], ignore_index=True))

    # 3C
    bottom = GridSpecFromSubplotSpec(1, 2, outer[1], width_ratios=[1.15, 1.0], wspace=0.06)
    ax_c = fig.add_subplot(bottom[0])
    y = np.arange(len(groups))
    for yi, (_, r) in zip(y, groups.iterrows()):
        ax_c.plot([r["base"], r["start"]], [yi, yi], color=BASE, lw=0.8, zorder=2)
        ax_c.annotate("", (r["all"], yi), (r["start"], yi),
                      arrowprops=dict(arrowstyle="-|>", color=COLOURS["all weights"], lw=0.9, mutation_scale=6,
                                      shrinkA=2, shrinkB=1.5), zorder=3)
    ax_c.scatter(groups["base"], y, s=14, color=BASE, zorder=4, label="base model (unmodified residue)")
    ax_c.scatter(groups["start"], y, s=14, facecolor="white", edgecolor=COLOURS["best-fit"], lw=1.0, zorder=4,
                 label="after the vocabulary extension (best-fit)")
    ax_c.scatter(groups["all"], y, s=14, color=COLOURS["all weights"], zorder=5,
                 label="after fine-tuning all weights")
    for i in range(1, len(groups), 2):
        ax_c.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    ax_c.set_yticks(y, [name(t) for t in groups.index])
    ax_c.set_ylim(len(groups) - 0.5, -0.5)
    ax_c.tick_params(axis="y", length=0)
    ax_c.grid(axis="y", visible=False)
    ax_c.set_xlim(0.4, 1.0)
    ax_c.set_xlabel(SA)
    ax_c.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, handletextpad=0.3, labelspacing=0.25)
    plotted_c = groups[["base", "start", "all"]].rename(columns={"base": "base model", "start": "after extension",
                                                                 "all": "all weights"})
    plotted_c.insert(0, "UNIMOD", [unimod(t) for t in groups.index])
    plotted_c.insert(0, "group", [name(t) for t in groups.index])
    plotted_c.insert(0, "token", groups.index)
    NOTES.panel("figure3.C", f"{len(groups)} PTM groups: base model, after the vocabulary extension (best-fit), after fine-tuning "
                "all weights",
                [("reports/figures/03_finetune_ptms/summary.csv",
                  "strategy == best-fit: ptm, sa_median_base, sa_median_before, sa_median"),
                 ("reports/figures/finetune_options/comparison.csv", "best-fit columns: checked equal")],
                f"{len(groups)} groups (decision 39: without {', '.join(E3_LEFT_OUT)}), one fine-tuned model each "
                "(best-fit start, learning rate 1e-4); each value a median over "
                f"the group's test spectra; rows ordered by the base model's median SA, highest at the top",
                [], ["mean and random starts (Supporting Information: figure S7, and the per-group summary.csv)",
                     "the learning rate 1e-3 runs (03_finetune_ptms-lr1e-3)"], plotted=plotted_c.reset_index(drop=True))

    # 3D
    ax_d = fig.add_subplot(bottom[1], sharey=ax_c)
    panel_options(ax_d, groups, forget, rows_json, "figure3.D", names=False)

    handles = strategy_handles([Line2D([], [], color=BASE, lw=1.0, ls=(0, (3, 2)), label="base model (unmodified "
                                       "residue)"),
                                Line2D([], [], ls="", marker="D", ms=3.4, color=MUTED, label="all labelled spectra")])
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.12, 0.995), ncol=5)
    fig.canvas.draw()
    letter(fig, axes_a[0], "A", dy=0.005)
    letter(fig, ax_b, "B", dy=0.005)
    letter(fig, ax_c, "C", dy=0.004)
    letter(fig, ax_d, "D", dy=0.004)
    NOTES.figure("figure3", height, save(fig, out, "figure3"),
                 "3A as small multiples (2 x 3). The one-panel alternative is figure3_alt-3A-one-panel "
                 "(the small multiples read better: 18 crossing lines in one panel hide which dataset a line is).")
    figure3a_one_panel(sizes, out)


def panel_options(ax_d, groups, forget, rows_json, key, names):
    """Figure 3D (and S17): new token only minus all weights on each group's test spectra (bars), and all weights'
    drop on the unmodified spectra (circles); names: the group names on the y axis (3D shares 3C's)."""
    y = np.arange(len(groups))
    ax_d.axvline(0, color=MUTED, lw=0.8, zorder=2)
    for i in range(1, len(groups), 2):
        ax_d.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    better = np.where(groups["d_ptm"] > 0, COLOURS["new token only"], COLOURS["all weights"])
    ax_d.barh(y, groups["d_ptm"], height=0.62, color=better, zorder=3)
    ax_d.scatter(groups["d_unmod"], y, s=16, facecolor="white", edgecolor=INK, lw=0.9, zorder=4)
    ax_d.tick_params(axis="y", length=0, labelleft=False)
    if names:
        ax_d.set_yticks(y, [name(t) for t in groups.index])
        ax_d.set_ylim(len(groups) - 0.5, -0.5)
        ax_d.tick_params(axis="y", labelleft=True)
    ax_d.grid(axis="y", visible=False)
    lo_d = min(groups["d_ptm"].min(), 0) - 0.01
    hi_d = max(groups["d_unmod"].max(), groups["d_ptm"].max()) + 0.01
    ax_d.set_xlim(lo_d, hi_d)
    ax_d.set_xlabel("median SA, new token only minus all weights")
    wins_all = int((groups["d_ptm"] < 0).sum())
    ax_d.text(0.98, 0.47, "new token only:\nunmodified spectra\nunchanged (0 by design)",
              transform=ax_d.transAxes, ha="right", va="center", color=MUTED)
    ax_d.legend(handles=[Patch(color=COLOURS["all weights"], label="PTM test spectra: all weights better"),
                         Patch(color=COLOURS["new token only"], label="PTM test spectra: new token only better"),
                         Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=INK,
                                label=f"{rows_json['rows']:,} unmodified spectra (drop of all weights)")],
                loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, handlelength=1.0, labelspacing=0.25)
    plotted_d = pd.DataFrame({"group": [name(t) for t in groups.index], "new token only": groups["new"].to_numpy(),
                              "all weights": groups["all"].to_numpy(), "new minus all (PTM test)": groups["d_ptm"]
                              .to_numpy(), "drop of all weights (unmodified)": groups["d_unmod"].to_numpy()})
    NOTES.panel(key, "new token only against all weights: on the PTM's test spectra, and the drop on "
                "unmodified spectra",
                [("reports/figures/finetune_options/comparison.csv",
                  "ptm, 'best-fit: full fine-tuning, 1e-4', 'best-fit: new token only, 1e-2'"),
                 ("reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv",
                  "strategy == best-fit: sa_median (checked equal)"),
                 ("reports/forgetting/03_finetune_ptms.csv", "strategy == best-fit: ptm, sa_median_drop"),
                 ("reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv",
                  "sa_median_drop: checked 0 for every group")],
                f"{len(groups)} groups (decision 39: without {', '.join(E3_LEFT_OUT)}), best-fit start; the drop on "
                f"{rows_json['rows']:,} unmodified Prosit-2020 test spectra (seed {rows_json['seed']}, base model median {forget.loc[forget['ptm'] == 'base', 'sa_median'].iloc[0]:.3f})",
                [("bottom right note", "0 (new token only: no change on the unmodified spectra)")],
                ["mean and random starts", f"all weights better on the PTM's test spectra in {wins_all} of "
                 f"{len(groups)} groups (not printed in the panel; for the text)"], plotted=plotted_d)


def figure_s17(inp, out):
    """S17 (the manuscript's S9 in v2.2, exchange/request_figures_v2.2.md item 3): figure 3D on its own, the group
    names on the y axis: the two ways of fine-tuning per group and the forgetting of all weights."""
    print("figure S17")
    groups, forget, rows_json = e3_groups(inp)
    e3 = inp.csv("reports/figures/03_finetune_ptms/summary.csv").set_index(["strategy", "ptm"])
    height = 3.6
    fig, ax = plt.subplots(figsize=(WIDTH * 0.62, height))
    fig.subplots_adjust(left=0.3, right=0.97, bottom=0.12, top=0.78)
    panel_options(ax, groups, forget, rows_json, "figureS17.A", names=True)
    gain = e3.loc["best-fit"].loc[groups.index, "gain"]
    rho = lambda a, b: pd.Series(a).corr(pd.Series(b), method="spearman")  # noqa: E731
    stats = pd.DataFrame({"quantity": [
        "Spearman: new token only minus all weights (PTM test) against the start (best-fit, after the extension)",
        "Spearman: all weights' drop on unmodified spectra against its gain (sa_median - sa_median_before)",
        "Spearman: all weights' drop against the start",
        "median SA: base / after the extension / all weights / new token only",
        "groups within ±0.01 (new token only minus all weights) / all weights higher / new token only higher"],
        "value": [f"{rho(groups['d_ptm'].to_numpy(), groups['start'].to_numpy()):+.2f}",
                  f"{rho(groups['drop_all'].to_numpy(), gain.to_numpy()):+.2f}",
                  f"{rho(groups['drop_all'].to_numpy(), groups['start'].to_numpy()):+.2f}",
                  " / ".join(f3(groups[c].median()) for c in ("base", "start", "all", "new")),
                  f"{int((groups['d_ptm'].abs() <= 0.01).sum())} / {int((groups['d_ptm'] < 0).sum())} / "
                  f"{int((groups['d_ptm'] > 0).sum())}"]})
    NOTES.panels["figureS17.A"]["sources"].append(("reports/figures/03_finetune_ptms/summary.csv",
                                                    "strategy == best-fit: gain (for the correlation below)"))
    NOTES.figure("figureS17", height, save(fig, out, "figureS17"),
                 "The manuscript's Figure S9 (v2.2). Figure 3D's panel (figure3.D) with the group names; rows ordered by "
                 "the base model's median SA, as figure3P's D. Numbers for the text, from the plotted values "
                 "(best-fit start, the reported groups):\n\n" + markdown(stats))


def figure3a_one_panel(sizes, out):
    """3A's alternative: one panel, 18 lines (colour = strategy, the dataset named at the line's end)."""
    height = 3.0
    fig, ax = plt.subplots(figsize=(WIDTH * 0.62, height))
    fig.subplots_adjust(left=0.12, right=0.76, bottom=0.14, top=0.88)
    ends = []
    for data, label in DATASETS.items():
        d = sizes[(sizes["dataset"] == data) & (sizes["n_train"] > 0)]
        for s in STRATEGIES:
            c = d[d["strategy"] == s].sort_values("n_train")
            ax.plot(c["n_train"], c["sa_median"], color=COLOURS[s], lw=1.0, marker="o", ms=2.2, alpha=0.9)
        last = d[(d["folder"] == "nall") & (d["strategy"] == "best-fit")].iloc[0]
        ends.append([last["n_train"], last["sa_median"], label])
    ends.sort(key=lambda e: e[1])
    for k in range(1, len(ends)):  # one line height apart
        ends[k][1] = max(ends[k][1], ends[k - 1][1] + 0.017)
    for x, yv, label in ends:
        ax.annotate(label, (1.0, yv), xycoords=("axes fraction", "data"), xytext=(3, 0), textcoords="offset points",
                    va="center", annotation_clip=False)
    log_axis(ax)
    ax.set_xlim(60, sizes["n_train"].max() * 1.5)
    ax.set_ylim(0.6, 0.95)
    ax.set_xlabel("labelled spectra")
    ax.set_ylabel(SA)
    ax.legend(handles=strategy_handles(), loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3)
    fig.text(0.01, 0.99, "A (alternative)", fontweight="bold", fontsize=8, va="top")
    NOTES.figure("figure3_alt-3A-one-panel", height, save(fig, out, "figure3_alt-3A-one-panel"),
                 "Alternative to 3A only (not composed): the same values in one panel; datasets named at the right "
                 "edge at their best-fit 'all' value (nudged apart); base models not drawn (six more lines).")


ZERO = 30  # where size 0 (the start, before training) sits on the log axis, left of the smallest size


def grid_2x3(fig, spec, share=None, hspace=0.12, wspace=0.08):
    """Six datasets as 2 x 3 small multiples, one x and y range (share: another grid's first axes, for its range);
    tick labels on the outer edges only."""
    g = GridSpecFromSubplotSpec(2, 3, spec, wspace=wspace, hspace=hspace)
    axes = [fig.add_subplot(g[i, j]) for i in range(2) for j in range(3)]
    first = share or axes[0]
    for i, ax in enumerate(axes):
        if ax is not first:
            ax.sharex(first)
            ax.sharey(first)
        ax.tick_params(labelleft=i % 3 == 0, labelbottom=i >= 3)
    return axes


def size_axis(ax, most, start=True):
    log_axis(ax)
    ax.set_xlim(ZERO * 0.7 if start else 60, most * 2.2)
    ax.set_xticks(([ZERO] if start else []) + [1e3, 1e5], (["0"] if start else []) + ["1k", "100k"])
    ax.set_xticks([100, 1e4, 1e6], minor=True)  # labelled 100, 10k, 1M would touch "0" and the next panel's


TWO_A = "reports/figures/02a_finetune_options-lr1e-3"  # 2A's reported runs: new token only at 1e-3 (decision 35)


def figure3_variant_b(inp, out):
    """Figure 3, variant B (docs/handoff_paper_variant_b.md): experiment 2A in place of experiment 2.
    A all weights and C new token only, median SA by labelled spectra (the same axes), B all weights' forgetting by
    labelled spectra, D experiment 3: per group the base model, the start after the vocabulary extension and the
    fine-tuned model (as figure 3C)."""
    print("figure 3, variant B")
    comp = inp.csv(f"{TWO_A}/comparison.csv")
    forg = inp.csv(f"{TWO_A}/forgetting.csv")
    sizes = inp.csv("reports/figures/02_finetune_all/sa_by_size.csv")
    comp["size"], forg["size"] = comp["size"].astype(str), forg["size"].astype(str)
    modes = {"all weights": "sa_median: all weights, 1e-4", "new token only": "sa_median: new token only, 1e-3"}
    if set(comp["dataset"]) != set(DATASETS) or len(comp) != 138:
        raise SystemExit(f"02a comparison.csv: {len(comp)} rows for {sorted(set(comp['dataset']))}; 138 expected "
                         "(6 datasets x 3 strategies x 7 sizes, plus size 0 of mean and random)")
    # A's values are experiment 2's, as figure 3A draws them
    check = comp[comp["n_train"] > 0].assign(folder=lambda c: "n" + c["size"]).merge(
        sizes, on=["dataset", "strategy", "folder"], validate="1:1")  # by folder: oglcnac's n20000 is its nall
    assert len(check) == 126 and np.allclose(check[modes["all weights"]], check["sa_median"], atol=1e-12), \
        "2A's all-weights SA differs from experiment 2's sa_by_size.csv"
    base = sizes.groupby("dataset")["base"].first()
    trained_forg = forg[forg["strategy"].notna() & (forg["n_train"] > 0)]
    new_forg = trained_forg[trained_forg["mode"].str.startswith("new token only")]
    assert len(new_forg) == 126 and (new_forg["sa_median_drop"].abs() < 1e-12).all(), \
        "new token only changes the unmodified spectra's SA"
    drops = trained_forg[trained_forg["mode"].str.startswith("all weights")]
    assert len(drops) == 126
    starts = {}  # the strategy's start before training: size 0 for mean and random, best-fit's at 100 spectra
    for (data, s), d in comp.groupby(["dataset", "strategy"]):
        row = d[d["size"] == ("100" if s == "best-fit" else "0")].iloc[0]
        starts[(data, s)] = row["start"] if s == "best-fit" else row[modes["all weights"]]
        if s != "best-fit":  # the two modes share the start
            assert abs(row[modes["new token only"]] - starts[(data, s)]) < 1e-12
    bf_start = comp[comp["strategy"] == "best-fit"].groupby("dataset")["start"].agg(lambda v: v.max() - v.min())
    groups, _, rows_json = e3_groups(inp)
    most = comp["n_train"].max()
    lo, hi = 0.55, 0.95

    height = 7.6
    fig = plt.figure(figsize=(WIDTH, height))
    outer = GridSpec(2, 1, figure=fig, left=0.1, right=0.985, top=0.91, bottom=0.06, height_ratios=[2.7, 3.6],
                     hspace=0.36)
    top = GridSpecFromSubplotSpec(1, 2, outer[0], wspace=0.1)
    bottom = GridSpecFromSubplotSpec(1, 2, outer[1], width_ratios=[1.0, 0.95], wspace=0.42)

    def sa_panel(axes, mode, key):
        printed = []
        for ax, (data, label) in zip(axes, DATASETS.items()):
            d = comp[comp["dataset"] == data]
            b = base[data]
            if b >= lo:
                ax.axhline(b, color=BASE, lw=1.0, ls=(0, (3, 2)), zorder=1)
            else:
                ax.plot(ZERO * 0.8, lo, marker="v", ms=4, color=BASE, clip_on=False, zorder=5)
                ax.annotate(f"base model {f3(b)}", (ZERO * 0.8, lo), xytext=(5, 2), textcoords="offset points",
                            va="bottom", color=MUTED)
                printed.append((f"{label}: base model, below the axis", f3(b)))
            for s in STRATEGIES:
                c = d[(d["strategy"] == s) & (d["n_train"] > 0)].sort_values("n_train")
                s0 = starts[(data, s)]
                ax.plot([ZERO, c["n_train"].iloc[0]], [s0, c[modes[mode]].iloc[0]], color=COLOURS[s], lw=0.7,
                        ls=":", zorder=2)
                ax.plot(ZERO, s0, "o", ms=3.0, mfc="white", mec=COLOURS[s], mew=0.8, zorder=4)
                ax.plot(c["n_train"], c[modes[mode]], color=COLOURS[s], lw=1.2, marker="o", ms=2.6, mew=0.4,
                        mec="white", zorder=3)
                last = c[c["size"] == "all"]
                ax.plot(last["n_train"], last[modes[mode]], "D", ms=3.4, color=COLOURS[s], mec="white", mew=0.4,
                        zorder=4)
            ax.set_ylim(lo, hi)
            size_axis(ax, most)
            ax.text(0.04, 0.97, label, transform=ax.transAxes, va="top", ha="left")
        axes[0].set_ylabel(SA, y=-0.06)
        axes[1].set_title(f"fine-tuning {mode}", color=COLOURS[mode], fontweight="bold")
        axes[4].set_xlabel("labelled spectra")
        trained = comp[comp["n_train"] > 0]
        NOTES.panel(f"figure3B.{key}", f"{mode}: median SA by labelled spectra, six datasets, three strategies",
                    [(f"{TWO_A}/comparison.csv",
                      f"dataset, strategy, size, n_train, start, '{modes[mode]}'"),
                     ("reports/figures/02_finetune_all/sa_by_size.csv",
                      "base" + ("; sa_median checked equal to the all-weights column" if mode == "all weights" else ""))],
                    f"{len(trained)} runs (6 datasets x 3 strategies x 7 sizes; all weights at 1e-4, new token only at "
                    "1e-3 (decision 35), both from the same starting models); the diamond is 'all'; the hollow marker "
                    "at 0 is the start before training (mean, random: size 0; best-fit: its start at 100 spectra), joined to "
                    "the first trained size by a dotted line", printed,
                    [f"best-fit's start per size: it searches the training spectra, so it changes with the size, by "
                     f"at most {bf_start.max():.3f} (per dataset: "
                     + ", ".join(f"{DATASETS[k]} {v:.3f}" for k, v in bf_start.items()) + "); the panel shows the "
                     "start at 100 spectra", "the selected learning rate and best epoch (in comparison.csv)"],
                    plotted=trained.pivot_table(index=["dataset", "n_train"], columns="strategy",
                                                values=modes[mode], sort=False).reset_index())

    axes_a = grid_2x3(fig, top[0])
    sa_panel(axes_a, "all weights", "A")
    axes_c = grid_2x3(fig, top[1], share=axes_a[0])
    sa_panel(axes_c, "new token only", "C")
    for ax in axes_c:
        ax.tick_params(labelleft=False)
    axes_c[0].set_ylabel("")

    # B: all weights' forgetting
    axes_b = grid_2x3(fig, bottom[0])
    lo_b = -0.25  # forgetting drawn as the change in SA, a loss below 0; room for the dataset's name below the lines
    for ax, (data, label) in zip(axes_b, DATASETS.items()):
        d = drops[drops["dataset"] == data]
        ax.axhline(0, color=COLOURS["new token only"], lw=1.4, zorder=2)
        for s in STRATEGIES:
            c = d[d["strategy"] == s].sort_values("n_train")
            ax.plot(c["n_train"], -c["sa_median_drop"], color=COLOURS[s], lw=1.2, marker="o", ms=2.6, mew=0.4,
                    mec="white", zorder=3)
            last = c[c["size"] == "all"]
            ax.plot(last["n_train"], -last["sa_median_drop"], "D", ms=3.4, color=COLOURS[s], mec="white", mew=0.4,
                    zorder=4)
        ax.set_ylim(lo_b, 0.025)
        size_axis(ax, most, start=False)
        ax.text(0.04, 0.03, label, transform=ax.transAxes, va="bottom", ha="left")
    axes_b[2].annotate("new token only:\nno change", (0.96, 0), xycoords=("axes fraction", "data"), xytext=(0, -3),
                       textcoords="offset points", ha="right", va="top", ma="right", color=COLOURS["new token only"])
    axes_b[0].set_ylabel(f"forgetting: change in median SA\non {rows_json['rows']:,} unmodified spectra", y=-0.06)
    axes_b[4].set_xlabel("labelled spectra")
    if -drops["sa_median_drop"].min() > 0.025 or -drops["sa_median_drop"].max() < lo_b:
        raise SystemExit("figure 3B variant B: a forgetting value outside the axis")
    NOTES.panel("figure3B.B", "forgetting of all weights by labelled spectra, six datasets, three strategies",
                [(f"{TWO_A}/forgetting.csv",
                  "dataset, mode, strategy, size, n_train, sa_median_drop (new token only: checked 0 in all 126 rows)")],
                f"126 all-weights runs; drawn as the change from the base model's median SA (minus the drop: a "
                f"loss is below 0) "
                f"({forg['base'].dropna().iloc[0]:.3f}) on {rows_json['rows']:,} unmodified Prosit-2020 test spectra "
                f"(seed {rows_json['seed']}); the line at 0 is new token only (all 126 runs); the diamond is 'all'",
                [("pyro-glu from E panel, under the zero line", "new token only: no change")],
                ["size 0 (no training, no forgetting)"],
                plotted=drops.pivot_table(index=["dataset", "n_train"], columns="strategy", values="sa_median_drop",
                                          sort=False).reset_index())

    # D: experiment 3, as figure 3C (OS: its best view), with the group names
    ax_d = panel_e3(fig, bottom[1], groups, "figure3B")

    handles = strategy_handles([Line2D([], [], ls="", marker="o", ms=3.4, mfc="white", mec=MUTED,
                                       label="start, before training"),
                                Line2D([], [], color=BASE, lw=1.0, ls=(0, (3, 2)), label="base model (unmodified "
                                       "residue)"),
                                Line2D([], [], ls="", marker="D", ms=3.4, color=MUTED, label="all labelled spectra")])
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 0.995), ncol=6)
    fig.canvas.draw()
    for ax, text in ((axes_a[0], "A"), (axes_c[0], "C"), (axes_b[0], "B"), (ax_d, "D")):
        letter(fig, ax, text, dy=0.004)
    NOTES.figure("figure3B", height, save(fig, out, "figure3B"),
                 "Variant B of figure 3 (docs/handoff_paper_variant_b.md): A and C on the same axes; D is figure "
                 "3C's view of experiment 3. New token only is at rate 1e-3 in C (2A's reported runs, decision 35) "
                 "and at 1e-2 in D (experiment 3's design). Built only with `--only 3B`; figure 3 stays as it is.")


PAX = "reports/figures/peptide_axis"  # the peptide axis (decision 38): cells.csv, groups_e3.csv (tools/peptide_axis_cells.py)
# the extended table of the stage-1 replicates, written beside cells.csv so the design table is not overwritten
# (exchange/request_figure3_replicates_v2.6.md, item 3; docs/reruns.md, F3-4): figure3R2's input, nothing else reads it
PAX_REPLICATES = f"{PAX}/replicates"
ZERO_P = 10  # size 0 on the peptide axis, left of K = 25
STARTS = STRATEGIES + ["unmodified"]  # decision 37: the new token's row copied from its residue's
START_COLOURS = {**{s: COLOURS[s] for s in STRATEGIES}, "unmodified": BASE}  # the base model's own reading, trainable
DODGE = {s: 10 ** (0.03 * (i - 1.5)) for i, s in enumerate(STARTS)}  # the four starts side by side at one K


def peptide_axis(ax, most, start=True):
    log_axis(ax)
    ax.set_xlim(ZERO_P * 0.7 if start else 17, most * 2.2)
    if FINAL:  # item 3.4: 25, 100, 1k and 10k labelled; a break mark between 0 and 25, where 0 is off the log scale
        ax.set_xticks(([ZERO_P] if start else []) + [25, 100, 1e3, 1e4],
                      (["0"] if start else []) + ["25", "100", "1k", "10k"])
        ax.set_xticks([], minor=True)
        if start:
            axis_break(ax, np.sqrt(ZERO_P * 25))
        return
    ax.set_xticks(([ZERO_P] if start else []) + [100, 1e4], (["0"] if start else []) + ["100", "10k"])
    ax.set_xticks([1e3], minor=True)


def axis_break(ax, x):
    """A break mark on the x axis at x (data): a gap in the spine and two slanted strokes."""
    trans = ax.get_xaxis_transform()
    ax.plot([x], [0], transform=trans, marker="s", ms=3.2, mfc="white", mec="none", clip_on=False, zorder=10)
    for dx in (-1.1, 1.1):
        shift = matplotlib.transforms.ScaledTranslation(dx / 72, 0, ax.figure.dpi_scale_trans)
        ax.plot([x], [0], transform=trans + shift, marker=[(-0.6, -1), (0.6, 1)], ms=4.5, mew=0.6, color=MUTED,
                clip_on=False, zorder=11)


# the K that cells.csv holds three seeds for: 25 and 50 from P-3, 100 and 250 from the stage-1 replicates
# (exchange/request_figure3_replicates_v2.6.md, item 1). figure3R2 aggregates all four, every other figure the
# first two, so the figures built before the replicates keep their data (3P, 3R, S6)
SEED_KS, SEED_KS_V1 = ["25", "50", "100", "250"], ["25", "50"]
SEED_BAND = 0.18  # figure3R2b: the opacity of the band between the three seeds' minimum and maximum


PAX_ALL_CELLS = 48  # cells.csv's "all" cells: experiment 2's nall and the unmodified start's pall


def pax_rows(cells):
    """The rows a complete cells.csv holds: every (dataset, mode, start) at every (seed, K) the file carries, minus
    the K at or above a dataset's peptides, plus the "all" cells. Derived, so the replicates of a later stage raise
    it by themselves; a missing run still leaves the file short."""
    from peptide_axis_cells import TOTALS
    axis = cells[cells["K"] != "all"]
    pairs = {(r.seed, r.K) for r in axis.itertuples()}
    keys = {(r.dataset, r.mode, r.start) for r in axis.itertuples()}
    return sum(int(k) < TOTALS[data] for data, _, _ in keys for _, k in pairs) + PAX_ALL_CELLS


def pin_seeds(d, ks):
    """Only the replicate seeds at the K a figure aggregates; seed 42 everywhere else."""
    return d[(d["seed"] == 42) | d["K"].isin(ks)]


def pax_series(d, column, how="mean"):
    """One start's line: per K the mean or median over its seeds (three at the pinned K, else seed 42) and their
    range; `mid` is whichever was asked for."""
    g = d.groupby("x")[column]
    return pd.DataFrame({"mid": g.median() if how == "median" else g.mean(),
                         "lo": g.min(), "hi": g.max(), "n": g.size()}).reset_index()


REPLAY = "reports/replay/results.csv"  # decision 36: one row per replay run and per 0:1 arm (tools/replay_pool.py)
REPLAY_RATIO = "1:1"  # old : new, the overlay in figure 3R (exchange/request_figures_v2.4.md, item 1)
REPLAY_KS = ["100", "500", "all"]
REPLAY_A_KS = ["500", "all"]  # figure3R2d: the replay squares in panel A (not at K = 100: one draw against a median)
D_LIM, D_BAND = 0.03, 0.01  # figure3R2e's panel D: the y range and the light band, both symmetric
D_MARKS = {"100": ("o", 3.0), "500": ("s", 3.2), "all": ("D", 3.2)}  # one marker per K, as the figure uses them
MS_REPLAY = 3.4  # figure3R2d: the replay square's size in points; two markers closer than this overlap on the page


def replay_overlay(inp, cells):
    """Figure 3R's replay markers: per dataset and K in REPLAY_KS, the best-fit run with replay at REPLAY_RATIO (or,
    where that ratio was not run, the highest one that was), next to the same cell without replay. The 0:1 arm must be
    the peptide-axis or experiment-2 run of cells.csv (same forgetting, same SA)."""
    r = inp.csv(REPLAY)
    r["K"] = r["K"].astype(str)
    plain = cells[(cells["start"] == "best-fit") & (cells["mode"] == "all weights") & (cells["seed"] == 42)]
    plain = plain.set_index(["dataset", "K"])
    zero = r[r["ratio"] == "0:1"].set_index(["data", "K"])
    assert np.allclose(zero["forget"], plain.loc[zero.index, "forgetting"], atol=1e-12) and \
        np.allclose(zero["sa"], plain.loc[zero.index, "sa_median"], atol=1e-12), "replay's 0:1 arm is not cells.csv's run"
    old = lambda q: float(q.split(":")[0]) / float(q.split(":")[1])  # noqa: E731
    rows = []
    for data in DATASETS:
        for k in REPLAY_KS:
            arms = r[(r["data"] == data) & (r["K"] == k) & (r["ratio"] != "0:1")]
            if arms.empty:  # the cell was not run (phosphorylation 'all'; O-GlcNAc has fewer than 500 peptides)
                continue
            exact = arms[arms["ratio"] == REPLAY_RATIO]
            a = exact.iloc[0] if len(exact) else arms.loc[arms["ratio"].map(old).idxmax()]
            p = plain.loc[(data, k)]
            rows.append({"dataset": data, "K": k, "x": int(p["x"]), "ratio": a["ratio"],
                         "forgetting without replay": p["forgetting"], "forgetting with replay": a["forget"],
                         "reduction": 1 - a["forget"] / p["forgetting"], "SA without replay": p["sa_median"],
                         "SA with replay": a["sa"]})
    return pd.DataFrame(rows)


def figure3_replay(inp, out):
    """Figure 3R (exchange/request_figures_v2.4.md, item 1): figure 3P's A, C and B as A, B and C, without D (the 20
    modified residues move to figure 4_e3), with best-fit's replay at 1:1 drawn in C."""
    figure3_peptide_axis(inp, out, stem="figure3R")


def figure3_replicates(inp, out):
    """Figure 3R2 (exchange/request_figure3_replicates_v2.6.md, item 3 and the paper session's reply): figure 3R
    from the stage-1 replicates, the median of the three seeds at K = 25 to 250, the manuscript's legend wording,
    in three variants from the same numbers: a (figure3R2) without the seeds, as D4 asks; b (figure3R2b) with their
    range in every panel; c (figure3R2c) the hybrid OS chose on 17 Dec, the range in A and B and none in C, where the
    bands overlap and end in hard edges at K = 250. a and b stay as they are."""
    for stem in ("figure3R2", "figure3R2b", "figure3R2c"):
        figure3_peptide_axis(inp, out, stem=stem, pax=PAX_REPLICATES)


def figure3_replay_cost(inp, out):
    """Figure 3's two drafts of what replay costs on the new modification (exchange/request_main_v2.8_pools_replay.md,
    request 2, D2), both from figure3R2c, which stays: d (figure3R2d) the replay runs as open squares in panel A at
    K = 500 and all peptides; e (figure3R2e) a panel D with the paired difference. OS picks one by eye."""
    for stem in ("figure3R2d", "figure3R2e"):
        figure3_peptide_axis(inp, out, stem=stem, pax=PAX_REPLICATES)


def figure3_peptide_axis(inp, out, stem="figure3P", pax=PAX):
    """Figure 3 on the peptide axis (exchange/plan_peptide_axis.md section 5.2): figure 3B's four panels with
    x = labelled peptides K: A all weights, B its forgetting, C new token only, four starts each; D experiment 3.
    stem figure3R: A all weights, B new token only, C forgetting in one row with the replay overlay; no D.
    stem figure3R2: 3R's layout, the median of three seeds up to K = 250 and no seed bars."""
    r3 = stem in ("figure3R", "figure3R2", "figure3R2b", "figure3R2c", "figure3R2d", "figure3R2e")
    med = stem.startswith("figure3R2")  # the median of three seeds at every K of SEED_KS
    # variants b and c: the range of the three seeds as a shaded band per line, at K = 25 to 250 only, nothing above
    # (D4 unchanged; a comparison. Addendum of 16 Dec 2026: no added points, whiskers or markers). c keeps the
    # forgetting panel without bands (OS, 17 Dec)
    bars = stem in ("figure3R2b", "figure3R2c", "figure3R2d", "figure3R2e")
    bars_c = stem == "figure3R2b"  # the forgetting panel's bands
    # the cost of replay on the new modification (exchange/request_main_v2.8_pools_replay.md, request 2): both drafts
    # start from figure3R2c. d: the replay runs as open squares in A, at K = 500 and all peptides only (at K = 100 the
    # panel shows the median of three draws and the replay run is one draw). e: a panel D with the paired difference.
    replay_a = stem == "figure3R2d"
    panel_d = stem == "figure3R2e"
    replay_marks = []  # 3R2d: (axes, dataset, K, x, SA with replay, SA without, is 'all') per square, measured below
    names = []  # the final build: (axes, the dataset's name above it), checked clear of the data
    headers = []  # the final build: A's and B's headers, the letters level with them
    seed_ks = SEED_KS if med else SEED_KS_V1
    how = "median" if med else "mean"
    peptides_label = f"{'labeled' if med else 'labelled'} peptides (K)"
    aggregate = f"the {how} of seeds 42, 43, 44" + (" (K = 25 to 250)" if med else " (K = 25, 50)")
    print(f"figure 3, peptide axis" + (", replay overlay (3R)" if r3 and not med else "")
          + (", medians of three seeds (3R2)" if med else ""))
    cells = inp.csv(f"{pax}/cells.csv")
    cells["K"] = cells["K"].astype(str)
    expected = pax_rows(cells)
    if len(cells) != expected or set(cells["dataset"]) != set(DATASETS) or cells["forgetting"].isna().any():
        raise SystemExit(f"{pax}/cells.csv: {len(cells)} rows; {expected} complete expected "
                         f"({expected - PAX_ALL_CELLS} on the peptide axis, {PAX_ALL_CELLS} 'all')")
    assert (cells.loc[cells["seed"] != 42, "K"].isin(SEED_KS)).all(), f"replicate seeds outside K = {SEED_KS}"
    cells = pin_seeds(cells, seed_ks)  # the other figures keep the seeds they were built with
    cells["x"] = cells["K"].where(cells["K"] != "all", cells["peptides_train"] + cells["peptides_val"]).astype(int)
    small = cells[cells["K"].isin(seed_ks)].groupby(["dataset", "mode", "start", "K"]).size()
    assert (small == 3).all(), f"K = {', '.join(seed_ks)}: three seeds expected in every cell"
    new = cells[cells["mode"] == "new token only"]
    assert (new["forgetting"].abs() < 1e-12).all(), "new token only changes the unmodified spectra's SA"
    sizes = inp.csv("reports/figures/02_finetune_all/sa_by_size.csv")
    base = sizes.groupby("dataset")["base"].first()
    first = cells[(cells["seed"] == 42) & (cells["K"] == "25")].set_index(["dataset", "mode", "start"])
    starts = first["sa_median_start"]  # best-fit: its start at K = 25 (one per size); the others: their size 0
    unmod = starts.xs("unmodified", level="start").groupby(level="dataset").first()
    assert (abs(unmod - base[unmod.index]) < 1e-5).all(), "the unmodified start differs from the base model"
    bf = cells[(cells["start"] == "best-fit") & (cells["seed"] == 42) & (cells["mode"] == "all weights")]
    bf_start = bf.groupby("dataset")["sa_median_start"].agg(lambda v: v.max() - v.min())
    groups, _, rows_json = e3_groups(inp)
    labelled = inp.csv(f"{pax}/groups_e3.csv").set_index("ptm")
    if not set(groups.index) <= set(labelled.index):
        raise SystemExit(f"{pax}/groups_e3.csv: lacks some of experiment 3's {len(groups)} reported groups")
    most = cells["x"].max()
    lo, hi, lo_b = 0.55, 0.95, -0.25
    for column, (a, b) in (("sa_median", (lo, hi)), ("forgetting", (-0.025, -lo_b))):
        if cells[column].min() < a or cells[column].max() > b:
            raise SystemExit(f"figure 3P: a value of {column} outside the axis")

    if r3 and panel_d:  # 3R2e: A, B and C as in 3R2c, D below them; the width is unchanged (request 2)
        height = 6.4
        fig = plt.figure(figsize=(WIDTH, height))
        outer = GridSpec(3, 1, figure=fig, left=0.125, right=0.985, top=0.893, bottom=0.068,
                         height_ratios=[2.7, 1.25, 0.95], hspace=0.44)
    elif r3 and FINAL:  # items 3.2, 3.3: the names above the panels and C's own legend need room
        height = FINAL_F3_HEIGHT
        fig = plt.figure(figsize=(WIDTH, height))
        outer = GridSpec(2, 1, figure=fig, left=0.125, right=0.985, top=0.885, bottom=0.07,
                         height_ratios=[2.7, 1.25], hspace=0.4)
    elif r3:
        height = 5.6
        fig = plt.figure(figsize=(WIDTH, height))
        # 3R2's three-line forgetting label needs a wider left margin than 3R's two-line one
        outer = GridSpec(2, 1, figure=fig, left=0.125 if med else 0.1, right=0.985, top=0.875, bottom=0.075,
                         height_ratios=[2.7, 1.25], hspace=0.36)
    else:
        height = 7.6
        fig = plt.figure(figsize=(WIDTH, height))
        outer = GridSpec(2, 1, figure=fig, left=0.1, right=0.985, top=0.91, bottom=0.06, height_ratios=[2.7, 3.6],
                         hspace=0.36)
    top = GridSpecFromSubplotSpec(1, 2, outer[0], wspace=0.05 if FINAL else 0.1)  # final: wider panels (item 3.4)
    if not r3:
        bottom = GridSpecFromSubplotSpec(1, 2, outer[1], width_ratios=[1.0, 0.95], wspace=0.42)

    def draw(ax, d, column, sign=1.0, band_here=True):
        for s in STARTS:
            c = pax_series(d[d["start"] == s], column, how).sort_values("x")
            x, colour = c["x"] * DODGE[s], START_COLOURS[s]
            if not med:  # 3P, 3R: the three seeds at K = 25, 50 as a bar
                ax.vlines(x[c["n"] > 1], sign * c["lo"][c["n"] > 1], sign * c["hi"][c["n"] > 1], color=colour, lw=0.7,
                          alpha=0.8, zorder=2)
            elif bars and band_here:  # 3R2b, 3R2c: a shaded band from the minimum to the maximum of the three seeds, K = 25 to 250 only
                band = c["n"] > 1
                ax.fill_between(x[band], sign * c["lo"][band], sign * c["hi"][band], color=colour, alpha=SEED_BAND,
                                lw=0, zorder=1.5)
            # 3R2a (D4): the seeds are not drawn
            ax.plot(x, sign * c["mid"], color=colour, lw=1.2, marker="o", ms=2.6, mew=0.4, mec="white", zorder=3)
            last = d[(d["start"] == s) & (d["K"] == "all")]
            ax.plot(last["x"] * DODGE[s], sign * last[column], "D", ms=3.4, color=colour, mec="white", mew=0.4,
                    zorder=4)
        return

    def plotted(d, column):
        g = d.groupby(["dataset", "K", "x", "start"])[column]
        t = (g.median() if med else g.mean()).unstack("start")[STARTS].reset_index()
        t = t.sort_values(["dataset", "x"]).drop(columns="x")
        if med:  # the three values behind each median, their best epochs and the band's ends (item 3; addendum, 10)
            s = d[d["K"].isin(seed_ks)]
            by = ["dataset", "K", "start"]
            seeds = s.pivot_table(index=by, columns="seed", values=column)
            epochs = s.pivot_table(index=by, columns="seed", values="best_epoch").rename(columns="epoch {}".format)
            values, best = list(seeds.columns), list(epochs.columns)
            seeds = pd.concat([seeds, epochs], axis=1).apply(
                lambda r: ", ".join("" if pd.isna(v) else f3(v) for v in r[values])
                + f" (band {f3(r[values].min())} to {f3(r[values].max())}; best epochs "
                + ", ".join("" if pd.isna(v) else f"{v:g}" for v in r[best]) + ")", axis=1).unstack("start")
            seeds = seeds[STARTS].rename(columns={st: f"{st} (seeds 42, 43, 44; band; best epochs)" for st in STARTS})
            t = t.merge(seeds.reset_index(), on=["dataset", "K"], how="left")
        return t.rename(columns={"K": f"K ({', '.join(seed_ks)}: {how} of 3 seeds)"})

    def sa_panel(axes, mode, key):
        printed = []
        for ax, (data, label) in zip(axes, DATASETS.items()):
            d = cells[(cells["dataset"] == data) & (cells["mode"] == mode)]
            b = base[data]
            if b >= lo:
                ax.axhline(b, color=BASE, lw=1.0, ls=(0, (3, 2)), zorder=1)
            else:
                ax.plot(ZERO_P * 0.8, lo, marker="v", ms=4, color=BASE, clip_on=False, zorder=5)
                ax.annotate(f"base model {f3(b)}", (ZERO_P * 0.8, lo), xytext=(5, 2),
                            textcoords="offset points", va="bottom", color=MUTED)
                printed.append((f"{label}: base model (= the unmodified start), below the axis", f3(b)))
            for s in STARTS:
                s0 = starts[(data, mode, s)]
                if s0 < lo:  # the unmodified start below the axis: the marker above says so
                    continue
                k25 = pax_series(d[(d["start"] == s) & (d["K"] == "25")], "sa_median", how)
                ax.plot([ZERO_P, 25 * DODGE[s]], [s0, k25["mid"].iloc[0]], color=START_COLOURS[s], lw=0.7, ls=":",
                        zorder=2)
                ax.plot(ZERO_P, s0, "o", ms=3.0, mfc="white", mec=START_COLOURS[s], mew=0.8, zorder=4)
            draw(ax, d, "sa_median")
            if replay_a and mode == "all weights":  # 3R2d: best-fit with replay at 1:1, K = 500 and all only
                rp = replay[(replay["dataset"] == data) & (replay["K"].isin(REPLAY_A_KS))].sort_values("x")
                for _, q in rp.iterrows():  # how far the square sits from best-fit's own marker at the same K, on the page
                    replay_marks.append((ax, label, q["K"], q["x"] * DODGE["best-fit"], q["SA with replay"],
                                         q["SA without replay"], q["K"] == "all"))
                ax.plot(rp["x"] * DODGE["best-fit"], rp["SA with replay"], ls="", marker="s", ms=3.4, mfc="white",
                        mec=COLOURS["best-fit"], mew=0.9, zorder=6)
                for _, q in rp[rp["ratio"] != REPLAY_RATIO].iterrows():  # the highest ratio run where 1:1 was not
                    ax.annotate(q["ratio"], (q["x"] * DODGE["best-fit"], q["SA with replay"]), xytext=(0, 3),
                                textcoords="offset points", ha="center", va="bottom", fontsize=5.5,
                                color=COLOURS["best-fit"])
                printed += [(f"{label}, K = {q['K']}: the replay ratio (1:1 not run)", q["ratio"])
                            for _, q in rp[rp["ratio"] != REPLAY_RATIO].iterrows()]
            ax.set_ylim(lo, hi)
            peptide_axis(ax, most)
            if FINAL:  # item 3.3: the name above the panel, clear of every marker, line and band
                names.append((ax, ax.set_title(label, loc="left", pad=2)))
            else:
                ax.text(0.04, 0.97, label, transform=ax.transAxes, va="top", ha="left")
        axes[0].set_ylabel(SA, y=-0.06)
        title = "training only the new embeddings" if med and mode == "new token only" else f"fine-tuning {mode}"
        if FINAL:  # over the three columns, above the names
            headers.append(axes[1].annotate(title, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 13),
                                            textcoords="offset points", ha="center", va="bottom",
                                            color=COLOURS[mode], fontweight="bold"))
        else:
            axes[1].set_title(title, color=COLOURS[mode], fontweight="bold")
        axes[4].set_xlabel(peptides_label)
        d = cells[cells["mode"] == mode]
        NOTES.panel(f"{stem}.{key}", f"{mode}: median SA by labelled peptides, six datasets, four starts",
                    [(f"{pax}/cells.csv", "dataset, K, seed, start, mode, peptides_train, peptides_val, "
                      "sa_median_start, sa_median"),
                     ("reports/figures/02_finetune_all/sa_by_size.csv", "base (checked equal to the unmodified start, "
                      "within 1e-5)")],
                    f"{len(d)} runs ({(d['K'] != 'all').sum()} on the peptide axis, {(d['K'] == 'all').sum()} 'all'; "
                    f"{'1e-4' if mode == 'all weights' else '1e-3, from the all-weights starts (decision 35)'}); "
                    "x = labelled peptides K (training plus validation); the diamond is 'all' at the dataset's "
                    f"peptides; at K = {', '.join(seed_ks)} the marker is {aggregate}"
                    + (" and the shaded band their range, minimum to maximum of the three seeds, in the "
                       f"line's colour at {SEED_BAND:g} opacity and nowhere above K = {seed_ks[-1]}" if bars else
                       "" if med else " and the bar their range")
                    + ", elsewhere seed 42; the four starts are drawn side by side (0.03 decades apart)"
                    + (" so the bands and lines stay apart" if bars else "" if med else " so the bars do not overlap")
                    + "; the hollow marker at 0 is the start before training (mean, random, unmodified: size 0; "
                    "best-fit: its start at K = 25, seed 42), joined to K = 25 by a dotted line; the unmodified start "
                    "is drawn in the base model's grey: it is the base model's reading, now trainable", printed,
                    [f"best-fit's start per size and seed: it searches the training spectra, so it changes with K, by "
                     f"at most {bf_start.max():.3f} at seed 42 (per dataset: "
                     + ", ".join(f"{DATASETS[k]} {v:.3f}" for k, v in bf_start.items()) + ")",
                     "the single seeds at K = 25, 50 (in cells.csv)", "the best epoch (in cells.csv)"],
                    plotted=plotted(d, "sa_median"))

    replay = replay_overlay(inp, cells) if r3 else None  # panel A's squares (3R2d) and D (3R2e) need it too
    axes_a = grid_2x3(fig, top[0], hspace=0.3 if FINAL else 0.12, wspace=0.04 if FINAL else 0.08)
    sa_panel(axes_a, "all weights", "A")
    axes_c = grid_2x3(fig, top[1], share=axes_a[0], hspace=0.3 if FINAL else 0.12, wspace=0.04 if FINAL else 0.08)
    sa_panel(axes_c, "new token only", "B" if r3 else "C")
    for ax in axes_c:
        ax.tick_params(labelleft=False)
    axes_c[0].set_ylabel("")

    # B (3R: C): all weights' forgetting
    if r3:  # one row of six, full width
        row = GridSpecFromSubplotSpec(1, 6, outer[1], wspace=0.08)
        axes_b = [fig.add_subplot(row[0, j]) for j in range(6)]
        for ax in axes_b[1:]:
            ax.sharex(axes_b[0])
            ax.sharey(axes_b[0])
            ax.tick_params(labelleft=False)
    else:
        axes_b = grid_2x3(fig, bottom[0])
    drops = cells[cells["mode"] == "all weights"]
    for ax, (data, label) in zip(axes_b, DATASETS.items()):
        ax.axhline(0, color=COLOURS["new token only"], lw=1.4, zorder=2)
        draw(ax, drops[drops["dataset"] == data], "forgetting", sign=-1.0, band_here=bars_c)
        if r3:
            rp = replay[replay["dataset"] == data].sort_values("x")
            x = rp["x"] * DODGE["best-fit"]
            ax.plot(x, -rp["forgetting with replay"], color=COLOURS["best-fit"], lw=0.6, zorder=5)
            ax.plot(x, -rp["forgetting with replay"], "s", ms=3.4, mfc="white", mec=COLOURS["best-fit"], mew=0.9,
                    zorder=6)
            for _, q in rp[rp["ratio"] != REPLAY_RATIO].iterrows():  # the highest ratio run where 1:1 was not
                ax.annotate(q["ratio"], (q["x"] * DODGE["best-fit"], -q["forgetting with replay"]), xytext=(0, 3),
                            textcoords="offset points", ha="center", va="bottom", fontsize=5.5,
                            color=COLOURS["best-fit"])
        ax.set_ylim(lo_b, 0.025)
        peptide_axis(ax, most, start=False)
        if FINAL:  # item 3.3, as in A and B
            names.append((ax, ax.set_title(label, loc="left", pad=2)))
        else:
            ax.text(0.04, 0.03, label, transform=ax.transAxes, va="bottom", ha="left")
    if not r3:  # 3R: in the legend (the replay markers sit at the line)
        axes_b[2].annotate("new token only:\nno change", (0.96, 0), xycoords=("axes fraction", "data"), xytext=(0, -3),
                           textcoords="offset points", ha="right", va="top", ma="right",
                           color=COLOURS["new token only"])
    if r3:
        # 3R2: the manuscript's wording, over three lines so it stays inside the panel's height
        axes_b[0].set_ylabel(f"forgetting: change in median\nSA, {rows_json['rows']:,} spectra of\nunmodified peptides"
                             if med else
                             f"forgetting: change in median\nSA, {rows_json['rows']:,} unmod. spectra", labelpad=2)
        axes_b[2].set_xlabel(peptides_label, x=1.04)
    else:
        axes_b[0].set_ylabel(f"forgetting: change in median SA\non {rows_json['rows']:,} unmodified spectra", y=-0.06)
        axes_b[4].set_xlabel(peptides_label)
    NOTES.panel(f"{stem}.{'C' if r3 else 'B'}", "forgetting of all weights by labelled peptides, six datasets, four starts"
                + (f", with best-fit's replay at {REPLAY_RATIO} (open squares)" if r3 else ""),
                [(f"{pax}/cells.csv", "mode == all weights: dataset, K, seed, start, forgetting (new token only: "
                  f"checked 0 in all {len(new)} rows)")],
                f"{len(drops)} all-weights runs; drawn as the change from the base model's median SA (minus the drop: "
                f"a loss is below 0) on {rows_json['rows']:,} unmodified Prosit-2020 test spectra (seed "
                f"{rows_json['seed']}); the line at 0 is new token only (all {len(new)} runs); the diamond is 'all'; "
                f"at K = {', '.join(seed_ks)} {aggregate}"
                + (" and the band their range" if bars_c else "" if med else " and their range") + ", as in A",
                [("pyro-glu from E panel, under the zero line", "new token only: no change")],
                ["size 0 (no training, no forgetting)"], plotted=plotted(drops, "forgetting"))
    if r3:
        p = NOTES.panels[f"{stem}.C"]
        p["sources"].append((REPLAY, f"ratio == {REPLAY_RATIO} (and 0:1, checked equal to cells.csv's best-fit runs): "
                             "data, K, ratio, forget, sa"))
        p["counts"] += (f"; replay (decision 36): {len(replay)} open squares, best-fit, all weights at 1e-4, one run "
                        f"each, at K = {', '.join(REPLAY_KS)}, joined by a thin line; drawn as minus the forgetting on the "
                        f"same {rows_json['rows']:,} spectra (every replay run's forgetting file records the same rows, "
                        "seed, processed set and base model as the panel's; the 0:1 arm equals the panel's best-fit "
                        "run to 1e-12)")
        fallback = replay[replay["ratio"] != REPLAY_RATIO]
        p["printed"] = [("legend (not in the panel)", f"{F3_ZERO_FINAL} (C's legend)" if FINAL
                         else "new token only: no forgetting (C)")]
        p["printed"] += [(f"{DATASETS[q['dataset']]}, K = {q['K']}: the replay ratio (1:1 not run)", q["ratio"])
                         for _, q in fallback.iterrows()]
        p["omitted"] += ["replay where the cell was not run: phosphorylation with all peptides, O-GlcNAc at K = 500 "
                         "(390 peptides)", "the other replay ratios (1:8, 1:4, 1:2, 2:1; in results.csv)",
                         "replay's SA on the modification (not drawn in A: it barely changes; plotted values below)"]
        rp = replay.copy()
        rp.insert(0, "dataset ", rp.pop("dataset").map(DATASETS))
        p["plotted_replay"] = rp.drop(columns="x")

    if not r3:
        ax_d = panel_e3(fig, bottom[1], groups, "figure3P")
        table = NOTES.panels["figure3P.D"]["plotted"]
        table.insert(2, "labelled peptides", labelled.loc[groups.index, "peptides_labelled"].to_numpy())
        NOTES.panels["figure3P.D"]["sources"].append((f"{PAX}/groups_e3.csv", "peptides_labelled: the best-fit run's "
                                                      "training plus validation peptides (not drawn; to place the "
                                                      "groups on the peptide axis)"))

    if panel_d:  # 3R2e, panel D: what replay costs on the new modification, paired with the same draw (request 2)
        ax_dd = fig.add_subplot(outer[2])
        diff = replay.copy()
        diff["difference"] = diff["SA with replay"] - diff["SA without replay"]
        far = diff[diff["difference"].abs() > D_LIM]
        if len(far):
            raise SystemExit(f"{stem}, D: outside ±{D_LIM:g}:\n{far[['dataset', 'K', 'difference']]}")
        ax_dd.axhspan(-D_BAND, D_BAND, color=BAND, lw=0, zorder=0)
        ax_dd.axhline(0, color=MUTED, lw=0.8, zorder=1)
        offset = {"100": -0.22, "500": 0.0, "all": 0.22}
        for i, data in enumerate(DATASETS):
            for _, q in diff[diff["dataset"] == data].iterrows():
                mk, ms = D_MARKS[q["K"]]
                ax_dd.plot(i + offset[q["K"]], q["difference"], ls="", marker=mk, ms=ms, mfc="white",
                           mec=COLOURS["best-fit"], mew=0.9, zorder=3)
                if q["ratio"] != REPLAY_RATIO:  # pyro-glu from Q with all peptides: 1:2, as in C
                    ax_dd.annotate(q["ratio"], (i + offset[q["K"]], q["difference"]), xytext=(0, 4),
                                   textcoords="offset points", ha="center", va="bottom", fontsize=5.5,
                                   color=COLOURS["best-fit"])
        ax_dd.set_xticks(range(len(DATASETS)), list(DATASETS.values()))
        ax_dd.set_xlim(-0.5, len(DATASETS) - 0.5)
        ax_dd.set_ylim(-D_LIM, D_LIM)
        ax_dd.grid(axis="x", visible=False)
        ax_dd.set_ylabel("SA with replay minus\nwithout (same draw)", labelpad=2)
        ax_dd.legend(handles=[Line2D([], [], ls="", marker=mk, ms=ms, mfc="white", mec=MUTED, mew=0.9,
                                     label=f"K = {k}" if k != "all" else "all labeled peptides")
                              for k, (mk, ms) in D_MARKS.items()],
                     loc="upper left", ncol=3, handletextpad=0.3, columnspacing=1.0, borderpad=0.3)
        NOTES.panel(f"{stem}.D", "what replay costs on the new modification: median SA with replay at 1:1 minus the "
                    "same cell without replay (same dataset, K, seed and draw), best-fit, all weights",
                    [(REPLAY, "ratio == 1:1 (pyro-glu from Q with all peptides: 1:2, the highest ratio run) and 0:1: "
                      "data, K, ratio, sa")],
                    f"{len(diff)} pairs, {len(DATASETS)} modifications x K = {', '.join(REPLAY_KS)} (phosphorylation "
                    "with all peptides and O-GlcNAc at K = 500 were not run); one panel with the modifications as "
                    f"groups on the x axis; y symmetric at ±{D_LIM:g} with a zero line and a band at ±{D_BAND:g}; the "
                    "build stops if a point falls outside the panel; the SA is on the modification's own test split, "
                    "not the unmodified spectra of C",
                    [("pyro-glu from Q, all peptides", "1:2")],
                    ["the other ratios (1:8, 1:4, 1:2, 2:1; in results.csv)", "the forgetting of the same runs (C)"],
                    plotted=diff.assign(**{"dataset ": diff["dataset"].map(DATASETS)}).drop(columns=["dataset", "x"]))

    handles = [Line2D([], [], color=START_COLOURS[s], lw=1.4, marker="o", ms=3,
                      label="unmodified residue" if FINAL and s == "unmodified" else s) for s in STARTS]  # item 3.1
    handles += [Line2D([], [], ls="", marker="o", ms=3.4, mfc="white", mec=MUTED,
                       label="initialization, before training" if med else "start, before training"),
                Line2D([], [], color=BASE, lw=1.0, ls=(0, (3, 2)), label="base model (unmodified residue)"),
                Line2D([], [], ls="", marker="D", ms=3.4, color=MUTED,
                       label=f"all {'labeled' if med else 'labelled'} peptides")]
    if not med:  # 3R2a (D4): no legend entry for the seeds
        handles.append(Line2D([], [], color=MUTED, lw=0.7, marker="|", ms=5, label="range of 3 seeds (K = 25, 50)"))
    elif bars:  # one entry for all four bands, none per initialization (addendum, 3)
        handles.append(Patch(facecolor=MUTED, alpha=SEED_BAND, lw=0,
                             label="range of three draws" + ("" if bars_c else " (A, B)")))
    if r3:
        where = "(A, C)" if replay_a else "(C)"
        handles.append(Line2D([], [], color=COLOURS["best-fit"], lw=0.6, marker="s", ms=3.4, mfc="white",
                              mec=COLOURS["best-fit"], mew=0.9, label=f"best-fit with replay, {REPLAY_RATIO} {where}"))
        # the manuscript's wording for the two v2.8 drafts (request 2); figure3R2a-c keep theirs
        new_tokens_entry = ("new embeddings only: no forgetting (C)" if replay_a or panel_d
                            else "new token only: no forgetting (C)")
        handles.append(Line2D([], [], color=COLOURS["new token only"], lw=1.4, label=new_tokens_entry))
        if FINAL:  # item 3.2: C's two entries in a legend at C, without "(C)"; the rest at the top
            c_handles = [Line2D([], [], color=COLOURS["best-fit"], lw=0.6, marker="s", ms=3.4, mfc="white",
                                mec=COLOURS["best-fit"], mew=0.9, label=f"best-fit with replay, {REPLAY_RATIO}"),
                         Line2D([], [], color=COLOURS["new token only"], lw=1.4, label=F3_ZERO_FINAL)]
            handles = handles[:-2]
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.02, 0.995), ncol=4)
        fig.canvas.draw()
        if FINAL:  # item 3.4: 25 is labelled only where it stands at least 1 pt clear of its neighbours' labels
            rend, pt = fig.canvas.get_renderer(), fig.dpi / 72
            for block, key in ((axes_a, "A and B (one shared x axis)"), (axes_b, "C")):
                lab = {t.get_text(): t.get_window_extent(rend) for t in block[-1].get_xticklabels() if t.get_text()}
                gaps = {"100": (lab["100"].x0 - lab["25"].x1) / pt}
                if "0" in lab:
                    gaps["0"] = (lab["25"].x0 - lab["0"].x1) / pt
                said = "; ".join(f"25 and {k}: {v:.1f} pt apart" for k, v in gaps.items())
                if min(gaps.values()) < 1.0:
                    block[-1].set_xticks(block[-1].get_xticks(), [t.get_text() if t.get_text() != "25" else ""
                                                                  for t in block[-1].get_xticklabels()])
                    FINAL_REPORT.setdefault("figure3", []).append(
                        f"3.4, {key}: ticks at 25, 100, 1k, 10k; the label 25 does not fit at 7 pt in panels "
                        f"{block[-1].bbox.width / pt / 72:.2f} in wide ({said}), so its tick is unlabelled")
                else:
                    FINAL_REPORT.setdefault("figure3", []).append(f"3.4, {key}: 25, 100, 1k, 10k labelled ({said})")
            fig.canvas.draw()
        if FINAL:  # C's legend: on the line of C's letter, right of it, above the names
            inv = fig.transFigure.inverted()
            r = fig.canvas.get_renderer()
            top_c = max(t.get_window_extent(r).transformed(inv).y1 for a, t in names if a in axes_b)
            fig.legend(handles=c_handles, loc="lower left", bbox_to_anchor=(0.16, top_c + 0.004), ncol=2,
                       borderaxespad=0)
            fig.canvas.draw()
            names_clear(fig, names, stem)
        if replay_a:  # how far each square sits from best-fit's own marker at the same K, in points on the page
            rows = []
            for ax, label, k, x, y_rep, y_plain, is_all in replay_marks:
                (px, p1), (_, p2) = ax.transData.transform([(x, y_rep), (x, y_plain)])
                gap = abs(p1 - p2) * 72 / fig.dpi
                other = "diamond ('all labeled peptides')" if is_all else "round marker of the best-fit line"
                rows.append({"panel A": label, "K": k, "difference in SA": f3(y_rep - y_plain),
                             "gap to best-fit's": other, "gap (pt)": f"{gap:.1f}",
                             "clear of it": "yes" if gap >= MS_REPLAY else "no, it overlaps"})
            NOTES.panels[f"{stem}.A"]["printed"] += [
                (f"{r['panel A']}, K = {r['K']}: the replay square and best-fit's own marker", f"{r['gap (pt)']} pt apart")
                for r in rows if r["clear of it"] != "yes"]
            replay_gaps = pd.DataFrame(rows)
        marks = [(axes_a[0], "A"), (axes_c[0], "B"), (axes_b[0], "C")]
        if FINAL:  # A and B level with their headers; C level with its legend
            inv, rend = fig.transFigure.inverted(), fig.canvas.get_renderer()
            top_ab = min(h.get_window_extent(rend).transformed(inv).y0 for h in headers)
            for ax, text in marks[:2]:
                letter(fig, ax, text, top=top_ab)
            leg = fig.legends[-1].get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
            letter(fig, axes_b[0], "C", top=leg.y0)
            marks = []
        for ax, text in marks + ([(ax_dd, "D")] if panel_d else []):
            letter(fig, ax, text, dy=0.004)
        NOTES.figure(stem, height, save(fig, out, stem),
                     "Figure 3 without the 20 modified residues (they move to figure4_e3), with replay as an overlay in "
                     "C (exchange/request_figures_v2.4.md, D1 and D2): A, B and C are figure3P's A, C and B, same "
                     "data, axes and styles. " + (
                         "figure3R rebuilt from the stage-1 replicates "
                         "(exchange/request_figure3_replicates_v2.6.md, item 3): the marker is the median of seeds "
                         "42, 43, 44 at K = 25, 50, 100 and 250 (seed 42 alone above)"
                         + (", with the range of the three seeds as a band in every panel (variant b)" if bars_c
                            else ", with the range of the three seeds as a band in A and B, none in C (variant c, "
                            "OS's choice of 17 Dec)" if bars else ", the seeds are not drawn (D4, variant a)")
                         + ", and the legend follows the manuscript's wording. figure3R itself is unchanged. "
                         + ("Draft 1 of what replay costs on the new modification "
                            "(exchange/request_main_v2.8_pools_replay.md, request 2, D2): figure3R2c with the replay "
                            "runs (best-fit, 1:1) as open squares in A at K = 500 and all peptides only, and the "
                            "legend wording of the manuscript. figure3R2c stays. Built with `--only 3R2D`."
                            if replay_a else
                            "Draft 2 of what replay costs on the new modification "
                            "(exchange/request_main_v2.8_pools_replay.md, request 2, D2): figure3R2c with a panel D, "
                            "the paired difference in SA on the modification (with replay minus without, same draw) "
                            "for the six modifications at K = 100, 500 and all; A, B and C unchanged, the figure 0.8 "
                            "in higher and the same width. figure3R2c stays. Built with `--only 3R2D`."
                            if panel_d else
                            "All three variants are built with `--only 3R2`.") if med
                         else "Built only with `--only 3R`.")
                     + ("\n\nEach square in A against best-fit's own marker at the same K (the square is "
                        f"{MS_REPLAY:g} pt wide, so a smaller gap means they overlap on the page):\n\n"
                        + markdown(replay_gaps) if replay_a else ""))
        return
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 0.995), ncol=5)
    fig.canvas.draw()
    for ax, text in ((axes_a[0], "A"), (axes_c[0], "C"), (axes_b[0], "B"), (ax_d, "D")):
        letter(fig, ax, text, dy=0.004)
    NOTES.figure("figure3P", height, save(fig, out, "figure3P"),
                 "Figure 3 on the peptide axis (decision 38; exchange/plan_peptide_axis.md section 5.2): figure 3B's "
                 "panels with x = labelled peptides, four starts (decision 37's unmodified start added). New token only "
                 "is at rate 1e-3 in C and at 1e-2 in D (experiment 3's design). Built only with `--only 3P`.")


def panel_e3(fig, spec, groups, key, legend=True):
    """Experiment 3's reported groups as figure 3C (OS: its best view), with the group names: base model, start after the
    vocabulary extension (best-fit), all weights (arrow) and new token only (triangle). legend=False: no legend and no
    empty rows for it (figure 4_e3 has one legend for the whole figure)."""
    ax_d = fig.add_subplot(spec)
    y = np.arange(len(groups))
    for yi, (_, r) in zip(y, groups.iterrows()):
        ax_d.plot([r["base"], r["start"]], [yi, yi], color=BASE, lw=0.8, zorder=2)
        ax_d.annotate("", (r["all"], yi), (r["start"], yi),
                      arrowprops=dict(arrowstyle="-|>", color=COLOURS["all weights"], lw=0.9, mutation_scale=6,
                                      shrinkA=2, shrinkB=1.5), zorder=3)
    ax_d.scatter(groups["base"], y, s=14, color=BASE, zorder=4, label="base model (unmodified residue)")
    ax_d.scatter(groups["start"], y, s=14, facecolor="white", edgecolor=COLOURS["best-fit"], lw=1.0, zorder=4,
                 label="after the vocabulary extension (best-fit)")
    ax_d.scatter(groups["all"], y, s=14, color=COLOURS["all weights"], zorder=5, label="after fine-tuning all weights")
    ax_d.scatter(groups["new"], y, s=20, marker="^", color=COLOURS["new token only"], edgecolor="white", lw=0.4,
                 zorder=6, label="after fine-tuning new token only")
    for i in range(1, len(groups), 2):
        ax_d.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    ax_d.set_yticks(y, [name(t) for t in groups.index])
    ax_d.set_ylim(len(groups) - 0.5, -5.7 if legend else -0.6)  # five empty rows at the top hold the legend
    ax_d.tick_params(axis="y", length=0)
    ax_d.grid(axis="y", visible=False)
    ax_d.set_xlim(0.4, 1.0)
    ax_d.set_xlabel(SA)
    if legend:
        ax_d.legend(title="modified residues", title_fontproperties={"weight": "bold", "size": 7},
                    alignment="left", loc="upper left", handletextpad=0.3, labelspacing=0.25)
    if groups[["base", "start", "all", "new"]].min().min() < 0.4:
        raise SystemExit(f"{key}, D: a value below the axis")
    plotted_d = groups[["base", "start", "all", "new"]].rename(columns={
        "base": "base model", "start": "after extension", "all": "all weights", "new": "new token only"})
    plotted_d.insert(0, "UNIMOD", [unimod(t) for t in groups.index])
    plotted_d.insert(0, "group", [name(t) for t in groups.index])
    NOTES.panel(f"{key}.D", f"experiment 3, {len(groups)} PTM groups (legend title: modified residues): base model, after the vocabulary extension (best-fit), "
                "after fine-tuning all weights (figure 3C's values) and new token only (triangle), with the group names",
                [("reports/figures/03_finetune_ptms/summary.csv",
                  "strategy == best-fit: ptm, sa_median_base, sa_median_before, sa_median"),
                 ("reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv",
                  "strategy == best-fit: sa_median (same start, checked)"),
                 ("reports/figures/finetune_options/comparison.csv", "best-fit columns: checked equal")],
                f"{len(groups)} groups (decision 39: without {', '.join(E3_LEFT_OUT)}), two fine-tuned models each "
                "from the same best-fit start (all weights 1e-4, new token only "
                "1e-2); each value a median over the group's test spectra; rows ordered by the base model's median SA, "
                "highest at the top", [],
                [f"{', '.join(E3_LEFT_OUT)} (decision 39; trained, in the CSVs)",
                 "the forgetting per group (figureS17)",
                 "mean and random starts (figure S7)", "the learning rate 1e-3 runs (03_finetune_ptms-lr1e-3)"],
                plotted=plotted_d.reset_index(drop=True))
    return ax_d


F4 = "reports/figures/04r_rescoring/figure4_data"  # experiment 4r's panel data (figure4_main.py --new-tokens, sa_limit.py)
F4_20 = "reports/figures/04r_rescoring/20pools/figure4_data"  # the same on 20 pools (merge_pools.py, request_main_v2.8)
F4_EXAMPLES = [("Pmod_Hydroxyproline", "P[UNIMOD:35]", "hydroxyproline"),  # (rescored pool, experiment-3 group, title)
               ("Rmod_Citrullin", "R[UNIMOD:7]", "citrullination"), ("Kmod_Malonyl", "K[UNIMOD:747]", "malonylation")]
F4_LINES = {  # abc_examples' line -> (label, colour, line style, width, A's marker); the concepts of A and of figure 3
    "Without predictions": ("Oktoberfest without predictions", INK, ":", 1.0, None),
    "Base model": ("base model (unmodified residue)", BASE, (0, (3, 2)), 1.1, "o"),
    "Best-fit, before fine-tuning": ("after the vocabulary extension (best-fit)", COLOURS["best-fit"], "-", 0.9, "o"),
    "Best-fit, after fine-tuning": ("after fine-tuning all weights", COLOURS["all weights"], "-", 1.4, "o"),
    "New token only (best-fit)": ("after fine-tuning new token only", COLOURS["new token only"], "-", 1.4, "^"),
}
F4_SA = "median spectral angle on the group's test split"
F4_SA_PSM = "Oktoberfest's median spectral angle on the searched PSMs,\nmodel before fine-tuning"


def f4_panel_psms(ax, ex, pool, title, sa_in_panel, inside=False):
    """Identified PSMs (OT + IT) by q-value cutoff for one rescored pool, one line per model (figure4_main.py's a-c)."""
    t = ex[ex["ptm"] == pool]
    for line, (label, colour, ls, lw, _) in F4_LINES.items():
        u = t[t["line"] == line].sort_values("q")
        assert len(u), (pool, line)
        ax.plot(u["q"], u["psms"], color=colour, ls=ls, lw=lw, zorder=4 if line == "Base model" else 3)
    ax.set_xscale("log")
    ax.set_xlim(0.001 * 0.93, 0.05 * 1.07)
    ax.axvline(0.01, color=MUTED, lw=0.6, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks([0.001, 0.01, 0.05], ["0.1", "1", "5"])
    ax.set_xticks([0.002, 0.005, 0.02], minor=True)
    ax.xaxis.set_minor_formatter(ticker.NullFormatter())
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v / 1000:.0f}k"))
    if inside:  # a sub-panel, named in the panel as figure 3's datasets; lower right is free in all three
        ax.text(0.97, 0.05, title, transform=ax.transAxes, ha="right", va="bottom")
    else:
        ax.set_title(title, loc="left", fontweight="bold")
    sa = t.groupby("line")["sa_ot_it"].first()
    if sa_in_panel:  # the SA of each model (OT / IT), lower right, in its line's colour
        rows = [(F4_LINES[k][1], sa[k]) for k in F4_LINES if isinstance(sa.get(k), str)]
        for i, (colour, v) in enumerate(reversed(rows)):
            ax.text(0.97, 0.05 + i * 0.085, v, transform=ax.transAxes, ha="right", va="bottom", color=colour,
                    fontsize=6)
        ax.text(0.97, 0.05 + len(rows) * 0.085, "SA OT / IT", transform=ax.transAxes, ha="right", va="bottom",
                color=MUTED, fontsize=6)
    return pd.DataFrame({"pool": pool, "model": [F4_LINES[k][0] for k in F4_LINES],
                         "SA OT / IT (searched PSMs)": [sa.get(k) if isinstance(sa.get(k), str) else "-"
                                                        for k in F4_LINES]})


def f4_panel_boxes(ax, models, boxes, noise_between=False):
    """PSMs gained by fine-tuning per box of SA before fine-tuning, the SA limit and the noise band (sa_limit.py's d)."""
    L, noise = boxes["sa_limit"].iloc[0], boxes["noise"].iloc[0]
    assert boxes["sa_limit"].nunique() == 1 and boxes["noise"].nunique() == 1
    ax.axhspan(-noise, noise, color=GRID, lw=0, zorder=0)
    ax.axhline(0, color=MUTED, lw=0.6, zorder=1)
    labels = list(boxes["box"])
    for k, r in boxes.iterrows():
        u = models[models["box"] == r["box"]]
        assert len(u) == r["n"] + r["n_outliers"] and u["outlier"].sum() == r["n_outliers"], r["box"]
        c = INK if r["above_limit"] else MUTED
        ax.boxplot(u.loc[~u["outlier"], "added"], positions=[k], widths=0.5, showfliers=False, patch_artist=True,
                   whis=(0, 100), boxprops=dict(facecolor="#d9d9d9" if r["above_limit"] else "#f2f2f2", edgecolor=c,
                                                lw=0.7),
                   medianprops=dict(color=INK, lw=1.4), whiskerprops=dict(color=c, lw=0.7),
                   capprops=dict(color=c, lw=0.7))
        o = u[u["outlier"]]
        ax.scatter(np.full(len(o), k), o["added"], marker="x", s=10, lw=0.6, color=MUTED, zorder=4)
        ax.text(k, 1.02, f"n = {len(u)}\nΔSA {r['sa_gain_median']:+.2f}", transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=6, color=MUTED)
    kc = labels.index(next(b for b, a in zip(boxes["box"], boxes["above_limit"]) if a)) - 0.5
    ax.axvline(kc, color=INK, ls=(0, (3, 2)), lw=0.8)
    ax.text(kc, 0.93, f" SA limit {L:.2f}", transform=ax.get_xaxis_transform(), va="top", ha="left")
    if FINAL:  # item 4.2: the text no longer says "noise"; two lines, so it fits between the first two boxes
        ax.text(0.42, noise, f"±{noise:g}\npercentage points", va="bottom", ha="center", fontsize=6, color=MUTED,
                linespacing=1.0)
    elif noise_between:  # above the band, in the gap between the first two boxes (the final build's shorter panel)
        ax.text(0.5, noise, f"noise ±{noise:g}", va="bottom", ha="center", fontsize=6, color=MUTED)
    else:
        ax.text(-0.55, -noise, f"noise ±{noise:g}", va="top", ha="left", fontsize=6, color=MUTED)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ax.grid(axis="x", visible=False)
    ax.set_xlabel(F4_SA_PSM)
    ax.set_ylabel("PSMs gained by fine-tuning\n(percentage points, 1% FDR)")
    return L, noise


def figure4_e3(inp, out, boxes_from=F4, stem="figure4_e3", drafts=True):
    """Figure 4 with experiment 3's 20 groups (exchange/request_figures_v2.4.md, item 2), two layouts: A the 20
    modified residues (figure 3P's D) with the three examples marked, B-D the three rescored examples (figure 4's a-c
    with the new-token-only line), E the SA-limit boxes (figure 4's d). One legend for A-D; journal style.
    boxes_from/stem/drafts: figure4_e3b (manuscript v2.8, request_main_v2.8_pools_replay.md request 1) is the same
    build with panel C from the 20-pool tables; A and B read the same files as figure4_e3 and are unchanged."""
    print(f"{stem}, experiment 3" + (" (two drafts and the final build)" if drafts else " (20 pools, panel C)"))
    groups, _, _ = e3_groups(inp)
    ex = inp.csv(f"{F4}/abc_examples_new_tokens.csv")  # A and B: the three examples, no merged pool among them
    models = inp.csv(f"{boxes_from}/d_models.csv")
    boxes = inp.csv(f"{boxes_from}/d_boxes.csv")
    assert set(ex["ptm"]) == {p for p, _, _ in F4_EXAMPLES} and set(ex["line"]) == set(F4_LINES)
    assert (models["level"] == "psms").all() and (models["fdr"] == 0.01).all()
    marks = {g: "BCD"[i] for i, (_, g, _) in enumerate(F4_EXAMPLES)}
    assert set(marks) <= set(groups.index)
    handles = []
    for line, (label, colour, ls, lw, marker) in F4_LINES.items():
        kw = dict(marker=marker, ms=3.4, mfc="white" if line.startswith("Best-fit, before") else colour,
                  mec=colour) if marker else {}
        handles.append(Line2D([], [], color=colour, ls=ls, lw=lw, label=label, **kw))
    lim = (ex["psms"].min() * 0.97, ex["psms"].max() * 1.02)

    def draw(draft):
        final = draft == "final"  # OS, reply of 2026-12-08: draft 1 with three panels, about 6.8 in high
        if final and FINAL:  # item 4.4: 6.4 in, the space taken from A's rows and C's height, the margins kept in inches
            height = 6.4
            fig = plt.figure(figsize=(WIDTH, height))
            outer = GridSpec(2, 1, figure=fig, left=0.16, right=0.98, top=1 - 0.085 * 6.8 / height,
                             bottom=0.09 * 6.8 / height, height_ratios=[4.3, 1.25], hspace=0.3)
            top = GridSpecFromSubplotSpec(1, 2, outer[0], width_ratios=[1.0, 1.05], wspace=0.42)
            right = GridSpecFromSubplotSpec(3, 1, top[1], hspace=0.1)
            ax_a = panel_e3(fig, top[0], groups, stem, legend=False)
            axes = [fig.add_subplot(right[i]) for i in range(3)]
            ax_e = fig.add_subplot(outer[1])
            legend_at, ncol = (0.02, 0.998), 3
        elif final:  # A the residues; B the three examples as sub-panels, stacked; C the boxes at full width
            height = 6.8
            fig = plt.figure(figsize=(WIDTH, height))
            outer = GridSpec(2, 1, figure=fig, left=0.16, right=0.98, top=0.915, bottom=0.09,
                             height_ratios=[4.5, 1.5], hspace=0.3)
            top = GridSpecFromSubplotSpec(1, 2, outer[0], width_ratios=[1.0, 1.05], wspace=0.42)
            right = GridSpecFromSubplotSpec(3, 1, top[1], hspace=0.1)
            ax_a = panel_e3(fig, top[0], groups, stem, legend=False)
            axes = [fig.add_subplot(right[i]) for i in range(3)]
            ax_e = fig.add_subplot(outer[1])
            legend_at, ncol = (0.02, 0.998), 3
        elif draft == 1:  # A tall on the left, B-D stacked on the right, E below at full width
            height = 7.4
            fig = plt.figure(figsize=(WIDTH, height))
            outer = GridSpec(2, 1, figure=fig, left=0.16, right=0.98, top=0.91, bottom=0.085,
                             height_ratios=[4.6, 1.75], hspace=0.32)
            top = GridSpecFromSubplotSpec(1, 2, outer[0], width_ratios=[1.0, 1.05], wspace=0.42)
            right = GridSpecFromSubplotSpec(3, 1, top[1], hspace=0.38)
            ax_a = panel_e3(fig, top[0], groups, f"{stem}_draft{draft}", legend=False)
            axes = [fig.add_subplot(right[i]) for i in range(3)]
            ax_e = fig.add_subplot(outer[1])
            legend_at, ncol = (0.02, 0.998), 3
        else:  # A tall on the left at full height; B-D in a row on the right, E below them
            height = 6.4
            fig = plt.figure(figsize=(WIDTH, height))
            outer = GridSpec(1, 2, figure=fig, left=0.15, right=0.985, top=0.9, bottom=0.1, width_ratios=[1.0, 1.75],
                             wspace=0.34)
            right = GridSpecFromSubplotSpec(2, 1, outer[1], height_ratios=[1.0, 1.05], hspace=0.62)
            row = GridSpecFromSubplotSpec(1, 3, right[0], wspace=0.14)
            ax_a = panel_e3(fig, outer[0], groups, f"{stem}_draft{draft}", legend=False)
            axes = [fig.add_subplot(row[i]) for i in range(3)]
            ax_e = fig.add_subplot(right[1])
            legend_at, ncol = (0.02, 0.998), 3
        key = stem if final else f"{stem}_draft{draft}"
        ax_a.set_xlabel(F4_SA)
        for lab in ax_a.get_yticklabels():  # the three examples: bold (drafts: with the letter of their panel)
            g = next(t for t in groups.index if name(t) == lab.get_text())
            if g in marks:
                lab.set_fontweight("bold")
                if not final:
                    ax_a.text(0.995, list(groups.index).index(g), marks[g], transform=ax_a.get_yaxis_transform(),
                              ha="right", va="center", fontweight="bold", fontsize=7)
        sa_rows = []
        for i, (ax, (pool, g, title)) in enumerate(zip(axes, F4_EXAMPLES)):
            sa_rows.append(f4_panel_psms(ax, ex, pool, name(g) if FINAL else title, sa_in_panel=draft == 2,
                                         inside=final))  # item 4.3: named as their rows in A
            ax.set_ylim(*lim)
            if final:
                ax.tick_params(labelbottom=i == 2)
                if i == 1:
                    ax.set_ylabel("identified PSMs (OT + IT)")
                if i == 2:
                    ax.set_xlabel("q-value cutoff (FDR, %)")
            elif draft == 1:
                ax.set_ylabel("identified PSMs\n(OT + IT)")
                ax.tick_params(labelbottom=i == 2)
                if i == 2:
                    ax.set_xlabel("q-value cutoff (FDR, %)")
            else:
                ax.tick_params(labelleft=i == 0)
                if i == 0:
                    ax.set_ylabel("identified PSMs (OT + IT)")
                if i == 1:
                    ax.set_xlabel("q-value cutoff (FDR, %)")
        if draft == 1 or final:
            for ax in axes[:2]:
                ax.sharex(axes[2])
        L, noise = f4_panel_boxes(ax_e, models, boxes, noise_between=final)
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=legend_at, ncol=ncol)
        fig.canvas.draw()
        panels = [(ax_a, "A"), (axes[0], "B"), (ax_e, "C")] if final else zip([ax_a, *axes, ax_e], "ABCDE")
        for ax, text in panels:
            letter(fig, ax, text, dy=0.004)
        k_b, k_e = ("B", "C") if final else ("B-D", "E")
        NOTES.panel(f"{key}.A", f"the {len(groups)} modified residues (figure 3P's D), the three examples bold"
                    + ("" if final else " and marked with their panel's letter"), NOTES.panels[f"{key}.D"]["sources"],
                    NOTES.panels[f"{key}.D"]["counts"] + f"; x: {F4_SA} (not the searched PSMs of {k_b} and {k_e})",
                    [(name(g), "bold" if final else f"marked {marks[g]}") for g in marks],
                    NOTES.panels[f"{key}.D"]["omitted"], plotted=NOTES.panels[f"{key}.D"]["plotted"])
        del NOTES.panels[f"{key}.D"]
        NOTES.panel(f"{key}.{k_b}", "identified PSMs (OT + IT summed) by q-value cutoff for the three rescored examples"
                    + (", one sub-panel each, named in the panel (lower right)" if final else "")
                    + ", one line per model; one legend with A",
                    [(f"{F4}/abc_examples_new_tokens.csv", "ptm, line, q, psms, sa_ot_it (figure4_main.py "
                      "--new-tokens; the curves of figure4_main_new_tokens a-c)")],
                    f"q from 0.1% to 5% (axis in %); dotted line at 1% FDR; {'the sub-panels' if final else 'B-D'} on one y range; the SA of each model (median on "
                    "the searched PSMs, OT / IT) " + ("printed in the panel" if draft == 2 else
                                                      "in the table below, not in the figure"),
                    [] if draft != 2 else [(f"{t}, {r['model']}", r["SA OT / IT (searched PSMs)"])
                                           for (_, _, t), d in zip(F4_EXAMPLES, sa_rows) for _, r in d.iterrows()
                                           if r["SA OT / IT (searched PSMs)"] != "-"],
                    ["the other 18 pools (figure4_supp_per_ptm)"],
                    plotted=pd.concat(sa_rows).reset_index(drop=True))
        NOTES.panel(f"{key}.{k_e}", "PSMs gained by fine-tuning (best-fit, all weights) per box of SA before fine-tuning, "
                    "with the SA limit", [(f"{boxes_from}/d_models.csv", "box, added, outlier"),
                                          (f"{boxes_from}/d_boxes.csv", "box, n, n_outliers, above_limit, sa_gain_median, "
                                           "sa_limit, noise")],
                    f"{len(models)} models before fine-tuning (decision 41: identical base models counted once), OT and "
                    f"IT pooled, 1% FDR; box from quartile to quartile, whiskers to the extremes of the counted "
                    f"models, x the outliers (Tukey, not counted); grey band ±{noise:g} (noise); x: Oktoberfest's "
                    f"median SA on the searched PSMs (not the test split of A)",
                    [("above each box", "n (all models in the box) and the median SA gain")] +
                    [(r["box"], f"n = {r['n'] + r['n_outliers']}, ΔSA {r['sa_gain_median']:+.2f}")
                     for _, r in boxes.iterrows()] + [("limit", f"SA limit {L:.2f}"), ("band", f"noise ±{noise:g}")],
                    [], plotted=boxes[["box", "n", "n_outliers", "within_noise_pct", "added_median",
                                       "sa_gain_median"]])
        if final:
            NOTES.figure(key, height, save(fig, out, key),
                         "Figure 4 for manuscript v2.4 (exchange/request_figures_v2.4.md, the paper session's reply R2): "
                         "draft 1 with three panels, A the 20 modified residues (the three examples bold), B the three "
                         "rescored examples as stacked sub-panels named by the modification, C the SA-limit boxes; "
                         "6.8 in high. Journal style as the drafts. Built only with `--only 4E`."
                         if drafts else
                         "Figure 4 on 20 pools (exchange/request_main_v2.8_pools_replay.md, request 1, D1): the build of "
                         "`figure4_e3`, with panel C from the 20-pool tables (the two dimethylarginine pools merged: "
                         "counts summed, SA the median over both pools' PSMs). A and B read the same files as "
                         "`figure4_e3` and are unchanged; `figure4_e3` stays. Built only with `--only 4E20`.")
            return
        NOTES.figure(key, height, save(fig, out, key),
                     f"Draft {draft} of figure 4 with experiment 3's 20 groups (exchange/request_figures_v2.4.md, D2 "
                     "and item 2): " + ("A tall on the left, B-D stacked on the right, E below at full width"
                                        if draft == 1 else "A tall on the left at full height, B-D in a row on the "
                                        "right with E below them; the SAs of B-D printed in the panels")
                     + ". Journal style: no figure title, panel titles name the modification only, capital letters, "
                     "white background, the colours of figure 3. Built only with `--only 4E`.")

    if drafts:
        draw(1)
        draw(2)
    draw("final")


def supporting_finetune(inp, out):
    """S6 SA by labelled peptides per new token (the peptide axis, both modes), S7 starting points per group, S8
    best-fit picks."""
    print("figures S6-S8")
    tokens = inp.csv(f"{PAX}/tokens.csv")  # tools/peptide_axis_cells.py --tokens
    tokens["K"] = tokens["K"].astype(str)
    cells = inp.csv(f"{PAX}/cells.csv")
    # S6 aggregates the seeds it was built with (K = 25, 50); the replicates at K = 100, 250 are figure3R2's
    tokens, cells = pin_seeds(tokens, SEED_KS_V1), pin_seeds(cells, SEED_KS_V1)
    keys = list(dict.fromkeys(zip(tokens["dataset"], tokens["token"])))
    if set(tokens["dataset"]) != set(DATASETS) or len(tokens) != sum(
            len(cells[cells["dataset"] == d]) for d, _ in keys):
        raise SystemExit(f"{PAX}/tokens.csv: not one row per run of cells.csv and new token")
    tokens["x"] = tokens["K"].where(tokens["K"] != "all", tokens["peptides_train"] + tokens["peptides_val"]).astype(int)
    missing = tokens[tokens["sa_median"].isna()]
    assert (missing["start"] == "best-fit").all() and (missing["selected"] == "initial").all()
    lo, hi = 0.3, 1.0
    drawn = tokens["sa_median"].dropna()
    if drawn.min() < lo or drawn.max() > hi:
        raise SystemExit(f"S6: a value outside {lo}-{hi}")
    most = tokens["x"].max()
    cols = 4
    rows = -(-len(keys) // cols)
    modes = ["all weights", "new token only"]
    height = 2 * (1.25 * rows) + 1.1
    fig = plt.figure(figsize=(WIDTH, height))
    outer = GridSpec(2, 1, figure=fig, left=0.08, right=0.99, bottom=0.05, top=1 - 0.75 / height, hspace=0.2)
    printed, first = [], None
    for m, mode in enumerate(modes):
        grid = GridSpecFromSubplotSpec(rows, cols, outer[m], wspace=0.08, hspace=0.2)
        axes = []
        for i, (data, token) in enumerate(keys):
            ax = fig.add_subplot(grid[i // cols, i % cols], sharex=first, sharey=first)
            first = first or ax
            axes.append(ax)
            d = tokens[(tokens["dataset"] == data) & (tokens["token"] == token) & (tokens["mode"] == mode)]
            base = d["sa_median_base"].iloc[0]
            if base >= lo:
                ax.axhline(base, color=BASE, lw=1.0, ls=(0, (3, 2)), zorder=1)
            for st in STARTS:
                c = pax_series(d[(d["start"] == st) & (d["K"] != "all")].dropna(subset=["sa_median"]), "sa_median")
                c = c.sort_values("x")
                x, colour = c["x"] * DODGE[st], START_COLOURS[st]
                ax.vlines(x[c["n"] > 1], c["lo"][c["n"] > 1], c["hi"][c["n"] > 1], color=colour, lw=0.6, alpha=0.8,
                          zorder=2)
                ax.plot(x, c["mid"], color=colour, lw=1.0, marker="o", ms=2.0, mew=0.3, mec="white", zorder=3)
                last = d[(d["start"] == st) & (d["K"] == "all")]
                ax.plot(last["x"] * DODGE[st], last["sa_median"], "D", ms=2.8, color=colour, mec="white", mew=0.3,
                        zorder=4)
            n_test = int(d["n_test"].iloc[0])
            where = name(token) if name(token) == DATASETS[data] else f"{name(token)}, {DATASETS[data]}"
            ax.text(0.97, 0.04, f"{where}\n{n_test:,} test spectra", transform=ax.transAxes, va="bottom", ha="right")
            if m == 0:
                printed.append((f"{name(token)}, {DATASETS[data]}: test spectra", f"{n_test:,}"))
            peptide_axis(ax, most, start=False)
            ax.set_ylim(lo, hi)
            ax.tick_params(labelleft=i % cols == 0, labelbottom=i >= len(keys) - cols)
            if i % cols == 0:
                ax.set_ylabel(SA if i // cols == rows // 2 else "")
            if i >= len(keys) - cols:
                ax.set_xlabel("labelled peptides (K)")
        axes[0].set_title(f"fine-tuning {mode}" + (" (rate 1e-4)" if mode == "all weights" else " (rate 1e-3)"),
                          color=COLOURS[mode], fontweight="bold", loc="left")
        letter(fig, axes[0], "AB"[m], dx=-0.03, dy=0.012)
    handles = [Line2D([], [], color=START_COLOURS[st], lw=1.4, marker="o", ms=3, label=st) for st in STARTS]
    handles += [Line2D([], [], color=BASE, lw=1.0, ls=(0, (3, 2)), label="base model (unmodified residue)"),
                Line2D([], [], ls="", marker="D", ms=3.2, color=MUTED, label="all labelled peptides"),
                Line2D([], [], color=MUTED, lw=0.7, marker="|", ms=5, label="range of 3 seeds (K = 25, 50)")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.07, 1.0), ncol=4, handlelength=1.2,
               columnspacing=0.8)
    table = tokens.groupby(["mode", "dataset", "token", "K", "x", "start"])["sa_median"].mean().unstack("start")
    table = table[STARTS].reset_index().sort_values(["mode", "dataset", "token", "x"]).drop(columns="x")
    table.insert(3, "group", [name(t) for t in table["token"]])
    for key, mode in zip("AB", modes):
        left = missing[missing["mode"] == mode].groupby(["dataset", "token", "K"]).size().reset_index(name="n")
        NOTES.panel(f"figureS6.{key}", f"{mode}: median SA by labelled peptides per new token (the peptide axis, "
                    "experiment 2A's datasets)",
                    [(f"{PAX}/tokens.csv", "dataset, token, K, seed, start, mode, peptides_train, peptides_val, n_test, "
                      "sa_median, sa_median_base (tools/peptide_axis_cells.py --tokens, from each run's "
                      "predictions.parquet)"), (f"{PAX}/cells.csv", "the runs, checked one row per token")],
                    f"{len(keys)} new tokens in 6 datasets, {(tokens['mode'] == mode).sum():,} token rows "
                    f"({'1e-4' if mode == 'all weights' else '1e-3'}); each value the median SA over the test spectra "
                    "whose only new token it is (spectra with several new tokens are in no token's subset); x = the "
                    "dataset's labelled peptides K (training plus validation), not the token's; at K = 25 and 50 the "
                    "mean of seeds 42, 43, 44 and their range, elsewhere seed 42; the diamond is 'all'; the base model "
                    "is the unmodified start's size 0 on the same spectra", printed if key == "A" else [],
                    ["size 0 (the starts before training; figure3P draws them per dataset)",
                     f"base model values below {lo} (not drawn)",
                     "best-fit runs that kept their own start (no stored predictions): "
                     + ("; ".join(f"{DATASETS[r.dataset]} {name(r.token)} K = {r.K} ({r.n} of its seeds)"
                                  for r in left.itertuples()) if len(left) else "none in this mode")
                     + "; at K = 25 and 50 the mean is over the remaining seeds"],
                    plotted=table[table["mode"] == mode].drop(columns="mode"))
    NOTES.figure("figureS6", height, save(fig, out, "figureS6"),
                 "On the peptide axis since 2026-12-04 (exchange/request_figures_v2.2.md item 4; decision 38): figure "
                 "3P's x axis and four starts per new token, A all weights and B new token only. The earlier version "
                 "(experiment 2, labelled spectra, three strategies) is replaced.")

    e3 = inp.csv("reports/figures/03_finetune_ptms/summary.csv")
    e3 = e3[~e3["ptm"].isin(E3_LEFT_OUT)]  # decision 39
    if e3["ptm"].nunique() != E3_GROUPS or len(e3) != 3 * E3_GROUPS:
        raise SystemExit(f"S7, S8: {e3['ptm'].nunique()} groups; {E3_GROUPS} x 3 strategies expected")
    base = e3.drop_duplicates("ptm").set_index("ptm")["sa_median_base"]
    bf = e3[e3["strategy"] == "best-fit"].set_index("ptm")
    order = (bf["sa_median_before"] - base).sort_values(ascending=False).index
    if FINAL:  # Figure S2: the groups in the order of Figure 4A and Figure S3 (the base model's median SA, highest first)
        order = e3_groups(inp)[0].index
        assert set(order) == set(base.index)
    # S7
    height = 3.8
    fig, ax = plt.subplots(figsize=(WIDTH, height))
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.41, top=0.91)
    x = np.arange(len(order))
    ax.scatter(x, base.loc[order], marker="_", s=60, color=BASE, lw=1.6, zorder=3,
               label="base model (unmodified residue)")
    for k, s in enumerate(STRATEGIES):
        v = e3[e3["strategy"] == s].set_index("ptm").loc[order, "sa_median_before"]
        xs = x + (k - 1) * 0.22
        ax.vlines(xs, base.loc[order], v, color=COLOURS[s], lw=0.8, zorder=2)
        ax.scatter(xs, v, s=12, color=COLOURS[s], zorder=4, label=f"{s} start")
    for i in range(1, len(order), 2):
        ax.axvspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    ax.set_xticks(x, [f"{name(t)} ({pick(bf.loc[t, 'best_fit'])})" for t in order], rotation=60, ha="right",
                  rotation_mode="anchor")
    ax.set_xlim(-0.5, len(order) - 0.5)
    ax.set_ylim(0, 1)
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(f"{SA}\nbefore fine-tuning")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4)
    starts = e3.pivot_table(index="ptm", columns="strategy", values="sa_median_before").loc[order].reset_index()
    starts.insert(1, "base model", base.loc[order].to_numpy())
    starts.insert(0, "group", [name(t) for t in order])
    NOTES.panel("figureS7.A", "starting points per PTM group, before any fine-tuning",
                [("reports/figures/03_finetune_ptms/summary.csv",
                  "strategy, ptm, sa_median_base, sa_median_before, best_fit")],
                f"{E3_GROUPS} groups (decision 39: without {', '.join(E3_LEFT_OUT)}) x 3 strategies; medians over each group's test spectra; ordered by best-fit's jump over "
                "the base model; best-fit's pick in brackets", [], [], plotted=starts)
    NOTES.figure("figureS7", height, save(fig, out, "figureS7"))

    # S8
    height = 3.3
    fig, ax = plt.subplots(figsize=(WIDTH * 0.62, height))
    fig.subplots_adjust(left=0.36, right=0.97, bottom=0.12, top=0.9)
    o = bf.sort_values("best_fit_median_sa", ascending=False)
    y = np.arange(len(o))
    ax.scatter(base.loc[o.index], y, s=12, color=BASE, zorder=3, label="base model (unmodified residue), test")
    ax.scatter(o["best_fit_median_sa"], y, s=14, facecolor="white", edgecolor=COLOURS["best-fit"], lw=1.0, zorder=4,
               label="best-fit's pick, on the searched spectra")
    ax.scatter(o["sa_median_before"], y, s=12, color=COLOURS["best-fit"], zorder=4, label="best-fit's start, test")
    ax.set_yticks(y, [f"{name(t)} ← {pick(o.loc[t, 'best_fit'])}" for t in o.index])
    ax.set_ylim(len(o) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0.4, 1.0)
    ax.set_xlabel(SA)
    ax.legend(loc="lower left", bbox_to_anchor=(-0.6, 1.0), ncol=2, handletextpad=0.3)
    picks = o[["best_fit", "best_fit_median_sa", "sa_median_before"]].assign(base=base.loc[o.index]).reset_index()
    picks.insert(0, "group", [name(t) for t in o.index])
    NOTES.panel("figureS8.A", "best-fit's pick per group (the token the new one is copied from)",
                [("reports/figures/03_finetune_ptms/summary.csv",
                  "strategy == best-fit: ptm, best_fit, best_fit_median_sa, sa_median_before, sa_median_base")],
                f"{E3_GROUPS} groups (decision 39: without {', '.join(E3_LEFT_OUT)}); the pick's score is over the "
                "spectra best-fit searched, the start and base over the test spectra",
                [("row labels", f"group ← picked token, for all {E3_GROUPS} groups")], [], plotted=picks)
    NOTES.figure("figureS8", height, save(fig, out, "figureS8"))


# --- figure 5: experiment 1D

REFERENCE = "e32_b256_g512_d512_p3"  # Prosit 2020's arguments, trained in the grid
SCALED = [  # the highlighted path: every recurrent width scaled, embedding kept at 32 -> (name, label offset, ha, va)
    (REFERENCE, "Prosit", (-2, 6), "left", "bottom"),
    ("e32_b128_g256_d256_p3_long", "½ widths", (16, 3), "left", "bottom"),
    ("e32_b64_g128_d128_p3_long", "¼ widths", (6, 3), "left", "bottom"),  # above right: clear of both lines
    ("e32_b32_g64_d64_p3_long", "⅛ widths", (4, -6), "left", "top"),  # below right, above the HCD point
]
SETTINGS = {  # 5B: runs.csv column (each model's peak over the batch sweep, decision 33) -> (label, line style,
    # marker); one colour (the path's), told apart by style. The peak's batch size: the same name with "batch".
    "CPU1 peak spectra/s": ("1 CPU thread", "-", "o"),
    "CPU16 peak spectra/s": ("16 CPU threads", ":", "^"),
    "GPU peak spectra/s": ("GPU", "--", "s"),
}
SWEEP = "reports/prosit_grid/speed_by_batch.csv"  # S16: spectra/s per batch size (tools/plot_prosit_grid.py)
SWEEP_COLOURS = ["#000000", "#4d4d4d", "#808080", "#b0b0b0"]  # S16: Prosit to ⅛ widths, dark to light grey (OS,
# 2026-11-26: blue reads as CID, and speeds hold for either source)
PATH_COLOUR, OTHERS = "#0072B2", "#b5b5b5"
HCD_COLOUR = "#CC79A7"  # 5A: the scaled path trained and tested on HCD (decision 32); a colour no concept uses
HCD_ROOT = "runs/01d_prosit_grid_hcd"  # one run per scaled point, named without _long, seed 42
CUT = -0.058  # 5A's y-axis ends here; a run below it sits on the edge with its value
NOISE = 0.001  # tools/plot_prosit_grid.py: the largest difference between two same-seed runs of one configuration
NOISE_BAND = "#d6d6d6"  # darker than BAND: the band is thin at this scale
FOLDS = [1, 2, 4, 10, 20, 50, 100]


def check_1d(inp):
    """1D is final when every config of the grid has finished and runs.csv and the speeds were rebuilt from them with
    dlomix 0.4.0. Returns the runs table, or the reason it is not final."""
    root = inp.root
    grid = root / "runs/01d_prosit_grid"
    table = root / "reports/prosit_grid/runs.csv"
    bench = root / "reports/inference_benchmark.csv"
    for p in (grid, table, bench):
        if not p.exists():
            return None, f"missing {p}"
    out = subprocess.run([sys.executable, "experiments/01d_prosit_grid.py", "--list"], capture_output=True, text=True,
                         cwd=root)
    names = [row.split()[0] for row in out.stdout.splitlines() if "MACs" in row] if out.returncode == 0 else []
    if not names:
        return None, "`experiments/01d_prosit_grid.py --list` failed (run on the server, in .venv-0.4)"
    unfinished = [n for n in names if not (grid / n / "metrics.json").exists()]
    if unfinished:
        return None, f"1D not final: {len(names) - len(unfinished)}/{len(names)} configurations finished"
    runs = pd.read_csv(table)
    newest = max((grid / n / "metrics.json").stat().st_mtime for n in names)
    # file times say nothing in a fresh clone or a pull from the bucket: the final build checks instead that its
    # plotted values equal the source build's, which passed these checks when it was made
    if not FINAL and table.stat().st_mtime < newest:
        return None, "reports/prosit_grid/runs.csv is older than the grid's last run: rerun tools/plot_prosit_grid.py"
    for r in runs["run"]:
        cfg = json.loads((grid / r / "config.json").read_text())
        if cfg.get("environment", {}).get("dlomix") != "0.4.0":
            return None, f"{r}: config.json is not from dlomix 0.4.0"
    if any(c not in runs for c in SETTINGS) or runs[list(SETTINGS)].isna().any().any() or not (root / SWEEP).exists():
        return None, ("runs.csv lacks a peak speed or speed_by_batch.csv is missing: run the batch sweep "
                      "(tools/benchmark_inference.py, decision 33), then plot_prosit_grid.py")
    b = pd.read_csv(bench)
    b = b[b["model"].str.contains("01d_prosit_grid")]
    for r in runs["run"]:
        rows = b[b["model"].str.contains(f"01d_prosit_grid/{r.removesuffix('_long')}/")]
        made = (grid / r / "metrics.json").stat().st_mtime
        if rows.empty or (not FINAL and pd.to_datetime(rows["date"]).max().timestamp() < made - 86400):
            return None, f"{r}: no speed measured after its run finished (benchmark the 0.4.0 pipelines first)"
    hcd = [root / HCD_ROOT / r.removesuffix("_long") / "metrics.json" for r, *_ in SCALED]
    if not all(m.exists() for m in hcd):
        return None, f"1D's HCD path not final: {sum(m.exists() for m in hcd)}/{len(hcd)} runs finished"
    runs["series"] = [json.loads((grid / r / "config.json").read_text())["series"] for r in runs["run"]]
    return runs, ""


def fold_axis(ax, axis, label):
    """Log axis in folds relative to Prosit: 1×, 2×, 4×, 10×, ..."""
    getattr(ax, f"set_{axis}scale")("log")
    getattr(ax, f"set_{axis}lim")(0.8, 150)
    a = getattr(ax, f"{axis}axis")
    a.set_major_locator(ticker.FixedLocator(FOLDS))
    a.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}×"))
    a.set_minor_formatter(ticker.NullFormatter())
    getattr(ax, f"set_{axis}label")(label)


def times(v):
    """A speed-up: one decimal below 10×, none from 10×."""
    return f"{v:.1f}×" if v < 10 else f"{v:.0f}×"


def figure5(inp, out, runs):
    """A: median SA lost against how many times fewer parameters than Prosit; B: how many times faster, per setting.
    Both on the same x-axis; the scaled path highlighted, the other configurations grey in A."""
    print("figure 5")
    df = runs[runs["series"] != "recipe"].copy()  # the dropout runs: not shown (OS's call)
    ref = df[df["run"] == REFERENCE].iloc[0]
    df["fold"] = ref["weights"] / df["weights"]
    path = df.set_index("run").loc[[s[0] for s in SCALED]]
    hcd = pd.DataFrame([json.loads(inp.path(f"{HCD_ROOT}/{r.removesuffix('_long')}/metrics.json").read_text())
                        for r, *_ in SCALED], index=[s[0] for s in SCALED])
    hcd_ref = hcd.loc[REFERENCE, "sa_median_hcd"]
    hcd["fold"] = ref["weights"] / hcd["weights"]
    hcd["difference"] = hcd["sa_median_hcd"] - hcd_ref
    assert min(path["difference"].min(), hcd["difference"].min()) > CUT, "a scaled run below 5A's cut"
    n_cid = pq.read_metadata(inp.path(f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet")).num_rows
    height = 2.7
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(WIDTH, height))
    fig.subplots_adjust(left=0.085, right=0.88, bottom=0.15, top=0.9, wspace=0.4)
    widths = "layer widths: embedding / BiGRU / second GRU / decoder"  # 5A's labels: over A, clear of B's letter
    if not FINAL:  # item 5.2: the caption defines the notation
        box = ax_a.get_position()
        fig.text((box.x0 + box.x1) / 2, 0.965, widths, fontsize=7, color=MUTED, ha="center", va="center")
    ref_name = "reference" if FINAL else "Prosit"  # item 5.1: the retrained reference
    unit = "weights" if FINAL else "parameters"
    sources = [("reports/prosit_grid/runs.csv", "run, configuration, weights, median SA, difference"),
               ("runs/01d_prosit_grid/<run>/config.json", "series (to leave out the dropout runs)"),
               (f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet", "row count (the CID test spectra)"),
               (f"{HCD_ROOT}/<run>/metrics.json", "sa_median_hcd, weights (the HCD path)"),
               (f"{HCD_ROOT}/{REFERENCE}/predictions.parquet", "row count (the HCD test spectra)")]
    counts = (f"{len(df)} configurations, one run each (seed 42; the _long run where there is one); each median over "
              f"the {n_cid:,} CID test spectra; the HCD path: the {len(hcd)} scaled configurations trained and tested on "
              f"HCD (at most 60 epochs, seed 42), each median over the {pq.read_metadata(inp.path(f'{HCD_ROOT}/{REFERENCE}/predictions.parquet')).num_rows:,} HCD test spectra, "
              f"against the HCD Prosit run")

    # 5A
    printed = [] if FINAL else [("header", widths)]
    ax_a.axhspan(-NOISE, NOISE, color=NOISE_BAND, lw=0, zorder=0)
    ax_a.axhline(0, color=MUTED, lw=0.6, zorder=1)
    inside = df["difference"] >= CUT
    ax_a.scatter(df.loc[inside, "fold"], df.loc[inside, "difference"], s=9, color=OTHERS, lw=0, zorder=2)
    for _, r in df[~inside].iterrows():
        ax_a.scatter(r["fold"], CUT, marker="v", s=14, color=OTHERS, lw=0, zorder=2, clip_on=False)
        printed.append(("marker on the edge, its value in the legend (OS, 2026-11-26)",
                        f"{r['configuration']}: −{abs(r['difference']):.3f}"))
    ax_a.plot(path["fold"], path["difference"], "-o", color=PATH_COLOUR, ms=4, lw=1.3, zorder=3)
    for run, name, offset, ha, va in SCALED:
        r = path.loc[run]
        if FINAL:  # item 5.1: "reference", "sizes"
            name = name.replace("Prosit", "reference").replace("widths", "sizes")
        text = name + (f"\n{ref['weights'] / 1e6:.1f} M {unit}" if run == REFERENCE else "") + \
            f"\n{r['configuration']}"
        ax_a.annotate(text, (r["fold"], r["difference"]), xytext=offset, textcoords="offset points", ha=ha, va=va,
                      fontsize=6.5, color=MUTED)  # the widths hold for both paths: neutral
        printed.append((f"label at {r['fold']:.1f}×", text.replace("\n", ", ")))
    ax_a.plot(hcd["fold"], hcd["difference"], "-D", color=HCD_COLOUR, ms=3.6, lw=1.3, zorder=3)
    where = {SCALED[1][0]: ((0, -6), "center", "top"), SCALED[2][0]: ((-7, -1), "right", "center"),
             SCALED[3][0]: ((6, -2), "left", "top")}  # the HCD values: clear of the CID labels and both lines
    hcd_labels = []
    for run, r in hcd.drop(REFERENCE).iterrows():
        text = f"{r['difference']:+.3f}".replace("-", "−")
        (off, ha, va) = where[run]
        t = ax_a.annotate(text, (r["fold"], r["difference"]), xytext=off, textcoords="offset points", ha=ha, va=va,
                          fontsize=5.5, color=HCD_COLOUR)
        hcd_labels.append((run, t))
        printed.append((f"HCD value at {r['fold']:.1f}×", text))
    for y, text, colour in [(0.0105, f"CID: {ref_name} SA {f3(ref['median SA'])}", PATH_COLOUR),
                            (0.0065, f"HCD: {ref_name} SA {f3(hcd_ref)}", HCD_COLOUR)]:
        if FINAL:  # the longer wording ran into the ½ sizes label: lower left, where A has no data
            ax_a.text(0.9, y - 0.054, text, color=colour, fontsize=6, ha="left", va="bottom")
        else:
            ax_a.text(140, y, text, color=colour, fontsize=6, ha="right", va="bottom")
        printed.append(("lower left" if FINAL else "upper right", text))
    printed += [("grey band", f"rerun noise ±{NOISE} (not labelled)")]
    fold_axis(ax_a, "x", "fewer weights than the reference" if FINAL else "fewer parameters than Prosit")
    ax_a.set_ylim(CUT, 0.014)
    ax_a.set_yticks([0, -0.01, -0.02, -0.03, -0.04, -0.05])
    ax_a.set_ylabel("difference in median SA to the reference" if FINAL else "Δ median SA from Prosit")
    if FINAL:  # item 5.3: each HCD value clear of both lines (and of the grey points), the first place that is
        for run, t in hcd_labels:
            place_clear(fig, ax_a, t, F5_HCD_PLACES[run] if run in F5_HCD_PLACES else [])
    ax_a.spines["bottom"].set_linestyle((0, (4, 2)))  # the cut
    NOTES.panel("figure5.A", "median SA minus Prosit's against how many times fewer parameters", sources, counts,
                printed, ["the dropout runs (series recipe), at OS's call", "markers for runs at the epoch cap "
                          "(¼ and ⅛ widths are, on CID and on HCD; OS's call: not marked)", "names of the grey configurations (the legend says what they are)",
                          "the Koina line (CID only; both Prosit SAs are printed; OS, 2026-11-26)", "the second HCD Prosit seed (in reports/prosit_grid/hcd.md)"],
                plotted=pd.concat([df[["configuration", "weights", "fold", "median SA", "difference"]]
                                   .sort_values("fold").assign(data="CID"),
                                   pd.DataFrame({"configuration": path["configuration"], "weights": hcd["weights"],
                                                 "fold": hcd["fold"], "median SA": hcd["sa_median_hcd"],
                                                 "difference": hcd["difference"], "data": "HCD"})]))

    # 5B: absolute peak spectra/s (decision 33, OS 2026-11-26); each point labelled with its speed-up over Prosit in
    # the same setting; the other configurations grey at their GPU peak
    printed = []
    factor_labels = []  # the final build: (setting, x, label), checked clear of the lines
    rest = df[~df["run"].isin(path.index)]
    ax_b.scatter(rest["fold"], rest["GPU peak spectra/s"], s=9, color=OTHERS, lw=0, zorder=2)
    end_dy = {"CPU1 peak spectra/s": -8, "CPU16 peak spectra/s": 8,  # the CPU ends lie close; the GPU's below
              "GPU peak spectra/s": -8}  # its end, clear of the smallest model's grey dot above right
    for col, (text, ls, marker) in SETTINGS.items():
        v = path[col]
        rel = v / ref[col]
        ax_b.plot(path["fold"], v, ls=ls, marker=marker, ms=3.8, color=INK, lw=1.2, zorder=3)
        start = f"{ref[col]:,.0f}"
        ax_b.annotate(start, (1, ref[col]), xytext=(-6, 0), textcoords="offset points", ha="right", va="center",
                      fontsize=5.5, color=INK, annotation_clip=False)
        printed.append((f"{text}, Prosit", start))
        below = col == "CPU1 peak spectra/s" and not FINAL  # 1 thread's values below its line, clear of 16 threads'
        for x, y, r in zip(path["fold"].iloc[1:-1], v.iloc[1:-1], rel.iloc[1:-1]):
            t = ax_b.annotate(times(r), (x, y), xytext=(0, -5 if below else 5), textcoords="offset points",
                              ha="center", va="top" if below else "bottom", fontsize=5.5, color=INK, zorder=4,
                              bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
            if FINAL:  # item 5.4: above for all three lines where space allows, else below (reported)
                factor_labels.append((text, x, t))
            printed.append((f"{text} at {x:.1f}×", times(r)))
        label = f"{text}\n{v.iloc[-1]:,.0f} · {times(rel.iloc[-1])}"
        ax_b.annotate(label, (path["fold"].iloc[-1], v.iloc[-1]), xytext=(6, end_dy[col]), textcoords="offset points",
                      ha="left", va="center", fontsize=6.5, color=INK, annotation_clip=False, linespacing=1.1)
        printed.append(("line end", label.replace("\n", ", ")))
    fold_axis(ax_b, "x", "fewer weights than the reference" if FINAL else "fewer parameters than Prosit")
    ax_b.set_xlim(0.3, 150)  # room for Prosit's values left of its points, clear of the y-axis
    ax_b.set_yscale("log")
    ax_b.yaxis.set_major_locator(ticker.FixedLocator([100, 1000, 10000, 100000]))
    ax_b.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax_b.yaxis.set_minor_formatter(ticker.NullFormatter())
    ax_b.set_ylabel("peak prediction speed (spectra/s)")
    b = pd.read_csv(inp.path("reports/inference_benchmark.csv"))
    b = b[b["model"].str.contains("01d_prosit_grid/") & b["status"].notna()]  # the sweep's rows (decision 33)
    batches = [c.replace("spectra/s", "batch") for c in SETTINGS]
    NOTES.panel("figure5.B", "peak spectra per second on the GPU and on 1 and 16 CPU threads, each point labelled "
                "with its speed-up over Prosit in the same setting", [("reports/prosit_grid/runs.csv", "run, weights, " + ", ".join([*SETTINGS, *batches])),
                            ("reports/inference_benchmark.csv", "the sweep's rows behind runs.csv's peaks (the "
                             "latest per model, setting and batch size)")],
                f"the {len(SCALED)} scaled models; Keras, in-memory test spectra, each model and setting at its "
                f"best batch size of the sweep (decision 33); measured "
                f"{b['date'].max()} (latest row); host {b['host'].iloc[-1]}, {b['cpu'].iloc[-1]}, "
                f"{b.loc[b['device'] == 'gpu', 'gpu'].iloc[-1]}", printed,
                ["the grey configurations' CPU speeds (in runs.csv)", "4 and 8 threads (in runs.csv's benchmark)",
                 "the peaks' batch sizes (in runs.csv and the plotted table)",
                 "the diagonal (speed-up equal to fewer parameters: no meaning on an absolute axis; OS, 2026-11-26)"],
                plotted=pd.DataFrame({"configuration": path["configuration"], "fold": path["fold"],
                                      **{SETTINGS[c][0]: path[c] / ref[c] for c in SETTINGS},
                                      **{f"{SETTINGS[c][0]}, spectra/s": path[c] for c in SETTINGS},
                                      **{f"{SETTINGS[c][0]}, batch": path[c.replace("spectra/s", "batch")]
                                         for c in SETTINGS}}).reset_index())
    if FINAL:
        for setting, x, t in factor_labels:
            if not place_clear(fig, ax_b, t, [((0, 5), "center", "bottom"), ((0, 7), "center", "bottom"),
                                              ((-3, 6), "center", "bottom"), ((0, -5), "center", "top")],
                               must=False):
                raise SystemExit(f"figure5 B: the factor label of {setting} at {x:.1f}× is clear of the lines "
                                 "neither above nor below")
            if t.get_va() == "top":
                FINAL_REPORT.setdefault("figure5", []).append(
                    f"B: {setting} at {x:.1f}×: the factor label below its point (no room above)")
    letter(fig, ax_a, "A", dy=0.01)
    letter(fig, ax_b, "B", dy=0.01)
    NOTES.figure("figure5", height, save(fig, out, "figure5"),
                 "Built only when 1D is final. The reference is the grid's own Prosit-size run, `" + REFERENCE + "`; "
                 "the highlighted path scales the three recurrent widths, the embedding stays at 32. 5A's HCD path (pink) is "
                 "the same four configurations trained on HCD, against its own Prosit run (decision 32).")


# --- main

FOLLOWED = {  # S9, S10: tools/plot_prosit_grid.py's SELECTED models and the ½ widths, in the paper's palette and markers
    REFERENCE: ("32/256/512/512 (reference, Prosit size)", "#0072B2", "o"),
    "e32_b256_g512_d512_p3_bibi": ("32/256/512/512, bidirectional 2nd layer", "#404040", "P"),
    "e32_b128_g256_d256_p3_long": ("32/128/256/256 (½ widths)", "#D55E00", "v"),
    "e64_b128_g256_d256_p3": ("64/128/256/256", "#E69F00", "D"),
    "e32_b64_g128_d128_p3_long": ("32/64/128/128 (¼ widths)", "#009E73", "^"),
    "e32_b32_g64_d64_p3_long": ("32/32/64/64 (⅛ widths)", "#CC79A7", "s"),
}
LENGTHS = [7, 10, 13, 16, 19, 22, 25, 31]  # bin edges as tools/plot_prosit_grid.py: 7-9, 10-12, ..., 25-30 residues


def figure_s16(inp, out):
    """S16 (number for the paper session to confirm): spectra/s against batch size per device, the scaled models;
    each line's peak ringed, an out-of-memory batch size marked at the bottom edge."""
    print("figure S16")
    sweep = pd.read_csv(inp.path(SWEEP))
    devices = [("1 CPU thread", "cpu", 1), ("16 CPU threads", "cpu", 16), ("GPU (GTX 1080)", "gpu", None)]
    height = 2.5
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, height))
    fig.subplots_adjust(left=0.1, right=0.99, bottom=0.2, top=0.8, wspace=0.35)
    plotted, printed = [], []
    for ax, (title, device, threads) in zip(axes, devices):
        part = sweep[(sweep["device"] == device) & ((sweep["threads"] == threads) if threads else True)]
        for (run, name, *_), colour in zip(SCALED, SWEEP_COLOURS):
            m = part[part["run"] == run.removesuffix("_long")].sort_values("batch size")
            ok = m[m["status"] == "ok"]
            ax.plot(ok["batch size"], ok["spectra/s"], "-o", ms=2.8, lw=1.0, color=colour, label=name, zorder=3)
            top = ok.loc[ok["spectra/s"].idxmax()]
            ax.scatter(top["batch size"], top["spectra/s"], s=46, facecolor="none", edgecolor=colour, lw=0.9, zorder=4)
            printed.append((f"{title}, {name}: peak", f"{top['spectra/s']:,.0f} at {top['batch size']:,.0f}"))
            for _, r in m[m["status"] == "oom"].iterrows():
                ax.scatter(r["batch size"], 0, transform=ax.get_xaxis_transform(), marker="x", s=16, color=colour,
                           lw=0.9, clip_on=False, zorder=4)
                printed.append((f"{title}, {name}: bottom edge", f"out of memory at {r['batch size']:,.0f}"))
            plotted.append(m.assign(setting=title, model=name))
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        sizes = sorted(part["batch size"].unique())
        ax.xaxis.set_major_locator(ticker.FixedLocator(sizes))
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(  # powers of 4 only: 2k and 8k (GPU) left unlabelled
            lambda v, _: "" if int(np.log2(v)) % 2 else f"{v / 1024:g}k" if v >= 1024 else f"{v:g}"))
        ax.xaxis.set_minor_locator(ticker.NullLocator())
        ax.set_xlim(sizes[0] / 1.5, sizes[-1] * 1.5)  # every batch size of the sweep, an OOM one too
        ax.yaxis.set_major_locator(ticker.LogLocator(subs=(1, 2, 5)))
        ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.yaxis.set_minor_formatter(ticker.NullFormatter())
        ax.set_xlabel("batch size")
        ax.set_title(title, loc="left", fontsize=7)
    axes[0].set_ylabel("spectra/s")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4)
    for ax, key in zip(axes, "ABC"):
        letter(fig, ax, key, dy=0.01)
    NOTES.panel("figureS16.A-C", "spectra per second against batch size: 1 and 16 CPU threads and the GPU, the scaled "
                "models", [(SWEEP, "run, device, threads, batch size, spectra/s, status")],
                "the four scaled models; Keras, in-memory test spectra, at least 4 full batches per pass, median of "
                "the passes (decision 33)", printed + [("ring", "each line's peak"),
                                                         ("× at the bottom edge", "out of memory")],
                ["peak GPU memory (in speed_by_batch.csv)", "the other grid configurations"],
                plotted=pd.concat(plotted)[["setting", "model", "batch size", "spectra/s", "peak GPU MB", "status"]])
    NOTES.figure("figureS16", height, save(fig, out, "figureS16"))


def groups_1d(inp):
    """S9, S10 (and S9_10): per grouping (S9 peptide length, S10 precursor charge) the x label, the group names, the
    spectra per group and the median SA of Koina and of each followed model per group, on the CID test split."""
    cols = ["position", "_parsed_sequence", "precursor_charge_onehot", "spectral_angle", "spectral_angle_koina"]
    first = pd.read_parquet(inp.path(f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet"), columns=cols)
    length = first["_parsed_sequence"].map(len).to_numpy()
    charge = np.stack(first["precursor_charge_onehot"].to_numpy()).argmax(1) + 1
    sa = {"koina": first["spectral_angle_koina"].to_numpy()}
    for run in FOLLOWED:
        t = pd.read_parquet(inp.path(f"runs/01d_prosit_grid/{run}/predictions.parquet"),
                            columns=["position", "spectral_angle"])
        if not (t["position"].to_numpy() == first["position"].to_numpy()).all():
            raise SystemExit(f"{run}: another test row order than the reference")
        sa[run] = t["spectral_angle"].to_numpy()
    groupings = {
        "S9": ("peptide length (residues)", pd.cut(length, LENGTHS, right=False).codes,
               [f"{LENGTHS[i]}{'–' if FINAL else '-'}{LENGTHS[i + 1] - 1}" for i in range(len(LENGTHS) - 1)]),  # G3
        "S10": ("precursor charge", np.minimum(charge, 5) - 1, ["1", "2", "3", "4", "5+"]),
    }
    if FINAL:  # item S6.2: "5–6" where the group holds charges 5 and 6 only (Figure S1's label), else "5+" (reported)
        top = sorted(set(charge[charge >= 5].tolist()))
        FINAL_REPORT.setdefault("figureS6", []).append(
            "S6.2: the CID test split's charges from 5 up: " + ", ".join(f"{c} ({int((charge == c).sum()):,} spectra)"
                                                                       for c in top))
        if top == [5, 6]:
            groupings["S10"][2][4] = "5–6"
    groups = {}
    for key, (xlabel, bins, names) in groupings.items():
        values = [i for i in range(len(names)) if (bins == i).any()]
        groups[key] = (xlabel, [names[i] for i in values], [int((bins == i).sum()) for i in values],
                       {m: np.array([np.median(v[bins == i]) for i in values]) for m, v in sa.items()})
    return groups, len(first)


def supporting_1d(inp, out):
    """S9, S10: the grid's followed models by peptide length and by precursor charge, on the CID test split."""
    print("figures S9-S10")
    groups, total = groups_1d(inp)
    for key, (xlabel, names, n, med) in groups.items():
        values = range(len(names))
        height = 2.6
        fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(WIDTH, height))
        fig.subplots_adjust(left=0.085, right=0.99, bottom=0.25, top=0.78, wspace=0.28)
        x = np.arange(len(values))
        ax_a.plot(x, med["koina"], color=COLOURS["published"], ls="--", lw=0.9, label=LABELS["published"], zorder=2)
        ax_b.axhline(0, color=MUTED, lw=0.8)
        ax_b.axhspan(-NOISE, NOISE, color=BAND, lw=0, zorder=0)
        ax_b.plot(x, med["koina"] - med[REFERENCE], color=COLOURS["published"], ls="--", lw=0.9, zorder=2)
        for run, (text, colour, marker) in FOLLOWED.items():
            ax_a.plot(x, med[run], "-", marker=marker, ms=3.5, color=colour, lw=0.9, label=text, zorder=3)
            if run != REFERENCE:
                ax_b.plot(x, med[run] - med[REFERENCE], "-", marker=marker, ms=3.5, color=colour, lw=0.9, zorder=3)
        for ax in (ax_a, ax_b):
            ax.set_xticks(x, [f"{g}\n{c:,}" for g, c in zip(names, n)])
            ax.set_xlim(-0.4, len(values) - 0.6)
            ax.grid(axis="x", visible=False)
            ax.tick_params(axis="x", length=0)
            ax.set_xlabel(f"{xlabel}; spectra under the label")
        ax_a.set_ylabel(SA)
        ax_b.set_ylabel("median SA minus the reference's")
        ax_b.yaxis.set_major_locator(ticker.MaxNLocator(6, steps=[1, 2, 5, 10]))
        fig.legend(*ax_a.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=3)
        letter(fig, ax_a, "A", dy=0.01)
        letter(fig, ax_b, "B", dy=0.01)
        sources = [(f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet",
                    "position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina"),
                   ("runs/01d_prosit_grid/<run>/predictions.parquet", "position, spectral_angle (same row order)")]
        plotted = pd.DataFrame({"group": names, "spectra": n, "Koina": med["koina"],
                                **{FOLLOWED[r][0]: med[r] for r in FOLLOWED}})
        printed = [("x labels: spectra per group", "; ".join(f"{g}: {c:,}" for g, c in zip(names, n))),
                   ("B: band", f"rerun noise ±{NOISE}")]
        counts = f"all {total:,} CID test spectra, the same rows for every model; one run per model (seed 42)"
        NOTES.panel(f"figure{key}.A", f"median SA by {xlabel.split(' (')[0]}: Koina and six grid models", sources,
                    counts, printed, ["the other grid configurations (Figure 5 has them all, overall)"], plotted)
        NOTES.panel(f"figure{key}.B", f"median SA by {xlabel.split(' (')[0]} minus the reference's, per group",
                    sources, counts, [], ["the reference itself (zero by construction)"])
        NOTES.figure(f"figure{key}", height, save(fig, out, f"figure{key}"))


# --- manuscript v2.7, the trimmed SI (exchange/request_si_figures_v2.7.md): new files only, the old ones stay

SI_WIDTH = 5.8  # inches: the SI's width
FORGET = "#b0b0b0"  # S17b: the forgetting bar, a neutral grey (lighter than the base model's)
SI27_RULES = {  # item 1 and item 4: labels only, by regex (relabel)
    "figureS7": [("xticks", r"^(.+) \((.+)\)$", r"\1 ← \2"),  # D4: group ← best-fit's pick
                 ("text", r"^(best-fit|mean|random) start$", r"\1 initialization"),  # D3
                 ("text", r"^median spectral angle \(test\)\nbefore fine-tuning$",
                  "median spectral angle (test), before training")],
    "figureS9": [("text", r"(½|¼|⅛) widths\)", r"\1 sizes)")],
    "figureS10": [("text", r"(½|¼|⅛) widths\)", r"\1 sizes)")],
    "figureS16": [("text", r"^Prosit$", "reference"), ("text", r"^(½|¼|⅛) widths$", r"\1 sizes")],
}


def inside(fig, stem):
    """Stop if a text sticks out of the figure (a clipped label)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    box = fig.bbox
    ticks = {id(t) for ax in fig.axes for axis in (ax.xaxis, ax.yaxis) for tick in axis.get_major_ticks()
             + axis.get_minor_ticks() for t in (tick.label1, tick.label2)}
    drawn = [tick.label1 for ax in fig.axes for axis in (ax.xaxis, ax.yaxis) for tick in axis.get_major_ticks()
             if min(axis.get_view_interval()) - 1e-9 <= tick.get_loc() <= max(axis.get_view_interval()) + 1e-9]
    texts = [t for t in fig.findobj(matplotlib.text.Text) if id(t) not in ticks] + drawn
    texts = [t for t in texts if t.get_text() and t.get_visible()]
    out = [t.get_text() for t in texts if (e := t.get_window_extent(r)).x0 < box.x0 - 0.5
           or e.y0 < box.y0 - 0.5 or e.x1 > box.x1 + 0.5 or e.y1 > box.y1 + 0.5]
    if out:
        raise SystemExit(f"{stem}: clipped at the edge: {out}")


def figure_s17b(inp, out):
    """S17b (item 2): per group, right of zero what each approach gains over the best-fit extended model before
    training, left of zero the forgetting of fine-tuning all weights on the spectra of unmodified peptides."""
    print("figure S17b")
    groups, forget, rows_json = e3_groups(inp)  # the order of figure 4_e3's A (base model's median SA, highest first)
    g = pd.DataFrame({"all": groups["all"] - groups["start"], "new": groups["new"] - groups["start"],
                      "forget": groups["drop_all"]}, index=groups.index)
    height = 4.6
    fig, ax = plt.subplots(figsize=(SI_WIDTH, height))
    fig.subplots_adjust(left=0.25, right=0.97, bottom=0.1, top=0.86)
    y = np.arange(len(g))
    for i in range(1, len(g), 2):
        ax.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    h = 0.36
    ax.barh(y - h / 2, g["all"], height=h, color=COLOURS["all weights"], zorder=3, label="fine-tuning all weights")
    ax.barh(y + h / 2, g["new"], height=h, color=COLOURS["new token only"], zorder=3,
            label="training only the new embedding")
    ax.barh(y, -g["forget"], height=2 * h, color=FORGET, zorder=3,
            label="forgetting of fine-tuning all weights (spectra of unmodified peptides)")
    ax.axvline(0, color=MUTED, lw=0.8, zorder=4)
    ax.set_yticks(y, [name(t) for t in g.index])
    ax.set_ylim(len(g) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    lim = np.ceil(max(g["all"].max(), g["new"].max(), g["forget"].max()) * 20) / 20
    ax.set_xlim(-lim, lim)
    ax.xaxis.set_major_locator(ticker.MultipleLocator(0.05))
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:+.2f}".replace("-", "−") if abs(v) > 1e-9 else "0"))
    ax.set_xlabel("change in median SA")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.3, 1.01), ncol=1, handlelength=1.2, labelspacing=0.3)
    inside(fig, "figureS17b")
    plotted = pd.DataFrame({"group": [name(t) for t in g.index], "UNIMOD": [unimod(t) for t in g.index],
                            "fine-tuning all weights: gain": g["all"].to_numpy(),
                            "training only the new embedding: gain": g["new"].to_numpy(),
                            "forgetting of all weights (drop, drawn as its negative)": g["forget"].to_numpy()})
    NOTES.panel("figureS17b.A", "per group: the gain of each approach on the group's test spectra over the best-fit "
                "extended model before training, and the forgetting of fine-tuning all weights",
                [("reports/figures/03_finetune_ptms/summary.csv", "strategy == best-fit: ptm, sa_median_before, "
                  "sa_median (gain = sa_median - sa_median_before)"),
                 ("reports/figures/03_finetune_ptms_train_new_tokens_only/summary.csv",
                  "strategy == best-fit: sa_median (same start, checked)"),
                 ("reports/forgetting/03_finetune_ptms.csv", "strategy == best-fit: ptm, sa_median_drop"),
                 ("reports/forgetting/03_finetune_ptms_train_new_tokens_only.csv",
                  "sa_median_drop: checked 0 for every group (no bar)")],
                f"{len(g)} groups (decision 39: without {', '.join(E3_LEFT_OUT)}), best-fit initialization; rows in "
                "figure 4_e3's A order (the base model's median SA, highest at the top); forgetting on "
                f"{rows_json['rows']:,} spectra of unmodified peptides (seed {rows_json['seed']})", [],
                ["mean and random initializations", "training only the new embedding's forgetting: 0 by design, no bar "
                 "(the caption says it)", "the Spearman correlations (figureS17's notes)"],
                plotted=plotted)
    flags = pd.DataFrame({"check": [
        "gains <= 0 (fine-tuning all weights / training only the new embedding)",
        "groups whose best-fit initialization equals the base model (pick: the unmodified residue)",
        "smallest gain (all weights / new embedding)", "x axis"],
        "value": [f"{int((g['all'] <= 0).sum())} / {int((g['new'] <= 0).sum())}",
                  ", ".join(name(t) for t in groups.index[np.isclose(groups['start'], groups['base'], atol=1e-12)])
                  or "none",
                  f"{f3(g['all'].min())} / {f3(g['new'].min())}", f"symmetric, ±{lim:g}"]})
    NOTES.figure("figureS17b", height, save(fig, out, "figureS17b"),
                 f"{SI_WIDTH:g} in wide (the SI's width). Replaces figureS17's layout (manuscript v2.7, item 2); "
                 "figureS17 stays. Checks:\n\n" + markdown(flags), width=SI_WIDTH)


def figure_s3_5(inp, out):
    """S3-S5 as one figure (item 3): A precursor charge, B peptide length (HCD, CID), C collision energy (HCD); the
    same values, colours and y ranges (one per row, as each figure had)."""
    print("figure S3_5")
    summary = inp.csv("reports/figures/01_base_models/summary.csv")
    rows = [("charge", "precursor charge", SPLITS), ("length", "peptide length (residues)", SPLITS),
            ("energy", "collision energy (aligned NCE)", ("HCD",))]
    height = 6.4
    fig = plt.figure(figsize=(SI_WIDTH, height))
    grid = GridSpec(3, 2, figure=fig, left=0.11, right=0.99, bottom=0.07, top=0.93, hspace=0.62, wspace=0.08)
    printed, plotted, firsts = [], [], []
    for r, (by, xlabel, splits) in enumerate(rows):
        s = summary[summary["figure"] == by]
        axes = [fig.add_subplot(grid[r, :])] if len(splits) == 1 else [fig.add_subplot(grid[r, 0])]
        if len(splits) == 2:
            axes.append(fig.add_subplot(grid[r, 1], sharey=axes[0]))
        for ax, split in zip(axes, splits):
            d = s[s["split"] == split]
            groups = list(dict.fromkeys(d["group"]))
            for k, m in enumerate(("koina", "single", "combined")):
                concept = "published" if m == "koina" else m
                v = d[d["model"] == m].set_index("group").loc[groups, "median"]
                ax.plot(np.arange(len(groups)) + (k - 1) * 0.12, v.to_numpy(), "o", ms=3.0, color=COLOURS[concept],
                        label=LABELS[concept], zorder=3)
            n = d[d["model"] == "koina"].set_index("group").loc[groups, "n"]
            ax.set_xticks(range(len(groups)), groups)
            for i in range(1, len(groups), 2):
                ax.axvspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
            ax.set_xlim(-0.5, len(groups) - 0.5)
            ax.grid(axis="x", visible=False)
            ax.tick_params(axis="x", length=0)
            ax.text(0.0, 1.03, f"{split} test", transform=ax.transAxes)
            ax.set_xlabel(xlabel)
            printed.append((f"{xlabel.split(' (')[0]}, {split}: spectra per group (not printed in the panel)",
                            "; ".join(f"{g}: {int(c):,}" for g, c in zip(groups, n))))
        if len(axes) == 2:
            axes[1].tick_params(labelleft=False)
        axes[0].set_ylabel(SA)
        firsts.append(axes[0])
        plotted.append(s.pivot_table(index=["split", "group"], columns="model", values="median", sort=False)
                       .reset_index().assign(row="ABC"[r]))
    fig.canvas.draw()  # the three letters in one column, left of the widest tick labels
    boxes = [ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted()) for ax in firsts]
    for ax, box, key in zip(firsts, boxes, "ABC"):
        fig.text(min(b.x0 for b in boxes), box.y1 + 0.005, key, fontsize=8, fontweight="bold", ha="left",
                 va="bottom")
    fig.legend(*fig.axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    inside(fig, "figureS3_5")
    NOTES.panel("figureS3_5.A-C", "median SA by precursor charge (A), peptide length (B), collision energy (C): "
                "published, single and combined model",
                [("reports/figures/01_base_models/summary.csv", "figure in (charge, length, energy): split, group, "
                  "model, n, median")],
                "all test spectra of each subgroup; the numbers of test spectra are below (left out of the panels "
                "at this width)", [],
                ["the numbers of test spectra under the group labels (here only: " + "; ".join(
                    f"{a}: {b}" for a, b in printed) + ")", "CID in C: the CID split has no aligned collision energy "
                 "in the summary", "the per-spectrum distributions; medians only"],
                plotted=pd.concat(plotted)[["row", "split", "group", "koina", "single", "combined"]])
    NOTES.figure("figureS3_5", height, save(fig, out, "figureS3_5"),
                 f"{SI_WIDTH:g} in wide. figureS3, S4, S5 merged (manuscript v2.7, item 3), the same plotted values "
                 "(the rows of summary.csv that figureS3, S4, S5 draw); the three files stay.", width=SI_WIDTH)


def si_v27(inp, out, with_1d):
    """Manuscript v2.7's SI builds: figureS7b, S16b, S9b, S10b (labels only; S9b, S10b with_1d), figureS17b,
    figureS3_5. Only these files are written; the figures drawn along the way (S6, S8) are not saved."""
    global ONLY
    RELABEL.update(SI27_RULES)
    ONLY = set(SI27_RULES) | {"figureS17b", "figureS3_5"}
    supporting_finetune(inp, out)
    figure_s17b(inp, out)
    figure_s3_5(inp, out)
    figure_s16(inp, out)
    if with_1d:
        supporting_1d(inp, out)
    ONLY = None
    for k in [k for k, f in NOTES.figures.items() if not f["files"]]:
        del NOTES.figures[k]
    for k in [k for k in NOTES.panels if k.split(".")[0] not in NOTES.figures]:
        del NOTES.panels[k]
    for k, rules in SI27_RULES.items():
        if k in NOTES.figures:
            NOTES.figures[k]["note"] = (f"Labels only (manuscript v2.7, item {1 if k == 'figureS7' else 4}): {k} "
                                        "drawn as before, then " + "; ".join(f"{w} `{a}` → `{b}`" for w, a, b in rules)
                                        + f". {k} stays.").replace("\n", "\\n")


# --- manuscript v2.8's SI (exchange/request_si_figures_v2.8.md): one new file, the old ones stay

MS_1D = 3.5  # S9, S10's marker size (points)


def figure_s9_10(inp, out):
    """S9_10 (item 1, D1): figureS9b's and figureS10b's panel B side by side, the median SA minus the reference's by
    peptide length (A) and by precursor charge (B); each panel its own y range, every point inside it (checked)."""
    print("figure S9_10")
    groups, total = groups_1d(inp)
    height = 2.72 if FINAL else 2.6  # the final build: the legend above the letters (item S6.1), the axes as tall
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height))
    if FINAL:
        fig.subplots_adjust(left=0.1, right=0.99, bottom=0.25 * 2.6 / height, top=1 - 0.22 * 2.6 / height - 0.12 / height,
                            wspace=0.33)
    else:
        fig.subplots_adjust(left=0.085, right=0.99, bottom=0.25, top=0.78, wspace=0.28)
    label = {r: t.replace("widths)", "sizes)") for r, (t, _, _) in FOLLOWED.items()}  # figureS9b's legend (SI27_RULES)
    if FINAL:  # item S6.1
        label[REFERENCE] = label[REFERENCE].replace(", Prosit size)", ")")
    series, plotted, close = {}, [], []
    for ax, key in zip(axes, ("S9", "S10")):
        xlabel, names, n, med = groups[key]
        x = np.arange(len(names))
        d = {"published": med["koina"] - med[REFERENCE]} | {r: med[r] - med[REFERENCE] for r in FOLLOWED if r != REFERENCE}
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.axhspan(-NOISE, NOISE, color=BAND, lw=0, zorder=0)
        ax.plot(x, d["published"], color=COLOURS["published"], ls="--", lw=0.9, zorder=2)
        for run, (_, colour, marker) in FOLLOWED.items():
            if run != REFERENCE:
                ax.plot(x, d[run], "-", marker=marker, ms=MS_1D, color=colour, lw=0.9, zorder=3)
        values = np.concatenate(list(d.values()))
        lo, hi = min(values.min(), -NOISE), max(values.max(), NOISE)
        pad = 0.08 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_xticks(x, [f"{g}\n{c:,}" for g, c in zip(names, n)])
        ax.set_xlim(-0.4, len(names) - 0.6)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", length=0)
        ax.set_xlabel(f"{xlabel}; spectra under the label")
        ax.set_ylabel("difference in median SA\nto the reference" if FINAL else "median SA minus the reference's")
        ax.yaxis.set_major_locator(ticker.MaxNLocator(6, steps=[1, 2, 5, 10]))
        series[key] = (ax, x, d)
        plotted.append(pd.DataFrame({"panel": "A" if key == "S9" else "B", "group": names, "spectra": n,
                                     **{("published Prosit 2020 (Koina)" if r == "published" else label[r]): v
                                        for r, v in d.items()}}))
    handles = [Line2D([], [], color=COLOURS["published"], ls="--", lw=0.9, label=LABELS["published"])]
    for run, (_, colour, marker) in FOLLOWED.items():
        handles.append(Line2D([], [], color=MUTED, lw=0.8, label=label[run] + ": the zero line") if run == REFERENCE
                       else Line2D([], [], color=colour, marker=marker, ms=MS_1D, lw=0.9, label=label[run]))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=3)
    letter(fig, axes[0], "A", dy=0.01)
    letter(fig, axes[1], "B", dy=0.01)
    fig.canvas.draw()
    pt = fig.dpi / 72
    for key, (ax, x, d) in series.items():  # every point and its whole marker inside the panel; markers that touch
        box = ax.get_window_extent()
        names = groups[key][1]
        disp = {r: ax.transData.transform(np.c_[x, v])[:, 1] for r, v in d.items()} | {
            REFERENCE: ax.transData.transform(np.c_[x, np.zeros(len(x))])[:, 1]}
        for r, y in disp.items():
            if r != REFERENCE and ((y - MS_1D / 2 * pt < box.y0) | (y + MS_1D / 2 * pt > box.y1)).any():
                raise SystemExit(f"figureS9_10, {key}: a point of {r} lies (partly) outside the panel")
        runs = list(disp)
        for i, g in enumerate(names):
            for a in range(len(runs)):
                for b in range(a + 1, len(runs)):
                    gap = abs(disp[runs[a]][i] - disp[runs[b]][i]) / pt
                    if gap < MS_1D:
                        va = 0.0 if runs[a] == REFERENCE else d[runs[a]][i]
                        vb = 0.0 if runs[b] == REFERENCE else d[runs[b]][i]
                        close.append({"panel": "A" if key == "S9" else "B", "group": g,
                                      "series": " / ".join(LABELS["published"] if r == "published" else
                                                           label[r] + (" (zero line)" if r == REFERENCE else "")
                                                           for r in (runs[a], runs[b])),
                                      "difference (SA)": abs(va - vb), "apart on the page (pt)": gap})
    inside(fig, "figureS9_10")
    close = pd.DataFrame(close, columns=["panel", "group", "series", "difference (SA)", "apart on the page (pt)"])
    close["difference (SA)"] = close["difference (SA)"].map(lambda v: f"{v:.4f}")  # four decimals: near the noise
    close["apart on the page (pt)"] = close["apart on the page (pt)"].map(lambda v: f"{v:.1f}")
    plotted = pd.concat(plotted)
    for c in plotted.columns[3:]:
        plotted[c] = plotted[c].map(lambda v: f"{v:+.4f}")
    sources = [(f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet",
                "position, _parsed_sequence (length), precursor_charge_onehot, spectral_angle, spectral_angle_koina"),
               ("runs/01d_prosit_grid/<run>/predictions.parquet", "position, spectral_angle (same row order)")]
    counts = f"all {total:,} CID test spectra, the same rows for every model; one run per model (seed 42)"
    lims = {k: series[k][0].get_ylim() for k in series}
    NOTES.panel("figureS9_10.A-B", "median SA minus the reference's, per group: A by peptide length (figureS9b's B), "
                "B by precursor charge (figureS10b's B); the published model and five grid models", sources, counts,
                [("x labels: spectra per group", "; ".join(f"{g}: {c:,}" for k in series for g, c in
                                                            zip(groups[k][1], groups[k][2]))),
                 ("band", f"rerun noise ±{NOISE}")] +
                [(f"{'A' if k == 'S9' else 'B'}: y range", f"{a:+.4f} to {b:+.4f}") for k, (a, b) in lims.items()],
                ["the absolute median SA (figureS9b's and figureS10b's panel A; D1)", "the reference itself (zero by "
                 "construction: the zero line)"], plotted=plotted)
    NOTES.figure("figureS9_10", height, save(fig, out, "figureS9_10"),
                 "figureS9b's and figureS10b's panel B as one figure (manuscript v2.8, D1); both files stay. Same "
                 "models, colours, markers and plotted values; each panel its own y range, every point with its whole "
                 "marker inside the panel (the build stops otherwise). Markers closer than one marker size "
                 f"({MS_1D:g} pt) on the page, as measured, not offset:\n\n"
                 + (markdown(close) if len(close) else "none"))


# --- the final figure pass (exchange/request_figures_wp11.md, manuscript v2.11): `--only FINAL`

FINAL_FIGURES = [  # manuscript v2.11 -> the source build, its notes in reports/figures/paper (None: 4r's), notes key
    ("figure2", "figure2C", "figures-2C.md", "figure2C"),
    ("figure3", "figure3R2c", "figures-3R2.md", "figure3R2c"),
    ("figure4", "figure4_e3b", "figures-4E20.md", "figure4_e3b"),
    ("figure5", "figure5", "figures.md", "figure5"),
    ("figureS1", "figureS3_5", "figures-SI27.md", "figureS3_5"),
    ("figureS2", "figureS7b", "figures-SI27.md", "figureS7"),
    ("figureS3", "figureS17b", "figures-SI27.md", "figureS17b"),
    ("figureS4", "04r_rescoring/figure4_supp_scatterc", None, "figureS4_final"),
    ("figureS5", "04r_rescoring/figure4_backup_new_token_vs_allc", None, "figureS5_final"),
    ("figureS6", "figureS9_10", "figures-SI28.md", "figureS9_10"),
    ("figureS7", "figureS16b", "figures-SI27.md", "figureS16"),
]
FINAL_NAMES = {src: fin for fin, src, _, _ in FINAL_FIGURES}
FINAL_RENAMES = {  # labels the request changes inside a plotted table (new -> source), for the value check only
    "figure4": {"rescoring without predicted intensities": "Oktoberfest without predictions",
                "after training only the new embedding": "after fine-tuning new token only"},
    "figureS6": {"5–6": "5+"},
}
FINAL_REORDER = {"figureS2"}  # the rows come in another order (the request's S2 item): compared as sets
F3_ZERO_FINAL = "training only the new embeddings: no forgetting"  # item 3.1
FINAL_F3_HEIGHT = 5.85  # figure 3: 5.6 in before; the names above the panels and C's legend take the rest
F5_HCD_PLACES = {SCALED[1][0]: [((-4, -3), "right", "top"), ((0, -8), "center", "top"), ((5, -7), "left", "top"),
                                ((-7, -7), "right", "top")]}  # item 5.3, tried in order after the source's place
S4_TONES = ("#a6a6a6", "#3d3d3d")  # S4.2: below / above the SA limit, a light and a dark neutral (no concept's colour)
S5_POINTS = "#4d4d4d"  # S4.4: one neutral for the points
FINAL_OLD = (r"spectral angle|Δ median SA|minus the reference|labelled|colour|Prosit size|parameters|widths|noise|"
             r"new token only|\bProsit\b(?! 2020)|\d-\d|(?<![\w.])-\d")  # G2, G3, the items' old words
FINAL_OLD_F3 = r"no forgetting \(C\)"  # item 3.1: Figure 3's legend only (Figure 2's "(C)" names its own panel)
FINAL_REPORT = {}  # final name -> lines for the notes and the hand-off (counts, places, measurements)
FINAL_BUILT = {}  # final name -> source stem, size, files
FINAL_FONT = None


def final_font():
    """G1: Arial, else Liberation Sans (same metrics); neither: stop (no silent fallback). Fonts in the user's font
    folders count too, also when added after matplotlib cached its font list (the server: ~/.local/share/fonts)."""
    from matplotlib import font_manager
    folders = [str(d) for d in (Path.home() / ".local/share/fonts", Path.home() / ".fonts") if d.is_dir()]
    for f in font_manager.findSystemFonts(fontpaths=folders) if folders else []:
        font_manager.fontManager.addfont(f)
    for family in ("Arial", "Liberation Sans"):
        try:
            return family, font_manager.findfont(font_manager.FontProperties(family=family), fallback_to_default=False)
        except ValueError:
            continue
    raise SystemExit("neither Arial nor Liberation Sans is installed: the final figures need one (request G1)")


def drawn_texts(fig):
    """Every visible, non-empty text of the figure; tick labels only where a tick is drawn."""
    ticks = {id(t) for ax in fig.axes for axis in (ax.xaxis, ax.yaxis) for tick in axis.get_major_ticks()
             + axis.get_minor_ticks() for t in (tick.label1, tick.label2)}
    drawn = []
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            drawn += [t for tick in axis.get_major_ticks() if lo - 1e-9 <= tick.get_loc() <= hi + 1e-9
                      for t in (tick.label1, tick.label2) if t.get_visible() and t.get_text()]
    return [t for t in fig.findobj(matplotlib.text.Text)
            if id(t) not in ticks and t.get_text() and t.get_visible()] + drawn


def data_marks(ax, polygons=True):
    """What ax draws, in display coordinates: (x, y, radius) for line vertices with their marker, for points every
    pixel along a line's segments with half its width, for scatter points with their size; and the filled areas
    (fill_between) as polygons. A clipped artist counts only inside the axes."""
    px = ax.figure.dpi / 72
    box = ax.bbox
    pts, polys = [], []

    def keep(xy, clip):
        return xy if not clip else xy[(xy[:, 0] >= box.x0 - 1) & (xy[:, 0] <= box.x1 + 1)
                                      & (xy[:, 1] >= box.y0 - 1) & (xy[:, 1] <= box.y1 + 1)]
    for ln in ax.lines:
        if not ln.get_visible():
            continue
        xy = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
        xy = xy[np.isfinite(xy).all(1)]
        if ln.get_marker() not in (None, "None", "", " ") and ln.get_markersize():
            m = keep(xy, ln.get_clip_on())
            pts.append(np.c_[m, np.full(len(m), ln.get_markersize() / 2 * px)])
        if ln.get_linestyle() not in ("None", "", " ") and len(xy) > 1:
            seg = [np.linspace(a, b, max(2, int(np.hypot(*(b - a))) + 1)) for a, b in zip(xy[:-1], xy[1:])]
            m = keep(np.concatenate(seg), ln.get_clip_on())
            pts.append(np.c_[m, np.full(len(m), ln.get_linewidth() / 2 * px)])
    for c in ax.collections:
        if not c.get_visible():
            continue
        if isinstance(c, matplotlib.collections.PathCollection):
            xy = keep(c.get_offset_transform().transform(np.asarray(c.get_offsets(), float)), c.get_clip_on())
            sizes = np.resize(np.sqrt(c.get_sizes() if len(c.get_sizes()) else [36]) / 2 * px, len(xy))
            pts.append(np.c_[xy, sizes])
        elif polygons:
            for path in c.get_paths():
                polys.append(path.transformed(c.get_transform()))
    return (np.concatenate(pts) if pts else np.zeros((0, 3))), polys


def clash(fig, box, axes, pad=0.5, polygons=True):
    """Whether anything drawn in axes touches the box (display coordinates), with pad points around it."""
    p = pad * fig.dpi / 72
    for ax in axes:
        pts, polys = data_marks(ax, polygons)
        if len(pts) and ((pts[:, 0] + pts[:, 2] >= box.x0 - p) & (pts[:, 0] - pts[:, 2] <= box.x1 + p)
                         & (pts[:, 1] + pts[:, 2] >= box.y0 - p) & (pts[:, 1] - pts[:, 2] <= box.y1 + p)).any():
            return True
        corners = [(box.x0, box.y0), (box.x0, box.y1), (box.x1, box.y0), (box.x1, box.y1)]
        for poly in polys:
            v = poly.vertices
            if poly.contains_points(corners).any() or ((v[:, 0] >= box.x0) & (v[:, 0] <= box.x1)
                                                       & (v[:, 1] >= box.y0) & (v[:, 1] <= box.y1)).any():
                return True
    return False


def text_overlaps(fig, pad=0.3):
    """Pairs of texts (a legend counts as one) whose boxes overlap by more than pad points."""
    r = fig.canvas.get_renderer()
    legends = list(fig.legends) + [ax.get_legend() for ax in fig.axes if ax.get_legend()]
    inside_legend = {id(t) for leg in legends for t in leg.findobj(matplotlib.text.Text)}
    items = [("legend: " + ", ".join(t.get_text() for t in leg.get_texts())[:40], leg.get_window_extent(r))
             for leg in legends]
    items += [(t.get_text(), t.get_window_extent(r)) for t in drawn_texts(fig) if id(t) not in inside_legend]
    p = pad * fig.dpi / 72
    # rotated tick labels of one axis are parallel: their boxes overlap by construction, so they are checked by the
    # distance between neighbours across the text direction against the text's height
    tilted = {}
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            labs = [t for t in axis.get_ticklabels() if t.get_visible() and t.get_text() and t.get_rotation() % 180]
            for k, t in enumerate(labs):
                tilted[id(t)] = (id(axis), k)
            for t0, t1 in zip(labs[:-1], labs[1:]):
                e0, e1 = t0.get_window_extent(r), t1.get_window_extent(r)
                step = abs(e1.x1 - e0.x1) if axis is ax.xaxis else abs(e1.y1 - e0.y1)
                across = step * abs(np.sin(np.radians(t0.get_rotation())))
                if across < t0.get_fontsize() * fig.dpi / 72 * 1.0 + p:
                    items.append((f"tilted {t0.get_text()} / {t1.get_text()}", None))
    bad = [(name, "its neighbour") for name, box in items if box is None]
    items = [(n, b) for n, b in items if b is not None]
    texts = {t.get_text(): t for t in drawn_texts(fig)}
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            ti, tj = texts.get(items[i][0]), texts.get(items[j][0])
            if ti is not None and tj is not None and id(ti) in tilted and id(tj) in tilted \
                    and tilted[id(ti)][0] == tilted[id(tj)][0]:
                continue
            a, b = items[i][1], items[j][1]
            one = ti if ti is not None and id(ti) in tilted else tj if tj is not None and id(tj) in tilted else None
            if one is not None:  # a tilted label: its ink is a band along its box's diagonal, as thick as the text
                box, other = (a, b) if one is ti else (b, a)
                up = np.sin(np.radians(one.get_rotation())) > 0
                start, end = (np.array([box.x0, box.y0]), np.array([box.x1, box.y1])) if up else \
                    (np.array([box.x0, box.y1]), np.array([box.x1, box.y0]))
                edge = np.array([(x, y) for x in np.linspace(other.x0, other.x1, 25) for y in (other.y0, other.y1)]
                                + [(x, y) for y in np.linspace(other.y0, other.y1, 25) for x in (other.x0, other.x1)])
                d = end - start
                u = np.clip(((edge - start) @ d) / (d @ d), 0, 1)
                near = np.hypot(*(edge - start - u[:, None] * d).T).min()
                if near < one.get_fontsize() * fig.dpi / 72 / 2 + p:
                    bad.append((items[i][0], items[j][0]))
                continue
            if min(a.x1, b.x1) - max(a.x0, b.x0) > p and min(a.y1, b.y1) - max(a.y0, b.y0) > p:
                bad.append((items[i][0], items[j][0]))
    return bad


def place_clear(fig, ax, t, places, must=True, polygons=True, inside_ax=False):
    """Put the annotation t at the first of its own place and places ((offset), ha, va) where it touches nothing
    ax draws and no other text; stop (must) or return False when none is clear."""
    r = fig.canvas.get_renderer()
    for off, ha, va in [(tuple(t.xyann), t.get_ha(), t.get_va())] + list(places):
        t.xyann, _ = off, t.set_ha(ha)
        t.set_va(va)
        fig.canvas.draw()
        box = t.get_window_extent(r)
        others = [o for o in drawn_texts(fig) if o is not t]
        hit = any(min(box.x1, e.x1) > max(box.x0, e.x0) and min(box.y1, e.y1) > max(box.y0, e.y0)
                  for e in (o.get_window_extent(r) for o in others))
        out = inside_ax and not (ax.bbox.x0 <= box.x0 and box.x1 <= ax.bbox.x1 and ax.bbox.y0 <= box.y0
                                 and box.y1 <= ax.bbox.y1)
        if not hit and not out and not clash(fig, box, [ax], polygons=polygons):
            return True
    if must:
        raise SystemExit(f"{t.get_text()!r}: no place clear of the data and the other labels")
    return False


def names_clear(fig, names, stem):
    """Item 3.3: every dataset name lies outside the plotting areas and touches no marker, line or band."""
    r = fig.canvas.get_renderer()
    for ax, t in names:
        box = t.get_window_extent(r)
        inside_any = [a for a in fig.axes if min(box.x1, a.bbox.x1) > max(box.x0, a.bbox.x0)
                      and min(box.y1, a.bbox.y1) > max(box.y0, a.bbox.y0) + 0.5]
        if inside_any or clash(fig, box, fig.axes):
            raise SystemExit(f"{stem}: the name {t.get_text()!r} touches a panel or its data")


def final_checks(fig, name):
    """G1-G4 and the journal's limits, on the figure as saved."""
    from matplotlib import font_manager
    from matplotlib.ft2font import FT2Font
    fig.canvas.draw()
    inside(fig, name)
    over = text_overlaps(fig)
    if over:
        raise SystemExit(f"{name}: labels overlap: {over}")
    fonts, missing, small, old = set(), set(), set(), set()
    for t in drawn_texts(fig):
        f = FT2Font(font_manager.findfont(t.get_fontproperties()))
        fonts.add(f.family_name)
        missing |= {c for c in set(t.get_text()) - set(" \n") if f.get_char_index(ord(c)) == 0}
        if t.get_fontsize() < 4.5:
            small.add((t.get_text(), t.get_fontsize()))
        if re.search(FINAL_OLD, t.get_text()) or (name == "figure3" and re.search(FINAL_OLD_F3, t.get_text())):
            old.add(t.get_text())
        if re.fullmatch(r"[A-F]", t.get_text()) and t.get_fontweight() == "bold" and t.get_fontsize() != 8:
            small.add((t.get_text(), t.get_fontsize()))
    if fonts != {FINAL_FONT} or missing or small or old:
        raise SystemExit(f"{name}: fonts {fonts}, glyphs missing {missing}, sizes {small}, old wording {old}")
    w, h = fig.get_size_inches()
    if w > 7.0 + 1e-9:
        raise SystemExit(f"{name}: {w:g} in wide, the journal allows 7 in")
    thin = sorted({round(ln.get_linewidth(), 2) for ax in fig.axes for ln in ax.lines
                   if ln.get_linestyle() not in ("None", "", " ") and ln.get_linewidth() < 0.5})
    if thin:
        FINAL_REPORT.setdefault(name, []).append(f"lines thinner than 0.5 pt (not changed): {thin}")


def final_save(fig, out, stem):
    """The final build's save: the source build's relabeling (S7b, S16b), then only the eleven figures, checked, under
    the manuscript's names; every other figure drawn along the way is closed unsaved."""
    if stem in RELABEL:
        relabel(fig, RELABEL[stem])
        stem += "b"
    if stem not in FINAL_NAMES:
        plt.close(fig)
        return []
    name = FINAL_NAMES[stem]
    final_checks(fig, name)
    files = []
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{name}.{ext}", dpi=300, facecolor="white")
        files.append(f"{name}.{ext}")
    w, h = fig.get_size_inches()
    FINAL_BUILT[name] = {"source": stem, "width": w, "height": h, "files": files}
    plt.close(fig)
    print(f"  {out / name}.pdf/.png ({stem})")
    return files


def pool_token(ptm, unimod_of):
    """A rescored pool's experiment-3 group (the two dimethylarginine pools merged as Rmod_Dimethyl, 20 pools)."""
    acc = 36 if ptm == "Rmod_Dimethyl" else unimod_of[ptm]
    token = f"{ptm[0]}[UNIMOD:{acc}]"
    assert token in NAMES, ptm
    return token


def same_as_stored(new, stored, keys):
    """As tools/relabel_figure4_supp.py checks: the panel data drawn now equal the stored figure4_data/<file>."""
    old = pd.read_csv(stored)
    new = pd.read_csv(io.StringIO(new.to_csv(index=False)))[old.columns]
    a, b = new.sort_values(keys).reset_index(drop=True), old.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b, check_dtype=False, rtol=1e-9)
    return len(a)


def figure_s4_s5(inp, out):
    """Figures S4 and S5 (items S4.1-S4.4): experiment 4r's scatter supplement and the two approaches compared, drawn
    in the paper's style from the data their source builds drew (figure4_supp_scatterc, figure4_backup_new_token_vs_allc
    by tools/relabel_figure4_supp.py --tables .../20pools --suffix c): recomputed with the 4r scripts' own functions
    and checked equal to the stored 20-pool panel data, as that tool checks."""
    import tempfile
    print("figures S4, S5")
    sys.path.insert(0, str(inp.path("experiments/04r_rescoring/scripts")))
    import figure4_main as fm
    import sa_limit as sl
    from make_rescoring_config import UNIMOD as unimod_of
    tables = inp.path("reports/figures/04r_rescoring/20pools")
    stored = tables / "figure4_data"
    root = Path(tempfile.mkdtemp())
    os.symlink(tables, root / "meta")  # sa_limit reads <root>/meta/
    res = sl.compute(str(root), fm.LEVELS)
    models = pd.concat([r[2] for r in res])
    n_models = same_as_stored(models, stored / "cd_models.csv", ["level", "analyzer", "ptm", "strategy"])
    meta = pd.read_csv(tables / "meta.tsv", sep="\t")
    noise = res[0][4]
    scratch, scratch_axes = plt.subplots(1, 2)
    backup = pd.concat([fm.panel_new_token_vs_all(a, meta, fdr, noise) for a, fdr in zip(scratch_axes, (fm.FDR, 0.001))])
    plt.close(scratch)
    n_backup = same_as_stored(backup, stored / "backup_new_token_vs_all.csv", ["fdr", "analyzer", "ptm"])
    marks = {"OT": "o", "IT": "^"}
    height = 3.6

    # S4
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height))
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.12, top=0.93, wspace=0.22)
    inner = {"psms": "PSMs, 1% FDR", "peptides (>=2 PSMs)": "peptides with at least two PSMs, 1% FDR"}
    inner_drawn = {"psms": "PSMs, 1% FDR", "peptides (>=2 PSMs)": "peptides with at least\ntwo PSMs, 1% FDR"}
    counts, plotted = [], []
    for ax, (level, _, s, _, nz, L), key in zip(axes, res, "AB"):
        hi = max(s["gain_before"].max(), s["gain_after"].max()) * 1.05
        lo = min(0, s["gain_before"].min()) - 1
        xs = np.array([lo, hi])
        ax.fill_between(xs, xs - nz, xs + nz, color=GRID, lw=0, zorder=0)
        ax.plot(xs, xs, color=MUTED, lw=0.8, zorder=1)
        handles = []
        for flag, tone in ((False, S4_TONES[0]), (True, S4_TONES[1])):
            u = s[s["above_limit"] == flag]
            for an, mk in marks.items():
                v = u[u["analyzer"] == an]
                ax.scatter(v["gain_before"], v["gain_after"], s=12, marker=mk, color=tone, edgecolor="white", lw=0.5,
                           zorder=3)
            k, n = int(u["within_noise"].sum()), len(u)
            entry = f"SA {'≥' if flag else '<'} {L:.2f}: {k} of {n} within ±{nz:g} percentage points"
            counts.append(f"{inner[level]}: {entry}")
            handles.append(Line2D([], [], ls="", marker="o", ms=4, color=tone,
                                  label=entry.replace(" within ", " within\n")))  # two lines: clear of the diagonal
        handles += [Line2D([], [], ls="", marker=mk, ms=4, color=MUTED, label=an) for an, mk in marks.items()]
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xlabel("gain of the model before fine-tuning (%)")
        ax.set_ylabel("gain of best-fit after fine-tuning all weights (%)")
        ax.text(0.03, 0.97, inner_drawn[level], transform=ax.transAxes, ha="left", va="top")
        ax.legend(handles=handles, loc="lower right", handletextpad=0.2, borderaxespad=0.4, labelspacing=0.3)
        plotted.append(s[["level", "analyzer", "ptm", "strategy", "gain_before", "gain_after", "above_limit",
                          "within_noise"]])
    for ax, key in zip(axes, "AB"):
        letter(fig, ax, key, dy=0.01)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in axes:  # the legend and the label inside the panel touch no point
        for box in (ax.get_legend().get_window_extent(r), ax.texts[0].get_window_extent(r)):
            if clash(fig, box, [ax], polygons=False):
                raise SystemExit("figureS4: a label inside a panel touches a point")
    FINAL_REPORT["figureS4"] = ["S4.3, the legend's counts (all models of the group, outliers included, as the source "
                                "legend's shares): " + "; ".join(counts)]
    NOTES.panel("figureS4_final.A-B", "gain before (x) against after (y) fine-tuning, per model before fine-tuning; A "
                "PSMs, B peptides with at least two PSMs; 1% FDR",
                [("reports/figures/04r_rescoring/20pools/meta.tsv, meta_min2psm.tsv", "sa_limit.compute, as "
                  "figure4_supp_scatterc"), ("reports/figures/04r_rescoring/20pools/figure4_data/cd_models.csv",
                                             f"checked equal ({n_models} rows)")],
                f"{len(models)} rows ({len(models) // 2} models per level, decision 41); the SA limit and the noise "
                "band per level from sa_limit.compute", [("legend", c) for c in counts], [],
                plotted=pd.concat(plotted).reset_index(drop=True))
    NOTES.figure("figureS4_final", height, save(fig, out, "04r_rescoring/figure4_supp_scatterc"),
                 "Redrawn in the paper's style from figure4_supp_scatterc's data (items S4.1-S4.3).")

    # S5
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height))
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.12, top=0.93, wspace=0.22)
    placed = []
    for ax, fdr, key in zip(axes, (fm.FDR, 0.001), "AB"):
        t = backup[backup["fdr"] == fdr]
        hi = max(t["all"].max(), t["new_token"].max()) * 1.05
        lo = min(0, t["all"].min(), t["new_token"].min()) - 1
        xs = np.array([lo, hi])
        if fdr == fm.FDR:  # the noise was estimated at 1% FDR only (as the source)
            ax.fill_between(xs, xs - noise, xs + noise, color=GRID, lw=0, zorder=0)
        ax.plot(xs, xs, color=MUTED, lw=0.8, zorder=1)
        for an, mk in marks.items():
            v = t[t["analyzer"] == an]
            ax.scatter(v["all"], v["new_token"], s=12, marker=mk, color=S5_POINTS, edgecolor="white", lw=0.5,
                       zorder=3)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xlabel("gain, best-fit, fine-tuning all weights (%)")
        ax.set_ylabel("gain, best-fit, training only the new embedding (%)")
        ax.text(0.03, 0.97, f"PSMs, {fdr:.1%} FDR".replace(".0%", "%"), transform=ax.transAxes, ha="left", va="top")
        ax.legend(handles=[Line2D([], [], ls="", marker=mk, ms=4, color=S5_POINTS, label=an)
                           for an, mk in marks.items()], loc="upper left", bbox_to_anchor=(0.0, 0.92),
                  title=f"{int(t['within_noise'].sum())} of {len(t)} within ±{noise:g} percentage points"
                  if fdr == fm.FDR else None, alignment="left", handletextpad=0.2, labelspacing=0.3)
        top = t.reindex(t["difference"].abs().sort_values(ascending=False).index[:4])  # the source's four labels
        for row in top.itertuples():
            label = f"{name(pool_token(row.ptm, unimod_of))} ({row.analyzer})"
            a = ax.annotate(label, (row.all, row.new_token), xytext=(4, -3), textcoords="offset points", ha="left",
                            va="top")
            near = [((4, 3), "left", "bottom"), ((-4, -3), "right", "top"), ((-4, 3), "right", "bottom"),
                    ((0, -6), "center", "top"), ((0, 6), "center", "bottom"), ((6, -9), "left", "top"),
                    ((3, -4), "right", "top")]
            if not place_clear(fig, ax, a, near, must=False, polygons=False, inside_ax=True):
                a.set_text(label.replace(" (", "\n("))  # on two lines, next to its point
                a.xyann, _ = (4, -3), a.set_ha("left")
                a.set_va("top")
                place_clear(fig, ax, a, near, polygons=False, inside_ax=True)
            placed.append((key, label))
    for ax, key in zip(axes, "AB"):
        letter(fig, ax, key, dy=0.01)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in axes:
        for box in (ax.get_legend().get_window_extent(r), ax.texts[0].get_window_extent(r)):
            if clash(fig, box, [ax], polygons=False):
                raise SystemExit("figureS5: a label inside a panel touches a point")
    NOTES.panel("figureS5_final.A-B", "per pool and analyzer, the PSM gain of best-fit training only the new embedding "
                "(y) against fine-tuning all weights (x); A 1% FDR, B 0.1% FDR",
                [("reports/figures/04r_rescoring/20pools/meta.tsv", "figure4_main.panel_new_token_vs_all, as "
                  "figure4_backup_new_token_vs_allc"),
                 ("reports/figures/04r_rescoring/20pools/figure4_data/backup_new_token_vs_all.csv",
                  f"checked equal ({n_backup} rows)")],
                f"{len(backup) // 2} points per panel (20 pools x OT, IT); the four largest differences labelled, as "
                "the source", [("point labels", "; ".join(f"{k}: {l}" for k, l in placed))], [],
                plotted=backup[["fdr", "analyzer", "ptm", "all", "new_token", "difference"]].reset_index(drop=True))
    NOTES.figure("figureS5_final", height, save(fig, out, "04r_rescoring/figure4_backup_new_token_vs_allc"),
                 "Redrawn in the paper's style from figure4_backup_new_token_vs_allc's data (items S4.1, S4.4).")
    FINAL_REPORT.setdefault("figureS4", []).append(
        f"value check: the plotted rows equal the stored 20-pool cd_models.csv ({n_models} rows), the data "
        "figure4_supp_scatterc drew (relabel_figure4_supp.py checked them equal at its build)")
    FINAL_REPORT.setdefault("figureS5", []).append(
        f"value check: the plotted rows equal the stored 20-pool backup_new_token_vs_all.csv ({n_backup} rows), the "
        "data figure4_backup_new_token_vs_allc drew (checked equal at its build)")


def md_cells(line):
    return [c.strip() for c in line.strip()[1:-1].split("|")]


def source_panels(path, key):
    """A figure's panels in a figures-*.md: per panel the plotted rows, the replay rows and the printed values."""
    text = path.read_text().splitlines()
    start = text.index(f"## {key}")
    end = next((i for i in range(start + 1, len(text)) if text[i].startswith("## ")), len(text))
    panels, cur, i = {}, None, start + 1
    while i < end:
        line = text[i]
        if line.startswith("### "):
            cur = line[4:].split(":", 1)[0]
            panels[cur] = {"plotted": [], "replay": [], "printed": []}
        elif cur and (line.startswith("Plotted values") or line.startswith("Replay, plotted values")
                      or line == "Printed in the panel:"):
            kind = "plotted" if line.startswith("Plotted") else "replay" if line.startswith("Replay") else "printed"
            j = i + 1
            while j < end and not text[j].startswith("|"):
                j += 1
            rows = []
            while j < end and text[j].startswith("|"):
                rows.append(md_cells(text[j]))
                j += 1
            panels[cur][kind] = [r[1] for r in rows[2:]] if kind == "printed" else rows[2:]
            i = j
            continue
        i += 1
    return panels


def new_panels(key):
    out = {}
    for k, p in NOTES.panels.items():
        if k.split(".", 1)[0] == key:
            rows = lambda df: [md_cells(x) for x in markdown(df).splitlines()[2:]] if df is not None else []  # noqa: E731
            out[k.split(".", 1)[1]] = {"plotted": rows(p["plotted"]), "replay": rows(p.get("plotted_replay")),
                                       "printed": [b for _, b in p["printed"]]}
    return out


def numbers(values):
    return sorted(m.group().replace(",", "") for v in values
                  for m in re.finditer(r"(?<![\d.])-?\d[\d,]*(?:\.\d+)?", v.replace("−", "-").replace("–", " ")))


def value_check(final, src_md, key):
    """Guardrail 1: every plotted table of the new build equals the source build's (row by row; labels the request
    renames mapped back; S2 as a set of rows), and the numbers printed in each panel are the same."""
    renames = FINAL_RENAMES.get(final, {})

    def norm(cell, new):
        if new:
            for a, b in renames.items():
                cell = cell.replace(a, b)
        return cell.replace("−", "-").replace("–", "-")
    old, new = source_panels(src_md, key), new_panels(key)
    if set(old) != set(new):
        raise SystemExit(f"{final}: panels {sorted(new)} against the source's {sorted(old)}")
    rows, notes = 0, []
    for k in old:
        for kind in ("plotted", "replay"):
            a = [[norm(c, False) for c in r] for r in old[k][kind]]
            b = [[norm(c, True) for c in r] for r in new[k][kind]]
            if final in FINAL_REORDER:
                same_order = a == b
                a, b = sorted(a), sorted(b)
                if a == b and not same_order:
                    notes.append(f"{k}: the same rows in the new order")
            if a != b:
                diff = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                raise SystemExit(f"{final}, {k} ({kind}): plotted values differ from {src_md.name}, row {diff}: "
                                 f"{a[diff] if diff < len(a) else None} against {b[diff] if diff < len(b) else None}")
            rows += len(a)
        if numbers(norm(v, False) for v in old[k]["printed"]) != numbers(norm(v, True) for v in new[k]["printed"]):
            raise SystemExit(f"{final}, {k}: the numbers printed in the panel differ from {src_md.name}")
    return (f"equal: {rows} plotted rows in {len(old)} panel(s) ({', '.join(old)}) against `{src_md.name}`, section "
            f"`{key}`; the printed numbers equal" + (f"; {'; '.join(notes)}" if notes else ""))


def final_build(inp, out):
    """The eleven figures of manuscript v2.11 (exchange/request_figures_wp11.md) into out, named by the manuscript."""
    global FINAL, FINAL_FONT, FONT, SA, F4_SA, F4_SA_PSM, F4_LINES
    family, font_path = final_font()
    FINAL, FINAL_FONT, FONT = True, family, family
    plt.rcParams["font.sans-serif"] = [family]
    SA = "median SA (test spectra)"  # G2
    F4_SA = "median SA on the test split of each group"  # item 4.3
    F4_SA_PSM = "Oktoberfest's median SA on the searched PSMs,\nmodel before fine-tuning"  # G2
    new = {"Without predictions": "rescoring without predicted intensities",  # item 4.1
           "New token only (best-fit)": "after training only the new embedding"}
    F4_LINES = {k: (new.get(k, v[0]),) + v[1:] for k, v in F4_LINES.items()}
    RELABEL.clear()
    RELABEL["figureS7"] = SI27_RULES["figureS7"][:2] + [  # SI v2.7's labels, from the final build's SA label
        ("text", r"^median SA \(test spectra\)\nbefore fine-tuning$", "median SA (test spectra), before training")]
    RELABEL["figureS16"] = SI27_RULES["figureS16"]
    runs, reason = check_1d(inp)
    if runs is None or not (inp.root / f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet").exists():
        raise SystemExit(f"figure 5, S6, S7 need experiment 1D: {reason or 'no predictions'}")
    figure2c(inp, out)
    figure3_peptide_axis(inp, out, stem="figure3R2c", pax=PAX_REPLICATES)
    figure4_e3(inp, out, boxes_from=F4_20, stem="figure4_e3b", drafts=False)
    figure5(inp, out, runs)
    figure_s3_5(inp, out)
    supporting_finetune(inp, out)
    figure_s17b(inp, out)
    figure_s4_s5(inp, out)
    figure_s9_10(inp, out)
    figure_s16(inp, out)
    missing = [f for f, *_ in FINAL_FIGURES if f not in FINAL_BUILT]
    checks = {}
    try:
        if missing:
            raise SystemExit(f"not built: {missing}")
        for final, _, md, key in FINAL_FIGURES:
            checks[final] = value_check(final, inp.path(f"reports/figures/paper/{md}"), key) if md else \
                FINAL_REPORT[final][-1]
    except SystemExit:
        for f in FINAL_BUILT.values():  # the build stops: nothing of it stays
            for x in f["files"]:
                (out / x).unlink(missing_ok=True)
        raise
    head = ["# The final figures of manuscript v2.11\n",
            f"Built {datetime.now(timezone.utc):%Y-%m-%d %H:%M} UTC by `python tools/plot_paper_figures.py --only FINAL` "
            "(exchange/request_figures_wp11.md) from the same inputs as the source builds, with the request's wording "
            f"and layout items only. Font {family} (`{Path(font_path).name}`, on {platform.system()}), 7 pt, panel letters 8 pt bold, embedded as TrueType "
            "(`pdf.fonttype` 42); PDF and PNG at 300 dpi; white background. The build stops if a label is clipped or "
            "overlaps another, a text is set in another font or lacks a glyph, a text is under 4.5 pt, an old word of "
            "the request is left, a figure is wider than 7 in, or a plotted value differs from its source build.\n",
            "| file | manuscript v2.11 | source build | size (in) | plotted values against the source build |",
            "|---|---|---|---|---|"]
    for final, src, _, _ in FINAL_FIGURES:
        b = FINAL_BUILT[final]
        head.append(f"| `{final}.pdf`, `.png` | Figure {final.removeprefix('figure')} | `{src}` | "
                    f"{b['width']:g} x {b['height']:g} | {checks[final]} |")
    head.append("")
    for final, lines in FINAL_REPORT.items():
        head += [f"**{final}:** " + "; ".join(lines) + "\n"]
    notes = Notes()
    for final, src, _, key in FINAL_FIGURES:
        f = NOTES.figures[key]
        notes.figure(final, FINAL_BUILT[final]["height"], FINAL_BUILT[final]["files"],
                     f"Source build `{src}`. " + f["note"], width=FINAL_BUILT[final]["width"])
        for k, p in NOTES.panels.items():
            if k.split(".", 1)[0] == key:
                notes.panels[f"{final}.{k.split('.', 1)[1]}"] = p
    notes.write(out / "figures.md", inp.root, {}, head=head)
    print(out / "figures.md")
    for final, lines in FINAL_REPORT.items():
        print(f"{final}: " + "; ".join(lines))


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--only", nargs="+", choices=["2", "2C", "3", "3B", "3P", "3R", "3R2", "3R2D", "4E", "4E20", "5", "S", "SI27", "SI28", "FINAL"], default=["2", "3", "5", "S"])
    args.add_argument("--root", default=".", help="the folder holding reports/ and runs/")
    args.add_argument("--out", help="default <root>/reports/figures/paper")
    args = args.parse_args()
    inp = Inputs(Path(args.root))
    if "FINAL" in args.only:  # the manuscript's final figures (exchange/request_figures_wp11.md), on their own
        if args.only != ["FINAL"]:
            raise SystemExit("--only FINAL is built on its own")
        out = Path(args.out) if args.out else inp.root / "reports/figures/final"
        out.mkdir(parents=True, exist_ok=True)
        final_build(inp, out)
        return
    out = Path(args.out) if args.out else inp.root / "reports/figures/paper"
    out.mkdir(parents=True, exist_ok=True)
    skipped = {}
    if "2" in args.only:
        figure2(inp, out)
    if "2C" in args.only:  # figure 2 with a third panel (manuscript v2.4), final and two drafts, on request only
        figure2c(inp, out)
    if "3" in args.only:
        figure3(inp, out)
    if "3B" in args.only:  # variant B, on request only
        figure3_variant_b(inp, out)
    if "3P" in args.only:  # the peptide axis, on request only
        figure3_peptide_axis(inp, out)
    if "3R" in args.only:  # 3P without D, with the replay overlay (manuscript v2.4), on request only
        figure3_replay(inp, out)
    if "3R2" in args.only:  # 3R from the stage-1 replicates, medians of three seeds (v2.6), on request only
        figure3_replicates(inp, out)
    if "3R2D" in args.only:  # figure 3's two replay-cost drafts (manuscript v2.8), on request only
        figure3_replay_cost(inp, out)
    if "4E" in args.only:  # figure 4 with experiment 3's 20 groups (manuscript v2.4), on request only
        figure4_e3(inp, out)
    if "4E20" in args.only:  # figure4_e3b: panel C on 20 pools (manuscript v2.8), on request only
        figure4_e3(inp, out, boxes_from=F4_20, stem="figure4_e3b", drafts=False)
    if "S" in args.only:
        supporting_base(inp, out)
        supporting_finetune(inp, out)
        figure_s17(inp, out)
    if "SI27" in args.only:  # manuscript v2.7's SI: new files only (S9b, S10b need experiment 1D's predictions)
        with_1d = (inp.root / f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet").exists()
        if not with_1d:
            print("figureS9b, S10b skipped: no runs/01d_prosit_grid predictions here")
            skipped["figureS9b, S10b"] = "built where experiment 1D's predictions are (the server)."
        si_v27(inp, out, with_1d)
    if "SI28" in args.only:  # manuscript v2.8's SI: figureS9_10 only, where experiment 1D's predictions are
        if not (inp.root / f"runs/01d_prosit_grid/{REFERENCE}/predictions.parquet").exists():
            raise SystemExit("figureS9_10: no runs/01d_prosit_grid predictions here (build it on the server)")
        figure_s9_10(inp, out)
    if "5" in args.only:
        runs, reason = check_1d(inp)
        if runs is None:
            if args.only == ["5"]:
                raise SystemExit(f"figure 5: {reason}")
            print(f"figure 5 skipped: {reason}")
            skipped["figure5, S9, S10, S16"] = reason + "; built once experiment 1D is final (`--only 5`)."
        else:
            figure5(inp, out, runs)
            supporting_1d(inp, out)
            figure_s16(inp, out)
    notes = out / "figures.md"
    if args.only != ["2", "3", "5", "S"] and notes.exists():
        notes = out / f"figures-{'-'.join(args.only)}.md"  # a partial build does not overwrite the full notes
    NOTES.write(notes, args.root, skipped)
    print(notes)


if __name__ == "__main__":
    main()
