"""Does fine-tuning on a PTM degrade predictions of unmodified peptides? Checked on the RT/QC spike-in peptides.

The RT/QC peptides (JPT_RT_Peptide, JPT_QC_Peptide, PRTC_RT_Peptide in fasta/RT_QC.fasta: concatenated tryptic
peptides joined by PEPTIDEK/KPEPTIDE linkers) are in every sample, so their identifications are certain.
Per run (<root>/<OT|IT>/<PTM>/<model>): target PSMs of an RT/QC peptide (unmodified apart from M-oxidation and
carbamidomethyl-C) that pass 1% PSM FDR in the Oktoberfest-original run (no predictions, the same PSMs for every
model of a PTM), and their 'spectral_angle' feature (rescore.tab). The same is done for PTM-carrying PSMs.
Before fine-tuning (initial-*), an unmodified peptide never uses the new PTM token, so the initial model predicts
it like the base model: fine-tuned minus initial SA is the change caused by fine-tuning, paired per PSM.

usage: python rt_qc_sa.py <rescoring root>
writes <root>/meta/rt_qc_sa_runs.tsv (median SA per run), rt_qc_sa_peptides.tsv (median SA per peptide and run), rt_qc_sa_paired.tsv (fine-tuned - initial per PTM),
       rt_qc_sa.png
"""
import glob
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_rescoring_config import PTMS, ROOT, UNIMOD  # noqa: E402
from meta_analysis import INK, MUTED, SURFACE, style  # noqa: E402

RT_QC_FASTA = f"{ROOT}/fasta/RT_QC.fasta"  # ROOT: RESCORING_SOURCE
LINKERS = {"PEPTIDEK", "KPEPTIDE", "PEPTIDE"}
FINETUNED = ("best-fit", "mean", "random")
COLORS = {"best-fit": "#2a78d6", "mean": "#e8890c", "random": "#1baf7a"}
ALLOWED_MODS = {"4", "35"}


def rt_qc_peptides():
    seqs, cur = [], []
    if ROOT is None:
        sys.exit("set RESCORING_SOURCE (the folder of the searches, mzML and FASTA files)")
    for line in open(RT_QC_FASTA):
        if line.startswith(">"):
            seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    seqs.append("".join(cur))
    peps = set()
    for s in filter(None, seqs):
        peps |= {p for p in re.sub(r"(?<=[KR])(?!P)", " ", s).split() if len(p) >= 6}
    return peps - LINKERS


def read_run(run, ptm, peptides, fdr=0.01):
    perc = f"{run}/results/percolator"
    orig = pd.read_csv(f"{perc}/original.percolator.psms.txt", sep="\t", usecols=["PSMId", "q-value"])
    fixed = set(orig.loc[orig["q-value"] <= fdr, "PSMId"])
    tag = f"{PTMS[ptm][1]}[UNIMOD:{UNIMOD[ptm]}]"
    rows = []
    with open(f"{perc}/rescore.tab") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i_id, i_lab, i_sa, i_pep = h.index("SpecId"), h.index("Label"), h.index("spectral_angle"), h.index("Peptide")
        for line in fh:
            q = line.split("\t", i_pep + 1)
            if q[i_lab] != "1" or q[i_id] not in fixed:
                continue
            pep = q[i_pep].split(".")[1] if q[i_pep].count(".") >= 2 else q[i_pep]
            mods = set(re.findall(r"\[UNIMOD:(\d+)\]", pep))
            bare = re.sub(r"\[[^]]*\]", "", pep)
            if tag in pep:
                kind = "PTM"
            elif bare in peptides and mods <= ALLOWED_MODS:
                kind = "RT/QC"
            else:
                continue
            rows.append((q[i_id], kind, bare, float(q[i_sa])))
    return pd.DataFrame(rows, columns=["SpecId", "kind", "peptide", "sa"])


def main(root):
    peptides = rt_qc_peptides()
    print(f"{len(peptides)} RT/QC peptides")
    os.makedirs(f"{root}/meta", exist_ok=True)
    runs, paired, per_peptide = [], [], []
    for ptm_dir in sorted(glob.glob(f"{root}/*/*")):
        analyzer, ptm = ptm_dir.split("/")[-2:]
        if ptm not in PTMS:
            continue
        data = {}
        for run in sorted(glob.glob(f"{ptm_dir}/*/results/percolator/rescore.tab")):
            model = run.split("/")[-4]
            d = read_run(run.split("/results/")[0], ptm, peptides)
            data[model] = d
            for (kind, pep), u in d.groupby(["kind", "peptide"]):
                per_peptide.append({"analyzer": analyzer, "ptm": ptm, "model": model, "kind": kind, "peptide": pep,
                                    "n_psms": len(u), "sa_median": u["sa"].median()})
            for kind, u in d.groupby("kind"):
                runs.append({"analyzer": analyzer, "ptm": ptm, "model": model, "kind": kind, "n_psms": len(u),
                             "n_peptides": u["peptide"].nunique(), "sa_median": u["sa"].median()})
        for st in FINETUNED:
            if st in data and f"initial-{st}" in data:
                m = data[st].merge(data[f"initial-{st}"], on=["SpecId", "kind", "peptide"], suffixes=("_ft", "_init"))
                for kind, u in m.groupby("kind"):
                    d = u["sa_ft"] - u["sa_init"]
                    # per peptide first (median over its PSMs), so abundant peptides do not dominate
                    per_pep = u.assign(d=d).groupby("peptide")["d"].median()
                    paired.append({"analyzer": analyzer, "ptm": ptm, "strategy": st, "kind": kind, "n_psms": len(u),
                                   "n_peptides": len(per_pep), "sa_init": u["sa_init"].median(),
                                   "sa_ft": u["sa_ft"].median(), "delta_median_psm": d.median(),
                                   "delta_median_peptide": per_pep.median(),
                                   "pct_psms_worse": 100 * (d < 0).mean(),
                                   "pct_peptides_worse": 100 * (per_pep < 0).mean()})
    runs, paired = pd.DataFrame(runs), pd.DataFrame(paired)
    runs.to_csv(f"{root}/meta/rt_qc_sa_runs.tsv", sep="\t", index=False)
    pd.DataFrame(per_peptide).to_csv(f"{root}/meta/rt_qc_sa_peptides.tsv", sep="\t", index=False)
    paired.to_csv(f"{root}/meta/rt_qc_sa_paired.tsv", sep="\t", index=False)
    print(runs.pivot_table(index=["analyzer", "ptm"], columns=["kind", "model"], values="sa_median").round(3)
          .to_string())
    if paired.empty:
        print("no initial-* runs yet: no paired comparison")
        return
    cols = ["analyzer", "ptm", "strategy", "kind", "n_peptides", "sa_init", "sa_ft", "delta_median_peptide",
            "pct_peptides_worse"]
    print(paired[cols].round(3).to_string(index=False))

    # figure: per PTM, SA change by fine-tuning for RT/QC (x) vs the PTM peptides (y)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), gridspec_kw={"width_ratios": [1, 1, 1.25]})
    for ax, analyzer in zip(axes[:2], ("OT", "IT")):
        style(ax)
        p = paired[paired["analyzer"] == analyzer].pivot_table(
            index=["ptm", "strategy"], columns="kind", values="delta_median_peptide").reset_index()
        for st in FINETUNED:
            u = p[p["strategy"] == st]
            ax.scatter(u.get("RT/QC"), u.get("PTM"), s=26, color=COLORS[st], edgecolor=SURFACE, linewidth=0.7,
                       label=st, zorder=3)
        for _, r in p[p["strategy"] == "best-fit"].iterrows():
            ax.annotate(r["ptm"].split("_", 1)[1], (r.get("RT/QC"), r.get("PTM")), fontsize=6, color=MUTED,
                        xytext=(3, 2), textcoords="offset points")
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.axvline(0, color=MUTED, linewidth=0.8)
        ax.set_xlabel("Δ SA by fine-tuning, RT/QC peptides (unmodified)", fontsize=8, color=MUTED)
        ax.set_ylabel("Δ SA by fine-tuning, PTM peptides", fontsize=8, color=MUTED)
        ax.set_title(f"{analyzer}: fine-tuned − before fine-tuning (median per peptide)", fontsize=9, color=INK,
                     loc="left")
        ax.legend(frameon=False, fontsize=7)
    ax = axes[2]
    style(ax)
    q = paired[paired["kind"] == "RT/QC"].sort_values("delta_median_peptide")
    order = (q.groupby(["analyzer", "ptm"])["delta_median_peptide"].median().sort_values().index.tolist())
    ypos = {k: i for i, k in enumerate(order)}
    for st in FINETUNED:
        u = q[q["strategy"] == st]
        ax.scatter(u["delta_median_peptide"], [ypos[(a, b)] for a, b in zip(u["analyzer"], u["ptm"])], s=20,
                   color=COLORS[st], edgecolor=SURFACE, linewidth=0.6, label=st, zorder=3)
    ax.set_yticks(range(len(order)), [f"{a} {b}" for a, b in order], fontsize=6.5, color=INK)
    ax.axvline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("Δ SA of RT/QC peptides by fine-tuning (median per peptide)", fontsize=8, color=MUTED)
    ax.set_title("Decline on unmodified RT/QC peptides, per PTM model", fontsize=9, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(f"{root}/meta/rt_qc_sa.png", dpi=150, facecolor=SURFACE)


if __name__ == "__main__":
    main(*sys.argv[1:])
