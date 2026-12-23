"""Gain/loss of Oktoberfest rescoring vs. MSFragger on PTM-carrying PSMs that match the expected sequences.

Only PSMs that carry the search's PTM and whose sequence matches the pool's expected sequences count for
gain/loss, in two definitions:
  - expected: the sequence equals an expected base sequence, or is a substring of one with the same
    C-terminal end (i.e. the expected sequence ends with it)
  - full sequence: the sequence equals an expected base sequence
Unmodified PSMs and PSMs outside the expected sequences are only counted, as an accuracy check for both methods.
Oxidized and non-oxidized forms of a peptide (M[UNIMOD:35]) are merged into one peptidoform.

MSFragger baseline: Philosopher psm.tsv at 1% PSM FDR without protein FDR (Oktoberfest applies no protein filter).
Rescoring: Oktoberfest results/percolator/rescore.percolator.psms.txt, q-value <= FDR.

usage: python compare_gain_loss.py <msfragger psm.tsv dir> <oktoberfest dir> <PTM key, e.g. Ymod_Phospho> [fdr]
"""
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_rescoring_config import PTMS, RESIDUE_MASS, ROOT, UNIMOD  # noqa: E402

EXPECTED = f"{ROOT}/fasta/expected sequences.csv"  # ROOT: RESCORING_SOURCE
# search PTM key -> pool identifier ('ident') in the expected sequences file
POOL = {
    "Kmod_Biotinyl": "Kmod_Biotin", "Kmod_Ubiquitinyl": "Kmod_GlyGly", "Kmod_Hydroxyisobutyryl": "Kmod_Hydroxyisobut",
    "Kmod_Propionyl": "Kmod_Propion", "Pmod_Hydroxyproline": "Pmod_Hydroxypro",
    "Rmod_Dimethyl_asymm": "Rmod_Dimethyl-as", "Rmod_Dimethyl_symm": "Rmod_Dimethyl-sym",
}
COLORS = {"shared": "#2a78d6", "gained": "#1baf7a", "lost": "#eb6834"}


def strip_mods(p):
    return re.sub(r"\[[^\]]*\]", "", p)


def norm_okt(seq):
    """'_.DY[UNIMOD:21]ILK._' -> 'DY[UNIMOD:21]ILK' (static C carbamidomethylation dropped)."""
    seq = re.sub(r"^[^.]*\.|\.[^.]*$", "", seq) if seq.count(".") >= 2 else seq
    return seq.replace("[]-", "").replace("-[]", "").strip("_").replace("C[UNIMOD:4]", "C").replace("M[UNIMOD:35]", "M")


def load_msfragger(d, ptm_tag, unimod):
    psm = pd.read_csv(os.path.join(d, "psm.tsv"), sep="\t", low_memory=False)
    mod = psm["Modified Peptide"].fillna("")
    mod = mod.where(mod != "", psm["Peptide"])
    for pat, rep in {r"C\[160\]": "C", r"M\[147\]": "M",
                     re.escape(ptm_tag): f"{ptm_tag[0]}[UNIMOD:{unimod}]"}.items():
        mod = mod.str.replace(pat, rep, regex=True)
    spec_file = psm["Spectrum File"].map(lambda f: os.path.basename(f).split(".")[0].replace("interact-", ""))
    return pd.DataFrame({
        "psm_id": spec_file + "_" + psm["Spectrum"].str.split(".").str[1].astype(int).astype(str),
        "peptidoform": mod.str.replace(r"^n\[\d+\]", "", regex=True),
    })


def load_oktoberfest(d, fdr):
    psms = pd.read_csv(os.path.join(d, "results", "percolator", "rescore.percolator.psms.txt"), sep="\t")
    psms = psms[psms["q-value"] <= fdr]
    ids = psms["PSMId"].map(lambda s: re.match(r"(.+?)-(\d+)-", s)).map(lambda m: f"{m.group(1)}_{m.group(2)}")
    return pd.DataFrame({"psm_id": ids, "peptidoform": psms["peptide"].map(norm_okt)})


def annotate(df, unimod, expected):
    df["has_ptm"] = df["peptidoform"].str.contains(f"[UNIMOD:{unimod}]", regex=False)
    seqs = df["peptidoform"].map(strip_mods)
    match = {s: any(e.endswith(s) for e in expected) for s in seqs.unique()}
    df["expected"] = seqs.map(match)
    df["full_sequence"] = seqs.isin(expected)
    return df


def accuracy(df):
    ptm = df[df["has_ptm"]]
    return {"PSMs at 1% FDR": len(df), "unmodified PSMs": int((~df["has_ptm"]).sum()), "PTM PSMs": len(ptm),
            "PTM PSMs, expected": int(ptm["expected"].sum()),
            "PTM PSMs, full sequence": int(ptm["full_sequence"].sum()),
            "PTM PSMs, not expected": int((~ptm["expected"]).sum()),
            "% PTM PSMs expected": round(100 * ptm["expected"].mean(), 1) if len(ptm) else float("nan")}


def gain_loss(base, new):
    return {"shared": len(base & new), "gained": len(new - base), "lost": len(base - new)}


def plot(levels, acc, title, out):
    fig, axes = plt.subplots(1, len(levels), figsize=(4.2 * len(levels), 5.8))
    for ax, (name, gl) in zip(axes, levels.items()):
        top = gl["shared"] + gl["gained"]
        ax.bar(0, gl["shared"], width=0.55, color=COLORS["shared"], edgecolor="white", linewidth=2)
        ax.bar(0, gl["gained"], width=0.55, bottom=gl["shared"], color=COLORS["gained"], edgecolor="white", linewidth=2)
        ax.bar(0, -gl["lost"], width=0.55, color=COLORS["lost"], edgecolor="white", linewidth=2)
        ax.text(0.33, gl["shared"] / 2, f"shared\n{gl['shared']:,}", va="center", fontsize=9, color="#0b0b0b")
        ax.text(0.33, gl["shared"] + gl["gained"] / 2, f"gained\n+{gl['gained']:,}", va="center", fontsize=9, color="#0b0b0b")
        ax.text(0.33, -gl["lost"] / 2 if gl["lost"] else -top * 0.03, f"lost\n−{gl['lost']:,}", va="center", fontsize=9, color="#0b0b0b")
        base = gl["shared"] + gl["lost"]
        change = (top - base) / base * 100 if base else float("nan")
        ax.set_title(f"{name}\nMSFragger {base:,} → rescored {top:,} ({change:+.1f}%)", fontsize=10, color="#0b0b0b")
        ax.axhline(0, color="#52514e", linewidth=0.8)
        ax.set_xlim(-0.5, 1.1)
        ax.set_ylim(-max(gl["lost"], top * 0.06) * 1.25, top * 1.08)
        ax.set_xticks([])
        ax.spines[["top", "right", "bottom"]].set_visible(False)
        ax.tick_params(axis="y", colors="#52514e", labelsize=8)
        ax.grid(axis="y", color="#e6e5e0", linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("count at 1% PSM FDR", color="#52514e")
    lines = [f"{m:>9}:  {a['PTM PSMs']:,} PTM PSMs: {a['PTM PSMs, expected']:,} expected ({a['% PTM PSMs expected']}%; "
             f"{a['PTM PSMs, full sequence']:,} full sequence), {a['PTM PSMs, not expected']:,} not expected  |  "
             f"{a['unmodified PSMs']:,} unmodified PSMs (excluded)" for m, a in acc.items()]
    fig.text(0.5, 0.015, "\n".join(lines), ha="center", va="bottom", fontsize=8.5, color="#52514e", family="monospace")
    fig.suptitle(title, fontsize=11, color="#0b0b0b")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(out, dpi=150, facecolor="#fcfcfb")


def main(msfragger_dir, okt_dir, ptm, fdr=0.01):
    mass, site = PTMS[ptm]
    unimod = UNIMOD[ptm]
    ptm_tag = f"{site}[{round(RESIDUE_MASS[site] + mass)}]"
    if ROOT is None:
        sys.exit("set RESCORING_SOURCE (the folder of the searches, mzML and FASTA files)")
    exp = pd.read_csv(EXPECTED)
    expected = set(exp.loc[exp["ident"] == POOL.get(ptm, ptm), "base_peptide_sequence"])

    fp = annotate(load_msfragger(msfragger_dir, ptm_tag, unimod), unimod, expected)
    ok = annotate(load_oktoberfest(okt_dir, fdr), unimod, expected)
    levels = {}
    for label, col in (("expected", "expected"), ("full sequence", "full_sequence")):
        fp_k, ok_k = fp[fp["has_ptm"] & fp[col]], ok[ok["has_ptm"] & ok[col]]
        levels[f"PSMs ({label})"] = gain_loss(set(fp_k["psm_id"]), set(ok_k["psm_id"]))
        levels[f"Peptidoforms ({label})"] = gain_loss(set(fp_k["peptidoform"]), set(ok_k["peptidoform"]))
    acc = {"MSFragger": accuracy(fp), "Rescored": accuracy(ok)}

    table = pd.DataFrame([{"level": k, **v, "msfragger": v["shared"] + v["lost"], "rescored": v["shared"] + v["gained"]}
                          for k, v in levels.items()])
    print(table.to_string(index=False))
    print(pd.DataFrame(acc).to_string())
    table.to_csv(os.path.join(okt_dir, "gain_loss_vs_msfragger.tsv"), sep="\t", index=False)
    pd.DataFrame(acc).to_csv(os.path.join(okt_dir, "accuracy_vs_expected.tsv"), sep="\t")
    plot(levels, acc, f"{ptm}: Oktoberfest + DLOmix rescoring vs. MSFragger, {int(fdr * 100)}% PSM FDR — "
                      f"PTM-carrying PSMs matching the {POOL.get(ptm, ptm)} expected sequences",
         os.path.join(okt_dir, "gain_loss_vs_msfragger.png"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], *(float(x) for x in sys.argv[4:]))
