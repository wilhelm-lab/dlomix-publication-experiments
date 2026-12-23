"""One-to-one Percolator comparison of feature sets (see PAIRS), at PSM and peptide level.
Baselines: MSFragger-only features, and Oktoberfest original (no predictions) vs. Oktoberfest rescore.

All three runs use the same Percolator command (Oktoberfest's), so the only difference is the feature set:
  - MSFragger:                    merged MSFragger .pin files (run_msfragger_percolator.py)
  - Oktoberfest:                  Oktoberfest rescore.tab (DLOmix intensity features)
  - Oktoberfest + MSFragger feat.: rescore.tab with the MSFragger pin features added (add_msfragger_features.py)
  - Oktoberfest original:         Oktoberfest original.tab (its search-engine features only, no predictions)
PSMs are filtered on the PSM-level q-value, peptides on Percolator's peptide-level q-value. Only identifications
carrying the search's PTM and matching the pool's expected sequences count for gain/loss, as either
  - expected:      equal to an expected sequence, or a substring of one with the same C-terminal end
  - full sequence: equal to an expected sequence
  - substrings only: expected but not the full sequence (separate figure *_substrings.png)
Everything else (unmodified, not in the expected sequences) is only counted as an accuracy check.
Oxidized and non-oxidized forms of a peptide (M[UNIMOD:35]) are merged into one peptide.

usage: python compare_levels.py <run dir, e.g. IT/Ymod_Phospho> <PTM key, e.g. Ymod_Phospho> [fdr]
"""
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_gain_loss import COLORS, EXPECTED, POOL, strip_mods  # noqa: E402
from make_rescoring_config import PTMS, UNIMOD  # noqa: E402

RUNS = {
    "MSFragger": ("msfragger_percolator", "msfragger"),
    "Oktoberfest": (".", "rescore"),
    "Oktoberfest + MSFragger features": ("with_msfragger_features", "rescore"),
    "Oktoberfest original (no predictions)": (".", "original"),
}
# (baseline, rescored) pairs to compare
PAIRS = [("MSFragger", "Oktoberfest"), ("MSFragger", "Oktoberfest + MSFragger features"),
         ("MSFragger", "Oktoberfest original (no predictions)"),
         ("Oktoberfest original (no predictions)", "Oktoberfest")]
OUT_NAMES = {"Oktoberfest": "oktoberfest", "Oktoberfest + MSFragger features": "oktoberfest_msfragger_features",
             "Oktoberfest original (no predictions)": "oktoberfest_original"}


def norm_peptide(pep, ptm_mass, unimod):
    """Flanked Percolator peptide (Oktoberfest UNIMOD or MSFragger mass notation) -> 'SEQ[UNIMOD:x]'."""
    pep = re.sub(r"^[^.]*\.|\.[^.]*$", "", pep) if pep.count(".") >= 2 else pep
    pep = pep.replace("[]-", "").replace("-[]", "").strip("_")

    def mass_to_unimod(m):
        tag = m.group(1)
        if tag.startswith("UNIMOD:"):
            return "" if tag == "UNIMOD:4" else f"[{tag}]"
        mass = float(tag)
        if abs(mass - 57.0215) < 0.01:
            return ""
        if abs(mass - ptm_mass) < 0.01:
            return f"[UNIMOD:{unimod}]"
        if abs(mass - 15.9949) < 0.01:
            return "[UNIMOD:35]"
        return f"[{tag}]"

    return re.sub(r"\[([^\]]+)\]", mass_to_unimod, pep)


def psm_key(psm_id):
    m = re.match(r"(.+?)-(\d+)-", psm_id) or re.match(r"(.+?)\.(\d+)\.\d+\.\d+_\d+$", psm_id)
    return f"{m.group(1)}_{m.group(2)}"


def load(run_dir, prefix, level, fdr, ptm_mass, unimod, expected):
    df = pd.read_csv(os.path.join(run_dir, "results", "percolator", f"{prefix}.percolator.{level}.txt"),
                     sep="\t", usecols=["PSMId", "q-value", "peptide"])
    df = df[df["q-value"] <= fdr].copy()
    # oxidized and non-oxidized forms of a peptide count once
    df["peptidoform"] = df["peptide"].map(lambda p: norm_peptide(p, ptm_mass, unimod).replace("M[UNIMOD:35]", "M"))
    if level == "peptides":
        df = df.drop_duplicates("peptidoform")  # a merged peptide passes if any of its forms passes
    df["key"] = df["PSMId"].map(psm_key) if level == "psms" else df["peptidoform"]
    df["has_ptm"] = df["peptidoform"].str.contains(f"[UNIMOD:{unimod}]", regex=False)
    seqs = df["peptidoform"].map(strip_mods)
    match = {s: any(e.endswith(s) for e in expected) for s in seqs.unique()}
    df["expected"] = seqs.map(match)
    df["full_sequence"] = seqs.isin(expected)
    df["substring_only"] = df["expected"] & ~df["full_sequence"]
    return df


def gain_loss(base, new):
    return {"shared": len(base & new), "gained": len(new - base), "lost": len(base - new)}


def accuracy(df):
    ptm = df[df["has_ptm"]]
    return (f"{len(ptm):,} PTM ({ptm['expected'].sum():,} expected = {100 * ptm['expected'].mean():.1f}%, "
            f"{ptm['full_sequence'].sum():,} full seq., {(~ptm['expected']).sum():,} not expected), "
            f"{(~df['has_ptm']).sum():,} unmodified")


def draw(ax, name, gl):
    top = gl["shared"] + gl["gained"]
    ax.bar(0, gl["shared"], width=0.55, color=COLORS["shared"], edgecolor="white", linewidth=2)
    ax.bar(0, gl["gained"], width=0.55, bottom=gl["shared"], color=COLORS["gained"], edgecolor="white", linewidth=2)
    ax.bar(0, -gl["lost"], width=0.55, color=COLORS["lost"], edgecolor="white", linewidth=2)
    ax.text(0.33, gl["shared"] / 2, f"shared\n{gl['shared']:,}", va="center", fontsize=9, color="#0b0b0b")
    ax.text(0.33, gl["shared"] + gl["gained"] / 2, f"gained\n+{gl['gained']:,}", va="center", fontsize=9, color="#0b0b0b")
    ax.text(0.33, -gl["lost"] / 2 if gl["lost"] else -top * 0.03, f"lost\n−{gl['lost']:,}", va="center", fontsize=9, color="#0b0b0b")
    base = gl["shared"] + gl["lost"]
    change = (top - base) / base * 100 if base else float("nan")
    ax.set_title(f"{name}\n{base:,} → {top:,} ({change:+.1f}%)", fontsize=10, color="#0b0b0b")
    ax.axhline(0, color="#52514e", linewidth=0.8)
    ax.set_xlim(-0.5, 1.1)
    ax.set_ylim(-max(gl["lost"], top * 0.06) * 1.25, top * 1.08)
    ax.set_xticks([])
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.tick_params(axis="y", colors="#52514e", labelsize=8)
    ax.grid(axis="y", color="#e6e5e0", linewidth=0.6)
    ax.set_axisbelow(True)


def main(run, ptm, fdr=0.01):
    mass, _ = PTMS[ptm]
    unimod = UNIMOD[ptm]
    exp = pd.read_csv(EXPECTED)
    expected = set(exp.loc[exp["ident"] == POOL.get(ptm, ptm), "base_peptide_sequence"])
    data = {(name, level): load(os.path.join(run, sub), prefix, level, fdr, mass, unimod, expected)
            for name, (sub, prefix) in RUNS.items() for level in ("psms", "peptides")}
    pep_label = "peptide-level q"
    if fdr < 0.01:
        # Percolator's peptide-level q-values cannot get below ~1/(number of peptides) (~0.002 here), so below 1%
        # FDR peptides are taken as the unique peptides among the PSMs passing the PSM-level cutoff
        pep_label = "unique peptides of PSMs, PSM-level q"
        for name in RUNS:
            psm = data[(name, "psms")]
            data[(name, "peptides")] = psm.drop_duplicates("peptidoform").assign(key=lambda d: d["peptidoform"])

    out_dir = os.path.join(run, "comparison" if fdr == 0.01 else f"comparison_fdr{fdr:g}")
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    for base, name in PAIRS:
        base_short = "MSFragger" if base == "MSFragger" else "Oktoberfest original"
        fig, axes = plt.subplots(1, 4, figsize=(16.8, 6.0))
        panels = [(level, label, col) for level in ("psms", "peptides")
                  for label, col in (("expected", "expected"), ("full sequence", "full_sequence"))]
        for ax, (level, label, col) in zip(axes, panels):
            sets = {m: set(data[(m, level)].loc[lambda d: d["has_ptm"] & d[col], "key"]) for m in (base, name)}
            gl = gain_loss(sets[base], sets[name])
            title = f"{'PSMs' if level == 'psms' else 'Peptides'} ({label})\n{'PSM-level q' if level == 'psms' else pep_label} ≤ {fdr:g}"
            draw(ax, title, gl)
            rows.append({"baseline": base, "rescoring": name, "level": level, "set": label, **gl,
                         "baseline_n": gl["shared"] + gl["lost"], "rescored_n": gl["shared"] + gl["gained"]})
        axes[0].set_ylabel(f"identifications at {int(fdr * 100)}% FDR", color="#52514e")
        lines = [f"{lvl:>8} | {'baseline':>9}: {accuracy(data[(base, lvl)])}" for lvl in ("psms", "peptides")]
        lines += [f"{lvl:>8} | {'rescored':>9}: {accuracy(data[(name, lvl)])}" for lvl in ("psms", "peptides")]
        fig.text(0.5, 0.012, "\n".join(lines), ha="center", va="bottom", fontsize=8, color="#52514e", family="monospace")
        fig.suptitle(f"{ptm}: {name} vs. {base_short} (same Percolator settings) — PTM-carrying identifications "
                     f"matching the {POOL.get(ptm, ptm)} expected sequences", fontsize=11, color="#0b0b0b")
        fig.tight_layout(rect=(0, 0.1, 1, 1))
        stem = OUT_NAMES[name] if base == "MSFragger" else f"{OUT_NAMES[name]}_vs_{OUT_NAMES[base]}"
        out = os.path.join(out_dir, f"gain_loss_{stem}.png")
        fig.savefig(out, dpi=150, facecolor="#fcfcfb")
        print("wrote", out)

        # same-C-terminus substrings only (expected, but not the full expected sequence)
        fig, axes = plt.subplots(1, 2, figsize=(8.8, 5.6))
        for ax, level in zip(axes, ("psms", "peptides")):
            sets = {m: set(data[(m, level)].loc[lambda d: d["has_ptm"] & d["substring_only"], "key"])
                    for m in (base, name)}
            gl = gain_loss(sets[base], sets[name])
            draw(ax, f"{'PSMs' if level == 'psms' else 'Peptides'} (substrings only)\n"
                     f"{'PSM-level q' if level == 'psms' else pep_label} ≤ {fdr:g}", gl)
            rows.append({"baseline": base, "rescoring": name, "level": level, "set": "substrings only", **gl,
                         "baseline_n": gl["shared"] + gl["lost"], "rescored_n": gl["shared"] + gl["gained"]})
        axes[0].set_ylabel(f"identifications at {int(fdr * 100)}% FDR", color="#52514e")
        fig.suptitle(f"{ptm}: {name} vs. {base_short}\nPTM-carrying same-C-terminus substrings of the expected sequences",
                     fontsize=11, color="#0b0b0b")
        fig.tight_layout()
        out = os.path.join(out_dir, f"gain_loss_{stem}_substrings.png")
        fig.savefig(out, dpi=150, facecolor="#fcfcfb")
        print("wrote", out)

    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(out_dir, "gain_loss.tsv"), sep="\t", index=False)
    print(table.to_string(index=False))
    for (m, lvl), df in data.items():
        print(f"{m:34s} {lvl:8s} {accuracy(df)}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *(float(x) for x in sys.argv[3:]))
