"""Peptide-level gains counting only peptides supported by >= N PSMs (removes one-hit wonders).

For every run <root>/<OT|IT>/<PTM>/<model> and feature set (compare_levels.RUNS), a peptide counts if it passes
the peptide-level q-value cutoff (as in compare_levels) AND at least N target PSMs of the same peptidoform
(oxidized forms merged) pass the PSM-level cutoff in the same run. Only expected PTM-carrying peptides count.
Gains for the comparisons in compare_levels.PAIRS are written in meta.tsv's format, level 'peptides (>=N PSMs)',
with the model SA taken from meta.tsv.

usage: python peptides_min_psms.py <rescoring root> [--min-psms 2] [--fdr 0.01] [--procs 4]
writes <root>/meta/meta_min<N>psm.tsv and peptide_psm_counts.tsv (peptides per number of supporting PSMs)
"""
import argparse
import glob
import os
import sys
from multiprocessing import Pool

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_levels as cl  # noqa: E402
from make_rescoring_config import PTMS, UNIMOD  # noqa: E402


def one_run(args):
    run, fdr, n_min = args
    analyzer, ptm, strategy = run.split("/")[-3:]
    expected = set(pd.read_csv(cl.EXPECTED).query("ident == @cl.POOL.get(@ptm, @ptm)")["base_peptide_sequence"])
    counts, rows = {}, []
    for name, (sub, prefix) in cl.RUNS.items():
        d = os.path.join(run, sub)
        if not os.path.exists(f"{d}/results/percolator/{prefix}.percolator.peptides.txt"):
            continue
        psms = cl.load(d, prefix, "psms", fdr, PTMS[ptm][0], UNIMOD[ptm], expected)
        peps = cl.load(d, prefix, "peptides", fdr, PTMS[ptm][0], UNIMOD[ptm], expected)
        n_psm = psms.groupby("peptidoform").size()
        peps = peps[peps["has_ptm"] & peps["expected"]].assign(n_psms=lambda x: x["peptidoform"].map(n_psm).fillna(0))
        counts[name] = peps
        for k, c in peps["n_psms"].clip(upper=5).value_counts().items():
            rows.append({"analyzer": analyzer, "ptm": ptm, "strategy": strategy, "run": name, "n_psms": int(k),
                         "peptides": int(c)})
    out = []
    for base, resc in cl.PAIRS:
        if base not in counts or resc not in counts:
            continue
        b = set(counts[base].loc[counts[base]["n_psms"] >= n_min, "peptidoform"])
        r = set(counts[resc].loc[counts[resc]["n_psms"] >= n_min, "peptidoform"])
        out.append({"analyzer": analyzer, "ptm": ptm, "strategy": strategy, "fdr": fdr, "baseline": base,
                    "rescoring": resc, "level": f"peptides (>={n_min} PSMs)", "set": "expected",
                    "shared": len(b & r), "gained": len(r - b), "lost": len(b - r), "baseline_n": len(b),
                    "rescored_n": len(r), "gain_pct": 100 * (len(r) - len(b)) / len(b) if b else float("nan")})
    return out, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--min-psms", type=int, default=2)
    ap.add_argument("--fdr", type=float, default=0.01)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    runs = sorted(os.path.dirname(p) for p in glob.glob(f"{a.root}/*/*/*/config.json")
                  if p.split("/")[-3] in PTMS and p.split("/")[-2] != "shared")
    with Pool(a.procs) as pool:
        res = pool.map(one_run, [(r, a.fdr, a.min_psms) for r in runs])
    m = pd.DataFrame([r for o, _ in res for r in o])
    meta = pd.read_csv(f"{a.root}/meta/meta.tsv", sep="\t")
    sa = meta[meta["level"] == "peptides"].drop_duplicates(["analyzer", "ptm", "strategy"])
    m = m.merge(sa[["analyzer", "ptm", "strategy", "sa_median_data", "n_sa_psms"]], how="left",
                on=["analyzer", "ptm", "strategy"])
    m.to_csv(f"{a.root}/meta/meta_min{a.min_psms}psm.tsv", sep="\t", index=False)
    pd.DataFrame([r for _, rr in res for r in rr]).to_csv(f"{a.root}/meta/peptide_psm_counts.tsv", sep="\t",
                                                          index=False)
    print(f"{len(runs)} runs -> {a.root}/meta/meta_min{a.min_psms}psm.tsv")


if __name__ == "__main__":
    main()
