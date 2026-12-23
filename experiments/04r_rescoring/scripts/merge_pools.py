"""Experiment 4r reported on 20 pools: the two dimethylarginine pools merged after the fact (D1 of
exchange/request_main_v2.8_pools_replay.md, 2026-12-19). No rescoring, no training, no search: the stored outputs of
the 21-pool rerun are read and combined.

Rmod_Dimethyl_asymm and Rmod_Dimethyl_symm carry the same token R[UNIMOD:36] and were rescored with one model, so the
paper reports 20 pools, one per fine-tuned model. Each pool keeps its own search and its own Percolator run:
  counts (shared, gained, lost, baseline_n, rescored_n; every level, FDR, baseline and set)  summed; gain recomputed
  SA on the searched PSMs                     median over the PSMs of BOTH pools (not a mean of the two medians)
  per-model values (SA on the group's test split, training peptides and spectra)  identical for both pools, carried
The 21-pool outputs are not touched; everything here is written beside them under a 20pools/ folder.

two steps (the first needs the rescoring runs, so the server; the second runs anywhere):
  sa      the PSM-level medians, as meta_analysis.median_sa defines sa_median_data: PTM-carrying target PSMs passing
          1% FDR in the Oktoberfest run without predictions. Each pool's own median must equal the stored
          spectral_angle.tsv, which proves the selection is the stored one.
            python experiments/04r_rescoring/scripts/merge_pools.py sa --root rescoring
          writes reports/04r_rescoring/merged_sa_dimethyl_r.csv (per analyzer and model: both pools and the merge)
  tables  the 20-pool tables and the panel data of Figure 4's boxes (sa_limit.py on them)
            python experiments/04r_rescoring/scripts/merge_pools.py tables --meta reports/figures/04r_rescoring
          writes <meta>/20pools/{meta.tsv,meta_min2psm.tsv,spectral_angle.tsv} and 20pools/figure4_data/*.csv
"""
import argparse
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_rescoring_config import PTMS, UNIMOD  # noqa: E402

SOURCES = ("Rmod_Dimethyl_asymm", "Rmod_Dimethyl_symm")  # asymmetric and symmetric: one token, one model
MERGED = "Rmod_Dimethyl"  # the pool key of the merge; label in the figures: dimethyl-R, as the group in Figure 4A
SA_FILE = "reports/04r_rescoring/merged_sa_dimethyl_r.csv"
COUNTS = ["shared", "gained", "lost", "baseline_n", "rescored_n"]  # summed over the two pools
PER_MODEL = ["sa_median_train", "sa_median_train_before", "sa_gain_train", "n_train"]  # one model: both pools agree
KEYS = ["analyzer", "strategy", "fdr", "baseline", "rescoring", "level", "set"]
STRATEGIES = ("best-fit", "mean", "random", "initial-best-fit", "initial-mean", "initial-random", "base",
              "new-tokens-best-fit")


# ---------------------------------------------------------------- step 'sa' (the server: the rescoring runs)

def sa_values(run_dir, ptm, fdr=0.01):
    """The spectral angles meta_analysis.median_sa takes the median of: PTM-carrying target PSMs of this run that pass
    <fdr> in the Oktoberfest run without predictions (the same PSMs for every model of a pool)."""
    perc = f"{run_dir}/results/percolator"
    psms = pd.read_csv(f"{perc}/original.percolator.psms.txt", sep="\t", usecols=["PSMId", "q-value"])
    passing = set(psms.loc[psms["q-value"] <= fdr, "PSMId"])
    tag = f"{PTMS[ptm][1]}[UNIMOD:{UNIMOD[ptm]}]"
    sa = []
    with open(f"{perc}/rescore.tab") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i_id, i_sa, i_pep = h.index("SpecId"), h.index("spectral_angle"), h.index("Peptide")
        for line in fh:
            p = line.split("\t", i_pep + 1)
            if p[i_id] in passing and tag in p[i_pep]:
                sa.append(float(p[i_sa]))
    return np.array(sa)


def step_sa(root, out):
    stored = f"{root}/meta/spectral_angle.tsv"
    sa_stored = pd.read_csv(stored, sep="\t") if os.path.exists(stored) else None
    rows = []
    for analyzer in ("OT", "IT"):
        for strategy in STRATEGIES:
            v = {p: sa_values(f"{root}/{analyzer}/{p}/{strategy}", p) for p in SOURCES}
            both = np.concatenate([v[p] for p in SOURCES])
            row = {"analyzer": analyzer, "strategy": strategy,
                   "sa_median_data": float(np.median(both)), "n_sa_psms": len(both)}
            for p in SOURCES:
                row[f"sa_median_{p}"] = float(np.median(v[p]))
                row[f"n_{p}"] = len(v[p])
            if sa_stored is not None:  # the selection must be the stored one: each pool's own median, exactly
                for p in SOURCES:
                    s = sa_stored[(sa_stored["analyzer"] == analyzer) & (sa_stored["ptm"] == p)
                                  & (sa_stored["strategy"] == strategy)]
                    assert len(s) == 1, (analyzer, p, strategy)
                    assert abs(s["sa_median_data"].iloc[0] - row[f"sa_median_{p}"]) < 1e-12, (analyzer, p, strategy)
                    assert int(s["n_sa_psms"].iloc[0]) == row[f"n_{p}"], (analyzer, p, strategy)
            rows.append(row)
            each = " + ".join("{:.4f}/{}".format(row[f"sa_median_{p}"], row[f"n_{p}"]) for p in SOURCES)
            print(f"{analyzer} {strategy}: {row['sa_median_data']:.4f} over {row['n_sa_psms']} PSMs ({each})",
                  flush=True)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"\n{len(rows)} rows -> {out}" + ("" if sa_stored is None else f"\nevery pool median equals {stored}"))


# ---------------------------------------------------------------- step 'tables' (anywhere: the stored tables)

def merge_counts(df, sa, per_model):
    """The two pools' rows replaced by one: counts summed, gain recomputed, SA from the merge, per-model values kept."""
    two = df[df["ptm"].isin(SOURCES)]
    assert set(two["ptm"]) == set(SOURCES), sorted(set(two["ptm"]))
    keys = [k for k in KEYS if k in df.columns]
    one, other = (two[two["ptm"] == p].set_index(keys).sort_index() for p in SOURCES)
    assert one.index.equals(other.index) and one.index.is_unique, "the two pools do not have the same rows"
    m = (one[COUNTS] + other[COUNTS]).reset_index()
    m["gain_pct"] = 100 * (m["rescored_n"] - m["baseline_n"]) / m["baseline_n"].replace(0, np.nan)
    m = m.merge(sa[["analyzer", "strategy", "sa_median_data", "n_sa_psms"]], on=["analyzer", "strategy"], how="left")
    assert m["sa_median_data"].notna().all(), "no merged SA for some analyzer/model"
    if per_model:
        for c in PER_MODEL:  # one model for both pools: the value must be the same, and is carried unchanged
            assert np.allclose(one[c], other[c], rtol=0, atol=1e-12, equal_nan=True), f"{c} differs between the pools"
            m[c] = one[c].to_numpy()
    m.insert(1, "ptm", MERGED)
    out = pd.concat([df[~df["ptm"].isin(SOURCES)], m[df.columns]], ignore_index=True)
    assert out["ptm"].nunique() == 20, out["ptm"].nunique()
    return out


def step_tables(meta_dir, sa_file, out_dir):
    sa = pd.read_csv(sa_file)
    os.makedirs(out_dir, exist_ok=True)
    stored = pd.read_csv(f"{meta_dir}/spectral_angle.tsv", sep="\t")
    for p in SOURCES:  # the same check as in step 'sa', here against the table the figures read
        j = stored.merge(sa, on=["analyzer", "strategy"], suffixes=("", "_m"))
        j = j[j["ptm"] == p]
        assert len(j) == 16 and np.allclose(j["sa_median_data"], j[f"sa_median_{p}"], rtol=0, atol=1e-12), p

    s = stored[~stored["ptm"].isin(SOURCES)].copy()
    merged = sa[["analyzer", "strategy", "sa_median_data", "n_sa_psms"]].assign(ptm=MERGED)
    pd.concat([s, merged[s.columns]], ignore_index=True).to_csv(f"{out_dir}/spectral_angle.tsv", sep="\t", index=False)

    for name, per_model in (("meta.tsv", True), ("meta_min2psm.tsv", False)):
        df = pd.read_csv(f"{meta_dir}/{name}", sep="\t")
        merge_counts(df, sa, per_model).to_csv(f"{out_dir}/{name}", sep="\t", index=False)
        print(f"{name}: 21 -> 20 pools")

    data = f"{out_dir}/figure4_data"  # the boxes of Figure 4's panel C and the scatter supplement, on 20 pools
    os.makedirs(data, exist_ok=True)
    import sa_limit as sl
    import figure4_main as fm
    root = tempfile.mkdtemp()
    os.symlink(os.path.abspath(out_dir), f"{root}/meta")  # sa_limit reads <root>/meta/
    res = sl.compute(root, fm.LEVELS)
    pd.concat([r[2] for r in res]).to_csv(f"{data}/cd_models.csv", index=False)
    pd.concat([r[3] for r in res]).to_csv(f"{data}/cd_boxes.csv", index=False)
    (level, title, s, summary, noise, L), = sl.compute(root, fm.LEVELS[:1])
    s.to_csv(f"{data}/d_models.csv", index=False)
    summary.to_csv(f"{data}/d_boxes.csv", index=False)
    sl.sensitivity(root, fm.LEVELS).to_csv(f"{data}/d_sensitivity.csv", index=False)

    import matplotlib  # the backup panel's table (new embedding only against all weights): N2, and the figure's check
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2)
    merged = pd.read_csv(f"{out_dir}/meta.tsv", sep="\t")
    pd.concat([fm.panel_new_token_vs_all(ax, merged, fdr, noise) for ax, fdr in zip(axes, (fm.FDR, 0.001))]).to_csv(
        f"{data}/backup_new_token_vs_all.csv", index=False)
    plt.close(fig)

    print(f"\npanel C on 20 pools: {len(s)} models, noise ±{noise:g}, SA limit {L:.2f}")
    for lv, _, m, _, n, limit in res:
        print(f"  {lv}: {len(m)} models, noise ±{n:g}, SA limit {limit:.2f} (shared boxes)")


# ---------------------------------------------------------------- step 'numbers' (N1 to N8 of the request)

ORIG, OKT = "Oktoberfest original (no predictions)", "Oktoberfest"
N1_ARMS = [("base", "base model"), ("initial-best-fit", "best-fit before fine-tuning"),
           ("best-fit", "all weights"), ("new-tokens-best-fit", "new embedding only"),
           ("initial-mean", "mean before"), ("initial-random", "random before")]


def pooled(m, level, fdr, strategy):
    """Gain (%) over Oktoberfest without predictions, summed over pools and analyzers."""
    t = m[(m["level"] == level) & (m["fdr"] == fdr) & (m["set"] == "expected") & (m["baseline"] == ORIG)
          & (m["rescoring"] == OKT) & (m["strategy"] == strategy)]
    b, r = t["baseline_n"].sum(), t["rescored_n"].sum()
    return 100 * (r / b - 1), int(b), int(r)


def new_vs_all(m, noise=0.5):
    """N2: per pool and analyzer, new embedding only against all weights at 1% FDR (the backup panel's table)."""
    t = m[(m["level"] == "psms") & (m["fdr"] == 0.01) & (m["set"] == "expected") & (m["baseline"] == ORIG)
          & (m["rescoring"] == OKT)]
    a = t[t["strategy"] == "best-fit"].set_index(["analyzer", "ptm"])["gain_pct"]
    n = t[t["strategy"] == "new-tokens-best-fit"].set_index(["analyzer", "ptm"])["gain_pct"]
    d = (n - a).rename("difference").reset_index()
    d["within"] = d["difference"].abs() <= noise
    return d


def step_numbers(meta_dir, out_dir):
    sets = {"21 pools": meta_dir, "20 pools": out_dir}
    meta = {k: pd.read_csv(f"{d}/meta.tsv", sep="\t") for k, d in sets.items()}
    min2 = {k: pd.read_csv(f"{d}/meta_min2psm.tsv", sep="\t") for k, d in sets.items()}
    data = {k: f"{d}/figure4_data" for k, d in sets.items()}

    print("N1  pooled gain in PSMs over Oktoberfest without predictions (%), OT + IT, all pools\n")
    print(f"{'model':<30}" + "".join(f"{k + ', 1% / 0.1%':>26}" for k in sets))
    for st, name in N1_ARMS:
        cells = []
        for k in sets:
            cells.append("%.1f / %.1f" % (pooled(meta[k], "psms", 0.01, st)[0], pooled(meta[k], "psms", 0.001, st)[0]))
        print(f"{name:<30}" + "".join(f"{c:>26}" for c in cells))
    same = all(pooled(meta["21 pools"], "psms", f, st)[1:] == pooled(meta["20 pools"], "psms", f, st)[1:]
               for st, _ in N1_ARMS for f in (0.01, 0.001))
    print(f"\n    identification counts identical between the two tables: {same}")

    print("\nN2  new embedding only within ±0.5 points of all weights (PSMs, 1% FDR)\n")
    for k in sets:
        d = new_vs_all(meta[k])
        out = d[~d["within"]].sort_values("difference")
        print(f"    {k}: {int(d['within'].sum())} of {len(d)}; outside: "
              + ", ".join(f"{r.ptm} {r.analyzer} ({r.difference:+.1f})" for r in out.itertuples()))

    print("\nN3  pooled gain in peptides with >= 2 PSMs (%), 1% FDR\n")
    for st, name in (("base", "base model"), ("best-fit", "all weights")):
        print(f"    {name:<22}" + "".join(f"{pooled(min2[k], 'peptides (>=2 PSMs)', 0.01, st)[0]:>14.1f}" for k in sets))

    print("\nN4/N5  models before fine-tuning, noise and the SA limit (Figure 4 C and the supplement)\n")
    for k in sets:
        s = pd.read_csv(f"{data[k]}/d_sensitivity.csv")
        b = pd.read_csv(f"{data[k]}/d_boxes.csv")
        print(f"    {k}: {int(s['n_models'].iloc[0])} models counted once")
        for _, r in s.iterrows():
            print(f"      {r['level']:<20} noise ±{r['noise']:g}, {r['within_share']:.0%} within: limit "
                  f"{r['sa_limit']:.2f} ({int(r['n_within_noise_from_limit'])} of {int(r['n_from_limit'])})")
        for _, r in b.iterrows():
            print(f"      box {r['box']:<10} n = {int(r['n'] + r['n_outliers']):>3}, within noise "
                  f"{r['within_noise_pct']:5.1f}%, gained {r['added_median']:.2f}, ΔSA {r['sa_gain_median']:+.3f}")

    print("\nN6  the noise, from the pairs within a pool and analyzer (sa_limit.noise_nearest)\n")
    import sa_limit as sl
    import figure4 as f4
    for k, d in sets.items():
        root = tempfile.mkdtemp()
        os.symlink(os.path.abspath(d), f"{root}/meta")
        m = f4.model_gains(sl.load_meta(root), "psms", 0.01, "okt")
        pairs = []
        for _, g in m[m["strategy"] != "base"].groupby(["analyzer", "ptm"]):
            x, y = g["sa_median_data"].to_numpy(), g["gain_pct"].to_numpy()
            i, j = np.triu_indices(len(g), 1)
            dsa, dg = y[j] - y[i], x[j] - x[i]
            dsa = np.where(dg < 0, -dsa, dsa)
            pairs.append(-dsa[(np.abs(dg) > 0.005) & (dsa < 0)])
        p = np.concatenate(pairs)
        print(f"    {k}: {len(p)} inverted pairs, 95th percentile {np.percentile(p, 95):.3f} -> noise "
              f"±{sl.noise_nearest(m):g}")

    print("\nN7  SA on the test split minus SA on the searched PSMs, best-fit before fine-tuning\n")
    for k in sets:
        t = meta[k][(meta[k]["level"] == "psms") & (meta[k]["fdr"] == 0.01) & (meta[k]["set"] == "expected")
                    & (meta[k]["baseline"] == ORIG) & (meta[k]["strategy"] == "initial-best-fit")
                    & (meta[k]["rescoring"] == OKT)].copy()
        t["d"] = t["sa_median_train"] - t["sa_median_data"]
        for a in ("OT", "IT"):
            u = t[t["analyzer"] == a].sort_values("d")
            print(f"    {k} {a}: up to {u['d'].max():.3f} ({u['ptm'].iloc[-1]}), median {u['d'].median():.3f}")

    print("\nN8  SA gained by fine-tuning: rescored PSMs minus the group's test split (median per start and analyzer)\n")
    import training_overlap_checks as tov
    for k, d in sets.items():
        root = tempfile.mkdtemp()
        os.symlink(os.path.abspath(d), f"{root}/meta")
        e = tov.sa_excess(f"{root}/meta")
        g = e.groupby(["strategy", "analyzer"])["excess"].median()
        print(f"    {k}: {len(e)} models, excess > 0 in {(e['excess'] > 0).mean():.0%}, "
              f"medians {g.min():.3f} to {g.max():.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["sa", "tables", "numbers"])
    ap.add_argument("--root", default="rescoring", help="step sa: the rescoring runs")
    ap.add_argument("--meta", default="reports/figures/04r_rescoring", help="step tables: the stored 21-pool tables")
    ap.add_argument("--sa", default=SA_FILE, help="the file step sa wrote")
    ap.add_argument("--out", help="step sa: the CSV; step tables: default <meta>/20pools")
    a = ap.parse_args()
    if a.step == "sa":
        step_sa(a.root, a.out or SA_FILE)
    elif a.step == "tables":
        step_tables(a.meta, a.sa, a.out or f"{a.meta}/20pools")
    else:
        step_numbers(a.meta, a.out or f"{a.meta}/20pools")


if __name__ == "__main__":
    main()
