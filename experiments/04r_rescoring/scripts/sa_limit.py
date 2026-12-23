"""SA limit above which fine-tuning no longer adds identifications (Figure 4 c, d and its supplement).

Models: every model before fine-tuning (best-fit, mean or random initialization, and base) of every PTM, OT and IT
pooled, compared with the PTM's fine-tuned best-fit model (same analyzer); a base model identical to best-fit before
fine-tuning is counted once (decision 41). Gains are % over Oktoberfest original
(meta.tsv / meta_min2psm.tsv, comparison 'okt', expected identifications).
  added   = gain of the fine-tuned best-fit model - gain of the model (percentage points)
  sa_gain = SA of the fine-tuned best-fit model - SA of the model
Noise: 95th percentile of the drops in gain between two models of the same PTM and analyzer where the model with the
higher SA (by > 0.005) gains less, rounded to the nearest 0.5 (never above figure4.noise_level, which rounds up).
Boxes: models binned by their SA before fine-tuning; within each box, models beyond 1.5 x IQR of 'added' (Tukey) are
outliers and not counted.
SA limit: lowest L (0.01 steps) such that every box from L up ([L, next 0.05 step), ..., [0.85, 1]; boxes with < 10
models merged into the next) has >= 90% (WITHIN; 95% until 2026-12-04) of its counted models within noise. A box edge sits at L.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figure4 as f4  # noqa: E402
from figure4 import GRID, INK, MUTED, SURFACE, style  # noqa: E402

# share of a box's counted models within noise; 0.95 until 2026-12-04, then 0.90 (OS, docs/plan_experiment4r.md)
WITHIN, MIN_N = 0.90, 10
BELOW, ABOVE = "#e8890c", "#2a78d6"  # boxes / points below and above the SA limit
MARK = {"OT": "o", "IT": "^"}
STEPS = (0.6, 0.7, 0.75, 0.8, 0.85)


# Figure 4 is the colleague's design over their seven arms; the eighth (new-tokens-best-fit) is reported apart, so it
# does not enter the noise, the per-PTM best model or the models compared (docs/plan_experiment4r.md, 4R-F)
FIGURE4_ARMS = ("best-fit", "mean", "random", "initial-best-fit", "initial-mean", "initial-random", "base")


def load_meta(root):
    meta = pd.read_csv(f"{root}/meta/meta.tsv", sep="\t")
    meta = pd.concat([meta, pd.read_csv(f"{root}/meta/meta_min2psm.tsv", sep="\t")], ignore_index=True)
    return meta[meta["strategy"].isin(FIGURE4_ARMS)]


def noise_nearest(m):
    d = []
    for _, g in m[m["strategy"] != "base"].groupby(["analyzer", "ptm"]):
        sa, gain = g["sa_median_data"].to_numpy(), g["gain_pct"].to_numpy()
        i, j = np.triu_indices(len(g), 1)
        dsa, dg = sa[j] - sa[i], gain[j] - gain[i]
        dg = np.where(dsa < 0, -dg, dg)
        d.append(-dg[(np.abs(dsa) > 0.005) & (dg < 0)])
    p95 = np.percentile(np.concatenate(d), 95)
    return min(max(0.5, round(2 * p95) / 2), f4.noise_level(m))


def models(meta, level, fdr=0.01):
    """One row per model before fine-tuning, with the PTM's fine-tuned best-fit model alongside."""
    m = f4.model_gains(meta, level, fdr, "okt")
    noise = noise_nearest(m)
    top = m[m["strategy"] == "best-fit"].set_index(["analyzer", "ptm"])
    key = pd.MultiIndex.from_frame(m.loc[~m["finetuned"], ["analyzer", "ptm"]])
    s = m[~m["finetuned"]][["analyzer", "ptm", "strategy", "sa_median_data", "gain_pct"]].copy()
    s = s.rename(columns={"sa_median_data": "sa_before", "gain_pct": "gain_before"})
    s["sa_after"] = top["sa_median_data"].reindex(key).to_numpy()
    s["gain_after"] = top["gain_pct"].reindex(key).to_numpy()
    s["added"] = s["gain_after"] - s["gain_before"]
    s["sa_gain"] = s["sa_after"] - s["sa_before"]
    s = s.dropna(subset=["added"])
    s = drop_identical_base(s).reset_index(drop=True)
    s["within_noise"] = s["added"] <= noise
    s.insert(0, "level", level)
    s.insert(1, "fdr", fdr)
    return s, noise


def drop_identical_base(s):
    """Count a model once (decision 41, 2026-12-08): where best-fit initialization picked the unmodified residue
    (Hydroxyproline, Methyl R, both Dimethyl R; OT and IT), the base model is best-fit before fine-tuning, and its row
    is dropped. A base row goes only if best-fit before has the same SA and the same gain."""
    ibf = s[s["strategy"] == "initial-best-fit"].set_index(["analyzer", "ptm"])[["sa_before", "gain_before"]]
    base = s[s["strategy"] == "base"]
    same = [(r.analyzer, r.ptm) in ibf.index and ibf.loc[(r.analyzer, r.ptm)].tolist() == [r.sa_before, r.gain_before]
            for r in base.itertuples()]
    return s.drop(base.index[same])


def sensitivity(root, levels, shares=(0.95, 0.90)):
    """SA limit per level and within-noise share, with the number of models from the limit upward (Note S1)."""
    global WITHIN
    meta, rows, keep = load_meta(root), [], WITHIN
    try:
        for level, _ in levels:
            s, noise = models(meta, level)
            for w in shares:
                WITHIN = w
                L, _ = find_limit(s)
                up = s[s["sa_before"] >= L] if np.isfinite(L) else s.iloc[:0]
                rows.append({"level": level, "fdr": 0.01, "noise": noise, "within_share": w, "sa_limit": L,
                             "n_models": len(s), "n_from_limit": len(up),
                             "n_within_noise_from_limit": int(up["within_noise"].sum())})
    finally:
        WITHIN = keep
    return pd.DataFrame(rows)


def inliers(v):
    """Values inside the Tukey fences (1.5 x IQR)."""
    v = np.asarray(v, float)
    if len(v) < 4:
        return np.ones(len(v), bool)
    q1, q3 = np.percentile(v, [25, 75])
    w = 1.5 * (q3 - q1)
    return (v >= q1 - w) & (v <= q3 + w)


def merge_small(edges, x):
    """Merge boxes with < MIN_N models into the next one (the last into the previous)."""
    e = list(edges)
    while len(e) > 2:
        n = np.histogram(x, e)[0]
        small = np.flatnonzero(n < MIN_N)
        if not len(small):
            break
        k = small[0]
        del e[k + 1 if k < len(n) - 1 else k]
    return e


def upper_edges(L, x):
    return merge_small([L] + [v for v in STEPS if v > L + 0.02] + [1.01], x[x >= L])


def find_limit(s):
    x, ok, add = s["sa_before"].to_numpy(), s["within_noise"].to_numpy(), s["added"].to_numpy()
    for L in np.round(np.arange(0.50, 0.91, 0.01), 2):
        e = upper_edges(L, x)
        k = np.digitize(x, e) - 1
        sel = [(k == i) & (x >= L) for i in range(len(e) - 1)]
        if all(m.sum() >= MIN_N and ok[m][inliers(add[m])].mean() >= WITHIN for m in sel):
            return float(L), e
    return np.nan, None


def box_edges(s):
    """SA limit and all box edges (fixed steps below the limit, the limit, the boxes above it)."""
    x = s["sa_before"].to_numpy()
    L, up = find_limit(s)
    if not np.isfinite(L):
        return L, merge_small([0, *STEPS, 1.01], x)
    low = [v for v in STEPS if v < L - 0.02]
    return L, merge_small([0] + low + [L], x[x < L])[:-1] + up


def box_labels(e):
    return [f"<{e[1]:.2f}"] + [f"{a:.2f}–{b:.2f}" for a, b in zip(e[1:-2], e[2:-1])] + [f"≥{e[-2]:.2f}"]


def assign_boxes(s, L, e):
    """Add box, outlier and above-limit columns; return the per-box summary."""
    labels = box_labels(e)
    s["box"] = pd.cut(s["sa_before"], e, labels=labels, right=False).astype(str)
    s["outlier"] = False
    for lab in labels:
        idx = s.index[s["box"] == lab]
        s.loc[idx, "outlier"] = ~inliers(s.loc[idx, "added"])
    s["above_limit"] = s["sa_before"] >= L if np.isfinite(L) else False
    rows = []
    for lab in labels:
        u = s[s["box"] == lab]
        c = u[~u["outlier"]]
        rows.append({"level": s["level"].iloc[0], "fdr": s["fdr"].iloc[0], "box": lab, "n": len(c),
                     "n_outliers": int(u["outlier"].sum()), "above_limit": bool(u["above_limit"].all()) if len(u) else False,
                     "within_noise_pct": 100 * c["within_noise"].mean() if len(c) else np.nan,
                     "added_median": c["added"].median(), "sa_gain_median": u["sa_gain"].median(),
                     "sa_limit": L})
    return pd.DataFrame(rows)


def panel_box(ax, s, summary, noise, L, title):
    """Identifications gained by fine-tuning per SA box; n and the median SA gain above each box."""
    style(ax)
    ax.axhspan(-noise, noise, color=GRID, alpha=0.8, linewidth=0, zorder=0)
    labels = list(summary["box"])
    for k, r in summary.iterrows():
        u = s[s["box"] == r["box"]]
        if u.empty:
            continue
        c = ABOVE if r["above_limit"] else BELOW
        ax.boxplot(u["added"], positions=[k], widths=0.55, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor=c, edgecolor=c, alpha=0.35), medianprops=dict(color=INK, linewidth=2),
                   whiskerprops=dict(color=c), capprops=dict(color=c))
        o = u[u["outlier"]]
        ax.scatter(np.full(len(o), k), o["added"], marker="x", s=22, color=MUTED, zorder=4)
        ax.text(k, 1.045, f"ΔSA {r['sa_gain_median']:+.2f}", transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=9, color=INK)
        ax.text(k, 1.01, f"n={r['n'] + r['n_outliers']}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=9,
                color=MUTED)
    if np.isfinite(L):
        kc = labels.index(next(b for b, a in zip(summary["box"], summary["above_limit"]) if a)) - 0.5
        ax.axvline(kc, color=INK, linestyle="--", linewidth=1.2)
        ax.text(kc, 0.9, f" SA ≥ {L:.2f}", transform=ax.get_xaxis_transform(), fontsize=10, color=INK, va="top")
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xticks(range(len(labels)), labels, fontsize=8)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ax.set_xlabel("Spectral angle before fine-tuning", fontsize=11, color=MUTED)
    ax.set_ylabel("Identifications gained by fine-tuning (percentage points)", fontsize=11, color=MUTED)
    ax.set_title(title, fontsize=12.5, color=INK, loc="center", pad=42)


def panel_scatter(ax, s, noise, L, title):
    """Gain before (x) vs after (y) fine-tuning; on the diagonal fine-tuning adds nothing."""
    style(ax)
    hi = max(s["gain_before"].max(), s["gain_after"].max()) * 1.05
    lo = min(0, s["gain_before"].min()) - 1
    xs = np.array([lo, hi])
    ax.fill_between(xs, xs - noise, xs + noise, color=GRID, alpha=0.8, linewidth=0, zorder=0)
    ax.plot(xs, xs, color=MUTED, linewidth=0.8, zorder=1)
    for flag, c, lab in ((False, BELOW, f"SA < {L:.2f}"), (True, ABOVE, f"SA ≥ {L:.2f}")):
        u = s[s["above_limit"] == flag]
        for an, mk in MARK.items():
            v = u[u["analyzer"] == an]
            ax.scatter(v["gain_before"], v["gain_after"], s=26, marker=mk, color=c, edgecolor=SURFACE,
                       linewidth=0.5, zorder=3)
        ax.scatter([], [], s=30, color=c, label=f"{lab}: {u['within_noise'].mean():.0%} of {len(u)} within noise")
    for an, mk in MARK.items():
        ax.scatter([], [], s=30, marker=mk, color=MUTED, label=an)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("Gain of the model before fine-tuning (%)", fontsize=11, color=MUTED)
    ax.set_ylabel("Gain of best-fit after fine-tuning (%)", fontsize=11, color=MUTED)
    ax.set_title(title, fontsize=12.5, color=INK, loc="center")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")


def shared_edges(limits, xs):
    """One set of box edges for all levels: fixed edges (0.60, 0.70, 0.80) plus every level's SA limit, fixed edges
    closer than 0.02 to a limit dropped. Boxes with < MIN_N models in any level are merged, never across a limit."""
    lim = sorted(L for L in limits if np.isfinite(L))
    fixed = [v for v in (0.6, 0.7, 0.8) if all(abs(v - L) >= 0.02 for L in lim)]
    e = sorted(set([0] + fixed + lim + [1.01]))
    while True:
        small = [k for k in range(len(e) - 1)
                 if any(((x >= e[k]) & (x < e[k + 1])).sum() < MIN_N for x in xs)]
        movable = [k for k in small if (e[k + 1] not in lim and k < len(e) - 2) or (e[k] not in lim and k > 0)]
        if not movable:
            return e
        k = movable[0]
        del e[k + 1 if e[k + 1] not in lim and k < len(e) - 2 else k]


def compute(root, levels):
    """[(level, title, models table, box summary, noise, SA limit)] for every level at 1% FDR; the SA limit of each
    level is found with its own boxes, then all levels are shown with the same box edges (shared_edges)."""
    meta = load_meta(root)
    tabs = []
    for level, title in levels:
        s, noise = models(meta, level)
        L, _ = box_edges(s)
        tabs.append((level, title, s, noise, L))
    e = shared_edges([t[4] for t in tabs], [t[2]["sa_before"].to_numpy() for t in tabs])
    out = []
    for level, title, s, noise, L in tabs:
        summary = assign_boxes(s, L, e)
        summary["noise"] = noise
        out.append((level, title, s, summary, noise, L))
    return out
