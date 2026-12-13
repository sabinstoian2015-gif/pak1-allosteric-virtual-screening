#!/usr/bin/env python3
"""Manuscript figures for the PAK1 allosteric-pocket virtual screen (V2 consensus ranking).

Reads (read-only):
    <V2>/inputs/inputs_rederived.csv   n_heavy, logP, bestZ, bestZ_sizecorrected      (6,996 library compounds)
    <V2>/ranking_consensus.csv         tier, percentile axes, pose/contact metrics    (5,011 ranked = tier 1)
Writes: Fig1_*.png/.pdf, Fig2_*.png/.pdf, Fig3_*.png/.pdf, figure_numbers.txt, figure_legends.txt

Usage:  python3 make_figures.py [OUTPUT_DIR] [V2_DIR]

Every number drawn on a figure is computed here from the tables, and asserted against the V2 README where the
README states it. Display-only choices (the statistics are never jittered): a small x-jitter on the integer
heavy-atom count (Fig 1) and on the 17-level P_contact axis (Fig 3a,c).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import NullLocator
from scipy.stats import rankdata

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures_out")
V2 = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(
    "/mnt/user-data/outputs/job4alternate ranking consensus V2 protonation")
OUT.mkdir(parents=True, exist_ok=True)

# ---- validated reference palette (light surface) ---------------------------------------------------------
INK, INK2, MUTED, GRID, BASE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"      # categorical slots 1-3 (validated all-pairs)
NUM = {}                                                    # numbers drawn on the figures -> figure_numbers.txt
V = {}                                                      # same numbers, for the legends file

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
    "mathtext.bf": "Liberation Sans:bold", "mathtext.default": "it",
    "mathtext.cal": "Liberation Sans", "mathtext.sf": "Liberation Sans", "mathtext.tt": "Liberation Mono",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "axes.titleweight": "regular",
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": BASE, "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-", "axes.axisbelow": True,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300,
})


# ---- helpers ---------------------------------------------------------------------------------------------
def minus(s):
    return s.replace("-", "−")


def spearman(a, b):
    return pd.Series(np.asarray(a, float)).rank().corr(pd.Series(np.asarray(b, float)).rank())


def auc(pos, neg):
    """P(pos > neg) + 0.5 P(tie)  (Mann-Whitney U / n1 n2)."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    r = rankdata(np.concatenate([pos, neg]))
    n1, n2 = len(pos), len(neg)
    return (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2)


def letter(ax, s, dx, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", color=INK, ha="left", va="bottom")


def hgrid(ax):
    ax.grid(axis="y", color=GRID, linewidth=0.6)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def ranked():
    """The 5,011 compounds that were ranked (tier 1 = '1 clean')."""
    r = pd.read_csv(V2 / "ranking_consensus.csv", low_memory=False)
    t = r[r.tier.str.startswith("1")].copy()
    assert len(t) == 5011
    return t


# =========================================================================================================
# Figure 1 - size / lipophilicity bias of the docking score, before and after the quadratic correction
# =========================================================================================================
def fig1():
    d = pd.read_csv(V2 / "inputs/inputs_rederived.csv",
                    usecols=["ligand_id", "n_heavy", "logP", "bestZ", "bestZ_sizecorrected"])
    assert len(d) == 6996
    h, lp, y = d.n_heavy.values.astype(float), d.logP.values.astype(float), d.bestZ.values.astype(float)
    X = np.column_stack([np.ones(len(d)), h, lp, h ** 2, lp ** 2, h * lp])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    r2 = 1 - res.var() / y.var()
    assert abs(r2 - 0.594) < 5e-4                                     # README: R^2 0.594
    assert np.corrcoef(res, d.bestZ_sizecorrected)[0, 1] > 0.99999    # the table's column IS this residual
    V["r2"] = r2
    NUM["fig1 quadratic OLS R2 (library n=6,996)"] = round(r2, 4)
    NUM["fig1 corr(OLS residual, bestZ_sizecorrected)"] = round(np.corrcoef(res, d.bestZ_sizecorrected)[0, 1], 7)

    def binned(x, yy, key, nmin=50):
        g = pd.DataFrame({"k": key, "x": x, "y": yy}).groupby("k")
        a = g.agg(n=("y", "size"), x=("x", "median"), lo=("y", lambda s: s.quantile(.25)),
                  md=("y", "median"), hi=("y", lambda s: s.quantile(.75)))
        return a[a.n >= nmin].sort_values("x")

    rng = np.random.default_rng(42)
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.5), sharey=True,
                            gridspec_kw=dict(left=0.100, right=0.985, top=0.930, bottom=0.080, hspace=0.34, wspace=0.17))
    specs = [("n_heavy", "bestZ"), ("n_heavy", "bestZ_sizecorrected"), ("logP", "bestZ"), ("logP", "bestZ_sizecorrected")]
    xlab = {"n_heavy": "Heavy-atom count", "logP": "logP"}
    for k, (ax, (xc, yc)) in enumerate(zip(axs.ravel(), specs)):
        x, yy = d[xc].values.astype(float), d[yc].values.astype(float)
        xj = x + rng.uniform(-0.4, 0.4, len(x)) if xc == "n_heavy" else x
        ax.scatter(xj, yy, s=3.5, c=BLUE, alpha=0.20, linewidths=0, rasterized=True)
        key = np.round(x) if xc == "n_heavy" else np.floor(x / 0.4)
        a = binned(x, yy, key)
        ax.fill_between(a.x, a.lo, a.hi, color=INK, alpha=0.13, linewidth=0)
        ax.plot(a.x, a.md, color=INK, lw=1.8, solid_capstyle="round")
        r = spearman(x, yy)
        NUM[f"fig1 Spearman {xc} vs {yc} (library n=6,996)"] = round(r, 4)
        V[f"rho_{xc}_{yc}"] = r
        ax.text(0.975, 0.975, minus(f"Spearman ρ = {r:+.2f}"), transform=ax.transAxes, ha="right", va="top",
                fontsize=8.5, color=INK)
        hgrid(ax)
        ax.set_ylim(-4.2, 5.3)
        ax.set_yticks([-4, -2, 0, 2, 4])
        if xc == "n_heavy":
            ax.set_xticks([10, 20, 30, 40])
        else:
            ax.set_xticks([-2, 0, 2, 4, 6])
        ax.set_xlabel(xlab[xc])
        ax.set_ylabel("Best Z-score\n(lower = better)" if k % 2 == 0 else "Corrected Z-score\n(lower = better)")
        letter(ax, "abcd"[k], dx=-0.20 if k % 2 == 0 else -0.14, dy=1.02)
    axs[0, 0].set_title("Before correction (n = 6,996)", loc="left", color=INK2, pad=14)
    axs[0, 1].set_title(f"After quadratic size/logP correction (fit R² = {r2:.3f})", loc="left", color=INK2, pad=14)

    # the same correlations on the 5,011 ranked compounds, for the numbers file only
    dd = d.merge(ranked()[["ligand_id"]], on="ligand_id")
    assert len(dd) == 5011
    for xc in ("n_heavy", "logP"):
        for yc in ("bestZ", "bestZ_sizecorrected"):
            NUM[f"[ranked set n=5,011, not drawn] Spearman {xc} vs {yc}"] = round(spearman(dd[xc], dd[yc]), 4)
    save(fig, "Fig1_size_lipophilicity_debiasing")


# =========================================================================================================
# Figure 2 - pocket occupancy: PLIP contacts and the four pose-geometry sub-metrics
# =========================================================================================================
def fig2():
    t = ranked()
    g_in, g_out = t[t.bestvina_pose_in_pocket == "Yes"], t[t.bestvina_pose_in_pocket == "No"]
    n_in, n_out = len(g_in), len(g_out)
    assert (n_in, n_out) == (4013, 998)
    V["n_in"], V["n_out"] = n_in, n_out
    NUM["fig2 ranked compounds, best-Vina top pose inside crystal pocket"] = n_in
    NUM["fig2 ranked compounds, best-Vina top pose outside crystal pocket"] = n_out

    fig = plt.figure(figsize=(7.0, 5.5))
    gs = fig.add_gridspec(2, 3, left=0.085, right=0.985, top=0.905, bottom=0.145, hspace=0.64, wspace=0.52)
    A = {k: fig.add_subplot(gs[i // 3, i % 3]) for i, k in enumerate("abcdef")}

    # a, b - empirical CDFs of the two (near-)continuous metrics
    def ecdf(ax, vals, color, x0, x1):
        s = pd.Series(np.asarray(vals, float)).value_counts().sort_index().cumsum() / len(vals)
        ax.step(np.r_[x0, s.index.values, x1], np.r_[0.0, s.values, 1.0], where="post", color=color, lw=1.6)

    for k, col, xl, x0, x1, xt in (
            ("a", "plip_contacts_mean8", "Reference residues in contact\n(of 8; mean over 4 receptors)", 0.0, 4.05, [0, 1, 2, 3, 4]),
            ("b", "geo_mean_cons5", "Conserved residues within 4 Å\n(of 5; mean over 4 receptors)", 1.2, 5.05, [2, 3, 4, 5])):
        ecdf(A[k], g_in[col], BLUE, x0, x1)
        ecdf(A[k], g_out[col], ORANGE, x0, x1)
        A[k].set_xlim(x0, x1)
        A[k].set_ylim(0, 1.02)
        A[k].set_xticks(xt)
        A[k].set_xlabel(xl)
        A[k].set_ylabel("Cumulative share")
        hgrid(A[k])

    # c, d, e - grouped bars for the three integer-valued sub-metrics
    def bars(ax, col, cats, xl):
        w, gap = 0.36, 0.06
        for j, (g, c) in enumerate(((g_in, BLUE), (g_out, ORANGE))):
            p = g[col].astype(int).value_counts(normalize=True).reindex(cats, fill_value=0.0)
            ax.bar(np.array(cats) + (j - 0.5) * (w + gap), p.values, width=w, color=c, linewidth=0)
        ax.set_xticks(cats)
        ax.set_xlim(min(cats) - 0.6, max(cats) + 0.6)
        ax.set_ylim(0, 0.8)
        ax.set_xlabel(xl)
        ax.set_ylabel("Share of group")
        hgrid(ax)

    bars(A["c"], "geo_in_pocket_nrec", [0, 1, 2, 3, 4], "Receptors (of 4) with the pose\nin the crystal pocket*")
    bars(A["d"], "geo_anchor_nrec", [0, 1, 2, 3, 4], "Receptors (of 4) with a\nGlu315 anchor (≤ 3.6 Å)")
    bars(A["e"], "pose_agree_2A", [1, 2, 3, 4], "Largest group of receptors\nwith poses within 2 Å")

    # f - how well each metric separates the two groups (AUC); the two score axes in ink, P_geo's parts in grey
    axes_rows = [(r"$P_{\mathrm{contact}}$", "p_cont"), (r"$P_{\mathrm{geo}}$", "p_geo")]
    part_rows = [("Pocket occupancy*", "geo_in_pocket_nrec"), ("Conserved-5 contacts", "geo_mean_cons5"),
                 ("Pose agreement", "pose_agree_2A"), ("Glu315 anchor", "geo_anchor_nrec")]
    res = [(lab, c, auc(g_in[c], g_out[c]), "axis") for lab, c in axes_rows]
    res += sorted([(lab, c, auc(g_in[c], g_out[c]), "part") for lab, c in part_rows], key=lambda z: -z[2])
    # p_cont is a rank-preserving transform of plip_contacts_mean8, so the AUC must be identical
    assert abs(auc(g_in.p_cont, g_out.p_cont) - auc(g_in.plip_contacts_mean8, g_out.plip_contacts_mean8)) < 1e-12
    f = A["f"]
    n = len(res)
    for i, (lab, c, a, kind) in enumerate(res):
        yy = n - 1 - i
        col = INK if kind == "axis" else MUTED
        NUM[f"fig2 AUC inside vs outside: {c}"] = round(a, 4)
        V[f"auc_{c}"] = a
        f.plot([0.5, a], [yy, yy], color=col, lw=1.6, solid_capstyle="butt", zorder=2)
        f.plot([a], [yy], marker="o", ms=6.5, mfc=col, mec="white", mew=1.4, zorder=3)
        f.text(a + 0.025 if a >= 0.5 else a - 0.025, yy, f"{a:.2f}", va="center", ha="left" if a >= 0.5 else "right",
               fontsize=7.5, color=INK)
        f.text(0.512 if kind == "axis" else 0.535, yy + 0.22, lab, va="bottom", ha="left", fontsize=7.5,
               color=INK if kind == "axis" else INK2)
    f.axvline(0.5, color=BASE, lw=0.8, zorder=1)
    f.axhline(n - 2 - 0.5, color=GRID, lw=0.8, zorder=0)
    f.set_xlim(0.37, 1.0)
    f.set_ylim(-0.45, n - 0.25)
    f.set_xticks([0.5, 0.75, 1.0])
    f.set_xticklabels(["0.5", "0.75", "1.0"])
    f.set_yticks([])
    f.spines["left"].set_visible(False)
    f.set_xlabel("AUC, inside vs outside\n(0.5 = no separation)")

    for k in "abcdef":
        letter(A[k], k, dx=-0.30 if k in "abde" else (-0.32 if k == "c" else -0.06), dy=1.04)

    fig.legend([Line2D([0], [0], color=BLUE, lw=3), Line2D([0], [0], color=ORANGE, lw=3)],
               [f"Best Vina pose inside the crystal pocket (n = {n_in:,})",
                f"Best Vina pose outside the pocket (n = {n_out:,})"],
               loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0), handlelength=1.6, columnspacing=2.2)
    fig.text(0.085, 0.006, "*Part of the group definition, so its separation is partly by construction.",
             ha="left", va="bottom", fontsize=7, color=INK2)
    save(fig, "Fig2_pocket_contacts_pose_geometry")


# =========================================================================================================
# Figure 3 - non-compensatory minimum rule and the top-1,000 selection
# =========================================================================================================
def fig3():
    t = ranked()
    srt = t.sort_values("rank_consensus_clean")
    assert np.array_equal(srt.rank_consensus_clean.astype(int).values, np.arange(1, 5012))
    assert np.allclose(t.p_cons, t[["p_dock", "p_cont", "p_geo"]].min(axis=1))          # P_cons is the minimum
    C, C_next = float(srt.p_cons.iloc[999]), float(srt.p_cons.iloc[1000])
    Clab = f"{C:.5f}"                                           # '0.50309'
    assert int((t.p_cons >= float(Clab)).sum()) == 1000        # 5-decimal threshold that selects exactly 1,000
    sel = (t.rank_consensus_clean <= 1000).values
    for thr in (0.503, 0.5031, C):
        NUM[f"fig3 compounds with P_cons >= {thr:g}"] = int((t.p_cons >= thr).sum())
    NUM["fig3 P_cons at rank 999 / 1000 / 1001"] = (round(float(srt.p_cons.iloc[998]), 6), round(C, 6), round(C_next, 6))
    V["C"], V["Clab"], V["C_next"] = C, Clab, C_next

    fig = plt.figure(figsize=(7.0, 6.0))
    top = fig.add_gridspec(1, 3, left=0.085, right=0.985, top=0.915, bottom=0.645, wspace=0.46)
    bot = fig.add_gridspec(1, 2, width_ratios=[1.5, 1.0], left=0.085, right=0.985, top=0.500, bottom=0.185, wspace=0.58)
    sc = [fig.add_subplot(top[0, i]) for i in range(3)]
    axd, axe = fig.add_subplot(bot[0, 0]), fig.add_subplot(bot[0, 1])

    names = {"p_dock": r"$P_{\mathrm{dock}}$", "p_cont": r"$P_{\mathrm{contact}}$", "p_geo": r"$P_{\mathrm{geo}}$"}
    rng = np.random.default_rng(42)
    for k, (ax, (xc, yc)) in enumerate(zip(sc, [("p_dock", "p_cont"), ("p_dock", "p_geo"), ("p_cont", "p_geo")])):
        xs, ys = t[xc].values.astype(float), t[yc].values.astype(float)
        if xc == "p_cont":      # 17 distinct levels: display jitter, smaller than the gap to the cut (0.511 > 0.5031)
            xs = xs + rng.uniform(-0.012, 0.012, len(xs))
        if yc == "p_cont":
            ys = ys + rng.uniform(-0.012, 0.012, len(ys))
        ax.add_patch(Rectangle((C, C), 1.02 - C, 1.02 - C, fc=INK, alpha=0.055, ec="none", zorder=1))
        ax.scatter(xs[~sel], ys[~sel], s=3.2, c=BASE, alpha=0.60, linewidths=0, rasterized=True, zorder=2)
        ax.scatter(xs[sel], ys[sel], s=3.6, c=INK, alpha=0.45, linewidths=0, rasterized=True, zorder=3)
        ax.axvline(C, color=INK2, lw=0.8, zorder=4)
        ax.axhline(C, color=INK2, lw=0.8, zorder=4)
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.set_aspect("equal", adjustable="box")
        for axis_ in ("x", "y"):
            getattr(ax, f"set_{axis_}ticks")([0, 0.5, 1])
            getattr(ax, f"set_{axis_}ticklabels")(["0", "0.5", "1"])
        ax.set_xlabel(names[xc])
        ax.set_ylabel(names[yc])
        letter(ax, "abc"[k], dx=-0.30, dy=1.04)
    fig.legend([Line2D([0], [0], marker="o", ls="", ms=5, mfc=INK, mec="none", alpha=0.7),
                Line2D([0], [0], marker="o", ls="", ms=5, mfc=BASE, mec="none")],
               [f"Top 1,000 ($P_{{\\mathrm{{cons}}}}$ ≥ {Clab})", f"Other ranked compounds (n = {int((~sel).sum()):,})"],
               loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0), columnspacing=2.4, handletextpad=0.3)

    # d - P_cons against rank
    rk, pc = srt.rank_consensus_clean.values.astype(float), srt.p_cons.values
    for lo_, hi_ in ((50, 200), (500, 1000)):
        axd.axvspan(lo_ + 0.5, hi_ + 0.5, color=INK, alpha=0.05, lw=0)
    m = rk <= 1000
    axd.plot(rk[~m | (rk == 1000)], pc[~m | (rk == 1000)], color=BASE, lw=2.0, zorder=3, solid_capstyle="round")
    axd.plot(rk[m], pc[m], color=INK, lw=2.0, zorder=4, solid_capstyle="round")
    axd.plot([1, 1000], [C, C], color=INK2, lw=0.8, zorder=2)
    axd.plot([1000, 1000], [0, C], color=INK2, lw=0.8, zorder=2)
    axd.plot([1000], [C], marker="o", ms=6.5, mfc=INK, mec="white", mew=1.4, zorder=6)
    axd.text(880, 0.26, f"Rank 1,000\n$P_{{\\mathrm{{cons}}}}$ = {Clab}", fontsize=7.5, color=INK, ha="right", va="center")
    axd.set_xscale("log")
    axd.set_xlim(1, len(srt))
    axd.set_ylim(0, 0.97)
    axd.set_xticks([1, 10, 100, 1000])
    axd.set_xticklabels(["1", "10", "100", "1,000"])
    axd.xaxis.set_minor_locator(NullLocator())
    axd.set_xlabel("Rank among the 5,011 compounds (log scale)")
    axd.set_ylabel(r"$P_{\mathrm{cons}}$")
    bands = [("A", 1, 50), ("B", 51, 200), ("C", 201, 500), ("D", 501, 1000)]
    for name, lo_, hi_ in bands:
        axd.text(np.sqrt(max(lo_, 1) * hi_), 0.955, name, ha="center", va="top", fontsize=7.5, color=INK2, fontweight="bold")
    hgrid(axd)
    letter(axd, "d", dx=-0.115, dy=1.04)

    # e - which axis sets P_cons (the lowest of the three percentiles), by rank band and overall
    series = [("docking", BLUE, r"$P_{\mathrm{dock}}$", "white"), ("contacts", ORANGE, r"$P_{\mathrm{contact}}$", INK),
              ("pose", AQUA, r"$P_{\mathrm{geo}}$", INK)]
    rows = [(f"{b}\n{lo_:,}–{hi_:,}", lo_, hi_) for b, lo_, hi_ in bands] + [("All\n1–1,000", 1, 1000)]
    ypos = [0, 1, 2, 3, 4.45]
    pname = {"docking": "P_dock", "contacts": "P_contact", "pose": "P_geo"}
    unl = []
    for (lab, lo_, hi_), yy in zip(rows, ypos):
        sub = t[(t.rank_consensus_clean >= lo_) & (t.rank_consensus_clean <= hi_)]
        assert not sub.weakest_axis.str.contains(r"\+").any()          # no ties among the top 1,000
        vc, n_ = sub.weakest_axis.value_counts(), len(sub)
        left = 0.0
        for key, col, _, txtcol in series:
            c = int(vc.get(key, 0))
            w = c / n_
            NUM[f"fig3 weakest axis = {key}, ranks {lo_}-{hi_}"] = c
            axe.barh(yy, w, left=left, height=0.62, color=col, edgecolor="white", linewidth=1.0)
            if w >= 0.12:
                axe.text(left + w / 2, yy, str(c), ha="center", va="center", fontsize=7.5, color=txtcol)
            else:
                unl.append(f"{lab.splitlines()[0]}: {pname[key]} {c}")
            left += w
    axe.set_yticks(ypos)
    axe.set_yticklabels([r[0] for r in rows], fontsize=7.5, linespacing=1.0)
    axe.set_ylim(4.45 + 0.55, -0.55)
    axe.set_xlim(0, 1)
    axe.set_xticks([0, 0.5, 1])
    axe.set_xticklabels(["0", "50%", "100%"])
    axe.set_xlabel("Limiting axis (lowest percentile)")
    axe.spines["left"].set_visible(False)
    axe.tick_params(axis="y", length=0)
    V["unl"] = "; ".join(unl)
    axe.legend([Patch(fc=c, ec="none") for _, c, _, _ in series], [s[2] for s in series], loc="upper center",
               bbox_to_anchor=(0.5, -0.22), ncol=3, handlelength=1.0, columnspacing=1.2, handletextpad=0.4)
    letter(axe, "e", dx=-0.36, dy=1.04)
    save(fig, "Fig3_consensus_min_rule_selection")


# =========================================================================================================
def write_numbers_and_legends():
    with open(OUT / "figure_numbers.txt", "w", encoding="utf-8") as fh:
        fh.write("Numbers computed from the V2 tables for the figures (inputs read-only).\n"
                 "'library' = 6,996 compounds; 'ranked' = the 5,011 compounds that were ranked (tier 1).\n\n")
        for k, v in NUM.items():
            fh.write(f"  {k}: {v}\n")
    r = lambda k: minus(f"{V[k]:+.2f}")
    leg = f"""Figure legends (all numbers computed by make_figures.py).

Figure 1. Size and lipophilicity bias of the docking score, and its correction.
(a, c) Best docking Z-score (the lowest of the four per-receptor Z-scores; lower = better) against heavy-atom count (a)
and logP (c) for the 6,996 library compounds. Larger and more lipophilic compounds score better (Spearman rho
{r('rho_n_heavy_bestZ')} and {r('rho_logP_bestZ')}). (b, d) The same after subtracting a quadratic least-squares fit on heavy-atom count
and logP (R2 = {V['r2']:.3f}); the residual correlations are {r('rho_n_heavy_bestZ_sizecorrected')} and {r('rho_logP_bestZ_sizecorrected')}, as expected for the
residual of such a fit. Line, median per heavy-atom count (a, b) or per 0.4 logP units (c, d), bins with at least 50
compounds; band, interquartile range. Heavy-atom counts are jittered by +/-0.4 for display only.

Figure 2. Pocket occupancy and pose geometry of the 5,011 ranked compounds, split by whether the top pose of the
best-Vina receptor lies in the crystal pocket (inside, n = {V['n_in']:,}; outside, n = {V['n_out']:,}). (a) PLIP contacts with the eight
reference residues and (b) conserved residues within 4.0 A of the ligand, each averaged over the four receptors
(empirical distribution functions). (c-e) Shares of each group by the number of receptors in which the top pose is in
the crystal pocket (c), makes the Glu315 anchor contact (d), and by the size of the largest group of receptors whose top
poses agree within 2.0 A (e). (f) Separation of the two groups by each metric, as the area under the ROC curve
(0.5 = none): the two score axes (P_contact, P_geo) in black and the four components of P_geo in grey (AUC inside vs
outside; ties count one half). *Pocket occupancy is defined with the same pocket criterion as the grouping, so its
separation is partly by construction. No experimental decoy set was used: the panels show how the contact and
geometry descriptors co-vary with pocket occupancy, not binder-versus-decoy discrimination.

Figure 3. The non-compensatory consensus score and the top-1,000 selection. (a-c) The three percentile axes of the
5,011 ranked compounds in pairs. P_cons is the minimum of the three, so a compound is selected only if it lies in the
shaded box in all three projections (P_cons >= {V['Clab']}, ranks 1-1,000, black); grey points inside the box of one panel fail on the
third axis. P_contact takes 17 distinct values; points are jittered by +/-0.012 along it for display. (d) P_cons against rank
(log scale); rank 1,000 has P_cons = {V['C']:.6f} and rank 1,001 {V['C_next']:.6f}. Alternating shading marks the rank bands A-D (ranks 1-50, 51-200, 201-500, 501-1,000). (e) The axis that sets P_cons
(the lowest of the three percentiles) within each band and over all 1,000 selected compounds; numbers are compound counts; segments narrower than
12% are not labelled ({V['unl']}).
"""
    (OUT / "figure_legends.txt").write_text(leg, encoding="utf-8")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    write_numbers_and_legends()
    print(f"wrote figures, figure_numbers.txt and figure_legends.txt to {OUT}")
