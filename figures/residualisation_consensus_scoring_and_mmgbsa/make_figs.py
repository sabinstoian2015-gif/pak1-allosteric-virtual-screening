import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

BASE = "<PROJECT_ROOT>/"
OUT = sys.argv[1]
INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
BLUE, ORANGE, TEAL = "#2a6fb0", "#d9822b", "#2a9d8f"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6,
                     "axes.axisbelow": True, "figure.dpi": 150, "savefig.dpi": 300})

def rho(a, b): return spearmanr(a, b)[0]

# ---------------- Figure 1: docking ----------------
d = pd.read_csv(BASE + "job4alternate ranking consensus/inputs/inputs_rederived.csv")
n, lp = d.n_heavy.values.astype(float), d.logP.values
y = d.bestZ.values
X = np.column_stack([np.ones_like(n), n, lp, n**2, lp**2, n*lp])
beta, *_ = np.linalg.lstsq(X, y, rcond=None)
pred = X @ beta; res = y - pred
r2 = 1 - res.var() / y.var()
raw = -d[["vina_4zloA", "vina_4zjiA", "vina_4zjiD", "vina_4zjjA"]].min(axis=1).values  # better = higher
cl_ids = pd.read_csv(BASE + "job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv", low_memory=False)
cl_ids = set(cl_ids.loc[cl_ids.rank_consensus_clean_V3.notna(), "ligand_id"])
m = d.ligand_id.isin(cl_ids).values
print("clean n =", m.sum())
r_raw, r_res, r_z = rho(raw[m], n[m]), rho(-res[m], n[m]), rho(-y[m], n[m])
r_raw_all, r_res_all = rho(raw, n), rho(-res, n)
print(f"all-library rho raw={r_raw_all:.3f} resid={r_res_all:.3f}")
r_res_lp, r_raw_lp = rho(-res[m], lp[m]), rho(raw[m], lp[m])
print(f"DOCK N={len(d)} R2={r2:.4f} rho(rawVina,HA)={r_raw:.3f} rho(-bestZ,HA)={r_z:.3f} "
      f"rho(-resid,HA)={r_res:.3f} rho(raw,logP)={r_raw_lp:.3f} rho(-resid,logP)={r_res_lp:.3f}")
print("check vs stored residual: max|diff| =", np.abs(res - d.bestZ_sizecorrected_unrounded.values).max())

import os
D1, D2 = OUT + "/consensus_scoring", OUT + "/mmgbsa"
os.makedirs(D1, exist_ok=True); os.makedirs(D2, exist_ok=True)
def new(w=4.2, h=3.6):
    f, a = plt.subplots(figsize=(w, h), constrained_layout=True); return f, a
def save(f, folder, name):
    f.savefig(f"{folder}/{name}.png"); f.savefig(f"{folder}/{name}.pdf"); plt.close(f)
kw = dict(s=5, alpha=.25, lw=0, rasterized=True)
def note(a, t): a.text(.04, .96, t, transform=a.transAxes, va="top", fontsize=9.5)

f, a = new(); a.scatter(n[m], raw[m], color=BLUE, **kw)
a.set(xlabel="Heavy atoms", ylabel="Best Vina score (−kcal/mol)")
note(a, f"Spearman ρ = {r_raw:.2f}\nn = {m.sum():,}"); save(f, D1, "Fig1_raw_vina_vs_heavy_atoms")

f, a = new(); a.scatter(pred, y, color=BLUE, **kw)
lo, hi = min(pred.min(), y.min()), max(pred.max(), y.max())
a.plot([lo, hi], [lo, hi], color=INK, lw=1)
a.set(xlabel="Predicted best Z (heavy atoms, logP)", ylabel="Observed best Z")
note(a, f"R² = {r2:.3f}\nn = {len(d):,}"); save(f, D1, "Fig2_size_logP_model_fit")

f, a = new(); a.scatter(n[m], -res[m], color=TEAL, **kw); a.axhline(0, color=INK, lw=1)
a.set(xlabel="Heavy atoms", ylabel="Residual score (−Z)")
note(a, f"Spearman ρ = {r_res:.2f}\nn = {m.sum():,}"); save(f, D1, "Fig3_residual_vs_heavy_atoms")

# ---------------- Figure 2: MM-GBSA ----------------
g = pd.read_csv(BASE + "job4alternate ranking consensus V3 mmgbsa/mmgbsa/gbsa_per_pose.csv")
fit = pd.read_csv(BASE + "job4alternate ranking consensus V3 mmgbsa/mmgbsa/gbsa_model_fit.csv")
g = g[(g.pose_in_pocket == "Yes") & (g.cohort == "A_top1000_clean")].copy()
print("GBSA in-pocket poses:", len(g), "fit n sum:", fit.poses_fitted.sum())
recs = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]
rows = []
for r in recs:
    s = g[g.receptor == r]
    Xg = np.column_stack([np.ones(len(s)), s.n_heavy_atoms, s.logP,
                          (s.net_charge == -1).astype(float), (s.net_charge == 1).astype(float)])
    yg = s.dG_igb2.values
    b, *_ = np.linalg.lstsq(Xg, yg, rcond=None)
    rs = yg - Xg @ b
    r2g = 1 - rs.var() / yg.var()
    rows.append((r, len(s), r2g, rho(-yg, s.n_heavy_atoms), rho(-rs, s.n_heavy_atoms),
                 rho(-rs, s.logP), rho(-yg, s.logP)))
    g.loc[s.index, "resid"] = rs
    print(f"GBSA {r}: n={len(s)} R2={r2g:.3f} (stored {fit.set_index('receptor').r2[r]:.3f}) "
          f"rho(-dG,HA)={rows[-1][3]:.2f} rho(-resid,HA)={rows[-1][4]:.2f} "
          f"rho(-dG,logP)={rows[-1][6]:.2f} rho(-resid,logP)={rows[-1][5]:.2f}")


cc = {-1: ORANGE, 0: BLUE, 1: TEAL}
cl = {-1: "net charge −1", 0: "neutral", 1: "net charge +1"}
s0 = g[g.receptor == "4zloA"]
f, a = new()
for c in (0, -1, 1):
    t = s0[s0.net_charge == c]
    a.scatter(t.n_heavy_atoms, -t.dG_igb2, s=8, alpha=.5, lw=0, color=cc[c], label=f"{cl[c]} (n = {len(t)})")
a.set(xlabel="Heavy atoms", ylabel="−ΔG_GB (kcal/mol)")
a.legend(frameon=False, fontsize=7.5, loc="lower right"); note(a, f"4zloA\nSpearman ρ = {rows[0][3]:.2f}")
save(f, D2, "Fig1_raw_dG_vs_heavy_atoms_4zloA")

f, a = new()
for c in (0, -1, 1):
    t = s0[s0.net_charge == c]; a.scatter(t.n_heavy_atoms, -t.resid, s=8, alpha=.5, lw=0, color=cc[c], label=f"{cl[c]}")
a.axhline(0, color=INK, lw=1); a.set(xlabel="Heavy atoms", ylabel="Residual (−kcal/mol)")
a.legend(frameon=False, fontsize=7.5, loc="lower right"); note(a, f"4zloA\nSpearman ρ = {rows[0][4]:.2f}")
save(f, D2, "Fig2_residual_vs_heavy_atoms_4zloA")

f, a = new(); x = np.arange(4)
a.bar(x, [r[2] for r in rows], width=.55, color=BLUE)
for i, r in enumerate(rows): a.text(i, r[2] + .01, f"{r[2]:.2f}", ha="center", fontsize=9)
a.set_xticks(x, recs); a.set_ylim(0, .6); a.set(ylabel="R² (heavy atoms, logP, charge class)")
a.grid(axis="x", visible=False); note(a, f"n = {len(g):,} complexes"); a.texts[-1].set_x(.04)
save(f, D2, "Fig3_R2_per_receptor")

def box(a, key, neg=True):
    pos, data, cols = [], [], []; k = 0
    for r in recs:
        t = g[g.receptor == r]
        for c in (-1, 0, 1):
            v = t[t.net_charge == c][key].values; data.append(-v); pos.append(k); cols.append(cc[c]); k += 1
        k += .6
    bp = a.boxplot(data, positions=pos, widths=.8, patch_artist=True, showfliers=False,
                   medianprops=dict(color=INK, lw=1), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
    for p, c in zip(bp["boxes"], cols): p.set(facecolor=c, alpha=.75, edgecolor=MUTED)
    a.set_xticks([np.mean(pos[i*3:i*3+3]) for i in range(4)], recs); a.grid(axis="x", visible=False)
    from matplotlib.patches import Patch
    a.legend(handles=[Patch(facecolor=cc[c], alpha=.75, label=cl[c]) for c in (-1, 0, 1)], frameon=False,
             fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(.5, 1.12))
f, a = new(6.2, 3.6); box(a, "dG_igb2"); a.set(ylabel="−ΔG_GB (kcal/mol)"); save(f, D2, "Fig4_raw_dG_by_charge_class")
f, a = new(6.2, 3.6); box(a, "resid"); a.axhline(0, color=INK, lw=1); a.set(ylabel="Residual (−kcal/mol)")
save(f, D2, "Fig5_residual_by_charge_class")

for c in (-1, 0, 1):
    print("class", c, "median -dG raw:", round(float(np.median(-g[g.net_charge == c].dG_igb2)), 1),
          "median resid:", round(float(np.median(-g[g.net_charge == c].resid)), 2), "n", int((g.net_charge == c).sum()))
