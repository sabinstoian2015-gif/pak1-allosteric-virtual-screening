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

fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4), constrained_layout=True)
kw = dict(s=4, alpha=.25, lw=0, rasterized=True)
ax[0].scatter(n[m], raw[m], color=BLUE, **kw)
ax[0].set(xlabel="Heavy atoms", ylabel="Best Vina score (−kcal/mol)")
ax[0].set_title(f"a  Raw score tracks size\nSpearman ρ = {r_raw:.2f} (n = {m.sum():,} clean)", loc="left", fontsize=9.5)
ax[1].scatter(pred, y, color=BLUE, **kw)
lo, hi = min(pred.min(), y.min()), max(pred.max(), y.max())
ax[1].plot([lo, hi], [lo, hi], color=INK, lw=1)
ax[1].set(xlabel="Predicted best Z (size + logP polynomial)", ylabel="Observed best Z")
ax[1].set_title(f"b  Size/logP model explains the trend\nR² = {r2:.3f} (n = {len(d):,}, full library)", loc="left", fontsize=9.5)
ax[2].scatter(n[m], -res[m], color=TEAL, **kw)
ax[2].axhline(0, color=INK, lw=1)
ax[2].set(xlabel="Heavy atoms", ylabel="Residual score (−Z)")
ax[2].set_title(f"c  Residual is size-independent\nSpearman ρ = {r_res:.2f} (n = {m.sum():,} clean)", loc="left", fontsize=9.5)
fig.savefig(OUT + "/Fig1_docking_size_correction.png"); fig.savefig(OUT + "/Fig1_docking_size_correction.pdf")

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
fig = plt.figure(figsize=(10.5, 6.6), constrained_layout=True)
gs = fig.add_gridspec(2, 3)
a0, a1, a2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
# a: raw dG vs HA (pooled across receptors, 4zloA to keep one receptor per plot)
s = g[g.receptor == "4zloA"]
for c in (0, -1, 1):
    t = s[s.net_charge == c]
    a0.scatter(t.n_heavy_atoms, -t.dG_igb2, s=7, alpha=.5, lw=0, color=cc[c], label=f"{cl[c]} (n={len(t)})")
a0.set(xlabel="Heavy atoms", ylabel="−ΔG_GB (kcal/mol)")
a0.set_title(f"a  Raw MM-GBSA, 4zloA\nρ(size) = {rows[0][3]:.2f}", loc="left", fontsize=9.5)
a0.legend(frameon=False, fontsize=7.5, loc="upper left")
for c in (0, -1, 1):
    t = s[s.net_charge == c]
    a1.scatter(t.n_heavy_atoms, -t.resid, s=7, alpha=.5, lw=0, color=cc[c])
a1.axhline(0, color=INK, lw=1)
a1.set(xlabel="Heavy atoms", ylabel="Residual (−kcal/mol)")
a1.set_title(f"b  After size/logP/charge correction\nρ(size) = {rows[0][4]:.2f}", loc="left", fontsize=9.5)
# c: R2 per receptor
x = np.arange(4)
a2.bar(x, [r[2] for r in rows], width=.55, color=BLUE)
for i, r in enumerate(rows): a2.text(i, r[2] + .01, f"{r[2]:.2f}", ha="center", fontsize=8.5)
a2.set_xticks(x, recs); a2.set_ylim(0, .6)
a2.set(ylabel="R² of size + logP + charge model")
a2.set_title(f"c  Variance removed per receptor\n(n = {len(g):,} complexes)", loc="left", fontsize=9.5)
a2.grid(axis="x", visible=False)
# d: charge class offsets before/after (pooled receptors, per-receptor z-centred)
bx = fig.add_subplot(gs[1, 0:2])
pos, data, cols, labs = [], [], [], []
k = 0
for r in recs:
    t = g[g.receptor == r]
    for c in (-1, 0, 1):
        u = t[t.net_charge == c]
        data.append(-u.dG_igb2.values); pos.append(k); cols.append(cc[c]); k += 1
    k += .6
bp = bx.boxplot(data, positions=pos, widths=.8, patch_artist=True, showfliers=False,
                medianprops=dict(color=INK, lw=1), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
for p, c in zip(bp["boxes"], cols): p.set(facecolor=c, alpha=.75, edgecolor=MUTED)
bx.set_xticks([np.mean(pos[i*3:i*3+3]) for i in range(4)], recs)
bx.set(ylabel="−ΔG_GB raw (kcal/mol)")
bx.set_title("d  Raw energies differ by charge class (colours as in a)", loc="left", fontsize=9.5)
bx.grid(axis="x", visible=False)
ex = fig.add_subplot(gs[1, 2])
data2, pos2, cols2 = [], [], []
k = 0
for r in recs:
    t = g[g.receptor == r]
    for c in (-1, 0, 1):
        data2.append(-t[t.net_charge == c].resid.values); pos2.append(k); cols2.append(cc[c]); k += 1
    k += .6
bp = ex.boxplot(data2, positions=pos2, widths=.8, patch_artist=True, showfliers=False,
                medianprops=dict(color=INK, lw=1), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
for p, c in zip(bp["boxes"], cols2): p.set(facecolor=c, alpha=.75, edgecolor=MUTED)
ex.axhline(0, color=INK, lw=1)
ex.set_xticks([np.mean(pos2[i*3:i*3+3]) for i in range(4)], [r[:4] + "\n" + r[4:] for r in recs], fontsize=7.5)
ex.set(ylabel="Residual (−kcal/mol)")
ex.set_title("e  Offsets removed", loc="left", fontsize=9.5)
ex.grid(axis="x", visible=False)
fig.savefig(OUT + "/Fig2_mmgbsa_residualisation.png"); fig.savefig(OUT + "/Fig2_mmgbsa_residualisation.pdf")
for c in (-1, 0, 1):
    print("class", c, "median -dG raw:", round(float(np.median(-g[g.net_charge == c].dG_igb2)), 1),
          "median resid:", round(float(np.median(-g[g.net_charge == c].resid)), 2), "n", int((g.net_charge == c).sum()))
