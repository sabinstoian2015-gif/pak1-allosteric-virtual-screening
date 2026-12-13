"""Pgeo variants: does each part of Pgeo add information, and how do the rankings change?

Reads (never writes to) the V3 ranking table and the V2 'known binders' table.
Writes tables to ../results.  Python 3, numpy, pandas, scipy.

Pgeo as used in the paper (reproduced to 5e-13 from the table columns):
    Pgeo = mean of the average-rank Tier-1 percentiles of
           geo_mean_cons5  (core residues within 4 A)
           geo_in_pocket_nrec (receptors with pose centroid/coverage on the crystal ligand)
           geo_anchor_nrec (receptors with a Glu315 donor / basic amine anchor)
           pose_agree_2A   (largest subset of receptors whose poses agree within 2 A)
"""
import sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

BASE = "<PROJECT_ROOT>/"
V3 = BASE + "job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv"
KB = BASE + "job4alternate ranking consensus V2 protonation/reference/known_binders_would_rank.csv"
OUT = sys.argv[1]

d = pd.read_csv(V3, low_memory=False)
t = d[d.tier.str.startswith("1")].copy().reset_index(drop=True)
C4 = ["geo_mean_cons5", "geo_in_pocket_nrec", "geo_anchor_nrec", "pose_agree_2A"]
pct = lambda s: s.rank(pct=True, method="average")
for c in C4:
    t["pc_" + c] = pct(t[c])

# ---- sanity: reproduce Pgeo
t["pgeo_repro"] = t[["pc_" + c for c in C4]].mean(axis=1)
print("max |Pgeo - reproduced| =", float((t.pgeo_repro - t.p_geo).abs().max()))

# ---- how much does each component overlap with Pcontact / Pdock / the others?
rows = []
for c in C4:
    rows.append(dict(component=c, rho_with_Pgeo=spearmanr(t[c], t.p_geo)[0],
                     rho_with_Pcontact=spearmanr(t[c], t.p_cont)[0],
                     rho_with_Pdock=spearmanr(t[c], t.p_dock)[0],
                     n_distinct_values=t[c].nunique()))
pd.DataFrame(rows).round(3).to_csv(OUT + "/component_overlap.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))
print("component-component rho:\n", t[C4].corr(method="spearman").round(2))

# ---- variants
V = {
    "current_4terms": lambda x: x[C4].mean(axis=1),
    "current_reranked": lambda x: pct(x[C4].mean(axis=1)),
    "no_anchor_3terms": lambda x: x[["pc_geo_mean_cons5", "pc_geo_in_pocket_nrec", "pc_pose_agree_2A"]].mean(axis=1),
    "lean_pocket+agree": lambda x: x[["pc_geo_in_pocket_nrec", "pc_pose_agree_2A"]].mean(axis=1),
    "lean_pocket+agree_reranked": lambda x: pct(x[["pc_geo_in_pocket_nrec", "pc_pose_agree_2A"]].mean(axis=1)),
    "agreement_only": lambda x: x["pc_pose_agree_2A"],
}
V["current_4terms"] = lambda x: x[["pc_" + c for c in C4]].mean(axis=1)
cur_top = None
rows = []
for name, f in V.items():
    g = f(t)
    t["pg_" + name] = g
    m3 = pd.concat([t.p_dock, t.p_cont, g], axis=1).min(axis=1)
    order = pd.DataFrame({"m3": m3, "g": g, "c": t.p_cont, "d": t.p_dock, "i": t.index})
    top = order.sort_values(["m3", "g", "c", "d"], ascending=False).head(200)
    ids = set(t.loc[top.i, "ligand_id"])
    lim = pd.concat([t.p_dock, t.p_cont, g], axis=1).set_axis(["dock", "contacts", "geo"], axis=1).loc[top.i].idxmin(axis=1).value_counts()
    if cur_top is None:
        cur_top = ids
    rows.append(dict(variant=name, sd_of_axis=round(g.std(), 3), top200_shared_with_current=len(ids & cur_top),
                     limit_dock=int(lim.get("dock", 0)), limit_contacts=int(lim.get("contacts", 0)), limit_geo=int(lim.get("geo", 0)),
                     rho_with_current_Pgeo=round(spearmanr(g, t.p_geo)[0], 3)))
pd.DataFrame(rows).to_csv(OUT + "/library_variants_stage1_top200.csv", index=False)
print(pd.DataFrame(rows).to_string(index=False))

# ---- the six known binders (inputs derived from the crystal ligands -> optimistic, see README)
k = pd.read_csv(KB)
k["pIC50"] = 9 - np.log10(k.ic50_nM)
ref = {c: np.sort(t[c].values) for c in C4}
for c in C4:  # average-rank percentile the compound would have inside Tier 1 (plus itself)
    k["pc_" + c] = [(np.searchsorted(ref[c], v, "left") + (np.searchsorted(ref[c], v, "right") - np.searchsorted(ref[c], v, "left") + 1) / 2) / (len(ref[c]) + 1) for v in k[c]]
k["Pgeo_current"] = k[["pc_" + c for c in C4]].mean(axis=1)
k["Pgeo_no_anchor"] = k[["pc_geo_mean_cons5", "pc_geo_in_pocket_nrec", "pc_pose_agree_2A"]].mean(axis=1)
k["Pgeo_lean"] = k[["pc_geo_in_pocket_nrec", "pc_pose_agree_2A"]].mean(axis=1)
k["Pgeo_agreement_only"] = k["pc_pose_agree_2A"]
cols = ["ligand", "ic50_nM", "pIC50"] + C4 + ["Pgeo_current", "Pgeo_no_anchor", "Pgeo_lean", "Pgeo_agreement_only"]
k[cols].round(3).to_csv(OUT + "/six_binders_pgeo.csv", index=False)
print(k[cols].round(2).to_string(index=False))
res = []
for c in ["Pgeo_current", "Pgeo_no_anchor", "Pgeo_lean", "Pgeo_agreement_only"] + C4:
    x = k[c]
    r = spearmanr(x, k.pIC50)[0] if x.nunique() > 1 else np.nan
    res.append(dict(measure=c, spearman_with_pIC50_n6=round(r, 2)))
pd.DataFrame(res).to_csv(OUT + "/six_binders_spearman.csv", index=False)
print(pd.DataFrame(res).to_string(index=False))
