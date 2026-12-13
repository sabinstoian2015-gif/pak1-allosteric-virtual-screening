"""Claim-by-claim numeric audit of manuscript v5 against the data files.  Read-only.  python3 -P audit_numbers.py"""
import os, re, itertools
import numpy as np, pandas as pd
from scipy import stats
from lxml import etree

B = "<PROJECT_ROOT>/"
V3 = B + "job4alternate ranking consensus V3 mmgbsa/"
d = pd.read_csv(V3 + "ranking_consensus.csv", low_memory=False)
g = pd.read_csv(V3 + "mmgbsa/gbsa_per_pose.csv")
fit = pd.read_csv(V3 + "mmgbsa/gbsa_model_fit.csv")
R = []
def chk(label, claimed, found, ok=None):
    ok = (str(claimed) == str(found)) if ok is None else ok
    R.append((ok, label, claimed, found))
    print(("PASS " if ok else "FAIL ") + "%-62s claimed %-22s found %s" % (label, claimed, found))
close = lambda a, b, tol: abs(float(a) - float(b)) <= tol

print("=== A. library and tiers (Methods P007-P009)")
chk("compounds in library", 6996, len(d))
t = d.tier.astype(str)
chk("Tier 1", 5011, int(t.str.startswith("1").sum())); chk("Tier 2", 635, int(t.str.startswith("2").sum())); chk("Tier 3", 1350, int(t.str.startswith("3").sum()))
print("   exclusion_reason values:", d.exclusion_reason.fillna("-").value_counts().to_dict())
hr = int((d.adpglo_verdict == "HIGH_RISK").sum()); chk("HIGH_RISK (all 6,996)", 1113, hr)
mw5 = int((d.mw_gt_500.astype(str) == "Yes").sum()); chk("MW > 500", 252, mw5)
chg = d.net_charge_docked_state
print("   net_charge_docked_state distribution:", chg.value_counts().sort_index().to_dict())
print("   protonation flags: issue", d.protonation_issue.astype(str).value_counts().to_dict())
tier3 = d[t.str.startswith("3")]
chk("Tier 3 = HIGH_RISK or MW>500 or implausible charge (union)", 1350, len(tier3))
print("   in Tier 3: HIGH_RISK", int((tier3.adpglo_verdict == "HIGH_RISK").sum()), "| MW>500", int((tier3.mw_gt_500.astype(str) == "Yes").sum()))
print("   Tier-3 reasons:", tier3.exclusion_reason.fillna("-").value_counts().head(8).to_dict())

print("=== B. axis distributions in Tier 1 (P079, P134)")
t1 = d[t.str.startswith("1")]
chk("Pgeo min", 0.164, round(t1.p_geo.min(), 3)); chk("Pgeo max", 0.921, round(t1.p_geo.max(), 3)); chk("Pgeo median", 0.505, round(t1.p_geo.median(), 3))
chk("Pgeo SD (0.16)", 0.16, round(t1.p_geo.std(), 2)); chk("Pdock SD (0.29)", 0.29, round(t1.p_dock.std(), 2)); chk("Pcontact SD (0.29)", 0.29, round(t1.p_cont.std(), 2))
chk("Pcontact distinct values", 17, t1.p_cont.nunique())

print("=== C. limiting axes (P135, P136) and Pgbsa (P136, P093)")
s1 = d[d.rank_consensus_clean <= 200]
chk("Stage-1 top 200 rows", 200, len(s1)); print("   Stage-1 weakest_axis:", s1.weakest_axis.value_counts().to_dict())
s2 = d[d.rank_consensus_clean_V3 <= 200]
chk("Stage-2 top 200 rows", 200, len(s2)); print("   Stage-2 weakest_axis_V3:", s2.weakest_axis_V3.value_counts().to_dict())
sc = d[d.gbsa_status.astype(str).str.contains("scored|ok|yes", case=False, na=False)] if d.gbsa_status.notna().any() else d
print("   gbsa_status values:", d.gbsa_status.astype(str).value_counts().to_dict())
gs = d[d.p_gbsa.notna()]
chk("compounds with Pgbsa", 1000, len(gs)); chk("Pgbsa min", 0.5031, round(gs.p_gbsa.min(), 4)); chk("Pgbsa max", 1.0, round(gs.p_gbsa.max(), 4)); chk("Pgbsa median", 0.748, round(gs.p_gbsa.median(), 3))
chk("with >=2 in-pocket receptors", 983, int((gs.gbsa_n_receptors_used >= 2).sum())); chk("assigned the floor 0.5031", 17, int((gs.gbsa_n_receptors_used < 2).sum()))

print("=== D. MM-GBSA regression statistics (P092, P093, P131, P133, P320)")
el = g[(g.eligible == "Yes") & (g.cohort.astype(str).str.startswith("A"))]
chk("fitted in-pocket poses (main cohort)", 3591, len(el)); print("   cohorts:", g.cohort.value_counts().to_dict(), "| eligible by cohort:", g[g.eligible == "Yes"].cohort.value_counts().to_dict())
cls = el.net_charge.value_counts().to_dict(); chk("n by charge -1/0/+1", "116/3437/38", "%d/%d/%d" % (cls.get(-1, 0), cls.get(0, 0), cls.get(1, 0)))
med = el.assign(m=-el.dG_igb2).groupby("net_charge").m.median().round(1).to_dict()
chk("raw median -dG by class (-1/0/+1)", "27.3/34.4/36.9", "%.1f/%.1f/%.1f" % (med[-1], med[0], med[1]))
rho_raw, rho_res, r2s, ncl = {}, {}, {}, {}
for rc, sub in el.groupby("receptor"):
    rho_raw[rc] = stats.spearmanr(-sub.dG_igb2, sub.n_heavy_atoms)[0]; rho_res[rc] = stats.spearmanr(sub.z, sub.n_heavy_atoms)[0]
    ncl[rc] = sub.net_charge.value_counts().to_dict()
print("   per receptor raw rho(-dG, HA):", {k: round(v, 2) for k, v in rho_raw.items()}, "| residual rho(z, HA):", {k: round(v, 3) for k, v in rho_res.items()})
chk("raw rho range 0.50-0.66", "0.50-0.66", "%.2f-%.2f" % (min(rho_raw.values()), max(rho_raw.values())))
chk("raw rho on 4zloA", 0.50, round(rho_raw["4zloA"], 2)); chk("residual rho on 4zloA", 0.01, round(rho_res["4zloA"], 2)); chk("residual |rho| max <= 0.03", True, max(abs(v) for v in rho_res.values()) <= 0.0305)
print("   residual |rho| max = %.4f" % max(abs(v) for v in rho_res.values()))
chk("4zloA class counts neutral/-1/+1", "831/30/9", "%d/%d/%d" % (ncl["4zloA"].get(0, 0), ncl["4zloA"].get(-1, 0), ncl["4zloA"].get(1, 0)))
chk("R2 per receptor", "0.33,0.39,0.34,0.49", ",".join("%.2f" % fit.set_index("receptor").loc[r, "r2"] for r in ("4zloA", "4zjiA", "4zjiD", "4zjjA")))
# igb2 vs igb5
gl = g.groupby("ligand_id").agg(m2=("dG_igb2", "mean"), m5=("dG_igb5", "mean"), n5=("dG_igb5", lambda x: x.notna().sum()))
print("   compounds with igb5 on all four receptors:", int((gl.n5 == 4).sum()), "of", len(gl))
gl5 = gl[gl.n5 == 4]
chk("igb2 vs igb5 four-receptor means: Spearman", 0.95, round(stats.spearmanr(gl5.m2, gl5.m5)[0], 2))
print("   (per-complex Spearman igb2 vs igb5: %.3f ; mean shift igb5-igb2: %.2f)" % (stats.spearmanr(g.dG_igb2, g.dG_igb5, nan_policy="omit")[0], (g.dG_igb5 - g.dG_igb2).mean()))
top2 = set(gl5.m2.nsmallest(50).index); top5 = set(gl5.m5.nsmallest(50).index)
chk("top-50 shared igb2 vs igb5 (by 4-receptor mean)", 32, len(top2 & top5))
chk("compounds in the igb5 rerun", 1024, len(gl5))

print("=== E/F. top-15 table and narrative (Table 3, P315, P316, P322)")
t15 = d[d.rank_V3 <= 15].sort_values("rank_V3").reset_index(drop=True)
t15.to_pickle(os.path.join(os.environ.get('SCRATCH_DIR','scratch'),'audit_t15.pkl'))
chk("Pcons range", "0.771-0.831", "%.3f-%.3f" % (t15.p_cons_V3.min(), t15.p_cons_V3.max()))
chk("Vina range", "-8.93..-10.3", "%.2f..%.2f" % (t15.best_raw_vina.max(), t15.best_raw_vina.min()))
chk("dG mean4 range (all-4 means)", "-32.10..-43.11", "%.2f..%.2f" % (t15.gbsa_dG_mean4.max(), t15.gbsa_dG_mean4.min()))
npk = (t15[["gbsa_pocket_4zloA", "gbsa_pocket_4zjiA", "gbsa_pocket_4zjiD", "gbsa_pocket_4zjjA"]].astype(str) == "Yes").sum(1)
chk("in-pocket in 4 receptors: 14 of 15", 14, int((npk == 4).sum())); print("   K978-0113 pockets:", t15[t15.ligand_id == "K978-0113"][["gbsa_pocket_4zloA", "gbsa_pocket_4zjiA", "gbsa_pocket_4zjiD", "gbsa_pocket_4zjjA"]].values.tolist())
chk("plip mean8 range", "2.5-3.75", "%.2f-%.2f" % (t15.plip_contacts_mean8.min(), t15.plip_contacts_mean8.max()))
chk("plip key residues in best pose: 2 to 5", "2-5", "%d-%d" % (t15.plip_n_key_residues_pose.min(), t15.plip_n_key_residues_pose.max()))
kr = t15.plip_key_residues_pose.astype(str)
cnt = {r: int(kr.str.contains(r).sum()) for r in ("Lys299", "Glu315", "Met319", "Val328", "Met344", "Thr406", "Asp407", "Phe408")}
if not any(cnt.values()):
    cnt = {r: int(kr.str.contains(r[3:]).sum()) for r in ("Lys299", "Glu315", "Met319", "Val328", "Met344", "Thr406", "Asp407", "Phe408")}
print("   residue contact counts in the best-docked pose:", cnt, "| sample string:", kr.iloc[0])
chk("Asp407 12/15", 12, cnt["Asp407"]); chk("Lys299 8", 8, cnt["Lys299"]); chk("Met319 8", 8, cnt["Met319"]); chk("Val328 8", 8, cnt["Val328"]); chk("Glu315 6", 6, cnt["Glu315"]); chk("Met344 0", 0, cnt["Met344"]); chk("Thr406 0", 0, cnt["Thr406"])
chk("Glu315 H-bond/salt bridge (PLIP) 3", 3, int((t15.glu315_hbond_or_saltbridge_plip.astype(str) == "Yes").sum()))
chk("Lys299 contact (PLIP) 8", 8, int((t15.lys299_plip.astype(str) == "Yes").sum()))
chk("Glu315 donor within 3.6 A in >=1 receptor: 11", 11, int((t15.geo_anchor_nrec >= 1).sum()))
print("   done")
bad = [r for r in R if not r[0]]
print("\nSUMMARY: %d checks, %d FAIL" % (len(R), len(bad)))
for r in bad: print("   FAIL:", r[1], "| claimed", r[2], "| found", r[3])
