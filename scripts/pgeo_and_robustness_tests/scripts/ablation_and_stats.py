"""Ablation, redundancy, stability and benchmark statistics for the PAK1 V3 consensus.

Reads only existing files; writes new tables to OUT (argv[1]).  numpy, pandas, scipy.
Everything is computed from the V3 table columns (p_dock, p_cont, p_geo, p_gbsa) and the
existing six-binder tables.  No docking is run.
"""
import sys, re, itertools, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr, beta, rankdata, mannwhitneyu

OUT = sys.argv[1]
B = "<PROJECT_ROOT>/"
V3 = B + "job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv"
KB = B + "job4alternate ranking consensus V2 protonation/reference/known_binders_would_rank.csv"
CI = B + "job4alternate ranking consensus/reference/conformer_input_ranks.csv"
CTRL = B + "job4alternate ranking consensus V3 mmgbsa/mmgbsa/controls_six_binders.csv"
XD = B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/crossdock_log.txt"
rng = np.random.default_rng(20261102)
log = []
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); log.append(s)

d = pd.read_csv(V3, low_memory=False)
t = d[d.tier.str.startswith("1")].copy().reset_index(drop=True)          # 5,011 clean
s = d[d.gbsa_status == "scored"].copy().reset_index(drop=True)            # 1,000 with MM-GBSA
AX = ["p_dock", "p_cont", "p_geo", "p_gbsa"]
say(f"tier-1 n={len(t)}  scored n={len(s)}  scored all tier-1: {s.tier.str.startswith('1').all()}")

def order(df, score, tb):
    cols = [score] + tb + ["ligand_id"]
    return df.sort_values(cols, ascending=[False] * (1 + len(tb)) + [True])

def top_ids(df, score, tb, n=200):
    return list(order(df, score, tb).head(n).ligand_id)

# ---- reproduce the V3 top 200 exactly
s["m4"] = s[AX].min(axis=1)
base = top_ids(s, "m4", ["p_geo", "p_cont", "p_dock", "p_gbsa"])
ref = list(s.sort_values("rank_V3").head(200).ligand_id)
say("V3 top 200 reproduced from min(4 axes) + pipeline tie-break:", set(base) == set(ref), "(identical order:", base == ref, ")")
base_set = set(base)

# ---------------------------------------------------------------- A. axis geometry
rows = []
for a in ["p_dock", "p_cont", "p_geo"]:
    rows.append(dict(set="tier1 (5011)", axis=a, mean=t[a].mean(), sd=t[a].std(), min=t[a].min(), max=t[a].max(), distinct=t[a].nunique()))
for a in AX:
    rows.append(dict(set="scored (1000)", axis=a, mean=s[a].mean(), sd=s[a].std(), min=s[a].min(), max=s[a].max(), distinct=s[a].nunique()))
geo = pd.DataFrame(rows).round(3)
geo.to_csv(OUT + "/stats_A_axis_geometry.csv", index=False)
say("\nA. AXIS GEOMETRY\n" + geo.to_string(index=False))

# limiting axis in V3 top 200 vs what exchangeable axes would give
top = s[s.ligand_id.isin(base_set)]
lim = top[AX].idxmin(axis=1).value_counts()
say("limiting axis in V3 top 200:", lim.to_dict())
# permutation null: shuffle the axis labels independently within each compound (axes exchangeable)
shares = []
vals = s[AX].values
for _ in range(2000):
    v = vals.copy()
    for i in range(v.shape[0]):
        rng.shuffle(v[i])
    sc = v.min(axis=1)
    idx = np.argsort(-sc, kind="stable")[:200]
    shares.append(np.bincount(np.argmin(v[idx], axis=1), minlength=4))
    if _ >= 199:
        break
shares = np.array(shares).mean(axis=0)
say("expected limiting counts if the 4 axes were exchangeable (200 perms of column labels per compound):", dict(zip(AX, shares.round(1))))

# ---------------------------------------------------------------- B. ablations inside the scored set
def spearman_all(x, y):
    return spearmanr(x, y)[0]
def mk_variants(df, tgeo_balanced):
    V = {}
    V["V3 full: min(dock,cont,geo,gbsa)"] = (df[AX].min(axis=1), ["p_geo", "p_cont", "p_dock", "p_gbsa"])
    V["drop gbsa (= V2: min(dock,cont,geo))"] = (df[["p_dock", "p_cont", "p_geo"]].min(axis=1), ["p_geo", "p_cont", "p_dock"])
    V["drop geo: min(dock,cont,gbsa)"] = (df[["p_dock", "p_cont", "p_gbsa"]].min(axis=1), ["p_cont", "p_dock", "p_gbsa"])
    V["drop cont: min(dock,geo,gbsa)"] = (df[["p_dock", "p_geo", "p_gbsa"]].min(axis=1), ["p_geo", "p_dock", "p_gbsa"])
    V["drop dock: min(cont,geo,gbsa)"] = (df[["p_cont", "p_geo", "p_gbsa"]].min(axis=1), ["p_geo", "p_cont", "p_gbsa"])
    V["docking + PLIP only: min(dock,cont)"] = (df[["p_dock", "p_cont"]].min(axis=1), ["p_dock", "p_cont"])
    V["docking + PLIP + gbsa: min(dock,cont,gbsa)"] = V["drop geo: min(dock,cont,gbsa)"]
    V["docking only"] = (df["p_dock"], ["p_cont"])
    V["PLIP contacts only"] = (df["p_cont"], ["p_dock"])
    V["Pgeo only"] = (df["p_geo"], ["p_cont", "p_dock"])
    V["MM-GBSA only"] = (df["p_gbsa"], ["p_dock"])
    V["mean of the 4 axes"] = (df[AX].mean(axis=1), ["p_geo", "p_cont", "p_dock", "p_gbsa"])
    V["geometric mean of the 4 axes"] = (np.exp(np.log(df[AX]).mean(axis=1)), ["p_geo", "p_cont", "p_dock", "p_gbsa"])
    g2 = df.copy(); g2["p_geo"] = tgeo_balanced
    V["min4 with Pgeo re-percentiled (uniform) [pre-declared 'balanced']"] = (g2[AX].min(axis=1), ["p_geo", "p_cont", "p_dock", "p_gbsa"], g2)
    return V

# Pgeo re-percentiled on the whole clean pool, then looked up for the scored compounds
t["p_geo_bal"] = t.p_geo.rank(pct=True, method="average")
s = s.merge(t[["ligand_id", "p_geo_bal"]], on="ligand_id", how="left")
V = mk_variants(s, s.p_geo_bal)
base_score = s["m4"]
rows = []
for name, tup in V.items():
    sc, tb = tup[0], tup[1]
    df = tup[2] if len(tup) > 2 else s
    tmp = df.copy(); tmp["_sc"] = sc.values
    ids = set(top_ids(tmp, "_sc", tb))
    cols = [c for c in AX if c in name.replace("p_", "")] or None
    ranks_v = rankdata(-sc.values, method="average")
    rho = spearman_all(ranks_v, rankdata(-base_score.values, method="average"))
    lim_n = ""
    rows.append(dict(variant=name, top200_shared_with_V3=len(ids & base_set), chance_expected=round(200 * 200 / len(s), 1),
                     spearman_over_1000_with_V3=round(rho, 3), ties_at_200th=int((sc.round(12) == sc.sort_values(ascending=False).round(12).iloc[199]).sum())))
abl = pd.DataFrame(rows)
abl.to_csv(OUT + "/stats_B_ablation_scored1000.csv", index=False)
say("\nB. ABLATION inside the 1,000 scored compounds (top 200 of 1,000)\n" + abl.to_string(index=False))

# limiting axis under 'balanced'
g2 = s.copy(); g2["p_geo"] = g2.p_geo_bal
b_ids = top_ids(g2.assign(_sc=g2[AX].min(axis=1)), "_sc", ["p_geo", "p_cont", "p_dock", "p_gbsa"])
lim_b = g2[g2.ligand_id.isin(b_ids)][AX].idxmin(axis=1).value_counts().to_dict()
say("limiting axis in the 'balanced' top 200:", lim_b)

# ---------------------------------------------------------------- C. docking+PLIP baseline over all 5,011 clean compounds
t["m_dp"] = t[["p_dock", "p_cont"]].min(axis=1)
dp = order(t, "m_dp", ["p_dock", "p_cont"]).reset_index(drop=True)
dp["rank_dp"] = np.arange(1, len(dp) + 1)
t2 = t.merge(dp[["ligand_id", "rank_dp"]], on="ligand_id")
v3top = t2[t2.ligand_id.isin(base_set)]
say("\nC. DOCKING+PLIP-ONLY BASELINE over all 5,011 clean compounds (min(Pdock,Pcont); 17 distinct Pcont values)")
for n in (200, 500, 1000):
    k = int((v3top.rank_dp <= n).sum())
    say(f"  V3 top-200 members that are inside the docking+PLIP top {n}: {k}/200   (chance {200*n/len(t):.1f})")
say("  median docking+PLIP rank of the V3 top 200:", int(v3top.rank_dp.median()), " (pool median", len(t) // 2, ")")
say("  Spearman(V3 p_cons_V3 rank, docking+PLIP rank) over the 1,000 scored:", round(spearman_all(rankdata(-s.m4), rankdata(s.merge(t2[['ligand_id','m_dp']], on='ligand_id').m_dp * -1)), 3))
dpk = {"p_dock": "Pdock", "p_cont": "Pcont", "p_geo": "Pgeo"}
for n in (200,):
    topn = set(dp.head(n).ligand_id)
    v2 = set(t.assign(_m=t[["p_dock", "p_cont", "p_geo"]].min(axis=1)).pipe(lambda x: order(x, "_m", ["p_geo", "p_cont", "p_dock"])).head(n).ligand_id)
    say(f"  top {n}: docking+PLIP vs V2 (3-axis) share {len(topn & v2)}; docking+PLIP vs V3 share {len(topn & base_set)}; V2 vs V3 share {len(v2 & base_set)}")

# ---------------------------------------------------------------- D. size dependence
rows = []
for nm, df in [("tier1", t), ("scored1000", s)]:
    for a in AX + ["p_cons_V3"]:
        if a == "p_gbsa" and nm == "tier1":
            continue
        for c in ["n_heavy_atoms", "logP", "mw"]:
            x = df[[a, c]].dropna()
            rows.append(dict(set=nm, axis=a, vs=c, spearman=round(spearmanr(x[a], x[c])[0], 3)))
sz = pd.DataFrame(rows)
sz.to_csv(OUT + "/stats_D_size_dependence.csv", index=False)
say("\nD. SIZE DEPENDENCE (Spearman)\n" + sz.pivot_table(index=["set", "axis"], columns="vs", values="spearman").to_string())
say("  medians: heavy atoms V3 top 200 =", float(top.n_heavy_atoms.median()), " scored =", float(s.n_heavy_atoms.median()), " tier1 =", float(t.n_heavy_atoms.median()))

# ---------------------------------------------------------------- E. aggregation-rule robustness (robust core)
X = s[AX].values
def pmean(X, w, p):
    if abs(p) < 1e-9:
        return np.exp((np.log(X) * w).sum(axis=1))
    return ((X ** p) * w).sum(axis=1) ** (1.0 / p)
POW = [-8, -4, -2, -1, 0, 1]
nsch = 3000
cnt200 = np.zeros(len(s)); cnt50 = np.zeros(len(s)); cnt15 = np.zeros(len(s))
dropgeo_cnt = np.zeros(len(s))
for i in range(nsch):
    w = rng.dirichlet(np.ones(4)); p = POW[i % len(POW)]
    sc = pmean(X, w, p)
    o = np.argsort(-sc, kind="stable")
    cnt200[o[:200]] += 1; cnt50[o[:50]] += 1; cnt15[o[:15]] += 1
f200 = cnt200 / nsch; f50 = cnt50 / nsch; f15 = cnt15 / nsch
s["frac_top200_aggsweep"] = f200; s["frac_top50_aggsweep"] = f50; s["frac_top15_aggsweep"] = f15
inb = s.ligand_id.isin(base_set).values
say("\nE. AGGREGATION-RULE SWEEP: 3000 schemes = power mean (p in -8,-4,-2,-1,0,1) x Dirichlet(1,1,1,1) axis weights, scored 1000")
for th in (0.9, 0.75, 0.5, 0.25):
    say(f"  V3 top-200 members inside the top 200 in >= {int(th*100)}% of schemes: {int((f200[inb] >= th).sum())}/200")
say(f"  compounds outside the V3 top 200 that are inside the top 200 in >= 50% of schemes: {int(((f200 >= 0.5) & ~inb).sum())}")
say(f"  compounds inside the top 200 in >= 50% of schemes (any): {int((f200 >= 0.5).sum())}")
# equal weights, each exponent
eq = {}
for p in POW:
    sc = pmean(X, np.ones(4) / 4, p); o = np.argsort(-sc, kind="stable")[:200]
    eq[p] = len(set(s.ligand_id.iloc[o]) & base_set)
say("  equal weights, power mean p -> shared with V3 top 200:", eq)
topc = s.sort_values("rank_V3").head(30)[["rank_V3", "ligand_id", "weakest_axis_V3", "frac_top200_aggsweep", "frac_top50_aggsweep", "n_gbsa_variants_top200", "n_heavy_atoms"]]
topc.round(3).to_csv(OUT + "/stats_E_top30_robustness.csv", index=False)
say(topc.round(3).head(15).to_string(index=False))
s[["rank_V3", "ligand_id", "frac_top200_aggsweep", "frac_top50_aggsweep", "frac_top15_aggsweep"]].round(4).sort_values("rank_V3").to_csv(OUT + "/stats_E_aggregation_sweep_per_compound.csv", index=False)
core = s[inb & (f200 >= 0.75)].sort_values("rank_V3")
core[["rank_V3", "ligand_id", "frac_top200_aggsweep", "n_gbsa_variants_top200", "adpglo_verdict", "aggregator_risk"]].to_csv(OUT + "/stats_E_robust_core.csv", index=False)

# ---------------------------------------------------------------- F. six known binders
def exact_perm_p(x, y):
    r0 = spearmanr(x, y)[0]
    n = len(x); hits = 0; tot = 0
    for perm in itertools.permutations(range(n)):
        tot += 1
        if abs(spearmanr(x, np.array(y)[list(perm)])[0]) >= abs(r0) - 1e-12:
            hits += 1
    return r0, hits / tot
kb = pd.read_csv(KB); ci = pd.read_csv(CI); ctrl = pd.read_csv(CTRL)
kb["pIC50"] = 9 - np.log10(kb.ic50_nM)
mid = lambda sr: sr.map(lambda z: np.mean([float(q) for q in z.split("-")]))
six = kb[["ligand", "ic50_nM", "pIC50", "n_heavy"]].copy()
six["consensus_rank_clean_central_crystalinput"] = kb.would_rank_consensus_clean_of_5012_central
for a in ["p_dock", "p_cont", "p_geo", "p_cons"]:
    six[a + "_mid_crystalinput"] = mid(kb[a + "_range"])
six = six.merge(ci[ci.input == "independent_conformer"][["ligand", "rank_bestZ_of_6997", "rank_bestZ_without_own_receptors"]].rename(
    columns={"rank_bestZ_of_6997": "dockZ_rank_independent", "rank_bestZ_without_own_receptors": "dockZ_rank_independent_noOwnRec"}), on="ligand")
six = six.merge(ci[ci.input == "crystal_derived_input"][["ligand", "rank_bestZ_of_6997", "rank_bestZ_without_own_receptors"]].rename(
    columns={"rank_bestZ_of_6997": "dockZ_rank_crystalinput", "rank_bestZ_without_own_receptors": "dockZ_rank_crystalinput_noOwnRec"}), on="ligand")
c2 = ctrl.copy(); c2["ligand"] = c2.ligand.str.replace("NVS_", "")
six = six.merge(c2[["ligand", "S_all_logP3.6", "S_noncognate_logP3.6", "p_within_all_logP3.6", "p_within_noncognate_logP3.6"]], on="ligand")
six.round(4).to_csv(OUT + "/stats_F_six_binders_table.csv", index=False)
say("\nF. SIX KNOWN BINDERS (n = 6; c1 12 uM ... c3 5.2 nM)")
say(six[["ligand", "ic50_nM", "n_heavy", "consensus_rank_clean_central_crystalinput", "dockZ_rank_independent", "dockZ_rank_independent_noOwnRec"]].to_string(index=False))
y = six.pIC50.values
cands = {
    "heavy atoms (size alone)": six.n_heavy.values,
    "consensus (V2, crystal-derived input; -rank)": -six.consensus_rank_clean_central_crystalinput.values,
    "Pdock (crystal input; range mid)": six.p_dock_mid_crystalinput.values,
    "Pcont (crystal input; range mid)": six.p_cont_mid_crystalinput.values,
    "Pgeo (crystal input; range mid)": six.p_geo_mid_crystalinput.values,
    "docking Z rank, independent conformers (-rank)": -six.dockZ_rank_independent.values,
    "docking Z rank, independent, own receptors excluded (-rank)": -six.dockZ_rank_independent_noOwnRec.values,
    "docking Z rank, crystal input (-rank)": -six.dockZ_rank_crystalinput.values,
    "docking Z rank, crystal input, own receptors excluded (-rank)": -six.dockZ_rank_crystalinput_noOwnRec.values,
    "MM-GBSA S, all receptors": six["S_all_logP3.6"].values,
    "MM-GBSA S, own-series receptors excluded": six["S_noncognate_logP3.6"].values,
}
rows = []
for k, v in cands.items():
    r0, p = exact_perm_p(v, y)
    rows.append(dict(predictor=k, spearman_with_pIC50=round(r0, 2), exact_two_sided_p=round(p, 3)))
rr = pd.DataFrame(rows)
rr.to_csv(OUT + "/stats_F_six_binders_potency.csv", index=False)
say(rr.to_string(index=False))
# smallest |rho| that reaches p < 0.05 with n = 6 (exact, no ties, integer arithmetic: rho = 1 - 6*sum(d^2)/210)
from collections import Counter
cnt = Counter(sum((a - b) ** 2 for a, b in zip(range(6), pm)) for pm in itertools.permutations(range(6)))
cum = 0; one = {}; two = {}
for sd2 in sorted(cnt):
    rho_ = 1 - 6 * sd2 / 210
    if rho_ < 0: break
    cum += cnt[sd2]; one[round(rho_, 4)] = cum / 720; two[round(rho_, 4)] = min(1.0, 2 * cum / 720)
crit2 = min(r for r, p in two.items() if p < 0.05); crit1 = min(r for r, p in one.items() if p < 0.05)
say(f"  n=6, exact permutation: smallest |rho| with TWO-sided p<0.05 = {crit2} (p={two[crit2]:.3f}); with ONE-sided p<0.05 = {crit1} (p={one[crit1]:.3f}); two-sided p at {crit1} = {two[crit1]:.3f}")
# enrichment of the six among the library (library = presumed inactive)
def enrich(pos, N, nsim=400000):
    pos = np.array(pos, float); obs = pos.mean()
    sim = rng.integers(1, N + 1, size=(nsim, len(pos))).mean(axis=1)    # approx. with replacement; N large
    auc = 1 - (obs - (len(pos) + 1) / 2 * 0) / N
    return 1 - obs / N, float((sim <= obs).mean())
rows = []
for nm, col, N in [("docking Z, independent conformers", "dockZ_rank_independent", 6997),
                   ("docking Z, independent, own receptors excluded", "dockZ_rank_independent_noOwnRec", 6997),
                   ("docking Z, crystal-derived input", "dockZ_rank_crystalinput", 6997),
                   ("docking Z, crystal-derived, own receptors excluded", "dockZ_rank_crystalinput_noOwnRec", 6997),
                   ("V2 consensus (3 axes), crystal-derived input", "consensus_rank_clean_central_crystalinput", 5012)]:
    a, p = enrich(six[col].values, N)
    rows.append(dict(ranking=nm, positions=list(map(int, six[col].values)), AUC_approx=round(a, 2), one_sided_p_vs_random=round(p, 4)))
en = pd.DataFrame(rows)
en.to_csv(OUT + "/stats_F_six_binders_enrichment.csv", index=False)
say("\n  ENRICHMENT of the six among the library (AUC vs presumed-inactive library; mean-rank permutation p)\n" + en.to_string(index=False))
# size-matched check for the independent-conformer docking enrichment: library compounds of 24-33 heavy atoms
lib = d.copy()
mm = lib[(lib.n_heavy_atoms >= 24) & (lib.n_heavy_atoms <= 33)]
say(f"  library compounds with 24-33 heavy atoms (the six span 24-33): {len(mm)} of {len(lib)} ({100*len(mm)/len(lib):.0f}%); library median heavy atoms {lib.n_heavy_atoms.median():.0f}; six median {six.n_heavy.median():.1f}")

# ---------------------------------------------------------------- G. cross-docking validation numbers from the log
txt = open(XD).read()
blk = txt.split("TOP-RANKED POSE RMSD")[1].split("superposition quality")[0]
rm = {}
for line in blk.splitlines():
    m = re.match(r"^(4P\w|4O\w[^\d]*?)\s+(?:\(.*?\))?\s*(.*)$", line.strip())
for line in blk.splitlines():
    if re.match(r"^\s*4(PV|OQ|OR)", line):
        name = re.split(r"\s{2,}", line.strip())[0]
        nums = [float(x) for x in re.findall(r"(\d+\.\d+)\*?\s*\(\s*\d+\.\d+\)", line)]
        rm[name] = nums
say("\nG. CROSS-DOCKING (4 crystal-ligand inputs x 4 receptors, Vina exh 16): top-pose RMSD to own crystal pose")
own = {"4PV (cpd 1, 12000 nM)": 0, "4OQ chain B (cpd 11, 323 nM)": 1, "4OQ chain D (cpd 11, 323 nM)": 2, "4OR (cpd 2, 18 nM)": 3}
ok_self = ok_cross = n_cross = 0
for k, v in rm.items():
    j = own.get(k.strip())
    say(" ", k, v)
    if j is None: continue
    for i, x in enumerate(v):
        if i == j: ok_self += x <= 2
        else: n_cross += 1; ok_cross += x <= 2
cp = lambda k, n: (beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0, beta.ppf(0.975, k + 1, n - k) if k < n else 1.0)
say(f"  self-docking within 2 A: {ok_self}/4;  cross-docking within 2 A: {ok_cross}/{n_cross}  Clopper-Pearson 95% CI {cp(ok_cross, n_cross)[0]:.2f}-{cp(ok_cross, n_cross)[1]:.2f}")
open(OUT + "/stats_run_log.txt", "w").write("\n".join(log))
