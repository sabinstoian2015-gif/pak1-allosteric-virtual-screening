"""B4. T07 - the six reference dibenzodiazepine inhibitors: preparation, docking, scores, and statistics (exact and asymptotic p-values)."""
import sys, itertools, math
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import spearmanr, norm
from common import *
from chk import Log
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
RDLogger.DisableLog('rdApp.*')
L = Log('b4'); TB = f'{OUT}/tables'
LAP = '<HOME>/rev/laptop/PROJECT_ROOT'
kb  = pd.read_csv(f'{V2}/reference/known_binders_would_rank.csv').set_index('ligand')
cir = pd.read_csv(f'{V2}/reference/conformer_input_ranks.csv')
ctl = pd.read_csv(f'{V3}/mmgbsa/controls_six_binders.csv')
st_b = pd.read_csv(f'{PV2}/novartis6_states_baseline.csv'); st_v = pd.read_csv(f'{PV2}/novartis6_states_v2.csv')
nds = pd.read_csv(f'{PV2}/nvs_redock/nvs_dock_scores.csv')
IC = {'c1':12000.0,'c5':900.0,'c11':323.0,'c13':190.0,'c2':18.0,'c3':5.2}
ctl['label'] = ctl.ligand.str.replace('NVS_','')
ctl = ctl.set_index('label')
PDBID = {'c1':'4PV (PDB 4ZLO, chain A)','c11':'4OQ (PDB 4ZJI)','c2':'4OR (PDB 4ZJJ)','c3':'no crystal structure in the set (analogue of 4OR)','c13':'no crystal structure in the set (analogue of 4OR)','c5':'no crystal structure in the set (analogue of 4OQ/4PV)'}
rows=[]
for lab in ['c3','c2','c13','c11','c5','c1']:
    k = kb.loc[lab]; c = ctl.loc[lab]
    cn = 'compound_'+lab[1:]
    b = st_b.set_index('ligand_id').loc[cn]; v = st_v.set_index('ligand_id').loc[cn]
    ind = cir[(cir.ligand==lab)&(cir.input=='independent_conformer')].iloc[0]; cry = cir[(cir.ligand==lab)&(cir.input=='crystal_derived_input')].iloc[0]
    rb = nds[(nds.ligand==cn)&(nds.set=='base')].set_index('receptor').top_score; rv = nds[(nds.ligand==cn)&(nds.set=='v2')].set_index('receptor').top_score
    d = dict(compound=lab, IC50_nM=IC[lab], pIC50=round(9-math.log10(IC[lab]),2), heavy_atoms=int(c.heavy_atoms), molecular_weight_Da=round(Descriptors.MolWt(Chem.MolFromSmiles(b.parent_smiles)),1), crystal_ligand=PDBID[lab], docking_input=k.what.split(';')[1].strip().replace('docking input = ','') if ';' in k.what else k.what,
             own_series_receptors=c.own_series_receptors.replace('4zloA','4ZLO-A').replace('4zjiA','4ZJI-B').replace('4zjiD','4ZJI-D').replace('4zjjA','4ZJJ-A'),
             parent_smiles=b.parent_smiles, state_baseline_smiles=b.final_smiles, state_baseline_charge=int(b.net_charge), state_V2_smiles=v.final_smiles, state_V2_charge=int(v.net_charge),
             V2_rule_changed_protomer=('Yes (rule 5: charge moved from the amidine imine N to the piperazine N)' if b.final_smiles!=v.final_smiles else 'No'),
             redock_max_abs_score_change_V2_vs_baseline_over_4_receptors=round(float((rv.reindex(RECS)-rb.reindex(RECS)).abs().max()),3),
             stage1_consensus_position_of_5012_central=int(k.would_rank_consensus_clean_of_5012_central), stage1_consensus_position_range=k.would_rank_consensus_clean_of_5012_range,
             limiting_axis_best_case=k.weakest_axis_best_case, P_dock_range=k.p_dock_range, P_contact_range=k.p_cont_range, P_geo_range=k.p_geo_range,
             docking_only_rank_of_6997_crystal_derived_input=int(cry.rank_bestZ_of_6997), docking_only_rank_crystal_input_without_own_receptors=int(cry.rank_bestZ_without_own_receptors),
             docking_only_rank_of_6997_independent_conformer=int(ind.rank_bestZ_of_6997), docking_only_rank_independent_without_own_receptors=int(ind.rank_bestZ_without_own_receptors),
             MMGBSA_dG_4ZLO_A=c.dG_4zloA, MMGBSA_dG_4ZJI_B=c.dG_4zjiA, MMGBSA_dG_4ZJI_D=c.dG_4zjiD, MMGBSA_dG_4ZJJ_A=c.dG_4zjjA, MMGBSA_mean_dG_4_receptors=c.dG_mean4,
             MMGBSA_S_all_receptors_logP3p6=c['S_all_logP3.6'], MMGBSA_within_class_percentile_all_logP3p6=c['p_within_all_logP3.6'], MMGBSA_S_without_own_series_receptors_logP3p6=c['S_noncognate_logP3.6'], MMGBSA_within_class_percentile_without_own_logP3p6=c['p_within_noncognate_logP3.6'],
             reference_compounds_in_charge_class=int(c.n_reference_same_charge))
    rows.append(d)
    # checks: mean dG equals mean of the four receptor energies; IC50 equals the controls file; Table A1 mean values
    L.add('T07', f'{lab} mean dG over four receptors equals the mean of the four listed energies', round(np.mean([c.dG_4zloA,c.dG_4zjiA,c.dG_4zjiD,c.dG_4zjjA]),2), round(c.dG_mean4,2), 'V3 controls_six_binders.csv', 'arithmetic mean', tol=0.011)
    _m = Chem.AddHs(Chem.MolFromSmiles(b.parent_smiles)); L.add('T07', f'{lab} molecular weight (RDKit MolWt) equals the sum of atomic masses of the explicit-hydrogen structure (Da)', round(Descriptors.MolWt(Chem.MolFromSmiles(b.parent_smiles)),1), round(sum(a.GetMass() for a in _m.GetAtoms()),1), 'parent_smiles', 'two routes: MolWt vs sum of atom masses', tol=0.15)
    L.add('T07', f'{lab} heavy-atom count of the parent structure equals the controls file', int(Chem.MolFromSmiles(b.parent_smiles).GetNumHeavyAtoms()), int(c.heavy_atoms), 'V3 controls_six_binders.csv', 'RDKit vs file', tol=0)
    L.add('T07', f'{lab} IC50 equals the controls file', IC[lab], float(c.ic50_nM), 'V3 controls_six_binders.csv', 'lookup', tol=1e-9)
    L.add('T07', f'{lab} IC50 equals the conformer/known-binder files', IC[lab], float(kb.at[lab,'ic50_nM']), 'V2 reference/known_binders_would_rank.csv', 'lookup', tol=1e-9)
T07a = pd.DataFrame(rows); T07a.to_csv(f'{TB}/T07a_six_reference_inhibitors.csv', index=False)
A1 = {'c3':-49.72,'c2':-50.18,'c13':-50.85,'c11':-48.90,'c5':-41.31,'c1':-44.37}   # manuscript Appendix Table A1
for lab,v in A1.items():
    L.ref('T07', f'{lab} mean dG equals manuscript Appendix Table A1', float(T07a.set_index('compound').loc[lab,'MMGBSA_mean_dG_4_receptors']), v, 'manuscript v13 Appendix Table A1', 'transcribed from the manuscript', tol=0.011)

# ---- T07b statistics
pic = np.array([9-math.log10(IC[l]) for l in ['c3','c2','c13','c11','c5','c1']])
dG  = np.array([ctl.loc[l,'dG_mean4'] for l in ['c3','c2','c13','c11','c5','c1']])
S_all = np.array([ctl.loc[l,'S_all_logP3.6'] for l in ['c3','c2','c13','c11','c5','c1']]); S_nc = np.array([ctl.loc[l,'S_noncognate_logP3.6'] for l in ['c3','c2','c13','c11','c5','c1']])
def exact_spearman_p(x, y):
    from scipy.stats import rankdata
    rx, ry = rankdata(x), rankdata(y); n=len(x)
    obs = abs(np.corrcoef(rx,ry)[0,1]); cnt = 0; tot = 0
    for perm in itertools.permutations(range(n)):
        r = abs(np.corrcoef(rx, ry[list(perm)])[0,1]); tot += 1; cnt += (r >= obs - 1e-12)
    return cnt/tot, tot
def exact_crit(n, alpha=0.05):
    """smallest |rho| whose exact two-sided permutation p is <= alpha, with integer arithmetic on the sum of squared rank differences (no float rounding)"""
    dmax = n*(n*n-1)//3
    counts = {}
    for perm in itertools.permutations(range(1,n+1)):
        d2 = sum((i+1-p)**2 for i,p in enumerate(perm)); counts[d2] = counts.get(d2,0)+1
    tot = math.factorial(n); best=None
    for d0 in sorted(counts):                       # d0 = largest sum of squared differences allowed on the positive side
        two_sided = sum(c for d,c in counts.items() if d <= d0 or d >= dmax-d0)/tot
        if two_sided <= alpha: best = (1-6*d0/(n*(n*n-1)), two_sided)
    return best
rows=[]
for name, x in (('-mean dG_GB over four receptors (manuscript Appendix A1)', -dG), ('S (size/logP/charge-corrected), all four receptors, logP 3.6', S_all), ('S, own-series receptors left out, logP 3.6', S_nc)):
    r, p_asym = spearmanr(x, pic); p_ex, nperm = exact_spearman_p(x, pic)
    rows.append(dict(predictor=name, n=6, spearman_rho=round(r,3), p_asymptotic_t_approximation_scipy=round(p_asym,3), p_exact_two_sided_permutation=round(p_ex,3), n_permutations=nperm))
thr, pthr = exact_crit(6)
T07b = pd.DataFrame(rows); T07b['smallest_|rho|_with_exact_two_sided_p<=0.05_at_n6'] = round(thr,3); T07b['exact_p_at_that_threshold'] = round(pthr,4)
# power: simulation, bivariate normal with Pearson r = 0.7, n = 6, exact threshold on Spearman
rng = np.random.default_rng(20261205); sims=40000; hit=0
for _ in range(sims):
    z = rng.multivariate_normal([0,0], [[1,0.7],[0.7,1]], size=6)
    rr = spearmanr(z[:,0], z[:,1])[0]; hit += abs(rr) >= thr - 1e-9
T07b['simulated_power_if_true_Pearson_r_is_0.7'] = round(hit/sims,3)
T07b.to_csv(f'{TB}/T07b_six_reference_potency_statistics.csv', index=False); print(T07b.to_string(index=False))
L.ref('T07b','rho for -dG_GB vs pIC50 (manuscript 0.714)', float(T07b.iloc[0].spearman_rho), 0.714, 'manuscript v13 Appendix A1', 'scipy spearmanr', tol=1e-3)
L.ref('T07b','asymptotic p (manuscript 0.111)', float(T07b.iloc[0].p_asymptotic_t_approximation_scipy), 0.111, 'manuscript v13 Appendix A1', 'scipy spearmanr p-value', tol=1e-3)
L.ref('T07b','exact two-sided permutation p (earlier session: 0.136)', float(T07b.iloc[0].p_exact_two_sided_permutation), 0.136, 'earlier verification', '720-permutation enumeration', tol=1e-3)
L.ref('T07b','S own-series-receptors-left-out rho (V3 README: 0.71)', float(T07b.iloc[2].spearman_rho), 0.714, 'V3 README Section 4', 'scipy spearmanr', tol=5e-3)
L.ref('T07b','S all receptors rho (V3 README: 0.43)', float(T07b.iloc[1].spearman_rho), 0.429, 'V3 README Section 4', 'scipy spearmanr', tol=5e-3)
L.ref('T07b','smallest significant |rho| at n=6 (V3 README: above 0.89 i.e. 0.886)', float(thr), 0.886, 'V3 README Section 4', 'exact enumeration', tol=2e-3)
# second route for the exact p: closed-form count of permutations by sum of squared rank differences
def p_by_d2(rho_obs, n=6):
    d2_obs = (1-rho_obs)*n*(n*n-1)/6
    cnt=0
    for perm in itertools.permutations(range(1,n+1)):
        d2 = sum((i+1-p)**2 for i,p in enumerate(perm)); r = 1-6*d2/(n*(n*n-1))
        cnt += abs(r) >= abs(rho_obs)-1e-12
    return cnt/math.factorial(n)
L.add('T07b','exact p, second route (sum of squared rank differences)', round(p_by_d2(float(T07b.iloc[0].spearman_rho)),3), float(T07b.iloc[0].p_exact_two_sided_permutation), 'recomputation', 'enumeration via d^2 formula vs correlation of permuted ranks', tol=1e-3)

# ---- T07c retrospective docking-axis enrichment of the six (independent conformers) with exact null and bootstrap CI
N = 6997
def auc_from_ranks(r): return 1 - (np.mean(r)-1)/(N-1)
def irwin_hall_cdf(x, n):
    return sum(((-1)**k)*math.comb(n,k)*max(x-k,0)**n for k in range(int(math.floor(x))+1))/math.factorial(n)
rows=[]
sets = {'docking Z (best of four receptors), independent conformers': cir[cir.input=='independent_conformer'].rank_bestZ_of_6997.to_numpy(float),
        'docking Z, independent conformers, own-series receptors left out': cir[cir.input=='independent_conformer'].rank_bestZ_without_own_receptors.to_numpy(float),
        'docking Z, crystal-derived input (optimistic)': cir[cir.input=='crystal_derived_input'].rank_bestZ_of_6997.to_numpy(float),
        'docking Z, crystal-derived input, own-series receptors left out': cir[cir.input=='crystal_derived_input'].rank_bestZ_without_own_receptors.to_numpy(float)}
rng = np.random.default_rng(20261205)
for nm, r in sets.items():
    a = auc_from_ranks(r)
    # one-sided p: P(mean of six uniform percentiles <= observed) = Irwin-Hall CDF of the sum
    u = (r-1)/(N-1); p_ih = irwin_hall_cdf(float(u.sum()), 6)
    mc = rng.random((400000,6)).sum(axis=1); p_mc = float((mc <= u.sum()).mean())
    boots = [auc_from_ranks(rng.choice(r, 6, replace=True)) for _ in range(20000)]
    lo, hi = np.percentile(boots,[2.5,97.5])
    rows.append(dict(ranking=nm, positions_of_6997=str([int(x) for x in r]), AUC=round(a,3), bootstrap_95CI_low=round(lo,2), bootstrap_95CI_high=round(hi,2), one_sided_p_exact_IrwinHall=f'{p_ih:.4f}', one_sided_p_MonteCarlo=f'{p_mc:.4f}', note=('optimistic: input conformers derived from the crystal ligands' if 'crystal' in nm else 'independent conformers from the benchmark run (exhaustiveness 32, regenerated receptor files)')))
    L.add('T07c', f'one-sided p, {nm}: Irwin-Hall vs Monte Carlo', round(p_ih,3), round(p_mc,3), 'recomputation', 'closed form vs 400,000 draws', tol=0.002)
T07c = pd.DataFrame(rows); T07c.to_csv(f'{TB}/T07c_six_reference_docking_enrichment.csv', index=False); print(T07c.to_string(index=False))
enr = pd.read_csv(f'{PG}/results_stats/stats_F_six_binders_enrichment.csv')
for i,(nm, r) in enumerate(zip(enr.ranking, enr.AUC_approx)):
    L.add('T07c', f'AUC reported in PGEO_TEST stats_F: {nm}', float(T07c.iloc[i].AUC), float(r), 'PGEO_TEST stats_F_six_binders_enrichment.csv', 'recomputed from the rank positions', tol=0.006) if i < 4 else None
L.save()
