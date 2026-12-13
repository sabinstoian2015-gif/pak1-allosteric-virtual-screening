"""B3. T06 (the 24 compounds) from the V2 re-dock files and the V3 table; T06b comparison summary."""
import sys
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from common import *
from chk import Log
L = Log('b3'); TB = f'{OUT}/tables'
LAP = '<HOME>/rev/laptop/PROJECT_ROOT'
V2C = f'{V2}/V2_changes' if False else f'{LAP}/job4alternate ranking consensus V2 protonation/V2_changes'
pr = pd.read_csv(f'{V2C}/per_receptor_redock_24.csv')
ch = pd.read_csv(f'{V2C}/changes_24_compounds.csv')
cc = pd.read_csv(f'{PV2}/changed_compounds_24.csv')
sc = pd.read_csv(f'{PV2}/redock24/redock24_scores_long.csv')
ids24 = [x.strip() for x in open(f'{PV2}/redock24/ids24.txt').read().split() if x.strip()]
df = load_v3(); ship = df.set_index('ligand_id')
# ---- identity of the 24 across all sources
sets = {'ids24.txt': set(ids24), 'per_receptor_redock_24.csv': set(pr.ligand_id), 'changes_24_compounds.csv': set(ch.ligand_id), 'changed_compounds_24.csv': set(cc.ligand_id),
        'redock24_scores_long.csv': set(sc.id), 'V3 table gbsa_status = scored (V2 re-docked state)': set(ship.index[ship.gbsa_status.astype(str).str.startswith('scored (V2')]),
        'V3 table protonation_v2_update non-empty': set(ship.index[ship.protonation_v2_update.notna() & (ship.protonation_v2_update.astype(str)!='')])}
ref = sets['ids24.txt']
for k,v in sets.items():
    L.add('T06','same 24 compounds in '+k, int(v==ref and len(v)==24), 1, k, 'set equality with ids24.txt', tol=0)
# ---- per-pair table (24 x 4 = 96)
pr = pr.copy()
pr['batch_reproducibility_same_state_redock_minus_11Oct'] = pr.vina_redock_same_state - pr.vina_11Oct
pr['protonation_effect_V2_minus_same_state_redock'] = pr.vina_V2 - pr.vina_redock_same_state
pr['combined_V2_minus_11Oct'] = pr.vina_V2 - pr.vina_11Oct
# internal consistency with the shipped difference columns
L.add('T06','batch reproducibility column equals shipped search_noise column (max abs diff)', float((pr.batch_reproducibility_same_state_redock_minus_11Oct - pr.search_noise_same_state_redock_vs_11Oct).abs().max()), 0.0, 'V2_changes/per_receptor_redock_24.csv', 'recomputed from the three score columns', tol=2e-3)
L.add('T06','protonation effect column equals shipped change_V2_vs_same_state_redock (max abs diff)', float((pr.protonation_effect_V2_minus_same_state_redock - pr.change_V2_vs_same_state_redock).abs().max()), 0.0, 'V2_changes/per_receptor_redock_24.csv', 'recomputed', tol=2e-3)
L.add('T06','combined column equals shipped change_V2_vs_11Oct (max abs diff)', float((pr.combined_V2_minus_11Oct - pr.change_V2_vs_11Oct).abs().max()), 0.0, 'V2_changes/per_receptor_redock_24.csv', 'recomputed', tol=2e-3)
# cross-check scores against the raw redock24 long file (second source)
b = sc[sc.set=='base'].set_index(['id','rec']).score; v = sc[sc.set=='v2'].set_index(['id','rec']).score
x = pr.set_index(['ligand_id','receptor'])
L.add('T06','same-state re-dock scores equal redock24_scores_long (set=base), max abs diff', float((x.vina_redock_same_state - b.reindex(x.index)).abs().max()), 0.0, 'PROTONATION_V2/redock24/redock24_scores_long.csv', 'join on (id, receptor)', tol=1e-9)
L.add('T06','V2-state re-dock scores equal redock24_scores_long (set=v2), max abs diff', float((x.vina_V2 - v.reindex(x.index)).abs().max()), 0.0, 'PROTONATION_V2/redock24/redock24_scores_long.csv', 'join on (id, receptor)', tol=1e-9)
# 11-Oct library scores: compare with the original library table of the V2 inputs; V2-state scores: compare with the V3 table (which holds the V2 state for these 24)
lib0 = pd.read_csv(f'{V2}/inputs/library_flags_and_pose_metrics_all_6996.csv', usecols=['ligand_id','vina_4zloA','vina_4zjiA','vina_4zjiD','vina_4zjjA']).set_index('ligand_id')
o11 = np.array([lib0.at[r.ligand_id, 'vina_'+r.receptor] for _,r in pr.iterrows()])
v2s = np.array([ship.at[r.ligand_id, 'vina_'+r.receptor] for _,r in pr.iterrows()])
L.add('T06','11-Oct column equals the original library score (V2 inputs/library_flags_and_pose_metrics_all_6996.csv), max abs diff', float(np.abs(o11-pr.vina_11Oct.to_numpy()).max()), 0.0, 'V2 inputs/library_flags_and_pose_metrics_all_6996.csv', 'lookup by (ligand, receptor)', tol=1e-9)
L.add('T06','V2-state column equals the score held in the V3 table for the 24 (max abs diff)', float(np.abs(v2s-pr.vina_V2.to_numpy()).max()), 0.0, 'V3 ranking_consensus.csv vina_<receptor>', 'lookup by (ligand, receptor)', tol=1e-9)
# ---- summary table
def summ(x, label, prep, purpose):
    x = x.astype(float)
    return dict(comparison=label, ligand_preparation=prep, purpose=purpose, n_pairs=len(x), mean=round(x.mean(),3), sd=round(x.std(ddof=0),4), sd_ddof1=round(x.std(ddof=1),4), mean_abs=round(x.abs().mean(),3), max_abs=round(x.abs().max(),3),
                n_abs_gt_0_2=int((x.abs()>0.2).sum()), n_abs_gt_0_5=int((x.abs()>0.5).sum()))
T06b = pd.DataFrame([
  summ(pr.batch_reproducibility_same_state_redock_minus_11Oct, '(a) same-state re-dock (batch of 24) minus 11-Oct library score', 'identical protonation state and 3D input (held constant)', 'batch / search reproducibility of the Uni-Dock score (Methods 2.3)'),
  summ(pr.protonation_effect_V2_minus_same_state_redock, '(b) V2-state re-dock minus same-state re-dock (both batch of 24)', 'protonation state changed (V2 rules 4/5), same batch composition and protocol', 'effect of the revised protonation state (Methods 2.6)'),
  summ(pr.combined_V2_minus_11Oct, '(c) V2-state re-dock minus 11-Oct library score', 'protonation state changed AND different batch', 'combined change; NOT a pure reproducibility or pure protonation test')])
T06b.to_csv(f'{TB}/T06b_24_compounds_comparison_summary.csv', index=False)
print(T06b.to_string(index=False))
L.ref('T06b','(a) SD of differences (paper: 0.077)', float(T06b.iloc[0].sd), 0.077, 'manuscript Methods/Results; V2 README 0.5', 'population SD of 96 differences', tol=5e-4)
L.ref('T06b','(a) max |difference| (paper: 0.442)', float(T06b.iloc[0].max_abs), 0.442, 'same', 'max', tol=5e-4)
L.ref('T06b','(b) mean |difference| (REPORT_redock24: 0.095)', float(T06b.iloc[1].mean_abs), 0.095, 'REPORT_redock24.txt', 'mean', tol=5e-4)
L.ref('T06b','(b) max |difference| (REPORT_redock24: 0.755)', float(T06b.iloc[1].max_abs), 0.755, 'REPORT_redock24.txt', 'max', tol=5e-4)
L.ref('T06b','(b) pairs with |change| > 0.2 (REPORT: 17)', int(T06b.iloc[1].n_abs_gt_0_2), 17, 'REPORT_redock24.txt', 'count', tol=0)
L.ref('T06b','(b) pairs with |change| > 0.5 (REPORT: 1)', int(T06b.iloc[1].n_abs_gt_0_5), 1, 'REPORT_redock24.txt', 'count', tol=0)
L.ref('T06b','(a) mean (REPORT_redock24: -0.008)', float(T06b.iloc[0]['mean']), -0.008, 'REPORT_redock24.txt', 'mean', tol=1e-3)
L.ref('T06b','(a) pairs with |diff| > 0.1 (REPORT: 5)', int((pr.batch_reproducibility_same_state_redock_minus_11Oct.abs()>0.1).sum()), 5, 'REPORT_redock24.txt', 'count', tol=0)
L.ref('T06b','(b) SD (earlier verification: 0.164)', float(T06b.iloc[1].sd), 0.164, 'earlier session / V2 README', 'population SD, rounded to 3 decimals', tol=1e-3)
# ---- per-compound table
rows=[]
for lid in ids24:
    r = ship.loc[lid]; c = cc.set_index('ligand_id').loc[lid]; h = ch.set_index('ligand_id').loc[lid]
    q = pr[pr.ligand_id==lid].set_index('receptor')
    d = dict(ligand_id=lid, tier=str(r.tier), exclusion_reason_if_tier3=(r.exclusion_reason if isinstance(r.exclusion_reason,str) else ''),
             V2_protonation_change=h.v2_update, net_charge_before=int(h.charge_11Oct), net_charge_after=int(h.charge_V2), smiles_11Oct_state=h.smiles_11Oct, smiles_V2_state=h.smiles_V2,
             eligible_for_ranking_and_final_selection='No (outside Tier 1)', used_in_regression_fit_or_percentile_reference='No', MMGBSA_scored='Yes (cohort B, V2 state; four receptors)',
             p_cons_V2_if_eligible=round(float(h.p_cons_V2),3), position_among_tier1_if_it_were_eligible_V2_state=int(h.position_among_tier1_if_it_were_eligible_V2), p_cons_V3_if_eligible=round(float(r.p_cons_V3),3))
    for rec in RECS:
        d[f'vina_11Oct_{rec}'] = q.at[rec,'vina_11Oct']; d[f'vina_same_state_redock_{rec}'] = q.at[rec,'vina_redock_same_state']; d[f'vina_V2_state_{rec}'] = q.at[rec,'vina_V2']
    d['max_abs_batch_diff_over_4_receptors'] = round(float(q.batch_reproducibility_same_state_redock_minus_11Oct.abs().max()),3)
    d['max_abs_protonation_effect_over_4_receptors'] = round(float(q.protonation_effect_V2_minus_same_state_redock.abs().max()),3)
    rows.append(d)
T06 = pd.DataFrame(rows); T06.to_csv(f'{TB}/T06_the_24_compounds.csv', index=False)
pr_out = pr[['ligand_id','receptor','vina_11Oct','vina_redock_same_state','vina_V2','batch_reproducibility_same_state_redock_minus_11Oct','protonation_effect_V2_minus_same_state_redock','combined_V2_minus_11Oct']].round(3)
pr_out.to_csv(f'{TB}/T06c_the_24_compounds_per_receptor_scores_96_pairs.csv', index=False)
# tiers: 20 in tier 2 and 4 in tier 3 (README V3 section 6)
tt = T06.tier.str[0].value_counts().to_dict(); print('tiers of the 24:', tt)
L.ref('T06','24 compounds: tier 2 count (V3 README: 20)', int(tt.get('2',0)), 20, 'V3 README Section 6', 'count', tol=0)
L.ref('T06','24 compounds: tier 3 count (V3 README: 4)', int(tt.get('3',0)), 4, 'V3 README Section 6', 'count', tol=0)
# position the compound would take among the 5,011 Tier-1 compounds if it were eligible (keys of the score, no ligand_id tie-break), recomputed
t1 = tier1(df)
def would_sit(lid, version):
    r = ship.loc[lid]
    if version=='V3':
        key = (r.p_cons_V3, r.p_geo, r.p_cont, r.p_dock, r.p_gbsa)
        pc = t1.p_cons_V3.to_numpy(float); gbs = t1.p_gbsa.fillna(-1).to_numpy(float)
    else:
        key = (r.p_cons, r.p_geo, r.p_cont, r.p_dock, -1.0)
        pc = t1.p_cons.to_numpy(float); gbs = np.full(len(t1), -1.0)
    M = np.column_stack([pc, t1.p_geo.to_numpy(float), t1.p_cont.to_numpy(float), t1.p_dock.to_numpy(float), gbs])
    gt = np.zeros(len(M), bool); eq = np.ones(len(M), bool)
    for j,k in enumerate(key):
        gt |= eq & (M[:,j] > k + 1e-12); eq &= (np.abs(M[:,j]-k) <= 1e-12)
    return int(gt.sum()) + 1
ws2 = {lid: would_sit(lid,'V2') for lid in ids24}; ws3 = {lid: would_sit(lid,'V3') for lid in ids24}
readme_v2 = {'F571-0001': 3, 'C800-0017': 8, 'G199-0607': 51, 'C766-0003': 140, 'E200-0101': 142, 'G417-0070': 338, 'P684-3415': 378, 'F269-0049': 535, 'G199-0067': 673, 'A0061211': 897, 'C200-7613': 1169, 'P163-0138': 1263, 'C365-0052': 1268, 'C365-0001': 1268, 'E543-0295': 2042, 'E200-0022': 2228}
for k,v in readme_v2.items():
    L.add('T06', f'would-sit position V2 for {k} (V3 README Section 6)', ws2[k], v, 'V3 README Section 6 table / build_v3.py README_V2_WOULD_SIT', 'lexicographic count over the 5,011 Tier-1 compounds', tol=0)
T06['position_if_eligible_recomputed_V2'] = [ws2[l] for l in T06.ligand_id]; T06['position_if_eligible_recomputed_V3'] = [ws3[l] for l in T06.ligand_id]
T06.to_csv(f'{TB}/T06_the_24_compounds.csv', index=False)
L.ref('T06','24 compounds that would sit in the V2 top 200 (V3 README: 5)', sum(v<=200 for v in ws2.values()), 5, 'V3 README Section 6', 'recomputed', tol=0)
L.ref('T06','24 compounds that would sit in the V3 top 200 (V3 README: 3)', sum(v<=200 for v in ws3.values()), 3, 'V3 README Section 6', 'recomputed', tol=0)
print('would sit V3:', sorted(ws3.items(), key=lambda kv: kv[1])[:6])
L.save()
