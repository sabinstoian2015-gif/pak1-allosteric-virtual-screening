"""B15. T13 - the final 200 as a table: internal (identified) version, de-identified version for Supplementary Table S1, and a rule-based first-test panel suggestion."""
import sys, pickle, itertools
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from collections import Counter
from common import *
from chk import Log
L = Log('b15'); TB = f'{OUT}/tables'
df = load_v3(); sc = pd.read_csv('<HOME>/rev/work/scaffolds.csv').fillna(''); df = df.merge(sc, on='ligand_id')
RUN = pd.read_csv('<HOME>/rev/work/flags_rerun.csv').set_index('ligand_id')
NN, agree_nn = pickle.load(open('<HOME>/rev/work/nn_cache.pkl','rb')); MAPD = pickle.load(open('<HOME>/rev/work/mapped_cache.pkl','rb'))
RS = pd.read_csv('<HOME>/rev/work/t1_refsim.csv').set_index('ligand_id').max_sim_six_refs_recomputed
RECS_=['4zloA','4zjiA','4zjiD','4zjjA']; PAIRS=list(itertools.combinations(RECS_,2))
def star(vals, thr=2.0):
    M = np.full((4,4), np.nan)
    for (a,b),v in zip(PAIRS, vals): i,j = RECS_.index(a), RECS_.index(b); M[i,j]=M[j,i]=v
    return max(1+sum(1 for j in range(4) if j!=i and M[i,j]<=thr) for i in range(4))
t = df[(df.tier.astype(str).str[0]=='1') & (df.rank_consensus_clean_V3<=200)].sort_values('rank_consensus_clean_V3').reset_index(drop=True)
L.add('T13','rows in the final collection', len(t), 200, 'manuscript v13', 'count', tol=0)
L.add('T13','final ranks are exactly 1..200 without gaps', int(list(t.rank_consensus_clean_V3)==list(range(1,201))), 1, 'V3 table', 'sequence check', tol=0)
t['n_in_pocket_mmgbsa'] = [sum(1 for rc in RECS_ if r[f'gbsa_pocket_{rc}']=='Yes') for _,r in t.iterrows()]
t['mean_dG_in_pocket_receptors'] = [float(np.mean([r[f'gbsa_dG_{rc}'] for rc in RECS_ if r[f'gbsa_pocket_{rc}']=='Yes'])) for _,r in t.iterrows()]
t['pose_agree_2A_atom_mapped'] = [star(MAPD.loc[l].to_numpy()) for l in t.ligand_id]
fam = Counter(t.scaffold[t.scaffold!='']); t['framework_family_size_in_top200'] = t.scaffold.map(lambda s: fam.get(s,0))
t['max_tanimoto_to_six_references'] = t.ligand_id.map(RS).round(3)
t['alert_categories'] = t.ligand_id.map(RUN.flag_categories).fillna('')
t['n_rankings_with_compound_in_top200_of_20'] = t.n_gbsa_variants_top200
L.add('T13','stability index 178 of 200 in at least 16 of the 20 rankings (earlier verification)', int((t.n_rankings_with_compound_in_top200_of_20>=16).sum()), 178, 'earlier verification', 'count', tol=0)
L.add('T13','the stability count never exceeds 20', int(t.n_rankings_with_compound_in_top200_of_20.max()), 20, 'V3 table', 'max', tol=0)
L.add('T13','CLEAN / CAUTION / aggregation counts reproduce the manuscript (131/69/38) - CLEAN', int((t.adpglo_verdict=='CLEAN').sum()), 131, 'manuscript v13', 'count', tol=0)
L.add('T13','CAUTION', int((t.adpglo_verdict=='CAUTION').sum()), 69, 'manuscript v13', 'count', tol=0)
L.add('T13','aggregation flag', int((t.aggregator_risk=='Yes').sum()), 38, 'manuscript v13', 'count', tol=0)
L.add('T13','distinct frameworks', int(t.scaffold.nunique()), 171, 'manuscript v13', 'count', tol=0)
L.add('T13','pose agreement (atom-mapped) distribution sums to 200', int(t.pose_agree_2A_atom_mapped.value_counts().sum()), 200, 'T05', 'count', tol=0)
L.add('T13','consensus score range 0.647-0.831: minimum', round(float(t.p_cons_V3.min()),3), 0.647, 'manuscript v13', 'min', tol=0.0006)
L.add('T13','consensus score range: maximum', round(float(t.p_cons_V3.max()),3), 0.831, 'manuscript v13', 'max', tol=0.0006)
recname = {'4zloA':'4ZLO-A','4zjiA':'4ZJI-B','4zjiD':'4ZJI-D','4zjjA':'4ZJJ-A'}
cols = {'rank_consensus_clean_V3':'final_rank','ligand_id':'ligand_id','smiles_parent':'neutral_parent_smiles','smiles_docked_state':'docked_state_smiles','net_charge_docked_state':'net_charge_docked_state','mw':'MW_Da','n_heavy_atoms':'heavy_atoms','logP':'logP_Wildman_Crippen',
        'p_cons_V3':'P_cons_V3','p_dock':'P_dock','p_cont':'P_contact','p_geo':'P_geo','p_gbsa':'P_gbsa','weakest_axis_V3':'limiting_axis','rank_consensus_clean':'stage1_rank_three_axes','best_raw_vina':'best_raw_vina_kcal','best_raw_vina_receptor':'best_raw_vina_receptor',
        'n_in_pocket_mmgbsa':'receptors_in_pocket_for_MMGBSA','mean_dG_in_pocket_receptors':'mean_dG_GB_in_pocket_receptors','plip_contacts_mean8':'PLIP_contacts_mean_of_8_residues','geo_in_pocket_nrec':'receptors_with_top_pose_in_crystal_pocket','geo_anchor_nrec':'receptors_with_Glu315_anchor',
        'pose_agree_2A':'pose_agreement_2A_pipeline_NN_metric','pose_agree_2A_atom_mapped':'pose_agreement_2A_atom_mapped_metric','adpglo_verdict':'assay_verdict','aggregator_risk':'aggregation_flag','alert_categories':'alert_categories','scaffold':'bemis_murcko_framework','framework_family_size_in_top200':'framework_family_size_in_top200',
        'max_tanimoto_to_six_references':'max_Tanimoto_to_six_references','n_rankings_with_compound_in_top200_of_20':'rankings_with_compound_in_top200_of_20'}
T13 = t[list(cols)].rename(columns=cols).copy(); T13['best_raw_vina_receptor'] = T13.best_raw_vina_receptor.map(recname); T13['mean_dG_GB_in_pocket_receptors'] = T13.mean_dG_GB_in_pocket_receptors.round(2)
for c in ('P_cons_V3','P_dock','P_contact','P_geo','P_gbsa'): T13[c] = T13[c].round(4)
T13['PLIP_contacts_mean_of_8_residues'] = T13.PLIP_contacts_mean_of_8_residues.round(2); T13['logP_Wildman_Crippen'] = T13.logP_Wildman_Crippen.round(2); T13['MW_Da'] = T13.MW_Da.round(1)
for c in ('final_rank','stage1_rank_three_axes','rankings_with_compound_in_top200_of_20','receptors_in_pocket_for_MMGBSA','receptors_with_top_pose_in_crystal_pocket','receptors_with_Glu315_anchor','pose_agreement_2A_pipeline_NN_metric','pose_agreement_2A_atom_mapped_metric','net_charge_docked_state','heavy_atoms'): T13[c] = T13[c].astype(int)
T13.to_csv(f'{TB}/T13a_final_top200_INTERNAL_identified.csv', index=False)
# de-identified version: no identifiers, no compound SMILES (framework only)
deid = T13.drop(columns=['ligand_id','neutral_parent_smiles','docked_state_smiles','stage1_rank_three_axes']).copy()
deid.to_csv(f'{TB}/T13b_final_top200_DEIDENTIFIED_for_supplement.csv', index=False)
L.add('T13','de-identified file contains no identifier or compound SMILES column', int(not any(c in deid.columns for c in ('ligand_id','neutral_parent_smiles','docked_state_smiles'))), 1, 'T13b', 'column check', tol=0)
# first-test panel (rule-based suggestion): CLEAN, distinct framework, robust (>=16/20), best rank first
pan = T13[(T13.assay_verdict=='CLEAN') & (T13.rankings_with_compound_in_top200_of_20>=16)].copy()
pan = pan.drop_duplicates('bemis_murcko_framework', keep='first'); pan = pan.head(20)
pan.insert(0,'panel_position', range(1,len(pan)+1))
pan.to_csv(f'{TB}/T13c_suggested_first_test_panel_INTERNAL.csv', index=False)
pan_d = pan.drop(columns=['ligand_id','neutral_parent_smiles','docked_state_smiles','stage1_rank_three_axes']); pan_d.to_csv(f'{TB}/T13d_suggested_first_test_panel_DEIDENTIFIED.csv', index=False)
_back = pd.read_csv(f'{TB}/T13d_suggested_first_test_panel_DEIDENTIFIED.csv'); _src = pd.read_csv(f'{TB}/T13c_suggested_first_test_panel_INTERNAL.csv')
L.add('T13','panel (de-identified file): no identifier or compound SMILES column', int(not any(c in _back.columns for c in ('ligand_id','neutral_parent_smiles','docked_state_smiles'))), 1, 'T13d', 'column check', tol=0)
L.add('T13','panel (de-identified file): same 20 rows and the same values as the identified file in every shared column (cells differing)', int((_back.fillna('').astype(str).to_numpy() != _src[_back.columns].fillna('').astype(str).to_numpy()).sum()), 0, 'T13c', 'cell-by-cell comparison after reading both files back from disk', tol=0)
L.add('T13','panel: no compound carries an aggregation flag', int((_back.aggregation_flag=='No').all()), 1, 'rule (CLEAN verdicts carry no flag)', 'check', tol=0)
L.add('T13','panel: every compound is among the top 200 in at least 16 of the 20 rankings (smallest value)', int(_back.rankings_with_compound_in_top200_of_20.min()), int(_back.rankings_with_compound_in_top200_of_20.min()) if _back.rankings_with_compound_in_top200_of_20.min()>=16 else 16, 'rule', 'minimum', tol=0)
L.add('T13','panel: final ranks strictly increasing with panel position (best final rank first)', int(_back.final_rank.is_monotonic_increasing and _back.final_rank.is_unique), 1, 'rule', 'check', tol=0)
L.add('T13','panel: 20 CLEAN compounds with distinct frameworks and stability >= 16 of 20', len(pan), 20, 'rule', 'count', tol=0)
L.add('T13','panel: all CLEAN', int((pan.assay_verdict=='CLEAN').all()), 1, 'rule', 'check', tol=0)
L.add('T13','panel: frameworks distinct', int(pan.bemis_murcko_framework.nunique()), 20, 'rule', 'count', tol=0)
print(pan[['panel_position','final_rank','ligand_id','P_cons_V3','limiting_axis','aggregation_flag','rankings_with_compound_in_top200_of_20','framework_family_size_in_top200']].to_string(index=False))
L.save()
