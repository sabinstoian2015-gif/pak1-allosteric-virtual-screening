"""B13. T15 - do the geometric (pose) criteria favor compounds that resemble the reference dibenzodiazepines? (cross-docking)"""
import sys
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, rankdata
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*')
from common import *
from chk import Log
L = Log('b13'); TB = f'{OUT}/tables'
df = load_v3(); t1 = tier1(df).reset_index(drop=True)
refs = pd.read_csv(f'{TB}/T07a_six_reference_inhibitors.csv')
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fr = {r.compound: gen.GetFingerprint(Chem.MolFromSmiles(r.parent_smiles)) for r in refs.itertuples()}
fl = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in t1.smiles_parent]
S = pd.DataFrame({k: DataStructs.BulkTanimotoSimilarity(v, fl) for k,v in fr.items()}, index=t1.ligand_id)
t1['sim_max6'] = S.max(axis=1).to_numpy(); t1['sim_max3_crystallised'] = S[['c1','c2','c11']].max(axis=1).to_numpy()
prev = pd.read_csv('<HOME>/rev/work/t1_refsim.csv').set_index('ligand_id').max_sim_six_refs_recomputed
L.add('T15','similarity to the six references: BulkTanimoto route equals the matrix route of the scaffold script (max abs diff, 5,011 compounds)', float((t1.set_index('ligand_id').sim_max6 - prev.loc[t1.ligand_id]).abs().max()), 0.0, 'b6_scaffolds.py', 'two routes', tol=1e-6)
flg = pd.read_csv(f"{V2}/inputs/library_flags_and_pose_metrics_all_6996.csv").set_index('ligand_id')
ship = flg.loc[t1.ligand_id,'sim_max_novartis6']; rho_ship = spearmanr(ship, t1.sim_max6).statistic
L.find('shipped similarity column', f'The V2 flags column sim_max_novartis6 (maximum 0.25 in the final top 200, library mean 0.141) is not the quantity quoted in the manuscript (0.286). Recomputing with Morgan radius 2, 2048 bits, Tanimoto, neutral parent SMILES of the six references reproduces 0.286; the shipped column correlates with it at Spearman {rho_ship:.2f} but differs in value (different fingerprint or reference set). Use one documented definition in the deposit.')
top = t1[t1.rank_consensus_clean_V3<=200]
L.ref('T15','maximum Tanimoto of a top-200 compound to the six references (manuscript: 0.286)', round(float(top.sim_max6.max()),3), 0.286, 'manuscript', 'Morgan r2 2048', tol=0.0006)
# --- correlations over Tier 1
comp = {'P_geo (mean of the four percentiles)':'p_geo', 'P_contact':'p_cont', 'P_dock':'p_dock', 'geometry 1: conserved-residue contacts (geo_mean_cons5)':'geo_mean_cons5', 'geometry 2: receptors with a pose in the crystal pocket (geo_in_pocket_nrec)':'geo_in_pocket_nrec',
        'geometry 3: Glu315 anchor receptors (geo_anchor_nrec)':'geo_anchor_nrec', 'geometry 4: cross-receptor pose agreement (pose_agree_2A)':'pose_agree_2A', 'heavy atoms':'n_heavy_atoms'}
def partial_spearman(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz); ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return float(np.corrcoef(ex, ey)[0,1])
rows=[]
for lab, c in comp.items():
    r6 = spearmanr(t1[c], t1.sim_max6); r3 = spearmanr(t1[c], t1.sim_max3_crystallised)
    rows.append(dict(variable=lab, spearman_with_max_similarity_to_six_references=round(float(r6.statistic),3), p_value_6=float(f'{r6.pvalue:.2g}'), spearman_with_max_similarity_to_three_crystallised_references=round(float(r3.statistic),3),
                     partial_spearman_6_controlling_for_heavy_atoms=(round(partial_spearman(t1[c], t1.sim_max6, t1.n_heavy_atoms),3) if c!='n_heavy_atoms' else np.nan), n=len(t1)))
C = pd.DataFrame(rows); C.to_csv(f'{TB}/T15a_geometric_axes_vs_similarity_to_references_Tier1.csv', index=False); print(C.to_string(index=False))
# --- populations
def pop(name, d): return dict(population=name, n=len(d), median_max_sim_6=round(float(d.sim_max6.median()),3), mean_max_sim_6=round(float(d.sim_max6.mean()),3), p90=round(float(d.sim_max6.quantile(.9)),3), max=round(float(d.sim_max6.max()),3), median_max_sim_3_crystallised=round(float(d.sim_max3_crystallised.median()),3))
pops=[pop('all Tier 1', t1), pop('final top 200', top)]
for lab, c in (('P_dock','p_dock'),('P_contact','p_cont'),('P_geo','p_geo')):
    thr = t1[c].quantile(0.9); pops.append(pop(f'Tier 1, top decile of {lab} (>= {thr:.3f})', t1[t1[c]>=thr]))
pops.append(pop('stage-1 consensus top 200 (three axes)', t1[t1.rank_consensus_clean<=200]))
rng = np.random.default_rng(20261209); meds=[]
for i in range(2000): meds.append(t1.sim_max6.to_numpy()[rng.choice(len(t1),200,replace=False)].mean())
pops.append(dict(population='random Tier-1 subsets of 200 (2,000 draws): mean of the subset means', n=200, mean_max_sim_6=round(float(np.mean(meds)),3), median_max_sim_6=np.nan, p90=np.nan, max=np.nan, median_max_sim_3_crystallised=np.nan))
P = pd.DataFrame(pops); P.to_csv(f'{TB}/T15b_similarity_to_references_by_selection.csv', index=False); print(P.to_string(index=False))
mw = mannwhitneyu(top.sim_max6, t1.sim_max6, alternative='greater'); print('top200 vs Tier1 max-sim: one-sided MWU p =', mw.pvalue, '| mean top200', top.sim_max6.mean(), 'Tier1', t1.sim_max6.mean(), '| random-subset mean SD', np.std(meds, ddof=1))
L.add('T15','mean similarity of the top 200 to the references vs random Tier-1 subsets (z of the top-200 mean)', round(float((top.sim_max6.mean()-np.mean(meds))/np.std(meds,ddof=1)),2), round(float((top.sim_max6.mean()-np.mean(meds))/np.std(meds,ddof=1)),2), 'recorded', 'z-score (not asserted)', tol=0)
# --- pocket occupancy / anchor profile
prof=[]
for name, d in (('all Tier 1', t1), ('final top 200', top), ('stage-1 consensus top 200', t1[t1.rank_consensus_clean<=200])):
    prof.append(dict(population=name, n=len(d), pose_in_crystal_pocket_4_of_4_pct=round(100*(d.geo_in_pocket_nrec==4).mean(),1), pose_in_crystal_pocket_ge3_pct=round(100*(d.geo_in_pocket_nrec>=3).mean(),1), glu315_anchor_ge3_receptors_pct=round(100*(d.geo_anchor_nrec>=3).mean(),1), glu315_anchor_0_receptors_pct=round(100*(d.geo_anchor_nrec==0).mean(),1),
                     mean_conserved_residue_contacts_of_5=round(float(d.geo_mean_cons5.mean()),2), pose_agree_2A_ge3_pct=round(100*(d.pose_agree_2A>=3).mean(),1)))
Pr = pd.DataFrame(prof); Pr.to_csv(f'{TB}/T15c_pocket_occupancy_and_anchor_profile.csv', index=False); print(Pr.T.to_string())
L.save()
