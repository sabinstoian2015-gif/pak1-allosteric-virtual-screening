"""B14. T16 - the Gln413 -> Ala approximation in 4ZJI-D: sensitivity of docking scores and poses, from the author's existing 300-compound test (gln413_test)."""
import sys
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from common import *
from chk import Log
L = Log('b14'); TB = f'{OUT}/tables'
G = f"{PV2}/gln413_test"
cmp_ = pd.read_csv(f'{G}/gln_compare.csv'); noise = pd.read_csv(f'{G}/gln_noise.csv'); sel = pd.read_csv(f'{G}/selection.csv')
print(cmp_.grp.value_counts().to_dict(), '| noise', noise.grp.value_counts().to_dict(), '| selection', sel.grp.value_counts().to_dict())
lib = cmp_[cmp_.grp!='NVS'].copy(); nvs = cmp_[cmp_.grp=='NVS'].copy()
L.add('T16','library compounds docked in both receptor versions', len(lib), 300, 'gln413_test/gln_compare.csv', 'count', tol=0)
L.add('T16','reference (NVS) compounds docked in both versions', len(nvs), 6, 'gln_compare.csv', 'count', tol=0)
L.add('T16','top-scoring group (top150) and random group (random150) sizes', int(((lib.grp=='top150').sum()==150) and ((lib.grp=='random150').sum()==150)), 1, 'gln_compare.csv', 'count', tol=0)
# consistency of d = unrepaired - repaired
L.add('T16','d = unrepaired - repaired recomputed (max abs diff)', float((lib.su-lib.sr-lib.d).abs().max()), 0.0, 'gln_compare.csv', 'arithmetic', tol=1e-9)
# batch noise: repaired redock vs the recorded Job-4 score
nz = noise.copy(); dd = (nz.redock - nz.job4).abs()
rows=[]
rows.append(dict(quantity='library compounds compared', value=len(lib), note='150 highest-scoring in 4ZJI-D (Job 4) + 150 random'))
rows.append(dict(quantity='sanity: Gln413Ala re-dock vs Job-4 recorded top score, mean |diff| (kcal/mol)', value=round(float(dd.mean()),4), note=f'n = {len(nz)}; max {dd.max():.3f}; identical to 5e-4: {int((dd<5e-4).sum())}'))
rows.append(dict(quantity='sanity: repaired re-dock vs Job-4 top pose RMSD, median (A)', value=round(float(nz.rmsd.median()),3), note=f'max {nz.rmsd.max():.2f}; pose RMSD > 1 A: {int((nz.rmsd>1).sum())}'))
d = lib.d
rows += [dict(quantity='top score, Gln413 kept minus Gln413Ala: mean (kcal/mol)', value=round(float(d.mean()),3), note='positive = worse with the side chain present'),
         dict(quantity='  median', value=round(float(d.median()),3), note=''), dict(quantity='  SD', value=round(float(d.std()),3), note=''), dict(quantity='  minimum / maximum', value=f'{d.min():.2f} / {d.max():.2f}', note=''),
         dict(quantity='  compounds with |difference| > 0.5 kcal/mol', value=int((d.abs()>0.5).sum()), note=f'of {len(d)}'), dict(quantity='  compounds with |difference| > 1.0 kcal/mol', value=int((d.abs()>1).sum()), note=''),
         dict(quantity='  scored better (more negative) without the truncation', value=int((d<-0.05).sum()), note='difference < -0.05'), dict(quantity='  scored worse without the truncation', value=int((d>0.05).sum()), note='difference > 0.05')]
for g, x in lib.groupby('grp'): rows.append(dict(quantity=f'  group {g}: mean difference / mean |difference|', value=f'{x.d.mean():+.3f} / {x.d.abs().mean():.3f}', note=f'n = {len(x)}'))
rho = spearmanr(lib.sr, lib.su).statistic; rows.append(dict(quantity='Spearman rho of the scores, Gln413Ala vs Gln413 kept', value=round(float(rho),3), note='300 compounds'))
for n in (50,100,150):
    a = set(lib.nsmallest(n,'sr').id); b = set(lib.nsmallest(n,'su').id); rows.append(dict(quantity=f'top-{n} overlap of the 300 (by top Vina score)', value=len(a&b), note=''))
rows += [dict(quantity='top-pose RMSD between the two receptor versions, median (A)', value=round(float(lib.rmsd.median()),2), note='identical ligand input; heavy atoms; coordinate RMSD, same frame'),
         dict(quantity='  compounds with RMSD > 2 A', value=f'{int((lib.rmsd>2).sum())} of {len(lib)} ({100*(lib.rmsd>2).mean():.0f}%)', note=''), dict(quantity='  compounds with RMSD > 5 A', value=int((lib.rmsd>5).sum()), note='')]
S = pd.DataFrame(rows); S.to_csv(f'{TB}/T16a_Gln413Ala_sensitivity_summary.csv', index=False); print(S.to_string(index=False))
nvs2 = nvs[['id','sr','su','d','rmsd']].rename(columns={'id':'reference_compound','sr':'top_score_Gln413Ala','su':'top_score_Gln413_kept','d':'difference','rmsd':'top_pose_RMSD_A'}).round(3)
nvs2.to_csv(f'{TB}/T16b_Gln413Ala_sensitivity_reference_compounds.csv', index=False); print(nvs2.to_string(index=False))
lib[['id','grp','sr','su','d','rmsd']].rename(columns={'id':'ligand_id','sr':'top_score_Gln413Ala','su':'top_score_Gln413_kept','d':'difference','rmsd':'top_pose_RMSD_A'}).round(3).to_csv(f'{TB}/T16c_Gln413Ala_sensitivity_per_compound_300.csv', index=False)
# how many of the 300 are in the final top 200 / scored set
df = load_v3().set_index('ligand_id'); inf = lib.id.isin(df.index[df.rank_consensus_clean_V3<=200]).sum(); ins = lib.id.isin(df.index[df.gbsa_status=='scored']).sum()
L.find('Gln413 test coverage', f'The 300 library compounds of the Gln413 test contain {inf} members of the final top 200 and {ins} members of the 1,000 MM-GBSA-scored compounds; the test measures docking-score and pose sensitivity of the 4ZJI-D receptor only, not a re-ranking. The approximation has not been tested at the level of the final ranking; the only workflow-level evidence is variant G12 (4ZJI-D left out of the MM-GBSA mean only: 189 of 200 kept).')
L.add('T16','V3 README: leaving 4ZJI-D out of the MM-GBSA mean (G12) keeps 189 of the V3 top 200', int(pd.read_csv(f'{TB}/T01_sensitivity_variants_G01-G19_R1-R4.csv').set_index('id').loc['G12','shared_with_V3_top200']), 189, 'V3 README section 8 / T01', 'recomputed in T01', tol=0)
L.save()
