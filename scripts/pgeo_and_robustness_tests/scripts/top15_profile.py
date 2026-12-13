import json, itertools, collections
import numpy as np, pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold
B="<PROJECT_ROOT>/"
d=pd.read_csv(B+"job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv",low_memory=False)
t=d.sort_values('rank_V3').head(15).reset_index(drop=True)
rob=pd.read_csv(B+"PAK1_PGEO_TEST/results_stats/stats_E_top30_robustness.csv").head(15)
t=t.merge(rob[['ligand_id','frac_top200_aggsweep','frac_top50_aggsweep']],on='ligand_id')
mols=[Chem.MolFromSmiles(s) for s in t.smiles_docked_state]
# ---- properties
t['hbd']=[Lipinski.NumHDonors(m) for m in mols]; t['hba']=[Lipinski.NumHAcceptors(m) for m in mols]
t['tpsa']=[rdMolDescriptors.CalcTPSA(m) for m in mols]; t['rotb']=[rdMolDescriptors.CalcNumRotatableBonds(m) for m in mols]
t['fsp3']=[rdMolDescriptors.CalcFractionCSP3(m) for m in mols]; t['narom']=[rdMolDescriptors.CalcNumAromaticRings(m) for m in mols]
t['stereo']=[len(Chem.FindMolChiralCenters(m,includeUnassigned=True)) for m in mols]
for c in ['mw','logP','n_heavy_atoms','hbd','hba','tpsa','rotb','fsp3','narom','stereo']:
    print(f"{c:14s} min {t[c].min():7.2f}  median {t[c].median():7.2f}  max {t[c].max():7.2f}")
sc=d[d.gbsa_status=='scored']
print("scored-1000 medians: heavy",sc.n_heavy_atoms.median()," mw",sc.mw.median()," logP",sc.logP.median())
# ---- similarity among the 15 and to the six references
refs=json.load(open(B+"NOVARTIS_COMPOUND_BENCHMARK/raw/ligand_prep_summary.json"))
rm=[Chem.MolFromSmiles(r['orig_smiles']) for r in refs]; rn=[r['name'] for r in refs]
fp=lambda m: AllChem.GetMorganFingerprintAsBitVect(m,2,2048)
f15=[fp(m) for m in mols]; fr=[fp(m) for m in rm]
S=np.array([[DataStructs.TanimotoSimilarity(a,b) for b in f15] for a in f15])
iu=np.triu_indices(15,1)
print(f"\npairwise Tanimoto (Morgan r2) among the 15: median {np.median(S[iu]):.2f} mean {S[iu].mean():.2f} max {S[iu].max():.2f}  n pairs>=0.4: {(S[iu]>=0.4).sum()}  >=0.3: {(S[iu]>=0.3).sum()}")
pairs=sorted([(S[i,j],t.ligand_id[i],t.ligand_id[j]) for i,j in zip(*iu)],reverse=True)[:6]
print("top pairs:",[(round(a,2),b,c) for a,b,c in pairs])
mx=[max(DataStructs.TanimotoSimilarity(f,r) for r in fr) for f in f15]
print("max Tanimoto of each top-15 compound to the six reference inhibitors:",dict(zip(t.ligand_id,np.round(mx,2))))
print("overall max",round(max(mx),2),"median",round(float(np.median(mx)),2))
core=Chem.MolFromSmarts('[#7]1c2ccccc2[#7]~[#6]c2ccccc12')
print("reference compounds matching the dibenzodiazepine SMARTS:",[n for n,m in zip(rn,rm) if m.HasSubstructMatch(core)])
print("top-15 matching dibenzodiazepine SMARTS:",[l for l,m in zip(t.ligand_id,mols) if m.HasSubstructMatch(core)])
# ---- scaffolds
scaf=[MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in mols]
cnt=collections.Counter(scaf); print("\ndistinct Murcko scaffolds:",len(cnt),"of 15; repeated:",{k:v for k,v in cnt.items() if v>1})
gen=[Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(Chem.MolFromSmiles(s))) for s in scaf]
print("distinct generic scaffolds:",len(set(gen)))
# trio check
tri=Chem.MolFromSmarts('Cn1nc(CO*)c2c1CCN(C2)')
print("tetrahydropyrazolo[4,3-c]pyridine (N-Me, 3-CH2O) core:",[l for l,m in zip(t.ligand_id,mols) if m.HasSubstructMatch(tri)])
sulf=Chem.MolFromSmarts('c1ccc(cc1)S(=O)(=O)[NX3;H1]C')
print("aryl sulfonamide N-H:",[l for l,m in zip(t.ligand_id,mols) if m.HasSubstructMatch(sulf)])
# ---- functional groups
G={'aryl halide':'c[F,Cl,Br,I]','amide/urea C(=O)N':'[CX3](=O)[NX3]','secondary amide/urea N-H':'[CX3](=O)[NX3;H1]','urea':'[NX3][CX3](=O)[NX3]',
   'sulfonamide':'S(=O)(=O)[NX3]','aromatic N-H':'[nH]','imide':'[CX3](=O)[NX3][CX3](=O)','anilide (Ar-NH-C=O)':'c[NH]C(=O)','ether/thioether linker C-O-C or C-S-C':'[#6][OX2,SX2][#6]'}
for k,s in G.items():
    p=Chem.MolFromSmarts(s); hit=[l for l,m in zip(t.ligand_id,mols) if m.HasSubstructMatch(p)]
    print(f"{k:42s} {len(hit):2d}/15  {hit if len(hit)<=9 else ''}")
halo={}
for l,m in zip(t.ligand_id,mols):
    halo[l]=sorted({a.GetSymbol() for a in m.GetAtoms() if a.GetSymbol() in('F','Cl','Br','I')})
print("halogens:",halo)
# ---- PLIP residue frequency (displayed pose)
fr_=collections.Counter()
for s in t.plip_key_residues_pose:
    for r in str(s).split(','): fr_[int(r)]+=1
names={299:'Lys299',315:'Glu315',319:'Met319',328:'Val328',344:'Met344',406:'Thr406',407:'Asp407',408:'Phe408'}
print("\ndisplayed-pose contacts with the 8 reference residues (n of 15):",{names[k]:fr_.get(k,0) for k in names})
print("Glu315 hbond/saltbridge:",list(t.ligand_id[t.glu315_hbond_or_saltbridge_plip=='Yes']),"| Lys299 contact:",int((t.lys299_plip=='Yes').sum()),"| Glu315 contact:",int((t.glu315_plip=='Yes').sum()), "| Thr406:",int((t.thr406_plip=='Yes').sum()))
print("plip_n_key_residues_pose range",t.plip_n_key_residues_pose.min(),t.plip_n_key_residues_pose.max(),"median",t.plip_n_key_residues_pose.median())
print("plip_contacts_mean8 range",t.plip_contacts_mean8.min(),t.plip_contacts_mean8.max(),"median",t.plip_contacts_mean8.median(), "| max8 range",t.plip_contacts_max8.min(),t.plip_contacts_max8.max())
# ---- docking / MM-GBSA / geometry summaries
print("\nbest raw Vina range",t.best_raw_vina.min(),t.best_raw_vina.max(),"median",round(t.best_raw_vina.median(),2),"| best receptor counts",dict(t.best_raw_vina_receptor.value_counts()))
print("dG mean4 range",t.gbsa_dG_mean4.min(),t.gbsa_dG_mean4.max(),"median",round(t.gbsa_dG_mean4.median(),1))
print("p_gbsa_within_class range",round(t.p_gbsa_within_class.min(),2),round(t.p_gbsa_within_class.max(),2),"median",round(t.p_gbsa_within_class.median(),2))
print("gbsa receptors used:",dict(t.gbsa_n_receptors_used.value_counts()))
print("geo_in_pocket_nrec:",dict(t.geo_in_pocket_nrec.value_counts()),"| pose_agree_2A:",dict(t.pose_agree_2A.value_counts()),"| anchor_nrec:",dict(t.geo_anchor_nrec.value_counts()))
print("pose centroid dist range",t.pose_centroid_dist_A.min(),t.pose_centroid_dist_A.max(),"| coverage range",t.pose_crystal_ligand_coverage.min(),t.pose_crystal_ligand_coverage.max())
print("p_cons_V3 range",round(t.p_cons_V3.min(),3),round(t.p_cons_V3.max(),3),"| limiting axes:",dict(t.weakest_axis_V3.value_counts()))
for a in ['p_dock','p_cont','p_geo','p_gbsa']: print(a,"range",round(t[a].min(),3),round(t[a].max(),3),"median",round(t[a].median(),3))
print("rank_consensus_clean (V2 rank):",list(t.rank_consensus_clean),"| V2->V3 change:",list(t.rank_change_V3_vs_V2))
print("V3 rank bands:",dict(t.rank_band_V3.value_counts()))
print("flags: aggregator",list(t.ligand_id[t.aggregator_risk=='Yes']),"| brenk",list(t.ligand_id[t.brenk=='Yes']),"| thiol_reactive",list(t.ligand_id[t.thiol_reactive=='Yes']),"| adpglo CAUTION",list(t.ligand_id[t.adpglo_verdict=='CAUTION']),"| CLEAN",int((t.adpglo_verdict=='CLEAN').sum()))
print("logP of aggregator-flagged:",dict(zip(t.ligand_id[t.aggregator_risk=='Yes'],t.logP[t.aggregator_risk=='Yes'])),"| top logP:",t.sort_values('logP',ascending=False)[['ligand_id','logP']].head(4).values.tolist())
print("vendor prefixes:",collections.Counter(l.split('-')[0] for l in t.ligand_id))
print("plan_cohort:",dict(t.plan_cohort_DRAFT.fillna('none').value_counts()))
print("f200 range",t.frac_top200_aggsweep.min(),t.frac_top200_aggsweep.max(),"| f50 range",t.frac_top50_aggsweep.min(),t.frac_top50_aggsweep.max())
t.to_csv("top15_profile.csv",index=False)
