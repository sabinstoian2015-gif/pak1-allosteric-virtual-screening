"""B10. Table 1 / Section 3.5 descriptive statistics: which of the DataWarrior-reported descriptors can be reproduced with RDKit on the neutral parent structures?"""
import sys
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors, Lipinski, Crippen
RDLogger.DisableLog('rdApp.*')
from common import *
from chk import Log
L = Log('b10'); TB = f'{OUT}/tables'
df = load_v3().set_index('ligand_id')
rows = {}
for lid, smi in df.smiles_parent.items():
    m = Chem.MolFromSmiles(smi); mh = Chem.AddHs(m)
    nh_on_NO = sum(a.GetTotalNumHs() for a in m.GetAtoms() if a.GetSymbol() in ('N','O'))
    rows[lid] = dict(MW=Descriptors.MolWt(m), logP_Crippen=Crippen.MolLogP(m), TPSA_NO=rdMolDescriptors.CalcTPSA(m), TPSA_NOSP=rdMolDescriptors.CalcTPSA(m, includeSandP=True),
                     HBA_NplusO=sum(1 for a in m.GetAtoms() if a.GetSymbol() in ('N','O')), HBA_lipinski=Lipinski.NumHAcceptors(m), HBA_cdk=rdMolDescriptors.CalcNumHBA(m),
                     HBD_atoms=Lipinski.NumHDonors(m), HBD_H_on_NO=nh_on_NO, RotB_strict=rdMolDescriptors.CalcNumRotatableBonds(m), RotB_nonstrict=rdMolDescriptors.CalcNumRotatableBonds(m, strict=False),
                     AromRings=rdMolDescriptors.CalcNumAromaticRings(m), Fsp3=rdMolDescriptors.CalcFractionCSP3(m))
D = pd.DataFrame.from_dict(rows, orient='index')
D.to_csv('<HOME>/rev/work/rdkit_descriptors_all.csv')
manu = {  # Table 1: mean, sd, median, q1, q3, min, max
 'MW': (401.1, 69.3, 408.9, 362.8, 450.5, 99.1, 643.7), 'TPSA': (78.6, 25.5, 77.2, 59.8, 95.4, 0.0, 196.0), 'HBA': (5.69, 1.68, 6, 5, 7, 0, 11), 'HBD': (0.87, 0.72, 1, 0, 1, 0, 5), 'RotB': (4.36, 1.75, 4, 3, 5, 0, 14), 'AromRings': (2.72, 0.88, 3, 2, 3, 0, 5), 'logP': (3.14, 1.17, 3.17, 2.37, 3.99, -2.43, 6.94)}
def summ(s): return (s.mean(), s.std(), s.median(), s.quantile(.25), s.quantile(.75), s.min(), s.max())
out=[]
cands = {'MW':['MW'], 'TPSA':['TPSA_NO','TPSA_NOSP'], 'HBA':['HBA_NplusO','HBA_lipinski','HBA_cdk'], 'HBD':['HBD_atoms','HBD_H_on_NO'], 'RotB':['RotB_strict','RotB_nonstrict'], 'AromRings':['AromRings'], 'logP':['logP_Crippen']}
for k, cl in cands.items():
    for c in cl:
        v = summ(D[c]); mm = manu[k]
        out.append(dict(descriptor=k, rdkit_variant=c, rdkit_mean=round(v[0],2), manuscript_mean=mm[0], rdkit_sd=round(v[1],2), manuscript_sd=mm[1], rdkit_median=round(v[2],2), manuscript_median=mm[2], rdkit_range=f'{v[5]:.2f}-{v[6]:.2f}', manuscript_range=f'{mm[5]}-{mm[6]}',
                        reproduces_mean_sd=bool(abs(v[0]-mm[0])<=0.06*max(1,abs(mm[0])*0.01+0.05) and abs(v[1]-mm[1])<=0.06*max(1,abs(mm[1])*0.01+0.05))))
O = pd.DataFrame(out); print(O.to_string(index=False)); O.to_csv(f'{TB}/T10h_Table1_descriptors_RDKit_vs_manuscript_DataWarrior.csv', index=False)
# top-200 vs library
t = df.rank_consensus_clean_V3<=200
cmp = pd.DataFrame({'library_6996': D[['MW','TPSA_NO','TPSA_NOSP','logP_Crippen','Fsp3']].mean(), 'top200': D.loc[t,['MW','TPSA_NO','TPSA_NOSP','logP_Crippen','Fsp3']].mean()}); print(cmp.round(3)); cmp.round(3).to_csv(f'{TB}/T10i_top200_vs_library_descriptors_RDKit.csv')
L.ref('T10','top 200 mean MW (manuscript 385.1)', round(float(D.loc[t,'MW'].mean()),1), 385.1, 'manuscript v13', 'RDKit MolWt on parent', tol=0.06)
L.ref('T10','library mean MW (manuscript 401.1)', round(float(D.MW.mean()),1), 401.1, 'manuscript v13', 'RDKit MolWt', tol=0.06)
L.ref('T10','library SD MW (manuscript 69.3)', round(float(D.MW.std()),1), 69.3, 'manuscript v13', 'RDKit MolWt', tol=0.06)
L.ref('T10','library mean Fsp3 (manuscript 0.221)', round(float(D.Fsp3.mean()),3), 0.221, 'manuscript v13', 'RDKit CalcFractionCSP3', tol=0.0006)
L.ref('T10','top 200 mean Fsp3 (manuscript 0.203)', round(float(D.loc[t,'Fsp3'].mean()),3), 0.203, 'manuscript v13', 'RDKit CalcFractionCSP3', tol=0.0006)
L.find('Table 1 descriptors vs toolkit', 'RDKit (neutral parent) reproduces the DataWarrior values for molecular weight (401.1 +- 69.3; top 200 385.1) and Fsp3 (0.221; top 200 0.203) exactly, and is close for HBA (N+O count 5.71 vs 5.69), HBD (0.88 vs 0.87) and TPSA when S and P are included (79.3 vs 78.6; top 200 70.0 vs 69.4). It does NOT reproduce calculated logP (Wildman-Crippen 3.75 +- 1.13 vs DataWarrior 3.14 +- 1.17; top 200 3.89 vs 3.34), the aromatic-ring count (2.98 vs 2.72) or rotatable bonds (4.45 vs 4.36). The DataWarrior descriptor table was not among the staged files (the .dwar on the laptop holds only the early docking results), so the DataWarrior numbers are quoted from the manuscript, not recomputed. The aggregation flag uses the RDKit logP and the RDKit aromatic-ring count (mean 2.98), not the Table 1 values.')
L.save()
