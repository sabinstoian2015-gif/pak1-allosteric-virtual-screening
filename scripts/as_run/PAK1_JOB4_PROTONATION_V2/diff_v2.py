import pandas as pd, json
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
b=pd.read_csv("base/molgpka_states.csv").set_index('ligand_id'); n=pd.read_csv("v2res/molgpka_states.csv").set_index('ligand_id')
assert list(b.index)==list(n.index)
ch=(b.final_smiles!=n.final_smiles); print("changed",int(ch.sum()),"of",len(b),"| roundtrip fails in v2:",int((n.roundtrip_ok!=True).sum()),"| status not OK:",int((n.status!='OK').sum()))
d=b[ch][['final_smiles','net_charge']].join(n[ch][['final_smiles','net_charge','vetoes_json']],rsuffix='_v2')
d['dq']=d.net_charge_v2-d.net_charge
def reason(s):
    r=[v[0] for v in json.loads(s) if v[0].startswith(('v2','moved'))]
    return "pyrrole/indole NH" if any('pyrrole' in x for x in r) else "arom NH acid >=6.4" if any('aromatic N-H' in x for x in r) else "imine->amine" if any(x.startswith('moved') for x in r) else "other"
d['why']=d.vetoes_json.apply(reason)
print(d.groupby('why').size().to_dict()); print("charge change counts:",d.dq.value_counts().to_dict())
print("net charge dist  base:",b.net_charge.value_counts().sort_index().to_dict(),"\n                  v2:",n.net_charge.value_counts().sort_index().to_dict())
# unexpected: any change not explained by v2 vetoes
print("changes without a v2 veto record:",int((d.why=='other').sum()))
# compounds with moves
mv=d[d.why=='imine->amine']; print("moved compounds:",len(mv)); print(mv[['final_smiles','final_smiles_v2']].head(5).to_string())
for i in ['C800-0017','C200-7454','C200-7613','1682-3513+LIB_0129','D667-0140+LIB_1649','3455-0554+LIB_0344','4657-0155']:
    if i in d.index: print(i,d.loc[i,'net_charge'],'->',d.loc[i,'net_charge_v2'],d.loc[i,'why'])
    else: print(i,'unchanged', b.loc[i,'net_charge'])
# zwitterions
def zw(s):
    m=Chem.MolFromSmiles(s); nit=Chem.MolFromSmarts('[N+,n+;$([N+](=O)[O-]),$([n+][O-]),$([N+][O-])]')
    ox={i for x in m.GetSubstructMatches(nit) for i in x}
    ox|={a.GetIdx() for a in m.GetAtoms() if a.GetFormalCharge()<0 and any(nb.GetIdx() in ox for nb in a.GetNeighbors())}
    return any(a.GetFormalCharge()>0 and a.GetIdx() not in ox for a in m.GetAtoms()) and any(a.GetFormalCharge()<0 and a.GetIdx() not in ox for a in m.GetAtoms())
print("zwitterions  base:",int(b.final_smiles.apply(zw).sum()),"  v2:",int(n.final_smiles.apply(zw).sum()))
d.to_csv("changed_states_v2.csv")
