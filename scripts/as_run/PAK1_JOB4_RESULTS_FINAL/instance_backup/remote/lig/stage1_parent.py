# STAGE 1: neutral parent structure for each compound (largest fragment, neutralised). usage: stage1_parent.py source.sdf parents.csv
import sys, csv
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors, Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")
src, out = sys.argv[1], sys.argv[2]
w = csv.writer(open(out, "w", newline=""))
w.writerow(["ligand_id","source_n_heavy","source_n_frags","source_charge","parent_neutral_smiles","parent_n_heavy","parent_charge","n_stereo_assigned","n_stereo_unassigned","formula","mw"])
n = bad = 0
for m in Chem.ForwardSDMolSupplier(src, sanitize=False, removeHs=False):
    if m is None: bad += 1; continue
    pid = m.GetProp("IDNUMBER"); n += 1
    try:
        m.UpdatePropertyCache(strict=False); Chem.SanitizeMol(m, catchErrors=True); mh = Chem.RemoveHs(m)
        frags = Chem.GetMolFrags(mh, asMols=True); big = max(frags, key=lambda x: x.GetNumHeavyAtoms())
        par = rdMolStandardize.Uncharger().uncharge(big)
        try: cen = Chem.FindMolChiralCenters(par, includeUnassigned=True, useLegacyImplementation=False)
        except Exception: cen = []   # CIP labelling can fail on exotic centres; stereo itself is unaffected
        w.writerow([pid, mh.GetNumHeavyAtoms(), len(frags), Chem.GetFormalCharge(mh), Chem.MolToSmiles(par), par.GetNumHeavyAtoms(), Chem.GetFormalCharge(par),
                    sum(1 for c in cen if c[1] != "?"), sum(1 for c in cen if c[1] == "?"), rdMolDescriptors.CalcMolFormula(par), round(Descriptors.MolWt(par), 2)])
    except Exception as e:
        bad += 1; w.writerow([pid, "", "", "", "", "", "", "", "", "FAILED " + str(e)[:60], ""])
print(f"stage1: read {n}, failures {bad}")
