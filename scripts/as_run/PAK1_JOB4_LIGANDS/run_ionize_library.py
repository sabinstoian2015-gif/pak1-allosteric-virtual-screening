import sys, csv, collections
sys.path.insert(0, ".")
from ionize_rules import *
import dimorphite_dl as dd
from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*')
rows = []; fail = 0; n = 0
for m in Chem.ForwardSDMolSupplier("source_6996.sdf", sanitize=False, removeHs=False):
    if m is None: fail += 1; continue
    pid = m.GetProp("IDNUMBER"); n += 1
    try:
        m.UpdatePropertyCache(strict=False); Chem.SanitizeMol(m, catchErrors=True)
        mh = Chem.RemoveHs(m); par = neutral_parent(mh)
        out, fired, flags, q = assign(par)
        psmi = Chem.MolToSmiles(par); osmi = Chem.MolToSmiles(out)
        rows.append(dict(ligand_id=pid, parent_neutral_smiles=psmi, final_smiles=osmi, net_charge=q,
                         original_formal_charge=Chem.GetFormalCharge(mh),
                         groups="; ".join(f"{a}[{d}]" for a, _, _, d in fired), n_charged_sites=len(fired),
                         rule_flags=" | ".join(flags), status="OK"))
    except Exception as e:
        rows.append(dict(ligand_id=pid, parent_neutral_smiles="", final_smiles="", net_charge="", original_formal_charge="", groups="", n_charged_sites=0, rule_flags="", status="FAILED: "+str(e)[:80])); fail += 1
print("read", n, "failures", fail)
with open("ligand_states.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
