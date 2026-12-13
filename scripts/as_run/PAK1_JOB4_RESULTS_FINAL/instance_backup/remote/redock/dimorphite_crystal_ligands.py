# Dimorphite-DL on the three crystal ligands (compounds 1, 11, 2 = 4PV, 4OQ, 4OR) vs the pipeline's MolGpKa state.
import csv, importlib.metadata as md
import dimorphite_dl as dd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open("/root/molgpka/redock/parents.csv"))}
mg = {r["ligand_id"]: r for r in csv.DictReader(open("/root/molgpka/redock/states.csv"))}
q = lambda s: Chem.GetFormalCharge(Chem.MolFromSmiles(s))
import json
STATES = {}
print("Dimorphite-DL", md.version("dimorphite-dl"), "| pH 7.4")
for i in ("NVS1_4PV", "NVS11_4OQ", "NVS2_4OR"):
    allst = dd.protonate_smiles(par[i], ph_min=7.4, ph_max=7.4, precision=1.0); one = dd.protonate_smiles(par[i], ph_min=7.4, ph_max=7.4, precision=0.0)
    print(f"\n{i}: parent {par[i]}\n  MolGpKa (pipeline) : charge {mg[i]['net_charge']:>2}  {mg[i]['final_smiles']}")
    print(f"  Dimorphite precision 0.0 (single state): " + " | ".join(f"charge {q(s):+d} {s}" for s in one))
    print(f"  Dimorphite precision 1.0 ({len(allst)} states within +-1 pH):")
    for s in allst: print(f"      charge {q(s):+d}  {s}")
    STATES[i] = allst

json.dump(STATES, open("/root/molgpka/redock/dimorphite_states.json", "w"))
