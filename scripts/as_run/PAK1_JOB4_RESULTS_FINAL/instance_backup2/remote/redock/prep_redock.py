# Builds the input table for the crystal-ligand redock from the article-compound SMILES (CCD SMILES for compounds 1, 11, 2).
import json, csv, os
from rdkit import Chem
d = {x["name"]: x for x in json.load(open("/root/molgpka/ref/ligand_prep_summary.json"))}
pairs = [("NVS1_4PV", "compound_1"), ("NVS11_4OQ", "compound_11"), ("NVS2_4OR", "compound_2")]
os.makedirs("/root/molgpka/redock", exist_ok=True)
w = csv.writer(open("/root/molgpka/redock/parents.csv", "w", newline="")); w.writerow(["ligand_id", "parent_neutral_smiles", "parent_charge"])
for lid, nm in pairs:
    m = Chem.MolFromSmiles(d[nm]["orig_smiles"]); assert Chem.GetFormalCharge(m) == 0
    w.writerow([lid, Chem.MolToSmiles(m), 0]); print(lid, Chem.MolToSmiles(m), "heavy atoms", m.GetNumHeavyAtoms())
