# Diagnostic ligand inputs that separate the two differences between condition A (pipeline conformer + protonated) and B (crystal conformer, no H):
#  V1: pipeline conformer, NEUTRAL ligand (built by the normal stage 3/4 scripts from a states table whose final_smiles = neutral parent)
#  V4: CRYSTAL conformer + hydrogens + the pipeline's protonation state (charge placed exactly as in condition A)
import csv, os, subprocess, sys
from rdkit import Chem
from rdkit.Chem import AllChem
from openbabel import pybel
W = "/root/molgpka/redock"; os.makedirs(f"{W}/neutral", exist_ok=True); os.makedirs(f"{W}/crystprot", exist_ok=True)
par = list(csv.DictReader(open(f"{W}/parents.csv"))); st = {r["ligand_id"]: r for r in csv.DictReader(open(f"{W}/states.csv"))}
with open(f"{W}/neutral/states.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["ligand_id", "parent_smiles", "final_smiles", "net_charge"])
    for r in par: w.writerow([r["ligand_id"], r["parent_neutral_smiles"], r["parent_neutral_smiles"], 0])
R = "/root/molgpka/remote/lig"
for cmd in (["stage3_3d.py", f"{W}/neutral/states.csv", f"{W}/neutral/ligands_3d.sdf"], ["stage4_pdbqt.py", f"{W}/neutral/ligands_3d.sdf", f"{W}/neutral/ligand_pdbqt", f"{W}/neutral/manifest.csv"]):
    print(subprocess.run([sys.executable, "-W", "ignore", f"{R}/{cmd[0]}"] + cmd[1:], capture_output=True, text=True).stdout.strip())
REF = [("NVS1_4PV", "/root/molgpka/ref/4zloAmodel.pdb", "4PV"), ("NVS11_4OQ", "/root/molgpka/ref/4zjiAmodel.pdb", "4OQ"), ("NVS11_4OQ_D", "/root/molgpka/ref/4zjiD.pdb", "4OQ"), ("NVS2_4OR", "/root/molgpka/ref/4zjjAmodel.pdb", "4OR")]
for lid, f, res in REF:
    base = lid.replace("_D", ""); blk = "".join(l for l in open(f) if l.startswith("HETATM") and l[17:20] == res) + "END\n"
    xt = Chem.RemoveHs(Chem.MolFromPDBBlock(blk, removeHs=False, proximityBonding=True))
    charged = Chem.MolFromSmiles(st[base]["final_smiles"])                       # the pipeline's protonation state
    charged = Chem.RemoveHs(charged, Chem.RemoveHsParameters())
    m = AllChem.AssignBondOrdersFromTemplate(charged, xt)                        # crystal heavy atoms with the charged template's bonds and charges
    Chem.SanitizeMol(m); mh = Chem.AddHs(m, addCoords=True)
    ob = pybel.readstring("mol", Chem.MolToMolBlock(mh)); ob.calccharges("gasteiger"); ob.write("pdbqt", f"{W}/crystprot/{lid}.pdbqt", overwrite=True)
    print(lid, "crystal conformer + pipeline protonation; heavy atoms", m.GetNumHeavyAtoms(), "net charge", Chem.GetFormalCharge(mh), "H added", sum(1 for a in mh.GetAtoms() if a.GetAtomicNum() == 1))
