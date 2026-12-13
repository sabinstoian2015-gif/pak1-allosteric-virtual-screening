# Symmetry-aware heavy-atom RMSD of every docked pose to the crystal ligand (no re-alignment: receptor and ligand share the crystal frame).
import glob, os, re, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
RDLogger.DisableLog("rdApp.*")
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
TEMPLATE = {"4PV": "NVS1_4PV", "4OQ": "NVS11_4OQ", "4OR": "NVS2_4OR"}
import csv
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open("/root/molgpka/redock/parents.csv"))}
def tmpl(res): return Chem.RemoveHs(Chem.MolFromSmiles(par[TEMPLATE[res]]))
def crystal(f, res):
    blk = "".join(l for l in open(f) if l.startswith("HETATM") and l[17:20] == res) + "END\n"
    m = Chem.MolFromPDBBlock(blk, removeHs=False, proximityBonding=True); m = Chem.RemoveHs(m)
    return AllChem.AssignBondOrdersFromTemplate(tmpl(res), m)
def poses(path):
    out, cur = [], None
    for l in open(path):
        if l.startswith("MODEL"): cur = {"score": None, "atoms": []}
        elif l.startswith("REMARK VINA RESULT") and cur is not None: cur["score"] = float(l.split()[3])
        elif l.startswith(("ATOM", "HETATM")) and cur is not None:
            t = l[77:79].strip(); e = EL.get(t, t)
            if e == "H": continue
            cur["atoms"].append(l[:66].ljust(76) + f"{e:>2s}\n")      # keep columns 1-66 (name, coordinates), put the element in columns 77-78 for RDKit
        elif l.startswith("ENDMDL"): out.append(cur); cur = None
    return out
def pose_mol(p, res):
    blk = "".join(p["atoms"]) + "END\n"
    m = Chem.MolFromPDBBlock(blk, removeHs=False, proximityBonding=True)
    return AllChem.AssignBondOrdersFromTemplate(tmpl(res), m)
REF = {"4zloA": ("/root/molgpka/ref/4zloAmodel.pdb", "4PV"), "4zjiA": ("/root/molgpka/ref/4zjiAmodel.pdb", "4OQ"), "4zjiD": ("/root/molgpka/ref/4zjiD.pdb", "4OQ"), "4zjjA": ("/root/molgpka/ref/4zjjAmodel.pdb", "4OR")}
rows = []
OUT = sys.argv[1] if len(sys.argv) > 1 else "/root/molgpka/redock/out"
for d in sorted(glob.glob(OUT + "/*/")):
    tag = os.path.basename(d.rstrip("/")); cond, rec, res = tag.split("_"); f, r = REF[rec]
    xtal = crystal(f, res); files = glob.glob(d + "*_out.pdbqt")
    if not files: rows.append((tag, "NO OUTPUT")); continue
    ps = poses(files[0]); rm = []
    for p in ps:
        try:
            m = pose_mol(p, res); assert m.GetNumHeavyAtoms() == xtal.GetNumHeavyAtoms(), (m.GetNumHeavyAtoms(), xtal.GetNumHeavyAtoms())
            rm.append(rdMolAlign.CalcRMS(m, xtal))      # symmetry-aware, NOT aligned
        except Exception as e:
            rm.append(float("nan")); print("  pose mapping failed:", tag, str(e)[:80])
    best = int(np.nanargmin(rm))
    rows.append((tag, f"modes {len(ps)} | top-ranked pose score {ps[0]['score']:.2f} RMSD {rm[0]:.2f} A | best of {len(ps)}: mode {best+1} RMSD {rm[best]:.2f} A (score {ps[best]['score']:.2f}) | all RMSD " + " ".join(f"{x:.1f}" for x in rm)))
for r in rows: print(r[0], "->", r[1])
