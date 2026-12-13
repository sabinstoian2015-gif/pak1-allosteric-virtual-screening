# Literal redock: ligand coordinates taken from the ORIGINAL deposited crystal PDB files (chain-specific), no hydrogens, no re-protonation;
# docked with Uni-Dock v1.1.0 --scoring vina --exhaustiveness 32 --num_modes 9 --seed 42, 25 A box (job2_shared_config centres), into the matching repaired receptor.
import os, subprocess, csv, glob
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from openbabel import pybel
RDLogger.DisableLog("rdApp.*")
W = os.environ.get("RAWDIR", "/root/molgpka/redock/raw"); os.makedirs(W, exist_ok=True)
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open("/root/molgpka/redock/parents.csv"))}
RC = "/root/molgpka/receptors"
P = [("4zloA", "4ZLO.pdb", "A", "4PV", "NVS1_4PV", f"{RC}/4zloA_receptor_H.pdbqt", "42.569 4.944 -16.727"),
     ("4zjiA", "4ZJI.pdb", "B", "4OQ", "NVS11_4OQ", f"{RC}/4zjiA_receptor_H.pdbqt", "-31.938 47.232 14.324"),
     ("4zjiD", "4ZJI.pdb", "D", "4OQ", "NVS11_4OQ", f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "21.239 9.624 39.401"),
     ("4zjjA", "4ZJJ.pdb", "A", "4OR", "NVS2_4OR", f"{RC}/4zjjA_receptor_H.pdbqt", "12.890 45.403 43.635")]
procs = []
for i, (rec, f, ch, res, lid, rpdbqt, cen) in enumerate(P):
    lines = [l for l in open(f"/root/molgpka/ref/{f}") if l.startswith("HETATM") and l[17:20] == res and l[21] == ch]
    pdb = f"{W}/{rec}_{res}_crystal.pdb"; open(pdb, "w").write("".join(lines) + "END\n")
    mol = next(pybel.readfile("pdb", pdb)); q = f"{W}/{rec}_{res}.pdbqt"; mol.write("pdbqt", q, overwrite=True)
    od = f"{W}/out_{rec}"; os.makedirs(od, exist_ok=True); cx, cy, cz = cen.split()
    cmd = ["/root/molgpka/bin/unidock", "--receptor", rpdbqt, "--gpu_batch", q, "--center_x", cx, "--center_y", cy, "--center_z", cz, "--size_x", "25", "--size_y", "25", "--size_z", "25",
           "--scoring", "vina", "--exhaustiveness", os.environ.get("EXH", "32"), "--num_modes", "9", "--seed", "42", "--dir", od, "--verbosity", "1"]
    procs.append((rec, subprocess.Popen(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(i)), stdout=open(f"{od}.log", "w"), stderr=subprocess.STDOUT)))
    print(f"{rec}: {len(lines)} crystal ligand atoms from {f} chain {ch} ({res}); torsions in PDBQT: {[l.strip() for l in open(q) if 'TORSDOF' in l]}")
for rec, p in procs: print(rec, "unidock exit", p.wait())
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
for rec, f, ch, res, lid, rpdbqt, cen in P:
    tm = Chem.RemoveHs(Chem.MolFromSmiles(par[lid]))
    xt = AllChem.AssignBondOrdersFromTemplate(tm, Chem.RemoveHs(Chem.MolFromPDBBlock(open(f"{W}/{rec}_{res}_crystal.pdb").read(), removeHs=False, proximityBonding=True)))
    out = glob.glob(f"{W}/out_{rec}/*_out.pdbqt")[0]; poses = []; cur = None
    for l in open(out):
        if l.startswith("MODEL"): cur = {"s": None, "a": []}
        elif l.startswith("REMARK VINA RESULT") and cur is not None: cur["s"] = float(l.split()[3])
        elif l.startswith(("ATOM", "HETATM")) and cur is not None:
            e = EL.get(l[77:79].strip(), l[77:79].strip())
            if e != "H": cur["a"].append(l[:66].ljust(76) + f"{e:>2s}\n")
        elif l.startswith("ENDMDL"): poses.append(cur); cur = None
    rm = []
    for p in poses:
        m = AllChem.AssignBondOrdersFromTemplate(tm, Chem.MolFromPDBBlock("".join(p["a"]) + "END\n", removeHs=False, proximityBonding=True))
        rm.append(rdMolAlign.CalcRMS(m, xt))
    b = int(np.argmin(rm))
    print(f"RESULT {rec} ({res}, crystal chain {ch}): top-ranked pose score {poses[0]['s']:.2f} kcal/mol, RMSD {rm[0]:.2f} A | {len(poses)} modes, best RMSD {rm[b]:.2f} A (mode {b+1}) | all: " + " ".join(f"{x:.1f}" for x in rm))
