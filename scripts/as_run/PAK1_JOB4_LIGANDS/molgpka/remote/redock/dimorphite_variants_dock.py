# Dock every Dimorphite-DL state (pH 7.4, +-1) of the three crystal ligands, STARTING FROM THE CRYSTAL CONFORMER (so only protonation differs),
# Uni-Dock v1.1.0 --scoring vina --exhaustiveness 32 --num_modes 9 --seed 42, 25 A boxes; one docking per GPU in parallel; symmetry-aware heavy-atom RMSD to the crystal ligand.
import os, json, csv, subprocess, glob
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from openbabel import pybel
RDLogger.DisableLog("rdApp.*")
W = "/root/molgpka/redock"; O = f"{W}/dim"; os.makedirs(O, exist_ok=True); RC = "/root/molgpka/receptors"
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open(f"{W}/parents.csv"))}
pip = {r["ligand_id"]: r["final_smiles"] for r in csv.DictReader(open(f"{W}/states.csv"))}
S = json.load(open(f"{W}/dimorphite_states.json"))
P = [("4zloA", "NVS1_4PV", "4PV", f"{RC}/4zloA_receptor_H.pdbqt", "42.569 4.944 -16.727"), ("4zjiA", "NVS11_4OQ", "4OQ", f"{RC}/4zjiA_receptor_H.pdbqt", "-31.938 47.232 14.324"),
     ("4zjiD", "NVS11_4OQ", "4OQ", f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "21.239 9.624 39.401"), ("4zjjA", "NVS2_4OR", "4OR", f"{RC}/4zjjA_receptor_H.pdbqt", "12.890 45.403 43.635")]
q = lambda s: Chem.GetFormalCharge(Chem.MolFromSmiles(s))
def build(rec, res, lid, smi, path):
    tm = Chem.RemoveHs(Chem.MolFromSmiles(par[lid]))
    xt = Chem.RemoveHs(Chem.MolFromPDBBlock(open(f"{W}/raw/{rec}_{res}_crystal.pdb").read(), removeHs=False, proximityBonding=True))
    ch = Chem.RemoveHs(Chem.MolFromSmiles(smi), Chem.RemoveHsParameters())
    m = AllChem.AssignBondOrdersFromTemplate(ch, xt); Chem.SanitizeMol(m); mh = Chem.AddHs(m, addCoords=True)      # crystal heavy atoms + charged state + hydrogens
    pos = {tuple(round(x, 3) for x in mh.GetConformer().GetAtomPosition(a.GetIdx())) for a in mh.GetAtoms() if a.GetSymbol() == "N" and a.GetFormalCharge() > 0}
    ob = pybel.readstring("mol", Chem.MolToMolBlock(mh)); ob.calccharges("gasteiger"); out = []
    for l in ob.write("pdbqt").splitlines():
        if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() == "NA" and (round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3)) in pos: l = l[:77] + "N " + l[79:]
        out.append(l)
    open(path, "w").write("\n".join(out) + "\n"); return Chem.GetFormalCharge(mh), sum(1 for l in out if l.startswith("ATOM") and l[77:79].strip() == "HD")
jobs = []
for rec, lid, res, rp, cen in P:
    for k, smi in enumerate(S[lid]):
        tag = f"{rec}_{res}_D{k}"; pq = f"{O}/{tag}.pdbqt"; chg, hd = build(rec, res, lid, smi, pq); cx, cy, cz = cen.split(); od = f"{O}/out_{tag}"; os.makedirs(od, exist_ok=True)
        jobs.append((tag, rec, res, lid, smi, chg, hd, od, ["/root/molgpka/bin/unidock", "--receptor", rp, "--gpu_batch", pq, "--center_x", cx, "--center_y", cy, "--center_z", cz, "--size_x", "25", "--size_y", "25", "--size_z", "25", "--scoring", "vina", "--exhaustiveness", "32", "--num_modes", "9", "--seed", "42", "--verbosity", "1"]))
procs = [subprocess.Popen(j[8] + ["--dir", j[7]], env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(g % 8)), stdout=open(j[7] + ".log", "w"), stderr=subprocess.STDOUT) for g, j in enumerate(jobs)]
print(f"{len(jobs)} dockings launched on {min(len(jobs), 8)} GPUs; exit codes:", [p.wait() for p in procs], flush=True)
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
for tag, rec, res, lid, smi, chg, hd, od, _ in jobs:
    tm = Chem.RemoveHs(Chem.MolFromSmiles(par[lid]))
    xt = AllChem.AssignBondOrdersFromTemplate(tm, Chem.RemoveHs(Chem.MolFromPDBBlock(open(f"{W}/raw/{rec}_{res}_crystal.pdb").read(), removeHs=False, proximityBonding=True)))
    poses, cur = [], None
    for l in open(glob.glob(od + "/*_out.pdbqt")[0]):
        if l.startswith("MODEL"): cur = {"s": None, "a": []}
        elif l.startswith("REMARK VINA RESULT") and cur is not None: cur["s"] = float(l.split()[3])
        elif l.startswith(("ATOM", "HETATM")) and cur is not None:
            e = EL.get(l[77:79].strip(), l[77:79].strip())
            if e != "H": cur["a"].append(l[:66].ljust(76) + f"{e:>2s}\n")
        elif l.startswith("ENDMDL"): poses.append(cur); cur = None
    rm = [rdMolAlign.CalcRMS(AllChem.AssignBondOrdersFromTemplate(tm, Chem.MolFromPDBBlock("".join(p["a"]) + "END\n", removeHs=False, proximityBonding=True)), xt) for p in poses]
    b = int(np.argmin(rm)); same = "SAME AS PIPELINE" if smi == pip[lid] or Chem.MolToSmiles(Chem.MolFromSmiles(smi), isomericSmiles=False) == Chem.MolToSmiles(Chem.MolFromSmiles(pip[lid]), isomericSmiles=False) else "differs from pipeline"
    print(f"RESULT {rec} {res} Dimorphite state {tag[-2:]} (charge {chg:+d}, {hd} donor H, {same}): top-ranked score {poses[0]['s']:.2f}, RMSD {rm[0]:.2f} A | {len(poses)} modes, best RMSD {rm[b]:.2f} A (mode {b+1}) | {smi}")
