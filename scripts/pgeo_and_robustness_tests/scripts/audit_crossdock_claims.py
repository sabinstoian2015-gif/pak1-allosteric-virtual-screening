"""Check the cross-docking sentence of the manuscript (P101): shape RMSD <= 0.34 A, 4-9 A from the crystal site, B/D crystal poses differ by ~1.4 A.  Read-only."""
import glob, numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
RDLogger.DisableLog("rdApp.*")
B = "<PROJECT_ROOT>/PAK1_JOB4_RESULTS_FINAL/instance_backup2/"
REF = B + "ref/"; OUT = B + "redock/cross/"
SMI = {"4OQ": "CCN1c2ccc(F)cc2N=C(N2CCN(C)CC2)c2cc(Cl)ccc21"}          # compound 11 (neutral parent) = 4OQ, from work_six/source_6.sdf
tm = Chem.RemoveHs(Chem.MolFromSmiles(SMI["4OQ"]))
xyz = lambda l: np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
def ca(path, chain=None, off=0): return {int(l[22:26]) + off: xyz(l) for l in open(path) if l.startswith("ATOM") and l[12:16].strip() == "CA" and (chain is None or l[21] == chain)}
def heavy(path, chain): return [(int(l[22:26]), xyz(l)) for l in open(path) if l.startswith("ATOM") and l[21] == chain and not l[12:16].strip().startswith("H")]
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0); U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc)); d = np.sign(np.linalg.det(Vt.T @ U.T)); return Vt.T @ np.diag([1, 1, d]) @ U.T, pc, qc
def crystal_in_frame(f, res, ch, model, off):
    lig = [(ln, xyz(ln)) for ln in open(REF + f) if ln.startswith("HETATM") and ln[17:20] == res and ln[21] == ch]
    src, rec = ca(REF + f, ch), ca(REF + model, None, off)
    pocket = sorted({k for k, x in heavy(REF + f, ch) if min(np.linalg.norm(x - c[1]) for c in lig) < 8.0} & set(src) & set(rec))
    R, pc, qc = kabsch(np.array([src[k] for k in pocket]), np.array([rec[k] for k in pocket]))
    blk = "".join(ln[:30] + "".join(f"{v:8.3f}" for v in ((x - pc) @ R.T + qc)) + ln[54:] for ln, x in lig) + "END\n"
    return AllChem.AssignBondOrdersFromTemplate(tm, Chem.RemoveHs(Chem.MolFromPDBBlock(blk, removeHs=False, proximityBonding=True)))
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
def top_pose(path):
    atoms, on = [], False
    for l in open(path):
        if l.startswith("MODEL"): on = True
        elif l.startswith(("ATOM", "HETATM")) and on:
            e = EL.get(l[77:79].strip(), l[77:79].strip())
            if e != "H": atoms.append(l[:66].ljust(76) + f"{e:>2s}\n")
        elif l.startswith("ENDMDL"): break
    return AllChem.AssignBondOrdersFromTemplate(tm, Chem.MolFromPDBBlock("".join(atoms) + "END\n", removeHs=False, proximityBonding=True))
cent = lambda m: m.GetConformer().GetPositions().mean(0)
recs = {"4zloA": ("4zloAmodel.pdb", 248), "4zjiA": ("4zjiAmodel.pdb", 246), "4zjiD": ("4zjiD.pdb", 246), "4zjjA": ("4zjjAmodel.pdb", 246)}
print("The three 4OQ failures named in the manuscript (P101):")
print("%-26s %12s %16s %22s" % ("pair", "RMSD (Table 2)", "shape RMSD (A)", "centroid shift (A)"))
res = []
for tag, ch, rname in (("4OQ_B", "B", "4zloA"), ("4OQ_B", "B", "4zjiD"), ("4OQ_D", "D", "4zjiA")):
    xt = crystal_in_frame("4ZJI.pdb", "4OQ", ch, *recs[rname])
    pose = top_pose(glob.glob(OUT + "out_%s__%s/*_out.pdbqt" % (tag, rname))[0])
    rm = rdMolAlign.CalcRMS(pose, xt)
    p2 = Chem.Mol(pose); shape = rdMolAlign.GetBestRMS(p2, Chem.Mol(xt))
    shift = float(np.linalg.norm(cent(pose) - cent(xt)))
    res.append((rm, shape, shift)); print("%-26s %12.2f %16.2f %22.2f" % ("%s in %s" % (tag, rname), rm, shape, shift))
print("claimed: Table 2 values 6.16, 10.59, 3.22 | shape RMSD <= 0.34 | 4-9 A from the crystal site")
print("found:   shape RMSD max %.2f | centroid shifts %.1f-%.1f A" % (max(r[1] for r in res), min(r[2] for r in res), max(r[2] for r in res)))
# crystal poses of chains B and D: chain D's pose placed in chain B's frame vs chain B's pose
xt_D_in_B = crystal_in_frame("4ZJI.pdb", "4OQ", "D", *recs["4zjiA"])
xt_B_in_B = crystal_in_frame("4ZJI.pdb", "4OQ", "B", *recs["4zjiA"])
print("\n4OQ chain D crystal pose in the chain-B frame vs chain B crystal pose: RMSD %.2f A (manuscript: 'about 1.4 A')" % rdMolAlign.CalcRMS(xt_D_in_B, xt_B_in_B))
xt_B_in_D = crystal_in_frame("4ZJI.pdb", "4OQ", "B", *recs["4zjiD"]); xt_D_in_D = crystal_in_frame("4ZJI.pdb", "4OQ", "D", *recs["4zjiD"])
print("4OQ chain B crystal pose in the chain-D frame vs chain D crystal pose: RMSD %.2f A" % rdMolAlign.CalcRMS(xt_B_in_D, xt_D_in_D))

# ---------------------------------------------------------------- same quantities in the pipeline's GLOBAL frame (all four receptors on 4zloA)
import json
T = json.load(open("<PROJECT_ROOT>/job4alternate ranking consensus V3 mmgbsa/receptor_to_4zloA_transform.json"))
def moved(mol, rec):
    m = Chem.Mol(mol); conf = m.GetConformer(); X = conf.GetPositions() @ np.array(T[rec]["rotation"]).T + np.array(T[rec]["translation"])
    for i, x in enumerate(X): conf.SetAtomPosition(i, x.tolist())
    return m
def crystal_native(ch):
    lig = "".join(ln for ln in open(REF + "4ZJI.pdb") if ln.startswith("HETATM") and ln[17:20] == "4OQ" and ln[21] == ch) + "END\n"
    return AllChem.AssignBondOrdersFromTemplate(tm, Chem.RemoveHs(Chem.MolFromPDBBlock(lig, removeHs=False, proximityBonding=True)))
srcframe = {"B": "4zjiA", "D": "4zjiD"}
print("\nGLOBAL frame (all receptors superposed on 4zloA; the frame of Pgeo and of the pocket-volume analysis):")
print("%-26s %14s %20s" % ("pair", "RMSD (A)", "centroid shift (A)"))
for tag, ch, rname in (("4OQ_B", "B", "4zloA"), ("4OQ_B", "B", "4zjiD"), ("4OQ_D", "D", "4zjiA")):
    pose = top_pose(glob.glob(OUT + "out_%s__%s/*_out.pdbqt" % (tag, rname))[0])
    pose_g = moved(pose, rname); xt_g = moved(crystal_native(ch), srcframe[ch])
    print("%-26s %14.2f %20.2f" % ("%s in %s" % (tag, rname), rdMolAlign.CalcRMS(pose_g, xt_g), float(np.linalg.norm(cent(pose_g) - cent(xt_g)))))
b_g = moved(crystal_native("B"), "4zjiA"); d_g = moved(crystal_native("D"), "4zjiD")
print("4OQ chain B vs chain D crystal poses, global frame: RMSD %.2f A" % rdMolAlign.CalcRMS(b_g, d_g))
print("4OQ chain B vs chain D crystal poses, best-fit alignment of the two ligands: RMSD %.2f A" % rdMolAlign.GetBestRMS(Chem.Mol(b_g), Chem.Mol(d_g)))
