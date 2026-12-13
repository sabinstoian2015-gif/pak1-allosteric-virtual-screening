# CROSS-DOCKING: every crystal ligand (crystal conformer, extracted from its NATIVE PDB, no hydrogens, no re-protonation) docked into ALL four receptors.
# Uni-Dock v1.1.0 --scoring vina --exhaustiveness 16 --num_modes 9 --seed 42, 25 A boxes. RMSD of every pose is measured against the ligand's own crystal pose
# after superposing the ligand's source crystal onto the receptor (Calpha of the pocket residues, real numbering) so cross-docked poses can be judged.
import os, subprocess, glob, csv, itertools
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from scipy.stats import spearmanr
from openbabel import pybel
RDLogger.DisableLog("rdApp.*")
EXH = os.environ.get("EXH", "16"); W = "/root/molgpka/redock/cross"; os.makedirs(W, exist_ok=True); REF = "/root/molgpka/ref"; RC = "/root/molgpka/receptors"
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open("/root/molgpka/redock/parents.csv"))}
LIG = [("4PV (cpd 1, 12000 nM)", "NVS1_4PV", "4PV", "4ZLO.pdb", "A", 12000), ("4OQ chain B (cpd 11, 323 nM)", "NVS11_4OQ", "4OQ", "4ZJI.pdb", "B", 323), ("4OQ chain D (cpd 11, 323 nM)", "NVS11_4OQ", "4OQ", "4ZJI.pdb", "D", 323), ("4OR (cpd 2, 18 nM)", "NVS2_4OR", "4OR", "4ZJJ.pdb", "A", 18)]
REC = [("4zloA", "4zloAmodel.pdb", 248, f"{RC}/4zloA_receptor_H.pdbqt", (42.569, 4.944, -16.727)), ("4zjiA(=ch B)", "4zjiAmodel.pdb", 246, f"{RC}/4zjiA_receptor_H.pdbqt", (-31.938, 47.232, 14.324)),
       ("4zjiD", "4zjiD.pdb", 246, f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", (21.239, 9.624, 39.401)), ("4zjjA", "4zjjAmodel.pdb", 246, f"{RC}/4zjjA_receptor_H.pdbqt", (12.890, 45.403, 43.635))]
def ca(path, chain=None, off=0):
    return {int(l[22:26]) + off: np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) for l in open(path) if l.startswith("ATOM") and l[12:16].strip() == "CA" and (chain is None or l[21] == chain)}
def heavy_atoms(path, chain):
    return [(int(l[22:26]), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])) for l in open(path) if l.startswith("ATOM") and l[21] == chain and not l[12:16].strip().startswith("H")]
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0); U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc)); d = np.sign(np.linalg.det(Vt.T @ U.T)); return Vt.T @ np.diag([1, 1, d]) @ U.T, pc, qc
# 1) ligands from the native PDBs -> PDB + PDBQT
for name, lid, res, f, ch, ic in LIG:
    L = [l for l in open(f"{REF}/{f}") if l.startswith("HETATM") and l[17:20] == res and l[21] == ch]; tag = f"{res}_{ch}"
    open(f"{W}/{tag}.pdb", "w").write("".join(L) + "END\n"); next(pybel.readfile("pdb", f"{W}/{tag}.pdb")).write("pdbqt", f"{W}/{tag}.pdbqt", overwrite=True)
# 2) 16 dockings, 8 GPUs, two waves
jobs = [(l, r) for l in LIG for r in REC]; procs = []
def launch(i, l, r):
    tag = f"{l[2]}_{l[4]}__{r[0].split('(')[0]}"; od = f"{W}/out_{tag}"; os.makedirs(od, exist_ok=True); cx, cy, cz = r[4]
    cmd = ["/root/molgpka/bin/unidock", "--receptor", r[3], "--gpu_batch", f"{W}/{l[2]}_{l[4]}.pdbqt", "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25",
           "--scoring", "vina", "--exhaustiveness", EXH, "--num_modes", "9", "--seed", "42", "--dir", od, "--verbosity", "1"]
    return subprocess.Popen(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(i % 8)), stdout=open(od + ".log", "w"), stderr=subprocess.STDOUT), tag, l, r
for wave in (jobs[:8], jobs[8:]):
    ps = [launch(i, l, r) for i, (l, r) in enumerate(wave)]; [p[0].wait() for p in ps]; procs += ps
print("dockings finished; exit codes:", [p[0].returncode for p in procs], flush=True)
# 3) analysis
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
def poses(path):
    out, cur = [], None
    for l in open(path):
        if l.startswith("MODEL"): cur = {"s": None, "a": []}
        elif l.startswith("REMARK VINA RESULT") and cur is not None: cur["s"] = float(l.split()[3])
        elif l.startswith(("ATOM", "HETATM")) and cur is not None:
            e = EL.get(l[77:79].strip(), l[77:79].strip())
            if e != "H": cur["a"].append(l[:66].ljust(76) + f"{e:>2s}\n")
        elif l.startswith("ENDMDL"): out.append(cur); cur = None
    return out
SC, RM, NOTE = {}, {}, []
for p, tag, l, r in procs:
    name, lid, res, f, ch, ic = l; tm = Chem.RemoveHs(Chem.MolFromSmiles(par[lid]))
    # crystal ligand coordinates of the SOURCE structure, moved into the RECEPTOR's frame via the pocket Calpha superposition
    lig = [(ln, np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])) for ln in open(f"{REF}/{f}") if ln.startswith("HETATM") and ln[17:20] == res and ln[21] == ch]
    src_ca = ca(f"{REF}/{f}", ch); rec_ca = ca(f"{REF}/{r[1]}", None, r[2])
    pocket = sorted({k for k, x in heavy_atoms(f"{REF}/{f}", ch) if min(np.linalg.norm(x - c[1]) for c in lig) < 8.0} & set(src_ca) & set(rec_ca))
    R, pc, qc = kabsch(np.array([src_ca[k] for k in pocket]), np.array([rec_ca[k] for k in pocket])); fit = np.sqrt((((np.array([src_ca[k] for k in pocket]) - pc) @ R.T + qc - np.array([rec_ca[k] for k in pocket])) ** 2).sum(1).mean())
    blk = "".join(ln[:30] + "".join(f"{v:8.3f}" for v in ((x - pc) @ R.T + qc)) + ln[54:] for ln, x in lig) + "END\n"
    xt = AllChem.AssignBondOrdersFromTemplate(tm, Chem.RemoveHs(Chem.MolFromPDBBlock(blk, removeHs=False, proximityBonding=True)))
    ps = poses(glob.glob(f"{W}/out_{tag}/*_out.pdbqt")[0]); rm = [rdMolAlign.CalcRMS(AllChem.AssignBondOrdersFromTemplate(tm, Chem.MolFromPDBBlock("".join(q["a"]) + "END\n", removeHs=False, proximityBonding=True)), xt) for q in ps]
    SC[(name, r[0])] = ps[0]["s"]; RM[(name, r[0])] = (rm[0], min(rm), len(ps), len([x for x in rm if x < 2.0])); NOTE.append((name, r[0], len(pocket), fit))
names = [l[0] for l in LIG]; recs = [r[0] for r in REC]
print(f"\nTOP-POSE VINA SCORE (kcal/mol), exhaustiveness {EXH}, seed 42   [rows = ligand from its native PDB; columns = receptor]")
print(f"{'':32s}" + "".join(f"{r:>14s}" for r in recs))
for n in names: print(f"{n:32s}" + "".join(f"{SC[(n, r)]:14.2f}" for r in recs))
print("\nTOP-RANKED POSE RMSD to the ligand's own crystal pose, in the receptor frame (A)   [* = within 2 A]   (best of all modes in brackets)")
print(f"{'':32s}" + "".join(f"{r:>20s}" for r in recs))
for n in names: print(f"{n:32s}" + "".join(f"{RM[(n, r)][0]:9.2f}{'*' if RM[(n, r)][0] < 2 else ' '} ({RM[(n, r)][1]:5.2f})" for r in recs))
print("\nsuperposition quality (pocket residues, Calpha RMSD after fit):", sorted({(a, b, n, round(f, 2)) for a, b, n, f in NOTE if a.startswith("4PV") or b.startswith("4zloA")}, key=lambda x: -x[3])[:3], "... (full list in the log file)")
print("\nRANKING OF THE LIGANDS WITHIN EACH RECEPTOR vs the article potency order (IC50: 4OR 18 nM < 4OQ 323 nM < 4PV 12000 nM)")
ic = {n: l[5] for n, l in zip(names, LIG)}
for r in recs:
    order = sorted(names, key=lambda n: SC[(n, r)]); rho = spearmanr([-np.log10(ic[n]) for n in names], [-SC[(n, r)] for n in names])[0]
    print(f"  {r:14s} Vina best -> worst: " + "  >  ".join(f"{n.split(' (')[0]} ({SC[(n, r)]:.2f})" for n in order) + f"   | Spearman vs potency (4 ligands, 2 of them the same compound): {rho:+.2f}")
