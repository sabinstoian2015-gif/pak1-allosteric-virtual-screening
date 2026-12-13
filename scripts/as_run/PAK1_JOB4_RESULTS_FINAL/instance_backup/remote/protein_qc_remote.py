# Re-verifies the four receptors ON THE INSTANCE exactly as they will be docked: PDB (Dock Prep) -> PDBQT, box, ligand clash, hydrogens, provenance hashes.
import sys, os, hashlib, re
sys.path.insert(0, "/root/molgpka/remote")
import stage_qc as S
from stage_qc import chk
R = "/root/molgpka"; REF = f"{R}/ref"; DP = f"{R}/receptors_pdb"; Q = f"{R}/receptors"
# 4zjiD: the SWISS-MODEL input with the Gln413 side chain removed on purpose (CG, CD, OE1, NE2 of model residue 167) + CB re-placed by the Ala mutation
txt = [l for l in open(f"{REF}/4zjiD.pdb") if not (l.startswith("ATOM") and int(l[22:26]) == 167 and l[12:16].strip() in ("CG", "CD", "OE1", "NE2"))]
open(f"{R}/ref/4zjiD_GlnToAla_reference.pdb", "w").write("".join(txt))
cfg = {"4zloA": (f"{REF}/4zloAmodel.pdb", "4PV", (42.569, 4.944, -16.727), 248, "4zloAdockprep.pdb", "4zloA_receptor_H.pdbqt", 0.002, ""),
       "4zjiA": (f"{REF}/4zjiAmodel.pdb", "4OQ", (-31.938, 47.232, 14.324), 246, "4zjiAdockprep.pdb", "4zjiA_receptor_H.pdbqt", 0.002, ""),
       "4zjiD": (f"{REF}/4zjiD_GlnToAla_reference.pdb", "4OQ", (21.239, 9.624, 39.401), 246, "4zjiDdockprepglnchangedtoala.pdb", "4zjiD_Gln413Ala_receptor_H.pdbqt", 0.15, "[declared: Gln413->Ala, CB re-placed]"),
       "4zjjA": (f"{REF}/4zjjAmodel.pdb", "4OR", (12.890, 45.403, 43.635), 246, "4zjjAdockprep.pdb", "4zjjA_receptor_H.pdbqt", 0.002, "")}
LOCAL_SHA = {l.split()[0]: l.split()[-1].split("/")[-1] for l in open(f"{R}/ref/upload_checksums_local.txt")} if os.path.exists(f"{R}/ref/upload_checksums_local.txt") else {}
for t, (ref, lig, cen, off, pdb, pq, tol, note) in cfg.items():
    A, res = S.stage_R1(t, f"{DP}/{pdb}", ref, tol, note)
    S.stage_R2(t, f"{DP}/{pdb}", f"{Q}/{pq}")
    L = S.stage_R3(t, f"{DP}/{pdb}", f"{REF}/{ {'4zloA':'4zloAmodel.pdb','4zjiA':'4zjiAmodel.pdb','4zjiD':'4zjiD.pdb','4zjjA':'4zjjAmodel.pdb'}[t] }", lig, cen)
    S.stage_R4(t, f"{DP}/{pdb}", L); S.stage_R5(t, f"{DP}/{pdb}", L, off)
    sha = hashlib.sha256(open(f"{Q}/{pq}", "rb").read()).hexdigest()
    chk(f"R6 {t}", "PDBQT identical to the locally verified file", sha in LOCAL_SHA, f"sha256 {sha[:12]} {'matches the locally verified file' if sha in LOCAL_SHA else 'NOT in the locally verified list'}")
nf = sum(1 for x in S.RES if x[2] == "FAIL"); nw = sum(1 for x in S.RES if x[2] == "WARN")
for s, n, r, d in S.RES: print(f"{r:5s} [{s}] {n}\n        {d}")
print(f"\nPROTEIN CHECKS: {len(S.RES)} checks, {nf} FAIL, {nw} WARN -> {'CLEARED' if nf == 0 else 'BLOCKED'}")
sys.exit(1 if nf else 0)
