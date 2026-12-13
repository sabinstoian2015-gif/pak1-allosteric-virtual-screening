#!/usr/bin/env python3
"""Stages L2 (ligand PDBQT), D2 (docking output sanity), G1 (GNINA output sanity). Read-only. Samples files for speed."""
import csv, glob, os, random, sys, collections
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import stage_qc as Q
from stage_qc import chk

def pdbqt_atoms(path, first_model_only=True):
    xyz, types, n = [], [], 0
    for l in open(path):
        if l.startswith("ENDMDL"): break
        if l.startswith(("ATOM", "HETATM")):
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])]); types.append(l[77:80].strip() or l.split()[-1])
    return np.array(xyz), types

def stage_L2(lig_dir, n=300, seed=1):
    S = "L2 ligand PDBQT"; files = sorted(glob.glob(os.path.join(lig_dir, "*.pdbqt"))); random.Random(seed).shuffle(files); files = files[:n]
    bad_t = bad_n = bad_tor = 0
    for f in files:
        xyz, t = pdbqt_atoms(f)
        if len(xyz) == 0: bad_n += 1
        if set(t) - {"C", "A", "N", "NA", "OA", "O", "S", "SA", "HD", "F", "Cl", "Br", "I", "P", "B"}: bad_t += 1
        ntor = int([l for l in open(f) if "active torsions" in l][0].split()[1]) if any("active torsions" in l for l in open(f)) else -1
        if ntor < 0 or ntor > 20: bad_tor += 1
    chk(S, f"sample of {len(files)}: no empty files", bad_n == 0, f"{bad_n} empty")
    chk(S, "only standard AutoDock atom types", bad_t == 0, f"{bad_t} files with unusual types")
    chk(S, "torsion count present and <=20", bad_tor == 0, f"{bad_tor} files")

def stage_D2(dock_dir, center, lig_dir, n=400, seed=1, box=25.0):
    S = f"D2 docking {os.path.basename(dock_dir.rstrip('/'))}"; files = sorted(glob.glob(os.path.join(dock_dir, "*_out.pdbqt"))); random.Random(seed).shuffle(files); files = files[:n]
    pos = outside = natom = 0; scores = []
    for f in files:
        sc = None
        for l in open(f):
            if l.startswith("REMARK VINA RESULT:"): sc = float(l.split()[3]); break
        scores.append(sc if sc is not None else np.nan)
        xyz, _ = pdbqt_atoms(f)
        if sc is None or sc > 0: pos += 1
        if (np.abs(xyz.mean(0) - np.array(center)) > box / 2).any(): outside += 1
        lf = os.path.join(lig_dir, os.path.basename(f).replace("_out.pdbqt", ".pdbqt"))
        if os.path.exists(lf) and len(pdbqt_atoms(lf)[0]) != len(xyz): natom += 1
    s = np.array(scores)
    chk(S, f"sample {len(files)}: scores all negative and finite", pos == 0 and np.isfinite(s).all(), f"{pos} positive/missing; range {np.nanmin(s):.1f}..{np.nanmax(s):.1f}")
    chk(S, "pose centroid inside the box", outside == 0, f"{outside} outside")
    chk(S, "atom count of pose = ligand input", natom == 0, f"{natom} mismatches")

def stage_G1(csv_path, max_pos=0.05, max_far=0.10):
    S = "G1 GNINA"; rows = list(csv.DictReader(open(csv_path)))
    ok = [r for r in rows if r["status"] == "OK"]
    aff = np.array([float(r["minimizedAffinity"]) for r in ok]); rmsd = np.array([float(r["minimizedRMSD"]) for r in ok])
    chk(S, "every pair finished OK", len(ok) == len(rows), f"{len(ok)}/{len(rows)}")
    chk(S, f"positive minimizedAffinity <= {max_pos:.0%}", (aff > 0).mean() <= max_pos, f"{(aff>0).mean():.1%} positive (median {np.median(aff):.2f})")
    chk(S, f"poses moved >2 A <= {max_far:.0%}", (rmsd > 2).mean() <= max_far, f"{(rmsd>2).mean():.1%} moved >2 A (median {np.median(rmsd):.2f})")

if __name__ == "__main__":
    B = "<PROJECT_ROOT>/"
    stage_L2(B + "PAK1_Job1_deliverables/outputs/ligand_pdbqt")
    stage_D2(B + "PAK1_JOB3_CLEAN_REDOCK/docking/4loA", (42.569, 4.944, -16.727), B + "PAK1_Job1_deliverables/outputs/ligand_pdbqt")
    stage_G1(B + "PAK1_JOB3_CLEAN_REDOCK/outputs/JOB3E_gnina_results.csv")
    for s, n, r, d in Q.RES: print(f"{r:5s} [{s}] {n}\n        {d}")
