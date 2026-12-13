# usage: check5_docking.py <ligand_id_list> <outroot>   -- every ligand x receptor output must exist and be sane
import sys, os, glob, collections
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
import numpy as np
ids = [l.strip() for l in open(sys.argv[1]) if l.strip()]; root = sys.argv[2]; LP = "/root/molgpka/work_dw/ligand_pdbqt"
CEN = {"4zloA": (42.569, 4.944, -16.727), "4zjiA": (-31.938, 47.232, 14.324), "4zjiD": (21.239, 9.624, 39.401), "4zjjA": (12.890, 45.403, 43.635)}
def natoms(p): return sum(1 for l in open(p) if l.startswith(("ATOM", "HETATM")))
allscore = {}
for r, c in CEN.items():
    have = {os.path.basename(f)[:-10] for f in glob.glob(f"{root}/{r}/*_out.pdbqt")}; miss = [i for i in ids if i not in have]
    check(f"5.1 {r}: every ligand has a docking output", not miss, f"{len(have)}/{len(ids)} present; missing {len(miss)}: {miss[:5]}")
    sc, outside, badn, empty = [], [], [], []
    for i in ids:
        f = f"{root}/{r}/{i}_out.pdbqt"
        if not os.path.exists(f): continue
        s = None; P = []; first = True
        for l in open(f):
            if l.startswith("REMARK VINA RESULT") and s is None: s = float(l.split()[3])
            if l.startswith("ENDMDL"): break
            if l.startswith(("ATOM", "HETATM")): P.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if s is None or not P: empty.append(i); continue
        sc.append(s); P = np.array(P)
        if (np.abs(P.mean(0) - np.array(c)) > 12.5).any(): outside.append(i)
        if len(P) != natoms(f"{LP}/{i}.pdbqt"): badn.append(i)
    sc = np.array(sc); allscore[r] = dict(zip([i for i in ids if os.path.exists(f"{root}/{r}/{i}_out.pdbqt")], sc))
    check(f"5.2 {r}: every output has a score and coordinates", not empty, f"{len(empty)} empty {empty[:4]}")
    check(f"5.3 {r}: top-pose scores negative, finite, > -30 kcal/mol", len(sc) > 0 and (sc < 0).all() and (sc > -30).all() and np.isfinite(sc).all(), f"range {sc.min():.1f} .. {sc.max():.1f}, median {np.median(sc):.2f}")
    check(f"5.4 {r}: pose centroid inside the 25 A box", not outside, f"{len(outside)} outside {outside[:4]}")
    check(f"5.5 {r}: atom count of the pose = ligand input", not badn, f"{len(badn)} {badn[:4]}")
common = [i for i in ids if all(i in allscore[r] for r in CEN)]
check("5.6 every ligand scored on all four receptors (ensemble complete)", len(common) == len(ids), f"{len(common)}/{len(ids)}")
if len(common) > 5:
    M = np.array([[allscore[r][i] for r in CEN] for i in common]); cm = np.corrcoef(M.T)
    check("5.7 receptor-to-receptor score correlation reported", True, "pairwise Pearson " + " ".join(f"{a}-{b}:{cm[x][y]:.2f}" for x, a in enumerate(CEN) for y, b in enumerate(CEN) if y > x), "WARN")
done("STAGE 5 docking")
