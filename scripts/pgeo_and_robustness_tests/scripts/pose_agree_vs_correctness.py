"""Does cross-receptor pose agreement separate correct from incorrect cross-docked poses?
4 crystal ligands x 4 receptors (cross-docking, Vina exh 16).  Agreement is computed exactly as the pipeline's
pose_agreement.py does: receptor frames -> 4zloA with receptor_to_4zloA_transform.json, symmetry-tolerant RMSD
(nearest same-element heavy atom both ways, sqrt(0.5*(mean a^2 + mean b^2))), group = a receptor plus the receptors
within 2.0 A of it, largest group over the 4 centres.  Correctness = top-pose RMSD <= 2 A to the ligand's own crystal pose
(values from crossdock_log.txt).  Read-only; prints a report.
"""
import json, glob, itertools
import numpy as np
B = "<PROJECT_ROOT>/"
T = json.load(open(B + "job4alternate ranking consensus V3 mmgbsa/receptor_to_4zloA_transform.json"))
X = B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/redock/cross/"
RECS = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]
LIGS = {"4PV_A": "4PV", "4OQ_B": "4OQ chain B", "4OQ_D": "4OQ chain D", "4OR_A": "4OR"}
OWN = {"4PV_A": "4zloA", "4OQ_B": "4zjiA", "4OQ_D": "4zjiD", "4OR_A": "4zjjA"}
RMSD = {"4PV_A": [0.18, 3.14, 0.53, 1.19], "4OQ_B": [6.16, 0.28, 10.59, 0.44], "4OQ_D": [0.68, 3.22, 0.29, 0.96], "4OR_A": [5.82, 0.91, 5.13, 0.25]}
EL = {'C': 'C', 'A': 'C', 'N': 'N', 'NA': 'N', 'NS': 'N', 'OA': 'O', 'OS': 'O', 'O': 'O', 'SA': 'S', 'S': 'S', 'F': 'F', 'Cl': 'Cl', 'CL': 'Cl', 'Br': 'Br', 'BR': 'Br', 'I': 'I', 'P': 'P'}
def read_top(path):
    xyz, el = [], []
    for l in open(path):
        if l.startswith("ENDMDL"): break
        if l.startswith(("ATOM", "HETATM")):
            t = l[77:79].strip(); e = EL.get(t, EL.get(t[:1], None))
            if e is None: continue
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54]))); el.append(e)
    return np.array(xyz), np.array(el)
def sym_rmsd(A, ea, Bm, eb):
    D = np.linalg.norm(A[:, None] - Bm[None], axis=2)
    D = np.where(ea[:, None] == eb[None, :], D, 99.0)
    a = D.min(axis=1); b = D.min(axis=0); a = a[a < 99]; b = b[b < 99]
    return float(np.sqrt(0.5 * ((a ** 2).mean() + (b ** 2).mean())))
def tf(x, rec):
    R = np.array(T[rec]["rotation"]); t = np.array(T[rec]["translation"]); return x @ R.T + t
res = {}
for lig in LIGS:
    P = {}
    for r in RECS:
        xyz, el = read_top(glob.glob(f"{X}out_{lig}__{r}/*_out.pdbqt")[0]); P[r] = (tf(xyz, r), el)
    res[lig] = np.array([[sym_rmsd(*P[a], *P[b]) if a != b else 0.0 for b in RECS] for a in RECS])
d = [res[l][i, j] for l in LIGS for i, j in itertools.combinations([k for k in range(4) if RMSD[l][k] <= 2], 2)]
print(f"transform check: mean pairwise sym-RMSD among CORRECT poses {np.mean(d):.2f} A (max {np.max(d):.2f}, n={len(d)})")
print("\nPose agreement across receptors vs correctness (pipeline definition, 2.0 A)")
rows = []
for lig, M in res.items():
    ok = [RMSD[lig][i] <= 2 for i in range(4)]
    best = (1, [0])
    for c in range(4):
        mem = [c] + [j for j in range(4) if j != c and M[c, j] <= 2.0]
        if len(mem) > best[0]: best = (len(mem), mem)
    grp = best[1]
    print(f"{LIGS[lig]:13s} correct: {[RECS[i] for i in range(4) if ok[i]]}  group(2A) size {best[0]}: {[RECS[i] for i in sorted(grp)]}  group purely correct: {all(ok[i] for i in grp)}  group == all correct: {sorted(grp) == [i for i in range(4) if ok[i]]}")
    wrong = [i for i in range(4) if not ok[i]]
    if len(wrong) > 1:
        print("    pairwise sym-RMSD among WRONG poses:", {f"{RECS[a]}-{RECS[b]}": round(float(M[a, b]), 1) for a, b in itertools.combinations(wrong, 2)})
    print("    min sym-RMSD of each wrong pose to any correct pose:", {RECS[w]: round(float(min(M[w, c] for c in range(4) if ok[c])), 1) for w in wrong})
    for i in range(4): rows.append((lig, RECS[i], ok[i], i in grp, RECS[i] == OWN[lig]))
n = lambda f: sum(1 for r in rows if f(r))
print("\nall 16 poses: in group & correct", n(lambda r: r[3] and r[2]), "| in group & wrong", n(lambda r: r[3] and not r[2]), "| outside & correct", n(lambda r: not r[3] and r[2]), "| outside & wrong", n(lambda r: not r[3] and not r[2]))
print("12 cross-docked:  in group & correct", n(lambda r: r[3] and r[2] and not r[4]), "| in group & wrong", n(lambda r: r[3] and not r[2] and not r[4]), "| outside & correct", n(lambda r: not r[3] and r[2] and not r[4]), "| outside & wrong", n(lambda r: not r[3] and not r[2] and not r[4]))

print("\nfull sym-RMSD matrices (A), order", RECS)
for lig, M in res.items():
    print(LIGS[lig]); print(np.round(M, 2))
