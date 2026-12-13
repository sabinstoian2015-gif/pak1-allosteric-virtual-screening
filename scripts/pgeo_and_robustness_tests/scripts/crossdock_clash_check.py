"""READ-ONLY geometry check, nothing is docked or re-ranked.

Question: how close does a crystal ligand come to the atoms of another receptor, and does the number depend on the superposition?
Two alignments are compared for the 12 non-cognate (+4 cognate) ligand/receptor pairs of the cross-docking experiment:

  A  "cross-dock frame": the alignment used by redock/crossdock.py (Job 4): Kabsch fit of the Calpha atoms of the pocket residues
     (residues of the source chain with a heavy atom < 8.0 A from the ligand, present in source and receptor model), source crystal
     ligand moved into the receptor's own frame.  This is the frame in which the cross-docking RMSDs of Table 1 (3.14, 5.82, 6.16,
     10.59 ... A) were measured.  Reimplemented here from the script (geometry only; the script itself is not run).
  B  "pipeline frame": the global Calpha superposition of the four receptors onto 4zloA (receptor_to_4zloA_transform.json), as used
     by the Pgeo pose-agreement axis and by scripts/pocket_volume.py.  Numbers copied from results_stats/pocket_volume_crossfit.csv.

Distances: minimum over ligand heavy atoms x receptor atoms of the docking receptor files (receptors/*.pdbqt, Dock Prep + hydrogens);
reported for receptor heavy atoms only and for all receptor atoms (polar H included).
Outputs: results_stats/crossdock_clash_check.csv, results_stats/crossdock_clash_check_log.txt
"""
import csv, os
import numpy as np

B = "<PROJECT_ROOT>/"
REF = B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/ref"
RC = B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/receptors"
OUT = B + "PAK1_PGEO_TEST/results_stats/"
LIG = [("4PV (cpd 1)", "4PV", "4ZLO.pdb", "A"), ("4OQ chain B (cpd 11)", "4OQ", "4ZJI.pdb", "B"),
       ("4OQ chain D (cpd 11)", "4OQ", "4ZJI.pdb", "D"), ("4OR (cpd 2)", "4OR", "4ZJJ.pdb", "A")]
REC = [("4zloA", "4zloAmodel.pdb", 248, "4zloA_receptor_H.pdbqt"), ("4zjiA", "4zjiAmodel.pdb", 246, "4zjiA_receptor_H.pdbqt"),
       ("4zjiD", "4zjiD.pdb", 246, "4zjiD_Gln413Ala_receptor_H.pdbqt"), ("4zjjA", "4zjjAmodel.pdb", 246, "4zjjA_receptor_H.pdbqt")]
log = []
def say(s=""):
    print(s); log.append(s)

xyz = lambda l: np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
def ca(path, chain=None, off=0):
    return {int(l[22:26]) + off: xyz(l) for l in open(path) if l.startswith("ATOM") and l[12:16].strip() == "CA" and (chain is None or l[21] == chain)}
def heavy_atoms(path, chain):
    return [(int(l[22:26]), xyz(l)) for l in open(path) if l.startswith("ATOM") and l[21] == chain and not l[12:16].strip().startswith("H")]
def kabsch(P, Q):                      # identical to crossdock.py
    pc, qc = P.mean(0), Q.mean(0); U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc)); d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, pc, qc
KEEP = {}
TYPES = []
def pdbqt_atoms(path):
    xs, heavy = [], []
    TYPES.clear()
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")):
            t = l.split()[-1]
            xs.append(xyz(l)); heavy.append(t not in ("H", "HD")); TYPES.append(t)
    return np.array(xs), np.array(heavy)
def mindist(a, b):
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    return float(d.min()), d

# pipeline-frame numbers (alignment B) from my earlier pocket analysis
pipe = {}
for r in csv.DictReader(open(OUT + "pocket_volume_crossfit.csv")):
    pipe[(r["ligand"], r["receptor"])] = float(r["min_heavy_atom_distance_A"])

rows = []
for name, res, f, ch in LIG:
    lig = [(ln, xyz(ln)) for ln in open(f"{REF}/{f}") if ln.startswith("HETATM") and ln[17:20] == res and ln[21] == ch]
    lig_h = [(ln, x) for ln, x in lig if not ln[12:16].strip().startswith("H")]
    for rname, rmodel, off, rpdbqt in REC:
        src_ca = ca(f"{REF}/{f}", ch); rec_ca = ca(f"{REF}/{rmodel}", None, off)
        pocket = sorted({k for k, x in heavy_atoms(f"{REF}/{f}", ch) if min(np.linalg.norm(x - c[1]) for c in lig) < 8.0} & set(src_ca) & set(rec_ca))
        P = np.array([src_ca[k] for k in pocket]); Q = np.array([rec_ca[k] for k in pocket])
        R, pc, qc = kabsch(P, Q)
        fit = float(np.sqrt((((P - pc) @ R.T + qc - Q) ** 2).sum(1).mean()))
        L = np.array([(x - pc) @ R.T + qc for _, x in lig_h])
        rx, hv = pdbqt_atoms(f"{RC}/{rpdbqt}")
        dh, Dh = mindist(L, rx[hv]); da, Da = mindist(L, rx)
        key = (res + "_" + ch, rname)
        KEEP[(name, rname)] = (L, [ln[76:78].strip().upper() or ln[12:16].strip()[0] for ln, _ in lig_h], rx[hv], [t for t, h in zip(TYPES, hv) if h])
        rows.append(dict(ligand=name, receptor=rname, pocket_residues=len(pocket), calpha_fit_rmsd_A=round(fit, 2),
                         min_dist_heavy_A=round(dh, 2), min_dist_all_atoms_A=round(da, 2),
                         ligand_heavy_atoms_lt_2A_of_receptor_heavy=int((Dh.min(1) < 2.0).sum()),
                         pipeline_frame_min_heavy_A=pipe.get(key, "")))
say("Alignment A = cross-docking script's pocket-Calpha fit (receptor's own frame); alignment B = pipeline global fit onto 4zloA")
say("Check of the reimplementation against crossdock_log.txt ('superposition quality'): expected 4OQ chain B/4zloA 52 res 3.59 A; 4OR/4zloA 60 res 3.38 A; 4OQ chain D/4zloA 47 res 2.68 A")
hdr = ["ligand", "receptor", "pocket_residues", "calpha_fit_rmsd_A", "min_dist_heavy_A", "min_dist_all_atoms_A", "ligand_heavy_atoms_lt_2A_of_receptor_heavy", "pipeline_frame_min_heavy_A"]
say("")
say("%-22s %-6s %6s %9s %14s %13s %9s %13s" % ("ligand", "recept", "n_res", "fit_RMSD", "A: min heavy", "A: min all", "A: <2.0", "B: min heavy"))
for r in rows:
    say("%-22s %-6s %6d %9.2f %14.2f %13.2f %9d %13s" % (r["ligand"], r["receptor"], r["pocket_residues"], r["calpha_fit_rmsd_A"], r["min_dist_heavy_A"],
                                                       r["min_dist_all_atoms_A"], r["ligand_heavy_atoms_lt_2A_of_receptor_heavy"], r["pipeline_frame_min_heavy_A"]))
fails = [("4OQ chain B (cpd 11)", "4zloA"), ("4OQ chain B (cpd 11)", "4zjiD"), ("4OQ chain D (cpd 11)", "4zjiA")]
sel = [r for r in rows if (r["ligand"], r["receptor"]) in fails]
say("")
say("The three 4OQ cases named in the manuscript (4OQ B in 4zloA and 4zjiD, 4OQ D in 4zjiA):")
for r in sel:
    say("  %-22s in %-6s  A: heavy %.2f A, all atoms %.2f A | B: %s A" % (r["ligand"], r["receptor"], r["min_dist_heavy_A"], r["min_dist_all_atoms_A"], r["pipeline_frame_min_heavy_A"]))
say("  range A (heavy atoms): %.2f-%.2f A | range A (all receptor atoms): %.2f-%.2f A | range B: %.2f-%.2f A" % (
    min(r["min_dist_heavy_A"] for r in sel), max(r["min_dist_heavy_A"] for r in sel), min(r["min_dist_all_atoms_A"] for r in sel),
    max(r["min_dist_all_atoms_A"] for r in sel), min(float(r["pipeline_frame_min_heavy_A"]) for r in sel), max(float(r["pipeline_frame_min_heavy_A"]) for r in sel)))

# ------------------------------------------------------------------ part 2: does the steric-overlap separation hold in the cross-dock frame?
from scipy.spatial import cKDTree
from scipy import stats as sstats
import re
RAD = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}          # same Bondi radii and default (1.70) as scripts/pocket_volume.py
TYPE2EL = {"A": "C", "C": "C", "N": "N", "NA": "N", "OA": "O", "O": "O", "SA": "S", "S": "S"}
H = 0.5
def overlap_volume(L, lel, R, rtypes):
    lo = L.min(0) - 3.0; hi = L.max(0) + 3.0
    ax = [np.arange(lo[k], hi[k] + H, H) for k in range(3)]
    pts = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
    d, idx = cKDTree(L).query(pts)
    lrad = np.array([RAD.get(e, 1.70) for e in lel])[idx]
    in_lig = d < lrad
    rel = np.array([TYPE2EL.get(t, t.upper()) for t in rtypes])
    clr = np.full(len(pts), 99.0)
    for e in np.unique(rel):
        dd, _ = cKDTree(R[rel == e]).query(pts, distance_upper_bound=8.0)
        clr = np.minimum(clr, np.where(np.isinf(dd), 99.0, dd) - RAD.get(e, 1.70))
    return float((in_lig & (clr < 0)).sum()) * H ** 3
log_txt = open(B + "PAK1_JOB4_RESULTS_FINAL/instance_backup2/crossdock_log.txt").read().split("TOP-RANKED POSE RMSD")[1].splitlines()
rm_lines = [l for l in log_txt if l.startswith(("4PV", "4OQ chain", "4OR"))][:4]
RMSD = {}
for (name, *_), ln in zip(LIG, rm_lines):
    vals = [float(v) for v in re.findall(r"(\d+\.\d+)\*?\s+\(\s*\d+\.\d+\)", ln)]
    assert len(vals) == 4, ln
    for (rname, *_), v in zip(REC, vals): RMSD[(name, rname)] = v
say("")
say("Steric overlap volume (A3) of the crystal ligand with the receptor, cross-dock frame (alignment A), heavy atoms, Bondi radii, 0.5 A grid (same measure as pocket_volume.py)")
ovA = {}
for (name, rname), (L, lel, R, rt) in KEEP.items():
    ovA[(name, rname)] = overlap_volume(L, lel, R, rt)
say("%-22s %-6s %9s %10s %8s" % ("ligand", "recept", "RMSD(A)", "overlap A3", "outcome"))
cog = {"4PV (cpd 1)": "4zloA", "4OQ chain B (cpd 11)": "4zjiA", "4OQ chain D (cpd 11)": "4zjiD", "4OR (cpd 2)": "4zjjA"}
fail, succ = [], []
for (name, rname), o in ovA.items():
    if cog[name] == rname: continue
    ok = RMSD[(name, rname)] < 2.0
    (succ if ok else fail).append(o)
    say("%-22s %-6s %9.2f %10.1f %8s" % (name, rname, RMSD[(name, rname)], o, "success" if ok else "FAIL"))
say("cognate pairs (self-fit), overlap A3: " + ", ".join("%.1f" % ovA[(n, r)] for n, r in cog.items()))
say("")
say("failures (n=%d): %s" % (len(fail), ", ".join("%.1f" % v for v in sorted(fail))))
say("successes (n=%d): %s" % (len(succ), ", ".join("%.1f" % v for v in sorted(succ))))
mw = sstats.mannwhitneyu(fail, succ, alternative="two-sided", method="exact")
nonc = [(n, r) for (n, r) in ovA if cog[n] != r]
rho = sstats.spearmanr([ovA[k] for k in nonc], [RMSD[k] for k in nonc])
say("separation in the cross-dock frame: lowest failure %.1f A3 vs highest success %.1f A3 -> %s" % (min(fail), max(succ), "PERFECT" if min(fail) > max(succ) else "NOT perfect (overlap of the two sets)"))
say("exact Mann-Whitney two-sided p = %.4f | Spearman(overlap, RMSD) over the 12 pairs = %.2f" % (mw.pvalue, rho[0]))
with open(OUT + "crossdock_clash_check_overlap.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["ligand", "receptor", "top_pose_rmsd_A", "overlap_A3_crossdock_frame", "outcome"])
    for (name, rname), o in ovA.items(): w.writerow([name, rname, RMSD[(name, rname)], round(o, 2), "cognate" if cog[name] == rname else ("success" if RMSD[(name, rname)] < 2 else "fail")])

with open(OUT + "crossdock_clash_check.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=hdr); w.writeheader(); [w.writerow({k: r[k] for k in hdr}) for r in rows]
open(OUT + "crossdock_clash_check_log.txt", "w").write("\n".join(log) + "\n")
