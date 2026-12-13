# Cross-docking + potency-ranking matrix on the 3 Novartis compounds (4OR 18 nM > 4OQ 323 nM > 4PV 12000 nM), 4 crystal-ligand copies x 4 receptors, crystal conformers, 25 A boxes.
#   receptor set H   = Job 4 receptors (Dock Prep hydrogens, 4zjiD Gln413->Ala)
#   receptor set noH = Job 3 receptors (NO hydrogens, same heavy-atom coordinates; 4zjiD keeps the rebuilt Gln413)
#   exhaustiveness 16 and 125; seeds 42 (primary), 7, 123 (robustness).  Uni-Dock --scoring vina --num_modes 9.   ALL output in /root/molgpka/noH_exh125
import os, glob, csv, subprocess, sys, itertools
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "/root/molgpka/remote/lig"); from chk import check, done
X = "/root/molgpka/noH_exh125"; CR = "/root/molgpka/redock/cross"; NAT = "/root/molgpka/redock/native"; RC = "/root/molgpka/receptors"; UD = "/root/molgpka/bin/unidock"
LIG = [("4OR_A", "4OR", 18, "4zjjA", "NVS2_4OR"), ("4OQ_B", "4OQ(B)", 323, "4zjiA", "NVS11_4OQ"), ("4OQ_D", "4OQ(D)", 323, "4zjiD", "NVS11_4OQ_D"), ("4PV_A", "4PV", 12000, "4zloA", "NVS1_4PV")]
CEN = {"4zloA": (42.569, 4.944, -16.727), "4zjiA": (-31.938, 47.232, 14.324), "4zjiD": (21.239, 9.624, 39.401), "4zjjA": (12.890, 45.403, 43.635)}
SETS = {"H": {"4zloA": f"{RC}/4zloA_receptor_H.pdbqt", "4zjiA": f"{RC}/4zjiA_receptor_H.pdbqt", "4zjiD": f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "4zjjA": f"{RC}/4zjjA_receptor_H.pdbqt"},
        "noH": {"4zloA": f"{X}/receptors_noH/4loA_receptor_clean.pdbqt", "4zjiA": f"{X}/receptors_noH/4ziA_receptor_clean.pdbqt", "4zjiD": f"{X}/receptors_noH/4ziD_receptor_clean.pdbqt", "4zjjA": f"{X}/receptors_noH/4zjA_receptor_clean.pdbqt"}}
CONF = [(s, e, sd) for s in ("H", "noH") for e in (16, 125) for sd in (42, 7, 123)]
def heavy(path):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(path) if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD")])
def top(path):
    sc = None; xs = []
    for l in open(path):
        if l.startswith("ENDMDL"): break
        if l.startswith("REMARK VINA RESULT") and sc is None: sc = float(l.split()[3])
    return sc
def nmodes(path): return sum(1 for l in open(path) if l.startswith("ENDMDL"))
def first_heavy(path):
    out = []
    for l in open(path):
        if l.startswith("ENDMDL"): break
        if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD"): out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(out)
jobs = [(c, l, r) for c in CONF for l in LIG for r in CEN]
def one(a):
    k, ((s, e, sd), l, r) = a; od = f"{X}/runs/{s}_exh{e}_seed{sd}/{l[0]}__{r}"; os.makedirs(od, exist_ok=True); cx, cy, cz = CEN[r]
    if not glob.glob(f"{od}/*_out.pdbqt"):
        cmd = [UD, "--receptor", SETS[s][r], "--gpu_batch", f"{CR}/{l[0]}.pdbqt", "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25",
               "--scoring", "vina", "--exhaustiveness", str(e), "--num_modes", "9", "--seed", str(sd), "--dir", od, "--verbosity", "1"]
        p = subprocess.run(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(k % 8)), capture_output=True, text=True, timeout=3600); open(od + ".log", "w").write(p.stdout[-2000:] + p.stderr[-1000:])
    o = glob.glob(f"{od}/*_out.pdbqt"); d = dict(rec_set=s, exhaustiveness=e, seed=sd, ligand=l[1], potency_nM=l[2], receptor=r, own=int(r == l[3]), top_score=top(o[0]) if o else None, n_modes=nmodes(o[0]) if o else 0)
    if o and r == l[3]:
        ref = heavy(f"{NAT}/{l[4]}.pdbqt"); pose = first_heavy(o[0]); d["rmsd_own_top_pose"] = float(np.sqrt(((pose - ref) ** 2).sum(1).mean())) if pose.shape == ref.shape else None
    return d
os.makedirs(f"{X}/runs", exist_ok=True)
with ThreadPoolExecutor(8) as ex: rows = list(ex.map(one, enumerate(jobs)))
cols = list(dict.fromkeys(k for r in rows for k in r)); w = csv.DictWriter(open(f"{X}/ranking_matrix_results.csv", "w", newline=""), fieldnames=cols, restval=""); w.writeheader(); w.writerows(rows)
check("M1 every configuration x ligand x receptor docked", len(rows) == len(CONF) * 16 and all(r["top_score"] is not None for r in rows), f"{len(rows)} of {len(CONF)*16}")
check("M2 all runs returned 9 poses", all(r["n_modes"] == 9 for r in rows), f"{sum(1 for r in rows if r['n_modes']!=9)} runs with fewer")
check("M3 all top scores negative", all(r["top_score"] < 0 for r in rows), "")
check("M4 hydrogen-set receptors really differ: H files have HD, noH files have none", all(sum(1 for l in open(p) if l.startswith("ATOM") and l.split()[-1] == "HD") > 0 for p in SETS["H"].values()) and all(sum(1 for l in open(p) if l.startswith("ATOM") and l.split()[-1] == "HD") == 0 for p in SETS["noH"].values()), "")
done("ranking_matrix")
