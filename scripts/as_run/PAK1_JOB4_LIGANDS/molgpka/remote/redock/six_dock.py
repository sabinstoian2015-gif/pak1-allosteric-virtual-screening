# Docking matrix: ligands {6-compound series (pipeline PDBQT, hydrogens, MolGpKa state) + 4 raw-PDB crystal ligands (HETATM straight from the PDB)} x receptors {4} x receptor sets {H: Job4 Dock Prep, noH: Job3 SWISS-MODEL no hydrogens, raw: crystal chains straight from the PDB, heavy atoms}
#   x engines {unidock (Vina scoring, GPU), vinaxb (AutoDock Vina-XB 1.1.2 + halogen-bond term, CPU)}.   exhaustiveness 16, seed 42, num_modes 9, 25 A boxes.   Output: /root/molgpka/vinaxb_work
import os, glob, csv, subprocess, sys, itertools
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "/root/molgpka/remote/lig"); from chk import check, done
X = "/root/molgpka/vinaxb_work"; UD = "/root/molgpka/bin/unidock"; XB = f"{X}/vinaxb/linux/vinaXB"; RC = "/root/molgpka/receptors"; RAW = "/root/molgpka/raw_crystal/receptors"; NH = "/root/molgpka/noH_exh125/receptors_noH"; NAT = "/root/molgpka/redock/native"
CEN = {"4zloA": (42.569, 4.944, -16.727), "4zjiA": (-31.938, 47.232, 14.324), "4zjiD": (21.239, 9.624, 39.401), "4zjjA": (12.890, 45.403, 43.635)}
SETS = {"H": {"4zloA": f"{RC}/4zloA_receptor_H.pdbqt", "4zjiA": f"{RC}/4zjiA_receptor_H.pdbqt", "4zjiD": f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "4zjjA": f"{RC}/4zjjA_receptor_H.pdbqt"},
        "noH": {"4zloA": f"{NH}/4loA_receptor_clean.pdbqt", "4zjiA": f"{NH}/4ziA_receptor_clean.pdbqt", "4zjiD": f"{NH}/4ziD_receptor_clean.pdbqt", "4zjjA": f"{NH}/4zjA_receptor_clean.pdbqt"},
        "raw": {r: f"{RAW}/{r}_rawnoH.pdbqt" for r in CEN}}
# (name, pdbqt, ic50, own receptor, native pdb for RMSD)
LIG = [("c1", "/root/molgpka/work_six/ligand_pdbqt/compound_1.pdbqt", 12000, "4zloA", "NVS1_4PV"), ("c5", "/root/molgpka/work_six/ligand_pdbqt/compound_5.pdbqt", 900, None, None), ("c11", "/root/molgpka/work_six/ligand_pdbqt/compound_11.pdbqt", 323, "4zjiA", "NVS11_4OQ"),
       ("c13", "/root/molgpka/work_six/ligand_pdbqt/compound_13.pdbqt", 190, None, None), ("c2", "/root/molgpka/work_six/ligand_pdbqt/compound_2.pdbqt", 18, "4zjjA", "NVS2_4OR"), ("c3", "/root/molgpka/work_six/ligand_pdbqt/compound_3.pdbqt", 5.2, None, None),
       ("raw4PV", "/root/molgpka/redock/cross/4PV_A.pdbqt", 12000, "4zloA", "NVS1_4PV"), ("raw4OQ_B", "/root/molgpka/redock/cross/4OQ_B.pdbqt", 323, "4zjiA", "NVS11_4OQ"), ("raw4OQ_D", "/root/molgpka/redock/cross/4OQ_D.pdbqt", 323, "4zjiD", "NVS11_4OQ_D"), ("raw4OR", "/root/molgpka/redock/cross/4OR_A.pdbqt", 18, "4zjjA", "NVS2_4OR")]
def heavy_lines(path, first_only=True):
    out = []
    for l in open(path):
        if first_only and l.startswith("ENDMDL"): break
        if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD"): out.append(l)
    return out
def xyz(l): return [float(l[30:38]), float(l[38:46]), float(l[46:54])]
def elem(l): return {"A": "C", "NA": "N", "OA": "O", "SA": "S"}.get(l[77:79].strip(), l[77:79].strip().upper())
def top(path):
    for l in open(path):
        if l.startswith("REMARK VINA") and "RESULT" in l: return float(l.split()[3])      # Uni-Dock: "REMARK VINA RESULT", Vina-XB: "REMARK VINAXB RESULT" (1 decimal only)
def nmodes(path): return sum(1 for l in open(path) if l.startswith("ENDMDL"))
jobs = [(e, s, l, r) for e in ("unidock", "vinaxb") for s in SETS for l in LIG for r in CEN]
def one(a):
    k, (e, s, l, r) = a; od = f"{X}/runs/{e}_{s}/{l[0]}__{r}"; os.makedirs(od, exist_ok=True); cx, cy, cz = CEN[r]; rec = SETS[s][r]
    if not glob.glob(f"{od}/*out.pdbqt"):
        if e == "unidock":
            cmd = [UD, "--receptor", rec, "--gpu_batch", l[1], "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25", "--scoring", "vina", "--exhaustiveness", "16", "--num_modes", "9", "--seed", "42", "--dir", od, "--verbosity", "1"]
            p = subprocess.run(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(k % 8)), capture_output=True, text=True, timeout=3600)
        else:
            cmd = [XB, "--receptor", rec, "--ligand", l[1], "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25", "--exhaustiveness", "16", "--num_modes", "9", "--seed", "42", "--cpu", "2", "--out", f"{od}/{l[0]}_out.pdbqt", "--log", f"{od}/log.txt"]
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        open(od + ".log", "w").write((p.stdout + p.stderr)[-1500:])
    o = glob.glob(f"{od}/*out.pdbqt"); d = dict(engine=e, rec_set=s, ligand=l[0], ic50_nM=l[2], receptor=r, own=int(r == l[3]), top_score=top(o[0]) if o else None, n_modes=nmodes(o[0]) if o else 0)
    if o and r == l[3] and l[4]:
        ref = heavy_lines(f"{NAT}/{l[4]}.pdbqt"); pose = heavy_lines(o[0])
        if [elem(x) for x in ref] == [elem(x) for x in pose]: d["rmsd_own"] = float(np.sqrt(np.mean(np.sum((np.array([xyz(x) for x in ref]) - np.array([xyz(x) for x in pose])) ** 2, axis=1))))
        else: d["rmsd_own"] = None; d["rmsd_note"] = "element sequence differs"
    return d
if __name__ == "__main__":
    # input checks before docking
    for l in LIG: check(f"D0 ligand file exists: {l[0]}", os.path.exists(l[1]), l[1])
    for s, d in SETS.items():
        for r, p in d.items(): check(f"D0 receptor exists: {s}/{r}", os.path.exists(p), p)
    for l in LIG:
        if l[4]:
            ref = heavy_lines(f"{NAT}/{l[4]}.pdbqt"); lg = heavy_lines(l[1]); same = [elem(x) for x in ref] == [elem(x) for x in lg]
            dev = float(np.sqrt(np.mean(np.sum((np.array([xyz(x) for x in ref]) - np.array([xyz(x) for x in lg])) ** 2, axis=1)))) if same else None
            check(f"D1 {l[0]}: input ligand heavy atoms are the native crystal coordinates (same order, RMSD < 0.05 A)", same and dev is not None and dev < 0.05, f"RMSD {dev}")
    done_ok = True
    with ThreadPoolExecutor(36) as ex: rows = list(ex.map(one, enumerate(jobs)))
    cols = list(dict.fromkeys(k for r in rows for k in r)); w = csv.DictWriter(open(f"{X}/six_dock_results.csv", "w", newline=""), fieldnames=cols, restval=""); w.writeheader(); w.writerows(rows)
    check("D2 all dockings produced a pose", all(r["top_score"] is not None for r in rows), f"{sum(1 for r in rows if r['top_score'] is None)} missing of {len(rows)}")
    check("D3 all top scores negative", all(r["top_score"] < 0 for r in rows if r["top_score"] is not None), "")
    done("six_dock")
