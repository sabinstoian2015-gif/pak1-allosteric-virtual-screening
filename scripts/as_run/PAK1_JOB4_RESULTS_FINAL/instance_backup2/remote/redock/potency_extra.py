# Potency-ranking test on the 3 Novartis compounds (4OR 18 nM > 4OQ 323 nM > 4PV 12000 nM), 4 crystal-ligand copies x 4 receptors, crystal conformers, seed 42, 25 A boxes.
# ALL output goes to /root/molgpka/potency_extra (nothing else is touched). Methods, clearly separated:
#   VINA      Uni-Dock --scoring vina  (existing cross-dock poses, exhaustiveness 16)            -> baseline, read from redock/cross
#   VINARDO   Uni-Dock --scoring vinardo --exhaustiveness 16 --num_modes 9 (fresh docking)
#   VINARDO_RS  GNINA --scoring vinardo --score_only on the VINA pose (no CNN)
#   GNINA_RS  GNINA --score_only --cnn_scoring rescore on the VINA pose (CNNscore / CNNaffinity / Vina term)
#   GNINA_MIN GNINA --minimize --cnn_scoring rescore on the VINA pose
#   GNINA_DOCK GNINA docking, --scoring vina --cnn_scoring rescore, exhaustiveness 16, same box
import os, re, glob, csv, subprocess, sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "/root/molgpka/remote/lig"); from chk import check, done
X = "/root/molgpka/potency_extra"; CR = "/root/molgpka/redock/cross"; NAT = "/root/molgpka/redock/native"; RC = "/root/molgpka/receptors"; UD = "/root/molgpka/bin/unidock"; GN = "/root/molgpka/bin/gnina"
for d in ("vinardo", "gnina", "poses_in"): os.makedirs(f"{X}/{d}", exist_ok=True)
LIG = [("4OR_A", "4OR", 18, "4zjjA", "NVS2_4OR"), ("4OQ_B", "4OQ(B)", 323, "4zjiA", "NVS11_4OQ"), ("4OQ_D", "4OQ(D)", 323, "4zjiD", "NVS11_4OQ_D"), ("4PV_A", "4PV", 12000, "4zloA", "NVS1_4PV")]
REC = {"4zloA": (f"{RC}/4zloA_receptor_H.pdbqt", (42.569, 4.944, -16.727)), "4zjiA": (f"{RC}/4zjiA_receptor_H.pdbqt", (-31.938, 47.232, 14.324)),
       "4zjiD": (f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", (21.239, 9.624, 39.401)), "4zjjA": (f"{RC}/4zjjA_receptor_H.pdbqt", (12.890, 45.403, 43.635))}
def first_pose(src, dst=None):
    out, sc = [], None
    for l in open(src):
        if l.startswith("MODEL"): continue
        if l.startswith("ENDMDL"): break
        if l.startswith("REMARK VINA RESULT"): sc = float(l.split()[3])
        out.append(l)
    if dst: open(dst, "w").write("".join(out))
    return sc
def heavy(path):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(path) if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD")])
def sdf_heavy(path):
    L = open(path).read().split("\n"); n = int(L[3][:3]); return np.array([[float(L[4+i][0:10]), float(L[4+i][10:20]), float(L[4+i][20:30])] for i in range(n) if L[4+i][31:34].strip() != "H"])
def tags(path):
    t, k = {}, None
    for l in open(path):
        m = re.match(r">\s*<(.+)>", l)
        if m: k = m.group(1); continue
        if k and l.strip(): t.setdefault(k, l.strip()); k = None
        if l.startswith("$$$$"): break
    return t
def rmsd(a, b): return float(np.sqrt(((a - b) ** 2).sum(1).mean())) if a.shape == b.shape else float("nan")
def run(cmd, gpu): return subprocess.run(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu)), capture_output=True, text=True, timeout=900)
rows = []; pairs = [(l, r) for l in LIG for r in REC]
def one(args):
    k, (l, r) = args; lid, lname, pot, own, nat = l; rp, (cx, cy, cz) = REC[r]; gpu = k % 8; tag = f"{lid}__{r}"; d = dict(ligand=lname, potency_nM=pot, receptor=r, own=int(r == own)); lig = f"{CR}/{lid}.pdbqt"
    # --- VINA baseline
    vp = glob.glob(f"{CR}/out_{tag}/*_out.pdbqt"); pin = f"{X}/poses_in/{tag}.pdbqt"
    d["VINA"] = first_pose(vp[0], pin) if vp else None
    # --- VINARDO docking (Uni-Dock)
    od = f"{X}/vinardo/{tag}"; os.makedirs(od, exist_ok=True)
    c = [UD, "--receptor", rp, "--gpu_batch", lig, "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25", "--scoring", "vinardo", "--exhaustiveness", "16", "--num_modes", "9", "--seed", "42", "--dir", od, "--verbosity", "1"]
    p = run(c, gpu); vo = glob.glob(f"{od}/*_out.pdbqt"); d["VINARDO"] = first_pose(vo[0], f"{od}/top1.pdbqt") if vo else None
    # --- GNINA rescoring / minimisation of the Vina pose
    base = [GN, "-r", rp, "-l", pin, "--autobox_ligand", pin, "--autobox_add", "4", "--seed", "42", "--cpu", "2"]
    s = run(base + ["--scoring", "vinardo", "--score_only", "--cnn_scoring", "none"], gpu); m = re.search(r"Affinity:\s+(-?[\d.]+)", s.stdout); d["VINARDO_RS"] = float(m.group(1)) if m else None
    s = run(base + ["--scoring", "vina", "--score_only", "--cnn_scoring", "rescore"], gpu)
    for key, pat in (("GNINA_RS_vina", r"Affinity:\s+(-?[\d.]+)"), ("GNINA_RS_cnnscore", r"CNNscore:\s+(-?[\d.]+)"), ("GNINA_RS_cnnaff", r"CNNaffinity:\s+(-?[\d.]+)")):
        m = re.search(pat, s.stdout); d[key] = float(m.group(1)) if m else None
    mo = f"{X}/gnina/{tag}_min.sdf"; s = run(base + ["--scoring", "vina", "--minimize", "--cnn_scoring", "rescore", "-o", mo], gpu)
    if os.path.exists(mo):
        t = tags(mo); d["GNINA_MIN_vina"] = float(t["minimizedAffinity"]); d["GNINA_MIN_cnnscore"] = float(t["CNNscore"]); d["GNINA_MIN_cnnaff"] = float(t["CNNaffinity"]); d["GNINA_MIN_rmsd_from_vina_pose"] = float(t["minimizedRMSD"])
    go = f"{X}/gnina/{tag}_dock.sdf"
    s = run([GN, "-r", rp, "-l", lig, "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25", "--scoring", "vina", "--cnn_scoring", "rescore", "--exhaustiveness", "16", "--num_modes", "9", "--seed", "42", "--cpu", "2", "-o", go], gpu)
    if os.path.exists(go):
        t = tags(go); d["GNINA_DOCK_vina"] = float(t["minimizedAffinity"]); d["GNINA_DOCK_cnnscore"] = float(t["CNNscore"]); d["GNINA_DOCK_cnnaff"] = float(t["CNNaffinity"])
    # --- own-receptor pose RMSD to the crystal pose (same atom order, no symmetry correction => upper bound)
    if r == own:
        ref = heavy(f"{NAT}/{nat}.pdbqt"); d["rmsd_VINA"] = rmsd(heavy(pin), ref) if os.path.exists(pin) else None
        d["rmsd_VINARDO"] = rmsd(heavy(f"{od}/top1.pdbqt"), ref) if vo else None
        d["rmsd_GNINA_MIN"] = rmsd(sdf_heavy(mo), ref) if os.path.exists(mo) else None; d["rmsd_GNINA_DOCK"] = rmsd(sdf_heavy(go), ref) if os.path.exists(go) else None
    d["unidock_exit"] = p.returncode; return d
with ThreadPoolExecutor(8) as ex: rows = list(ex.map(one, enumerate(pairs)))
cols = list(dict.fromkeys(k for r in rows for k in r)); w = csv.DictWriter(open(f"{X}/potency_extra_results.csv", "w", newline=""), fieldnames=cols, restval=""); w.writeheader(); w.writerows(rows)
check("P1 16 ligand x receptor pairs processed", len(rows) == 16, f"{len(rows)}")
check("P2 Vina baseline poses found for all 16 pairs", all(r.get("VINA") is not None for r in rows), "")
check("P3 Vinardo docking produced a pose for all 16 (Uni-Dock exit 0)", all(r.get("VINARDO") is not None and r["unidock_exit"] == 0 for r in rows), "")
for k in ("VINARDO_RS", "GNINA_RS_cnnaff", "GNINA_MIN_vina", "GNINA_DOCK_vina"): check(f"P4 {k} present for all 16", all(r.get(k) is not None for r in rows), f"{sum(1 for r in rows if r.get(k) is None)} missing")
check("P5 own-receptor Vina baseline scores are negative and < -6", all(r["VINA"] < -6 for r in rows if r["own"]), str([r["VINA"] for r in rows if r["own"]]))
check("P6 no positive minimised/Vinardo/dock affinities", all((r.get(k) is None or r[k] < 0) for r in rows for k in ("VINARDO", "VINARDO_RS", "GNINA_MIN_vina", "GNINA_DOCK_vina")), "")
done("potency_extra")
