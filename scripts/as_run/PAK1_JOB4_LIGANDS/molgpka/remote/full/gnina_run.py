# GNINA v1.3.3 on the TOP Vina pose of every selected (ligand, receptor) pair, two passes, seed 42 for both:
#  A  RESCORE          : --score_only --scoring vina --cnn_scoring rescore    (pose unchanged; CNN scores of the Vina pose)
#  B  MINIMIZE+RESCORE : --minimize  --scoring vina --cnn_scoring rescore     (Vina drives the minimization, CNN rescores)            -> min/
#  C  MINIMIZE+REFINE  : --minimize  --scoring vina --cnn_scoring refinement  (CNN drives the minimization; what Jobs 1-3 used)     -> minref/
# usage: gnina_run.py <vina_outroot> <ids.txt> <gnina_root> [limit]
import sys, os, csv, re, subprocess, time, threading, queue
vroot, idl, G = sys.argv[1:4]; limit = int(sys.argv[4]) if len(sys.argv) > 4 else None
GN = "/root/molgpka/bin/gnina"; SEED = 42; RC = "/root/molgpka/receptors"
REC = {"4zloA": f"{RC}/4zloA_receptor_H.pdbqt", "4zjiA": f"{RC}/4zjiA_receptor_H.pdbqt", "4zjiD": f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "4zjjA": f"{RC}/4zjjA_receptor_H.pdbqt"}
PASSES = [("min", "rescore", "min")] + ([("ref", "refinement", "minref")] if os.environ.get("GNINA_WITH_REFINEMENT") == "1" else [])   # C (refinement) only for the diagnostic comparison
ids = [l.strip() for l in open(idl) if l.strip()][:limit]
for sub in ("in", "min", "minref", "score"):
    for r in REC: os.makedirs(f"{G}/{sub}/{r}", exist_ok=True)
def first_pose(src, dst):
    out = []
    for l in open(src):
        if l.startswith("ENDMDL"): break
        if l.startswith("MODEL"): continue
        out.append(l)
    open(dst, "w").write("".join(out))
def parse_sdf_tags(p):
    t = {}; k = None
    for l in open(p):
        m = re.match(r">\s*<(.+)>", l)
        if m: k = m.group(1); continue
        if k and l.strip(): t.setdefault(k, l.strip()); k = None
        if l.startswith("$$$$"): break
    return t
def num(s):
    try: return float(s)
    except Exception: return ""
def one(gpu, r, i):
    pin = f"{G}/in/{r}/{i}.pdbqt"; row = dict(ligand_id=i, receptor=r, status="OK", note="")
    try:
        first_pose(f"{vroot}/{r}/{i}_out.pdbqt", pin); env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu)); base = [GN, "-r", REC[r], "-l", pin, "--autobox_ligand", pin, "--autobox_add", "4", "--scoring", "vina", "--seed", str(SEED), "--cpu", "2"]
        sc = subprocess.run(base + ["--score_only", "--cnn_scoring", "rescore"], env=env, capture_output=True, text=True, timeout=300)
        row["so_stdout"] = sc.stdout.replace("\n", " | ")[-400:]
        for key, pat in (("so_vina", r"Affinity:\s+(-?[\d.]+)"), ("so_cnn_score", r"CNNscore:\s+(-?[\d.]+)"), ("so_cnn_affinity", r"CNNaffinity:\s+(-?[\d.]+)")):
            m = re.search(pat, sc.stdout); row[key] = float(m.group(1)) if m else ""
        for tagp, mode, sub in PASSES:
            mo = f"{G}/{sub}/{r}/{i}.sdf"
            mn = subprocess.run(base + ["--minimize", "--cnn_scoring", mode, "-o", mo], env=env, capture_output=True, text=True, timeout=300)
            if mn.returncode != 0 or not os.path.exists(mo): row["status"] = tagp.upper() + "_FAILED"; row["note"] = (mn.stderr or mn.stdout)[-200:].replace("\n", " ")
            else:
                t = parse_sdf_tags(mo)
                for k_out, k_in in (("affinity", "minimizedAffinity"), ("rmsd", "minimizedRMSD"), ("cnn_score", "CNNscore"), ("cnn_affinity", "CNNaffinity"), ("cnn_variance", "CNNvariance")): row[f"{tagp}_{k_out}"] = num(t.get(k_in, ""))
        if sc.returncode != 0: row["status"] = "SCORE_FAILED"
    except Exception as e: row["status"] = "ERROR"; row["note"] = str(e)[:150]
    return row
q = queue.Queue(); [q.put((r, i)) for i in ids for r in REC]; rows = []; lock = threading.Lock(); t0 = time.time(); total = q.qsize()
def worker(w):
    while True:
        try: r, i = q.get_nowait()
        except queue.Empty: return
        x = one(w % 8, r, i)
        with lock:
            rows.append(x)
            if len(rows) % 200 == 0: print(f"{time.strftime('%H:%M:%S')} gnina {len(rows)}/{total} pairs, {len(rows)/(time.time()-t0):.2f} pairs/s", flush=True)
ths = [threading.Thread(target=worker, args=(w,)) for w in range(40)]; [t.start() for t in ths]; [t.join() for t in ths]
cols = ["ligand_id", "receptor", "status", "so_vina", "so_cnn_score", "so_cnn_affinity"] + [f"{p}_{k}" for p in [x[0] for x in PASSES] for k in ("affinity", "rmsd", "cnn_score", "cnn_affinity", "cnn_variance")] + ["note", "so_stdout"]
w = csv.DictWriter(open(f"{G}/gnina_results.csv", "w", newline=""), fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(sorted(rows, key=lambda x: (x["receptor"], x["ligand_id"])))
print(f"gnina done: {len(rows)} pairs in {time.time()-t0:.0f} s; failures {sum(1 for x in rows if x['status']!='OK')}; seed {SEED}")
