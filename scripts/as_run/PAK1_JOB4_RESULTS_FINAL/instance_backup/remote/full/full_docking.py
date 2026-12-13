# FULL LIBRARY DOCKING: 6,996 ligands x 4 receptors. Uni-Dock v1.1.0 --scoring vina --exhaustiveness 16 --num_modes 9 --seed 42, 25 A boxes.
# Work is cut into chunks (~250 ligands, sizes interleaved so every chunk has the same load); 8 GPU workers pull chunks from one queue; every chunk has a timeout
# (Job 3's last batch hung); finished ligands are skipped on restart; ligands still missing at the end are re-docked in small chunks (2 retry rounds).
import os, sys, csv, time, json, subprocess, threading, queue, math, shutil
W = "/root/molgpka"; LP = f"{W}/work_dw/ligand_pdbqt"; OUT = f"{W}/full_out"; RC = f"{W}/receptors"; U = f"{W}/bin/unidock"
REC = {"4zloA": f"{RC}/4zloA_receptor_H.pdbqt", "4zjiA": f"{RC}/4zjiA_receptor_H.pdbqt", "4zjiD": f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "4zjjA": f"{RC}/4zjjA_receptor_H.pdbqt"}
CEN = {"4zloA": (42.569, 4.944, -16.727), "4zjiA": (-31.938, 47.232, 14.324), "4zjiD": (21.239, 9.624, 39.401), "4zjjA": (12.890, 45.403, 43.635)}
SEED, EXH, NM, CH, TMO = 42, 16, 9, 250, 2400   # exhaustiveness 16 chosen by the user for speed (the earlier validation used 32)
os.makedirs(f"{OUT}/logs", exist_ok=True)
for r in REC: os.makedirs(f"{OUT}/{r}", exist_ok=True)
ids = [l.strip() for l in open(f"{W}/work_dw/all_ids.txt") if l.strip()]
size = {r["ligand_id"]: int(r["n_atoms"]) for r in csv.DictReader(open(f"{W}/work_dw/manifest.csv"))}
def valid(r, i):
    p = f"{OUT}/{r}/{i}_out.pdbqt"
    try: t = open(p).read()
    except OSError: return False
    return "REMARK VINA RESULT" in t and "ENDMDL" in t
def log(m): print(time.strftime("%H:%M:%S"), m, flush=True)
def run_chunk(gpu, r, ligs, tag, tmo):
    ligs = [i for i in ligs if not valid(r, i)]
    if not ligs: return 0, 0.0
    cx, cy, cz = CEN[r]; t0 = time.time()
    cmd = [U, "--receptor", REC[r], "--gpu_batch"] + [f"{LP}/{i}.pdbqt" for i in ligs] + ["--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz), "--size_x", "25", "--size_y", "25", "--size_z", "25",
           "--scoring", "vina", "--exhaustiveness", str(EXH), "--num_modes", str(NM), "--seed", str(SEED), "--dir", f"{OUT}/{r}", "--verbosity", "1"]
    try:
        p = subprocess.run(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu)), stdout=open(f"{OUT}/logs/{tag}.log", "w"), stderr=subprocess.STDOUT, timeout=tmo); rc = p.returncode
    except subprocess.TimeoutExpired: rc = -9; log(f"TIMEOUT {tag} on gpu {gpu} after {tmo}s ({len(ligs)} ligands)")
    return rc, time.time() - t0
def phase(tasks, tmo, label):
    q = queue.Queue(); [q.put(t) for t in tasks]; stat = {"done_chunks": 0}; lock = threading.Lock(); t0 = time.time()
    def worker(g):
        while True:
            try: r, lig, tag = q.get_nowait()
            except queue.Empty: return
            rc, dt = run_chunk(g, r, lig, tag, tmo)
            with lock:
                stat["done_chunks"] += 1
                if rc != 0: log(f"chunk {tag} exit {rc}")
    def reporter():
        while any(t.is_alive() for t in ths):
            time.sleep(60); n = {r: sum(1 for i in ids if os.path.exists(f"{OUT}/{r}/{i}_out.pdbqt")) for r in REC}; tot = sum(n.values()); el = time.time() - t0
            rate = tot / max(el, 1); json.dump(dict(label=label, per_receptor=n, total=tot, of=len(ids) * 4, elapsed_s=int(el), rate_per_s=round(rate, 3), eta_h=round((len(ids) * 4 - tot) / max(rate, 1e-9) / 3600, 2)), open(f"{OUT}/status.json", "w"))
            log(f"[{label}] {tot}/{len(ids)*4} outputs, {rate:.2f}/s, ETA {(len(ids)*4-tot)/max(rate,1e-9)/3600:.1f} h")
    ths = [threading.Thread(target=worker, args=(g,)) for g in range(8)]; [t.start() for t in ths]; threading.Thread(target=reporter, daemon=True).start(); [t.join() for t in ths]
if __name__ == "__main__":
    log(f"START full docking: {len(ids)} ligands x 4 receptors; unidock {subprocess.run([U, '--version'], capture_output=True, text=True).stdout.strip()}; seed {SEED}, exhaustiveness {EXH}, num_modes {NM}")
    order = sorted(ids, key=lambda i: -size[i]); nch = math.ceil(len(order) / CH); chunks = [order[j::nch] for j in range(nch)]
    tasks = [(r, chunks[j], f"{r}_c{j:03d}") for j in range(nch) for r in REC]            # receptors interleaved so all four progress together
    phase(tasks, TMO, "main")
    for rnd in (1, 2):                                                                       # automatic repair of anything missing / invalid
        miss = {r: [i for i in ids if not valid(r, i)] for r in REC}; nm = sum(len(v) for v in miss.values()); log(f"repair round {rnd}: {nm} missing")
        if nm == 0: break
        tasks = [(r, v[k:k + 40], f"{r}_repair{rnd}_{k:05d}") for r, v in miss.items() for k in range(0, len(v), 40)]; phase(tasks, 900, f"repair{rnd}")
    miss = {r: [i for i in ids if not valid(r, i)] for r in REC}; nm = sum(len(v) for v in miss.values())
    json.dump(miss, open(f"{OUT}/still_missing.json", "w")); open(f"{OUT}/DOCKING_{'COMPLETE' if nm == 0 else 'INCOMPLETE'}", "w").write(time.ctime())
    log(f"END full docking: still missing {nm}"); sys.exit(0 if nm == 0 else 1)
