import sys, csv, json, os, time
sys.path.insert(0, "/root/molgpka/remote")
import multiprocessing as mp
inp, outp = sys.argv[1], sys.argv[2]
limit = int(sys.argv[3]) if len(sys.argv) > 3 else None
def init():
    import torch; torch.set_num_threads(1)
def work(row):
    from molgpka_core import one_state
    pid, smi = row
    try:
        r = one_state(smi)
        return [pid, smi, r["final_smiles"], r["net_charge"], r["n_ionized"], r["n_borderline"], json.dumps(r["sites"]), r["roundtrip_ok"], "OK", json.dumps(r["overrides"]), json.dumps(r["vetoes"])]
    except Exception as e:
        return [pid, smi, "", "", 0, 0, "[]", False, "FAILED: " + str(e)[:100], "[]", "[]"]
if __name__ == "__main__":
    rows = [(r["ligand_id"], r["parent_neutral_smiles"]) for r in csv.DictReader(open(inp))]
    if limit: rows = rows[:limit]
    t0 = time.time(); n = min(40, os.cpu_count() or 4)
    with mp.get_context("fork").Pool(n, initializer=init) as p: res = p.map(work, rows, chunksize=20)   # map keeps input order -> deterministic file
    w = csv.writer(open(outp, "w", newline="")); w.writerow(["ligand_id","parent_smiles","final_smiles","net_charge","n_ionized","n_borderline","sites_json","roundtrip_ok","status","overrides_json","vetoes_json"]); w.writerows(res)
    bad = sum(1 for r in res if r[-3] != "OK" or r[-4] is not True)
    print(f"{len(res)} compounds in {time.time()-t0:.0f}s with {n} workers; {bad} failed or round-trip mismatch")
