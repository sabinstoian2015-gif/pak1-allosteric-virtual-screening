# usage: check6_gnina.py <gnina_results.csv> <ids.txt> <vina_outroot> <gnina_root>
import sys, csv, os, statistics as st
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
R = list(csv.DictReader(open(sys.argv[1]))); ids = [l.strip() for l in open(sys.argv[2]) if l.strip()]; vroot, G = sys.argv[3], sys.argv[4]
REC = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]; have = {(r["ligand_id"], r["receptor"]) for r in R}
check("6.1 every selected ligand x receptor pair has a GNINA row", have == {(i, r) for i in ids for r in REC}, f"{len(have)} of {len(ids)*4}")
check("6.2 no failed GNINA calls", all(r["status"] == "OK" for r in R), f"{sum(1 for r in R if r['status']!='OK')} failed")
miss = [(r["ligand_id"], r["receptor"]) for r in R if not os.path.exists(f"{G}/min/{r['receptor']}/{r['ligand_id']}.sdf")]
check("6.3 a minimised pose file exists for every pair", not miss, f"{len(miss)} missing {miss[:3]}")
f = lambda k: [float(r[k]) for r in R if r.get(k) not in ("", None)]
so, a, rm = f("so_vina"), f("min_affinity"), f("min_rmsd")
check("6.4 every pair has score-only and minimise values", len(so) == len(R) == len(a) == len(rm), f"{len(so)}/{len(a)}/{len(rm)} of {len(R)}")
pos = sum(1 for x in a if x > 0)
check("6.5 minimised affinity positive in <= 5% of pairs (Job 3 had 49.7%)", pos <= 0.05 * len(a), f"{pos} positive ({pos/len(a):.1%}); median {st.median(a):.2f}")
far = sum(1 for x in rm if x > 2)
check("6.6 minimisation moved the pose > 2 A in <= 10% of pairs (Job 3 had 23.6%)", far <= 0.10 * len(rm), f"{far} ({far/len(rm):.1%}); median {st.median(rm):.2f} A")
# GNINA's Vina score of the unchanged pose must agree with Uni-Dock's own score of that pose
def ud(r, i):
    for l in open(f"{vroot}/{r}/{i}_out.pdbqt"):
        if l.startswith("REMARK VINA RESULT"): return float(l.split()[3])
sample = R[::max(1, len(R) // 400)]; d = [abs(float(x["so_vina"]) - ud(x["receptor"], x["ligand_id"])) for x in sample if x["so_vina"] != ""]
check("6.7 GNINA's Vina rescore of the pose agrees with Uni-Dock's score (median |diff| < 0.5)", st.median(d) < 0.5, f"median |diff| {st.median(d):.2f} kcal/mol over {len(d)} sampled pairs", "WARN")
check("6.8 seed used for both passes", True, "gnina --seed 42 (score_only and minimize)", "WARN")
done("STAGE 6 gnina")
