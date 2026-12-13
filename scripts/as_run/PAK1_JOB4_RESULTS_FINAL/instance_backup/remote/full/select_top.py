# Ensemble selection (as in Job 3): average the top-pose Vina score over the 4 receptors, keep the best 50% for GNINA/PLIP-GNINA.
# usage: select_top.py <outroot> <id_list> <fraction> <out_ids.txt> <out_scores.csv>
import sys, csv, os
outroot, idl, frac, outids, outcsv = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
R = ["4zloA", "4zjiA", "4zjiD", "4zjjA"]; ids = [l.strip() for l in open(idl) if l.strip()]
def top(r, i):
    for l in open(f"{outroot}/{r}/{i}_out.pdbqt"):
        if l.startswith("REMARK VINA RESULT"): return float(l.split()[3])
rows = []
for i in ids:
    s = [top(r, i) for r in R]; assert all(x is not None for x in s), i
    rows.append([i] + s + [sum(s) / 4])
rows.sort(key=lambda x: (x[5], x[0])); n = int(round(len(rows) * frac)); keep = [r[0] for r in rows[:n]]
open(outids, "w").write("\n".join(keep) + "\n")
w = csv.writer(open(outcsv, "w", newline="")); w.writerow(["ligand_id"] + [f"vina_{r}" for r in R] + ["vina_mean", "rank", "selected"])
for k, r in enumerate(rows): w.writerow([r[0]] + [f"{x:.3f}" for x in r[1:]] + [k + 1, int(k < n)])
print(f"selected {n} of {len(rows)} ligands (best mean Vina score {rows[0][5]:.2f} .. cutoff {rows[n-1][5]:.2f})")
