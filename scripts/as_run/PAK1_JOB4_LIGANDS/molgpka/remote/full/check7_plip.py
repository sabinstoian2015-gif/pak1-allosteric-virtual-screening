# usage: check7_plip.py <status.csv> [<status.csv> ...]
import sys, csv, collections
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
for p in sys.argv[1:]:
    S = list(csv.DictReader(open(p))); tag = S[0]["pose_source"]; I = list(csv.DictReader(open(p.replace("_status", "_interactions"))))
    check(f"7.1 [{tag}] every complex analysed (status OK)", all(s["status"] == "OK" for s in S), f"{sum(1 for s in S if s['status']!='OK')} of {len(S)} not OK: {collections.Counter(s['status'] for s in S if s['status']!='OK')}")
    check(f"7.2 [{tag}] exactly one ligand binding site per complex", all(s["n_sites"] == "1" for s in S), f"{sum(1 for s in S if s['n_sites']!='1')} differ")
    z = sum(1 for s in S if s["n_interactions"] == "0")
    check(f"7.3 [{tag}] complexes with zero interactions <= 5%", z <= 0.05 * len(S), f"{z} ({z/len(S):.1%})", "WARN")
    d = [float(x["distance"]) for x in I if x["distance"]]
    check(f"7.4 [{tag}] distances plausible (0.9 .. 6.5 A)", min(d) > 0.9 and max(d) < 6.5, f"{min(d):.2f} .. {max(d):.2f}", "WARN")
    key = {(s["ligand_id"], s["receptor"]) for s in S}; check(f"7.5 [{tag}] one analysis per ligand x receptor", len(key) == len(S), f"{len(S)} complexes, {len(key)} unique")
    check(f"7.6 [{tag}] interaction types", True, str(dict(collections.Counter(x["interaction_type"] for x in I))), "WARN")
done("STAGE 7 plip")
