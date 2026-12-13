# usage: check2_protonation.py parents.csv molgpka_states.csv
import sys, csv, json
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
par = list(csv.DictReader(open(sys.argv[1]))); st = list(csv.DictReader(open(sys.argv[2])))
check("2.1 same IDs, same order as the parents", [r["ligand_id"] for r in par] == [r["ligand_id"] for r in st], f"{len(par)} vs {len(st)}")
check("2.2 every compound predicted (status OK)", all(r["status"] == "OK" for r in st), f"{sum(1 for r in st if r['status']!='OK')} failed")
check("2.3 round trip: neutralising the result returns the parent exactly", all(r["roundtrip_ok"] == "True" for r in st), f"{sum(1 for r in st if r['roundtrip_ok']!='True')} mismatches")
ch = [int(r["net_charge"]) for r in st]
out = [r["ligand_id"] for r in st if not -2 <= int(r["net_charge"]) <= 3]
check("2.4 net charge within -2..+3 (others reviewed by hand)", not out, f"{len(out)}: {out[:8]}", "WARN")
bad = 0; ex = []; pch = {p["ligand_id"]: int(p["parent_charge"]) for p in par}
for r in st:
    sites = json.loads(r["sites_json"]); n = 0
    vet = {v[1] for v in json.loads(r.get("vetoes_json", "[]"))}
    for idx, sym, kind, pka in sites:
        if idx in vet: continue
        if kind == "B" and pka > 7.4: n += 1
        if kind == "A" and pka < 7.4: n -= 1
    n += len(json.loads(r.get("overrides_json", "[]")))
    if pch[r["ligand_id"]] + n != int(r["net_charge"]): bad += 1; ex.append(r["ligand_id"])
check("2.5 net charge equals (#ionised bases - #ionised acids) from the predicted pKa values", bad == 0, f"{bad} inconsistent {ex[:5]}")
WRONG_N = Chem.MolFromSmarts("[N+;!$(N=*);!$(N-[O-])]-[$([C,S,P]=[O,S]),$(a),$(C=[C,N])]")
w = [r["ligand_id"] for r in st if Chem.MolFromSmiles(r["final_smiles"]).HasSubstructMatch(WRONG_N)]
check("2.6 no N+ on amide / sulfonamide / aryl / enamine N", not w, f"{len(w)}: {w[:6]}")
ALLOWED_ANION = [Chem.MolFromSmarts(s) for s in ["[O-]C=O","[O-]S(=O)=O","[O-]P=O","[n-]","[N-]S(=O)=O","[O-]C=C","[N-;$(N(C=O)a)]","[O-]c","[S-]","[N-]C#N","[O-][N+]=O","[O-][n+]","[O-][N+]"]]
odd = []
for r in st:
    m = Chem.MolFromSmiles(r["final_smiles"])
    for a in m.GetAtoms():
        if a.GetFormalCharge() < 0 and not any(a.GetIdx() in x for p in ALLOWED_ANION for x in m.GetSubstructMatches(p)): odd.append((r["ligand_id"], a.GetSymbol()))
check("2.7 every anionic atom is in a recognised acidic group", not odd, f"{len(odd)} unrecognised: {odd[:6]}", "WARN")
phen = [r["ligand_id"] for r in st if Chem.MolFromSmiles(r["final_smiles"]).HasSubstructMatch(Chem.MolFromSmarts("[O-]c1ccccc1"))]
check("2.8 phenolates listed (phenol pKa ~10: should be rare, nitro/halogen-activated only)", len(phen) < 20, f"{len(phen)}: {phen[:6]}", "WARN")
for i in ("C205-0014+LIB_0952", "0325-0388+LIB_0037"):
    r = next((x for x in st if x["ligand_id"] == i), None)
    check(f"2.9 known amide/sulfonamide compound {i} is neutral" if r else f"2.9 {i} not in this subset (pilot)", r is None or int(r["net_charge"]) == 0, r["final_smiles"] if r else "not in subset", "FAIL")
nb = sum(1 for r in st if int(r["n_borderline"]) > 0)
check("2.10 borderline sites reported (|pKa-7.4|<=1; judged by the model, not certain)", True, f"{nb} compounds ({nb/len(st):.1%})", "WARN")
def _zw(r):
    s = json.loads(r["sites_json"]); return any(k == "B" and p > 7.4 for _, _, k, p in s) and any(k == "A" and p < 7.4 for _, _, k, p in s)
zw = sum(1 for r in st if _zw(r))
check("2.11 zwitterions reported", True, f"{zw}", "WARN")
done("STAGE 2 protonation")
