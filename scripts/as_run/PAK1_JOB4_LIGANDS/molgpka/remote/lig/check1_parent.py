import sys, csv
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
rows = list(csv.DictReader(open(sys.argv[1])))
ids = [r["ligand_id"] for r in rows]
import os
EXPECT_N = int(os.environ.get("EXPECT_N", "6996")); EXPECT_ID = os.environ.get("EXPECT_ID", "!LIB_0001")   # defaults = the full library; overridden for the 6-compound series
check(f"1.1 row count is {EXPECT_N}", len(rows) == EXPECT_N, f"{len(rows)}")
check("1.2 IDs unique", len(set(ids)) == len(ids), f"{len(set(ids))} unique")
check("1.3 no failed rows", all(not r["formula"].startswith("FAILED") and r["parent_neutral_smiles"] for r in rows))
check(f"1.4 compound {EXPECT_ID} present", EXPECT_ID in set(ids))
ok = [r for r in rows if r["parent_neutral_smiles"]]
check("1.5 parent keeps ALL heavy atoms of the largest fragment (no atoms lost)", all(r["parent_n_heavy"] == r["source_n_heavy"] or int(r["source_n_frags"]) > 1 for r in ok),
      f"{sum(1 for r in ok if r['parent_n_heavy'] != r['source_n_heavy'] and int(r['source_n_frags']) == 1)} single-fragment compounds changed atom count")
mf = [r["ligand_id"] for r in ok if int(r["source_n_frags"]) > 1]
check("1.6 multi-fragment sources (counter-ions dropped) listed", True, f"{len(mf)} compounds: {mf[:8]}", "WARN")
chg = [r["ligand_id"] for r in ok if int(r["parent_charge"]) != 0]
check("1.7 parents are neutral (permanent charges listed: quaternary/zwitterionic)", len(chg) < 0.01 * len(ok), f"{len(chg)} non-neutral parents: {chg[:8]}", "WARN")
mw = [float(r["mw"]) for r in ok]
check("1.8 MW range plausible 90-700", min(mw) > 90 and max(mw) < 700, f"{min(mw):.0f}-{max(mw):.0f}")
els = set()
for r in ok:
    m = Chem.MolFromSmiles(r["parent_neutral_smiles"]); els |= {a.GetSymbol() for a in m.GetAtoms()}
check("1.9 only expected elements (explicit H allowed only for imine E/Z geometry)", (els - {"H"}) <= set(["C","N","O","S","F","Cl","Br","I","P","B","Si","Se"]), f"{sorted(els)}")
expl = [r["ligand_id"] for r in ok if "[H]" in r["parent_neutral_smiles"]]
imine_only = all(Chem.MolFromSmiles(r["parent_neutral_smiles"]).HasSubstructMatch(Chem.MolFromSmarts("[#1]-[NX2]=*")) for r in ok if r["ligand_id"] in expl)
check("1.9b every explicit H is the H of a C=N-H imine (kept for E/Z geometry; amidine-like, strongly basic: review by hand)", imine_only, f"{len(expl)} compounds: {expl}", "WARN" if imine_only else "FAIL")
rt = sum(1 for r in ok if Chem.MolToSmiles(Chem.MolFromSmiles(r["parent_neutral_smiles"])) != r["parent_neutral_smiles"])
check("1.10 parent SMILES are canonical and re-parse identically", rt == 0, f"{rt} differ", "WARN")
un = sum(int(r["n_stereo_unassigned"]) for r in ok); na = sum(1 for r in ok if int(r["n_stereo_unassigned"]) > 0)
check("1.11 undefined stereocentres reported (one fixed isomer is used downstream)", True, f"{na} compounds / {un} centres undefined in the parent", "WARN")
done("STAGE 1 parent")
