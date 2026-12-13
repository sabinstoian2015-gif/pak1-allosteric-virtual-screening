#!/usr/bin/env python3
"""PAK1 pre-docking gate. Nothing goes to the GPU until every check prints PASS.
Read-only on all inputs. Usage:
  python preflight_qc.py --receptors a.pdbqt b.pdbqt ... --ligands lib.sdf [--docked-dir DIR ...] [--out report.txt]
"""
import argparse, collections, sys
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')

BAD_RES = {"4OQ","4OR","4PV","GOL","HOH","MG","SO4","EDO","TPO","SEP"}
WRONG_NPLUS = Chem.MolFromSmarts("[N+;!$(N=*);!$(N-[O-])]-[$([C,S,P]=[O,S]),$(a),$(C=[C,N])]")  # N+ on C=O, S=O, aryl, enamine/amidine-N
BASIC = Chem.MolFromSmarts("[NX3;H0,H1,H2;+0;!$(N-a);!$(N-[C,S,P]=[O,S,N]);!$(N-[#7,#8]);!$(N-C=[C,N]);!$(N-C#N)]")
results = []
def check(name, ok, detail, severity="FAIL"):
    results.append((name, "PASS" if ok else severity, detail))

def receptor(path):
    n = hd = 0; types = collections.Counter(); bad = set(); bbN = collections.Counter(); lysNZ = []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")): continue
        n += 1; t = l[77:80].strip() or l.split()[-1]; res = l[17:20]; name = l[12:16].strip()
        types[t] += 1
        if t == "HD": hd += 1
        if res in BAD_RES: bad.add(res)
        if name == "N" and res != "PRO": bbN[t] += 1
        if res == "LYS" and name == "NZ": lysNZ.append(t)
    nb = sum(bbN.values())
    check(f"{path.split('/')[-1]}: polar hydrogens present", hd > 0, f"{hd} HD atoms of {n}")
    check(f"{path.split('/')[-1]}: backbone N donors typed correctly", nb > 0 and bbN.get("N", 0) / nb > 0.9,
          f"{bbN.get('N',0)}/{nb} non-Pro backbone N typed N (rest: {dict(bbN)})")
    check(f"{path.split('/')[-1]}: Lys NZ is donor-capable", all(t in ("N", "N1") for t in lysNZ) and bool(lysNZ) and hd > 0, f"Lys NZ types {collections.Counter(lysNZ)}")
    check(f"{path.split('/')[-1]}: no ligand/water/ion/phospho residues", not bad, f"found {sorted(bad) or 'none'}")

def ligands(path):
    ids = []; wrong = []; miss_basic = []; undefined = 0; charges = collections.Counter()
    for m in Chem.ForwardSDMolSupplier(path, sanitize=False, removeHs=False):
        if m is None: continue
        pid = m.GetProp("IDNUMBER") if m.HasProp("IDNUMBER") else m.GetProp("_Name"); ids.append(pid)
        m.UpdatePropertyCache(strict=False); Chem.SanitizeMol(m, catchErrors=True); mh = Chem.RemoveHs(m, sanitize=False)
        charges[Chem.GetFormalCharge(mh)] += 1
        if mh.HasSubstructMatch(WRONG_NPLUS): wrong.append(pid)
        if mh.HasSubstructMatch(BASIC): miss_basic.append(pid)
        try:
            if any(c[1] == "?" for c in Chem.FindMolChiralCenters(mh, includeUnassigned=True, useLegacyImplementation=False)): undefined += 1
        except Exception: pass
    dup = [k for k, v in collections.Counter(ids).items() if v > 1]
    check("ligands: exactly one structure per ID", not dup, f"{len(ids)} structures, {len(dup)} duplicated IDs")
    check("ligands: no N+ on amide/sulfonamide/aryl/enamine N", not wrong, f"{len(wrong)} ligands, e.g. {wrong[:5]}")
    check("ligands: basic aliphatic amines are protonated", len(miss_basic) < 0.01 * max(1, len(ids)), f"{len(miss_basic)} neutral basic amines (review list; some are weak bases)", "WARN")
    check("ligands: stereochemistry defined", undefined == 0, f"{undefined} ligands with undefined stereocentres (one arbitrary isomer would be docked)", "WARN")
    check("ligands: net charge range sane", all(-2 <= c <= 2 for c in charges), f"charge distribution {dict(sorted(charges.items()))}", "WARN")
    return set(ids)

def docked(dirs, ids):
    for d in dirs:
        import os
        got = {f.rsplit("_out", 1)[0] for f in os.listdir(d) if f.endswith("_out.pdbqt")}
        miss = ids - got
        check(f"docked poses complete in {d.rstrip('/').split('/')[-1]}", not miss, f"{len(got)}/{len(ids)} poses, {len(miss)} missing e.g. {sorted(miss)[:3]}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--receptors", nargs="*", default=[]); ap.add_argument("--ligands")
    ap.add_argument("--docked-dir", nargs="*", default=[]); ap.add_argument("--out"); a = ap.parse_args()
    for r in a.receptors: receptor(r)
    ids = ligands(a.ligands) if a.ligands else set()
    if a.docked_dir: docked(a.docked_dir, ids)
    lines = [f"{s:5s} {n}\n        {d}" for n, s, d in results]
    nf = sum(s == "FAIL" for _, s, _ in results)
    lines.append(f"\nOVERALL: {'PASS - cleared for GPU' if nf == 0 else f'FAIL ({nf} blocking checks) - DO NOT LAUNCH'}")
    txt = "\n".join(lines); print(txt)
    if a.out: open(a.out, "w").write(txt + "\n")
    sys.exit(1 if nf else 0)
