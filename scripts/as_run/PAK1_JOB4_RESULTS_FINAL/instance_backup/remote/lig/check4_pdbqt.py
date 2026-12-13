# usage: check4_pdbqt.py ligands_3d.sdf manifest.csv
import sys, csv, os, re
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
RDLogger.DisableLog("rdApp.*")
man = {r["ligand_id"]: r for r in csv.DictReader(open(sys.argv[2]))}
ms = {m.GetProp("ligand_id"): m for m in Chem.SDMolSupplier(sys.argv[1], removeHs=False) if m}
check("4.1 manifest covers every 3D ligand exactly once", sorted(man) == sorted(ms), f"{len(man)} vs {len(ms)}")
ALLOWED = {"C","A","N","NA","OA","SA","S","HD","F","Cl","Br","I","P","B","Si","Se","O"}
bad_cnt = []; bad_hd = []; bad_t = []; bad_nplus = []; bad_tree = []; bad_xyz = []; bad_box = []; bad_q = []; tor_diff = []; qsum = []
for pid, r in man.items():
    m = ms[pid]; heavy = [a for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    polarH = sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetSymbol() in ("N", "O", "S"))
    L = open(r["path"]).read().splitlines(); at = [l for l in L if l.startswith(("ATOM", "HETATM"))]
    if len(at) != len(heavy) + polarH: bad_cnt.append(pid)
    types = [l[77:79].strip() for l in at]
    if types.count("HD") != polarH: bad_hd.append(pid)
    if set(types) - ALLOWED: bad_t.append((pid, sorted(set(types) - ALLOWED)))
    P = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in at])
    # N+ must not be typed NA (acceptor)
    cat = [tuple(np.round(m.GetConformer().GetAtomPosition(a.GetIdx()), 3)) for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetFormalCharge() > 0]
    for l, t, p in zip(at, types, P):
        if t == "NA" and any(max(abs(p - np.array(c))) < 0.002 for c in cat): bad_nplus.append(pid)
    nb = sum(1 for l in L if l.startswith("BRANCH")); ne = sum(1 for l in L if l.startswith("ENDBRANCH")); nr = sum(1 for l in L if l.strip() == "ROOT"); ner = sum(1 for l in L if l.strip() == "ENDROOT")
    tors = [int(l.split()[1]) for l in L if l.startswith("TORSDOF")]
    if not (nb == ne and nr == 1 and ner == 1 and len(tors) == 1 and tors[0] == nb): bad_tree.append(pid)
    else: tor_diff.append(abs(tors[0] - rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(m))))
    # every PDBQT atom must coincide with an RDKit atom of the same element
    R = m.GetConformer().GetPositions(); el = [a.GetSymbol() for a in m.GetAtoms()]
    ok = True
    for l, t, p in zip(at, types, P):
        d = np.linalg.norm(R - p, axis=1); j = int(np.argmin(d)); sym = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}.get(t, t)
        if d[j] > 0.01 or el[j] != sym: ok = False; break
    if not ok: bad_xyz.append(pid)
    if np.ptp(P, axis=0).max() > 35: bad_box.append(pid)
    q = [float(l[70:76]) for l in at]; qsum.append((sum(q), Chem.GetFormalCharge(m)))
    if not np.isfinite(q).all() or max(abs(np.array(q))) > 2: bad_q.append(pid)
check("4.2 atom count = heavy atoms + polar hydrogens", not bad_cnt, f"{len(bad_cnt)} {bad_cnt[:4]}")
check("4.3 HD (donor hydrogen) count = polar hydrogens in the 3D structure", not bad_hd, f"{len(bad_hd)} {bad_hd[:4]}")
check("4.4 only standard AutoDock atom types", not bad_t, f"{len(bad_t)} {bad_t[:3]}")
check("4.5 no protonated N typed NA (acceptor)", not bad_nplus, f"{len(set(bad_nplus))} {sorted(set(bad_nplus))[:4]}")
check("4.6 torsion tree valid (1 ROOT, BRANCH=ENDBRANCH=TORSDOF)", not bad_tree, f"{len(bad_tree)} {bad_tree[:4]}")
check("4.7 PDBQT coordinates = RDKit coordinates, same elements (max 0.01 A)", not bad_xyz, f"{len(bad_xyz)} {bad_xyz[:4]}")
check("4.8 bounding box <= 35 A", not bad_box, f"{len(bad_box)}")
check("4.9 partial charges finite and |q| < 2", not bad_q, f"{len(bad_q)}")
td = np.array(tor_diff) if tor_diff else np.array([0]); check("4.10 TORSDOF within 4 of RDKit rotatable-bond count (OB freezes amides/ring-adjacent bonds)", (td > 4).sum() < 0.01 * len(man), f"mean diff {td.mean():.1f}, {(td>4).sum()} above 4", "WARN")
dq = np.array([abs(a - b) for a, b in qsum]); check("4.11 Gasteiger charges sum to the formal charge (informational: Vina ignores them)", (dq > 0.5).sum() < 0.05 * len(man), f"{(dq>0.5).sum()} off by > 0.5", "WARN")
names = sorted(os.listdir(os.path.dirname(next(iter(man.values()))["path"])))
check("4.12 one file per ligand named <ID>.pdbqt", names == sorted(p + ".pdbqt" for p in man), f"{len(names)} files")
done("STAGE 4 pdbqt")
