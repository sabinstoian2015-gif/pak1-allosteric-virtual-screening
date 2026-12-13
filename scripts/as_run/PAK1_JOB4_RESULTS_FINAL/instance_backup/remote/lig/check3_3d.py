# usage: check3_3d.py states.csv ligands_3d.sdf
import sys, csv, math
sys.path.insert(0, "/root/molgpka/remote/lig")
from chk import check, done
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolTransforms
RDLogger.DisableLog("rdApp.*")
_P = Chem.RemoveHsParameters(); _P.removeDefiningBondStereo = True      # explicit H atoms that only define C=N-H E/Z geometry are representation, not chemistry
def _norm(m, iso): return Chem.MolToSmiles(Chem.RemoveHs(m, _P), isomericSmiles=iso)
st = {r["ligand_id"]: r for r in csv.DictReader(open(sys.argv[1]))}
ms = [m for m in Chem.SDMolSupplier(sys.argv[2], removeHs=False)]
check("3.1 every SDF record parses", all(m is not None for m in ms), f"{sum(1 for m in ms if m is None)} unparsable")
ms = [m for m in ms if m is not None]; ids = [m.GetProp("ligand_id") for m in ms]
check("3.2 one structure per ID, none missing", sorted(ids) == sorted(st) and len(set(ids)) == len(ids), f"{len(ids)} written vs {len(st)} expected")
chg = sum(1 for m in ms if Chem.GetFormalCharge(m) != int(st[m.GetProp("ligand_id")]["net_charge"]))
check("3.3 formal charge equals stage-2 net charge", chg == 0, f"{chg} differ")
def _undef(s):
    try: return any(c[1] == "?" for c in Chem.FindMolChiralCenters(Chem.MolFromSmiles(s), includeUnassigned=True, useLegacyImplementation=False))
    except Exception: return True
flat_diff = sum(1 for m in ms if _norm(m, False) != _norm(Chem.MolFromSmiles(st[m.GetProp('ligand_id')]['final_smiles']), False))
check("3.4a 3D structure has exactly the stage-2 atoms, bonds and charges (non-stereo SMILES equal)", flat_diff == 0, f"{flat_diff} differ")
undef = {m.GetProp("ligand_id") for m in ms if _undef(st[m.GetProp("ligand_id")]["final_smiles"])}
iso = sum(1 for m in ms if m.GetProp("ligand_id") not in undef and _norm(m, True) != _norm(Chem.MolFromSmiles(st[m.GetProp("ligand_id")]["final_smiles"]), True))
check("3.4b where stereo is fully defined the 3D structure keeps it exactly (isomeric SMILES equal)", iso == 0, f"{iso} differ")
check("3.4c compounds with undefined stereocentres (3D embedding picked one isomer)", True, f"{len(undef)} compounds", "WARN")
nan = sum(1 for m in ms if not np.isfinite(m.GetConformer().GetPositions()).all())
check("3.5 no NaN/inf coordinates", nan == 0, f"{nan}")
flat = sum(1 for m in ms if np.ptp(m.GetConformer().GetPositions(), axis=0).min() < 0.3 and m.GetNumAtoms() > 6)
check("3.6 not flat (all three dimensions used)", flat == 0, f"{flat} planar by accident", "WARN")
hs = sum(1 for m in ms if sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1) != sum(a.GetTotalNumHs(includeNeighbors=True) for a in Chem.RemoveHs(m).GetAtoms()))
check("3.7 explicit hydrogens complete", hs == 0, f"{hs}")
badb = []; clash = []
for m in ms:
    c = m.GetConformer(); P = c.GetPositions()
    for b in m.GetBonds():
        d = np.linalg.norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]); sy = {b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()}
        hi = 2.35 if "I" in sy else 2.15 if "Br" in sy else 2.3 if ("S" in sy or "P" in sy or "Se" in sy) else 1.95 if "Cl" in sy else 1.75
        if not (0.9 <= d <= hi): badb.append((m.GetProp("ligand_id"), round(float(d), 2)))
    D = Chem.GetDistanceMatrix(m); dm = np.linalg.norm(P[:, None] - P[None], axis=-1)
    iu = np.triu_indices(m.GetNumAtoms(), 1); mask = (D[iu] >= 3) & (dm[iu] < 1.2)
    if mask.any(): clash.append(m.GetProp("ligand_id"))
check("3.8 all bond lengths within sane limits (0.9-1.75 A; Cl 1.95, Br 2.15, S/P 2.3, I 2.35)", not badb, f"{len(badb)} bad bonds, e.g. {badb[:4]}")
check("3.9 no non-bonded atoms closer than 1.2 A", not clash, f"{len(clash)}: {clash[:4]}")
conv = sum(1 for m in ms if m.GetProp("converged") == "True")
check("3.10 force-field optimisation converged for >= 98%", conv >= 0.98 * len(ms), f"{conv}/{len(ms)} ({conv/len(ms):.1%})", "WARN")
uff = sum(1 for m in ms if m.GetProp("forcefield") == "UFF")
check("3.11 UFF fallback rare", uff < 0.02 * len(ms), f"{uff} used UFF (no MMFF parameters)", "WARN")
en = np.array([float(m.GetProp("energy")) / m.GetNumHeavyAtoms() for m in ms]); thr = np.percentile(en, 50) + 8 * (np.percentile(en, 75) - np.percentile(en, 25))
hi = [m.GetProp("ligand_id") for m, e in zip(ms, en) if e > thr]
check("3.12 strain energy per heavy atom has no extreme outliers", len(hi) < 0.01 * len(ms), f"{len(hi)} above {thr:.1f}: {hi[:5]}", "WARN")
if len(sys.argv) > 3:   # DataWarrior-coordinate mode: independent proof that heavy atoms were NOT moved
    src = {}
    for m0 in Chem.ForwardSDMolSupplier(sys.argv[3], sanitize=False, removeHs=False):
        if m0 is not None: src[m0.GetProp("IDNUMBER")] = np.array([[*m0.GetConformer().GetAtomPosition(a.GetIdx())] for a in m0.GetAtoms() if a.GetAtomicNum() > 1]), sorted(a.GetSymbol() for a in m0.GetAtoms() if a.GetAtomicNum() > 1)
    bad_pos = []
    for m in ms:
        P = m.GetConformer().GetPositions(); S, el = src[m.GetProp("ligand_id")]
        H = [i for i, a in enumerate(m.GetAtoms()) if a.GetAtomicNum() > 1]
        d = np.linalg.norm(P[H][:, None] - S[None], axis=-1).min(axis=1)       # every heavy atom must coincide with a DataWarrior heavy atom
        if len(H) != len(S) or d.max() > 0.01 or sorted(m.GetAtomWithIdx(i).GetSymbol() for i in H) != el: bad_pos.append((m.GetProp("ligand_id"), round(float(d.max()), 3)))
    check("3.13 heavy-atom coordinates identical to the DataWarrior SDF (max 0.01 A, same elements)", not bad_pos, f"{len(bad_pos)} differ {bad_pos[:4]}")
    hs = [m.GetProp("ligand_id") for m in ms if float(m.GetProp("heavy_shift")) > 1e-4]
    check("3.14 MMFF hydrogen relaxation moved no heavy atom", not hs, f"{len(hs)} {hs[:4]}")
done("STAGE 3 3D")
