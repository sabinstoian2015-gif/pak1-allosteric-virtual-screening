# STAGE 3 (DataWarrior coordinates): keep the DataWarrior 3D geometry of every compound, apply the stage-2 protonation state ON that geometry.
#  - heavy-atom coordinates are copied unchanged from the DataWarrior SDF; only hydrogens are (re)placed (RDKit AddHs with coordinates) and relaxed with MMFF94 while ALL heavy atoms are held fixed.
#  usage: stage3dw_coords.py source.sdf states.csv out.sdf
import sys, csv, multiprocessing as mp
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")
_P = Chem.RemoveHsParameters(); _P.removeDefiningBondStereo = True
def skel(m):
    r = Chem.RWMol(Chem.RemoveHs(m, _P))
    for b in r.GetBonds(): b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
    for a in r.GetAtoms(): a.SetIsAromatic(False); a.SetFormalCharge(0); a.SetNumExplicitHs(0); a.SetNoImplicit(False)
    m2 = r.GetMol(); m2.UpdatePropertyCache(strict=False); Chem.GetSymmSSSR(m2); return m2
def work(a):
    pid, blk, final_smiles, charge = a
    try:
        m = Chem.MolFromMolBlock(blk, sanitize=False, removeHs=False); m.UpdatePropertyCache(strict=False); Chem.SanitizeMol(m, catchErrors=True)
        mh = Chem.RemoveHs(m); big = max(Chem.GetMolFrags(mh, asMols=True), key=lambda x: x.GetNumHeavyAtoms())
        par = Chem.RemoveHs(rdMolStandardize.Uncharger().uncharge(big), _P)         # same parent as stage 1 (conformer kept); explicit imine-geometry H atoms dropped
        fin = Chem.RemoveHs(Chem.MolFromSmiles(final_smiles), _P)                      # protonated state of stage 2
        mp = skel(par).GetSubstructMatch(skel(fin))                                    # final atom k -> parent atom mp[k]
        if len(mp) != fin.GetNumAtoms() or fin.GetNumAtoms() != par.GetNumAtoms(): return (pid, None, "atom mapping failed")
        P = par.GetConformer().GetPositions(); cf = Chem.Conformer(fin.GetNumAtoms())
        for k, j in enumerate(mp): cf.SetAtomPosition(k, P[j].tolist())
        new = Chem.RWMol(fin); new.RemoveAllConformers(); cf.Set3D(True); new.AddConformer(cf, assignId=True)
        Chem.AssignStereochemistryFrom3D(new, replaceExistingTags=False)
        nh = Chem.AddHs(new, addCoords=True)                                           # hydrogens placed on the existing heavy-atom geometry
        heavy = [a_.GetIdx() for a_ in nh.GetAtoms() if a_.GetAtomicNum() > 1]; before = nh.GetConformer().GetPositions()[heavy].copy(); conv = "n/a"
        if AllChem.MMFFHasAllMoleculeParams(nh):
            ff = AllChem.MMFFGetMoleculeForceField(nh, AllChem.MMFFGetMoleculeProperties(nh))
            for i in heavy: ff.AddFixedPoint(i)                                        # heavy atoms are NOT allowed to move
            conv = str(ff.Minimize(maxIts=2000) == 0); en = ff.CalcEnergy()
        else:
            ff = AllChem.UFFGetMoleculeForceField(nh)
            for i in heavy: ff.AddFixedPoint(i)
            conv = str(ff.Minimize(maxIts=2000) == 0); en = ff.CalcEnergy()
        shift = float(np.abs(nh.GetConformer().GetPositions()[heavy] - before).max())
        nh.SetProp("_Name", pid); props = dict(ligand_id=pid, final_smiles=final_smiles, net_charge=charge, embed="DataWarrior coordinates (kept)", forcefield="MMFF94-H-only", converged=conv, energy=f"{en:.2f}", heavy_shift=f"{shift:.6f}")
        return (pid, Chem.MolToMolBlock(nh) + "".join(f">  <{k}>\n{v}\n\n" for k, v in props.items()) + "$$$$\n", "")
    except Exception as e:
        return (pid, None, str(e)[:90])
if __name__ == "__main__":
    src, states, out = sys.argv[1:4]
    blocks = {}
    for b in open(src).read().split("$$$$\n"):
        if not b.strip(): continue
        for k, l in enumerate(b.splitlines()):
            if l.startswith("> ") and "<IDNUMBER>" in l: blocks[b.splitlines()[k + 1].strip()] = b; break
    rows = list(csv.DictReader(open(states)))
    tasks = [(r["ligand_id"], blocks[r["ligand_id"]], r["final_smiles"], r["net_charge"]) for r in rows]
    with mp.get_context("fork").Pool(min(40, mp.cpu_count())) as p: res = p.map(work, tasks, chunksize=20)
    bad = [x for x in res if x[1] is None]; open(out, "w").write("".join(x[1] for x in res if x[1]))
    print(f"stage3dw: {len(res)-len(bad)} written, {len(bad)} failed {bad[:5]}")
