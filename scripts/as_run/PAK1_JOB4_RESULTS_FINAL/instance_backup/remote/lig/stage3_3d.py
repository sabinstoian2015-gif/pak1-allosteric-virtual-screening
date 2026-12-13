# STAGE 3: 3D coordinates. ETKDGv3 (seed 42) + MMFF94 (UFF fallback). usage: stage3_3d.py states.csv out.sdf
import sys, csv, multiprocessing as mp
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")
def work(r):
    try:
        m = Chem.AddHs(Chem.MolFromSmiles(r["final_smiles"])); ps = AllChem.ETKDGv3(); ps.randomSeed = 42
        meth = "ETKDGv3"
        if AllChem.EmbedMolecule(m, ps) != 0:
            ps.useRandomCoords = True; meth = "ETKDGv3-randomcoords"
            if AllChem.EmbedMolecule(m, ps) != 0: return (r["ligand_id"], None, "embed failed")
        ff = "MMFF94"; conv = -1
        if AllChem.MMFFHasAllMoleculeParams(m):
            conv = AllChem.MMFFOptimizeMolecule(m, maxIters=5000); e = AllChem.MMFFGetMoleculeForceField(m, AllChem.MMFFGetMoleculeProperties(m)).CalcEnergy()
        else:
            ff = "UFF"; conv = AllChem.UFFOptimizeMolecule(m, maxIters=5000); e = AllChem.UFFGetMoleculeForceField(m).CalcEnergy()
        m.SetProp("_Name", r["ligand_id"])
        for k, v in dict(ligand_id=r["ligand_id"], final_smiles=r["final_smiles"], net_charge=r["net_charge"], embed=meth, forcefield=ff, converged=str(conv == 0), energy=f"{e:.2f}").items(): m.SetProp(k, str(v))
        return (r["ligand_id"], Chem.MolToMolBlock(m) + "\n".join(f">  <{k}>\n{m.GetProp(k)}\n" for k in ("ligand_id","final_smiles","net_charge","embed","forcefield","converged","energy")) + "\n$$$$\n", "")
    except Exception as e:
        return (r["ligand_id"], None, str(e)[:80])
if __name__ == "__main__":
    rows = list(csv.DictReader(open(sys.argv[1])))
    with mp.get_context("fork").Pool(min(40, mp.cpu_count())) as p: res = p.map(work, rows, chunksize=20)
    bad = [x for x in res if x[1] is None]
    open(sys.argv[2], "w").write("".join(x[1] for x in res if x[1]))
    print(f"stage3: {len(res)-len(bad)} written, {len(bad)} failed {bad[:5]}")
