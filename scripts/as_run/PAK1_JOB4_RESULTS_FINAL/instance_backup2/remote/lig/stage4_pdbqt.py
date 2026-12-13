# STAGE 4: Vina/Uni-Dock PDBQT per ligand. Open Babel (Gasteiger) as in the original pipeline + the cationic-N typing fix. usage: stage4_pdbqt.py ligands_3d.sdf outdir manifest.csv
import sys, os, csv, hashlib, multiprocessing as mp
from rdkit import Chem, RDLogger
from openbabel import pybel
RDLogger.DisableLog("rdApp.*")
sdf, outdir, manifest = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(outdir, exist_ok=True)
def work(blk):
    m = Chem.MolFromMolBlock(blk, removeHs=False); pid = m.GetProp("_Name")
    ncat = [tuple(round(x, 3) for x in m.GetConformer().GetAtomPosition(a.GetIdx())) for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetFormalCharge() > 0]
    ob = pybel.readstring("mol", Chem.MolToMolBlock(m)); ob.calccharges("gasteiger"); txt = ob.write("pdbqt")
    out = []; fixed = 0
    for l in txt.splitlines():
        if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() == "NA":
            xyz = (round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3))
            if any(max(abs(a - b) for a, b in zip(xyz, c)) < 0.002 for c in ncat): l = l[:77] + "N " + l[79:]; fixed += 1
        out.append(l)
    path = os.path.join(outdir, pid + ".pdbqt"); open(path, "w").write("\n".join(out) + "\n")
    atoms = [l for l in out if l.startswith(("ATOM", "HETATM"))]
    return [pid, path, len(atoms), sum(1 for l in atoms if l[77:79].strip() == "HD"), fixed, hashlib.sha256(open(path, "rb").read()).hexdigest()]
if __name__ == "__main__":
    blocks = [b for b in open(sdf).read().split("$$$$\n") if b.strip()]
    with mp.get_context("fork").Pool(min(40, mp.cpu_count())) as p: res = p.map(work, blocks, chunksize=20)
    w = csv.writer(open(manifest, "w", newline="")); w.writerow(["ligand_id","path","n_atoms","n_HD","n_cationicN_retyped","sha256"]); w.writerows(res)
    print(f"stage4: {len(res)} PDBQT written; cationic N retyped in {sum(1 for r in res if r[4])} files")
