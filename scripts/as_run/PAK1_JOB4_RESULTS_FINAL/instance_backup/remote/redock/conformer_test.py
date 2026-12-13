# Ring-conformer hypothesis test. Per ligand (pipeline protonation state): 300 ETKDGv3 conformers + MMFF94.
#  ORACLE: the conformer closest to the crystal ligand (uses the answer - tests the hypothesis only).  ENSEMBLE: 10 diverse low-energy conformers chosen WITHOUT the crystal (realistic protocol).
import os, glob, csv, subprocess, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.ML.Cluster import Butina
from openbabel import pybel
RDLogger.DisableLog("rdApp.*")
W = "/root/molgpka/redock"; C = f"{W}/conf"; os.makedirs(C, exist_ok=True)
par = {r["ligand_id"]: r["parent_neutral_smiles"] for r in csv.DictReader(open(f"{W}/parents.csv"))}
st = {r["ligand_id"]: r["final_smiles"] for r in csv.DictReader(open(f"{W}/states.csv"))}
RC = "/root/molgpka/receptors"
P = [("4zloA", "NVS1_4PV", "4PV", f"{RC}/4zloA_receptor_H.pdbqt", "42.569 4.944 -16.727"), ("4zjiA", "NVS11_4OQ", "4OQ", f"{RC}/4zjiA_receptor_H.pdbqt", "-31.938 47.232 14.324"),
     ("4zjiD", "NVS11_4OQ", "4OQ", f"{RC}/4zjiD_Gln413Ala_receptor_H.pdbqt", "21.239 9.624 39.401"), ("4zjjA", "NVS2_4OR", "4OR", f"{RC}/4zjjA_receptor_H.pdbqt", "12.890 45.403 43.635")]
def xtal(rec, res):
    f = f"{W}/raw/{rec}_{res}_crystal.pdb"; tm = Chem.RemoveHs(Chem.MolFromSmiles(par[{"4PV":"NVS1_4PV","4OQ":"NVS11_4OQ","4OR":"NVS2_4OR"}[res]]))
    return AllChem.AssignBondOrdersFromTemplate(tm, Chem.RemoveHs(Chem.MolFromPDBBlock(open(f).read(), removeHs=False, proximityBonding=True))), tm
def core_atoms(tm):   # largest fused ring system = the tricyclic core
    rings = [set(r) for r in tm.GetRingInfo().AtomRings()]; sysm = []
    for r in rings:
        merged = [s for s in sysm if s & r]; new = set(r)
        for s in merged: new |= s; sysm.remove(s)
        sysm.append(new)
    return sorted(max(sysm, key=len))
def pdbqt(mol, cid, path):
    m = Chem.Mol(mol, confId=cid) if False else Chem.Mol(mol); m.RemoveAllConformers(); m.AddConformer(Chem.Conformer(mol.GetConformer(cid)), assignId=True)
    pos = {tuple(round(x, 3) for x in m.GetConformer().GetAtomPosition(a.GetIdx())) for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetFormalCharge() > 0}
    ob = pybel.readstring("mol", Chem.MolToMolBlock(m)); ob.calccharges("gasteiger"); out = []
    for l in ob.write("pdbqt").splitlines():
        if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() == "NA" and (round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3)) in pos: l = l[:77] + "N " + l[79:]
        out.append(l)
    open(path, "w").write("\n".join(out) + "\n")
summary = {}
for lid in ("NVS1_4PV", "NVS11_4OQ", "NVS2_4OR"):
    mh = Chem.AddHs(Chem.MolFromSmiles(st[lid])); ps = AllChem.ETKDGv3(); ps.randomSeed = 42; ps.pruneRmsThresh = 0.1
    cids = list(AllChem.EmbedMultipleConfs(mh, 300, ps)); res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=5000)
    en = np.array([e for _, e in res]); en -= en.min()
    hv = Chem.RemoveHs(mh); heavy = [a.GetIdx() for a in hv.GetAtoms()]
    summary[lid] = dict(mh=mh, hv=hv, en=en, cids=cids)
    print(f"{lid}: {len(cids)} conformers generated; MMFF energy spread {en.max():.1f} kcal/mol")
def skel(m):   # heavy-atom graph only: single bonds, no aromaticity, no charges (protonated and neutral drawings of the same molecule then match)
    r = Chem.RWMol(m)
    for b_ in r.GetBonds(): b_.SetBondType(Chem.BondType.SINGLE); b_.SetIsAromatic(False)
    for a_ in r.GetAtoms(): a_.SetIsAromatic(False); a_.SetFormalCharge(0); a_.SetNumExplicitHs(0); a_.SetNoImplicit(False)
    m2 = r.GetMol(); m2.UpdatePropertyCache(strict=False); Chem.GetSymmSSSR(m2); return m2
def best_rms(hvmol, cid, ref, tm, core=False):
    probe = Chem.Mol(hvmol); probe.RemoveAllConformers(); probe.AddConformer(Chem.Conformer(hvmol.GetConformer(cid)), assignId=True)
    ps_, rs_, ts_ = skel(probe), skel(ref), skel(tm)
    if not core: return rdMolAlign.GetBestRMS(ps_, rs_)
    pm = ps_.GetSubstructMatch(ts_); rm = rs_.GetSubstructMatch(ts_); amap = [(pm[k], rm[k]) for k in core_atoms(tm)]
    return rdMolAlign.AlignMol(ps_, rs_, atomMap=amap)
sel = {}
for rec, lid, res, rpdbqt, cen in P:
    S = summary[lid]; ref, tm = xtal(rec, res); hv = S["hv"]
    allr = np.array([best_rms(hv, c, ref, tm) for c in S["cids"]]); corer = np.array([best_rms(hv, c, ref, tm, True) for c in S["cids"]])
    o = int(np.argmin(allr)); first = int(np.argmin(np.abs(np.array(S["cids"]) - S["cids"][0])))
    print(f"{rec} {res}: conformer closest to crystal: all-heavy RMSD {allr[o]:.2f} A, core RMSD {corer[o]:.2f} A, MMFF strain {S['en'][o]:.1f} kcal/mol | median over 300 conformers: all {np.median(allr):.2f} A, core {np.median(corer):.2f} A | {int((corer<0.5).sum())}/300 conformers have core RMSD < 0.5 A")
    pdbqt(S["mh"], S["cids"][o], f"{C}/{rec}_{res}_ORACLE.pdbqt")
    # ensemble WITHOUT the crystal: cluster by heavy-atom RMS, take lowest-energy member of each cluster, keep the 10 lowest-energy representatives
    dm = AllChem.GetConformerRMSMatrix(hv, prealigned=False); cl = Butina.ClusterData(dm, len(S["cids"]), 0.8, isDistData=True, reordering=True)
    reps = sorted((min(c, key=lambda i: S["en"][i]) for c in cl), key=lambda i: S["en"][i])[:10]
    for k, i in enumerate(reps): pdbqt(S["mh"], S["cids"][i], f"{C}/{rec}_{res}_ENS{k:02d}.pdbqt")
    sel[rec] = (len(cl), len(reps))
procs = []
for g, (rec, lid, res, rpdbqt, cen) in enumerate(P):
    cx, cy, cz = cen.split(); base = ["/root/molgpka/bin/unidock", "--receptor", rpdbqt, "--center_x", cx, "--center_y", cy, "--center_z", cz, "--size_x", "25", "--size_y", "25", "--size_z", "25", "--scoring", "vina", "--exhaustiveness", "32", "--num_modes", "9", "--seed", "42", "--verbosity", "1"]
    for tag, files in (("ORACLE", [f"{C}/{rec}_{res}_ORACLE.pdbqt"]), ("ENS", sorted(glob.glob(f"{C}/{rec}_{res}_ENS*.pdbqt")))):
        od = f"{C}/out_{tag}_{rec}"; os.makedirs(od, exist_ok=True)
        procs.append(subprocess.Popen(base + ["--gpu_batch"] + files + ["--dir", od], env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(g if tag == "ORACLE" else g + 4)), stdout=open(od + ".log", "w"), stderr=subprocess.STDOUT))
print("unidock exit codes:", [p.wait() for p in procs])
EL = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
def read(path):
    out, cur = [], None
    for l in open(path):
        if l.startswith("MODEL"): cur = {"s": None, "a": []}
        elif l.startswith("REMARK VINA RESULT") and cur is not None: cur["s"] = float(l.split()[3])
        elif l.startswith(("ATOM", "HETATM")) and cur is not None:
            e = EL.get(l[77:79].strip(), l[77:79].strip())
            if e != "H": cur["a"].append(l[:66].ljust(76) + f"{e:>2s}\n")
        elif l.startswith("ENDMDL"): out.append(cur); cur = None
    return out
for rec, lid, res, rpdbqt, cen in P:
    ref, tm = xtal(rec, res)
    def score(files):
        rows = []
        for f in files:
            for k, p in enumerate(read(f)):
                m = AllChem.AssignBondOrdersFromTemplate(tm, Chem.MolFromPDBBlock("".join(p["a"]) + "END\n", removeHs=False, proximityBonding=True)); rows.append((p["s"], rdMolAlign.CalcRMS(m, ref), os.path.basename(f), k + 1))
        return sorted(rows)
    o = score(glob.glob(f"{C}/out_ORACLE_{rec}/*_out.pdbqt")); e = score(glob.glob(f"{C}/out_ENS_{rec}/*_out.pdbqt"))
    ok = [r for r in e if r[1] < 2.0]
    print(f"RESULT {rec} ({res}) ORACLE conformer: top-ranked score {o[0][0]:.2f}, RMSD {o[0][1]:.2f} A | ENSEMBLE ({len(set(r[2] for r in e))} conformers docked, {sel[rec][0]} clusters): best-scoring pose over all conformers {e[0][0]:.2f} kcal/mol, RMSD {e[0][1]:.2f} A ({e[0][2].replace('_out.pdbqt','')}) | poses <2 A: {len(ok)} of {len(e)}" + (f", best of those scores {ok[0][0]:.2f}" if ok else ""))
