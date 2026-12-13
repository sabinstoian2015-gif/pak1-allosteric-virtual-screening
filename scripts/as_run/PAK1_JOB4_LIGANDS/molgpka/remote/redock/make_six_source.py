# Source SDF for the 6-compound Novartis series (Karpov et al. 2015; IC50 12000 .. 5.2 nM) with 3D HEAVY-atom coordinates:
#   compounds 1, 11, 2 = crystal ligands 4PV, 4OQ(chain B), 4OR: crystal coordinates (as in redock/native, receptor frame), bond orders from the neutral SMILES
#   compounds 5, 13, 3 = not crystallised: RDKit constrained embedding, the maximum common core with its crystal parent LOCKED to the crystal coordinates (ring fold preserved),
#                        20 embeddings, lowest-MMFF-energy one kept; stereo checked against the SMILES
# usage: make_six_source.py <ligand_prep_summary.json> <native_dir> <out.sdf>
import sys, json
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign
RDLogger.DisableLog("rdApp.*")
J, NAT, OUT = sys.argv[1:4]
D = {d["name"]: d for d in json.load(open(J))}
CRY = {"compound_1": "NVS1_4PV", "compound_11": "NVS11_4OQ", "compound_2": "NVS2_4OR"}; PARENT = {"compound_5": "compound_11", "compound_13": "compound_2", "compound_3": "compound_2"}
def crystal(name):
    tm = Chem.MolFromSmiles(D[name]["orig_smiles"]); blk = "".join(l for l in open(f"{NAT}/{CRY[name]}.pdb") if l.startswith(("ATOM", "HETATM"))) + "END\n"
    x = Chem.MolFromPDBBlock(blk, removeHs=True, proximityBonding=True); assert x.GetNumHeavyAtoms() == tm.GetNumHeavyAtoms(), (name, x.GetNumHeavyAtoms(), tm.GetNumHeavyAtoms())
    m = AllChem.AssignBondOrdersFromTemplate(tm, x); Chem.AssignStereochemistryFrom3D(m); return m
mols = {}; report = []
for n in CRY: mols[n] = crystal(n); mols[n].SetProp("_Name", n); mols[n].SetProp("IDNUMBER", n); mols[n].SetProp("origin", "crystal coordinates " + CRY[n])
def edit(n, p):
    """derive compound n from its crystal parent p by atom edits on the HEAVY-atom graph (every untouched heavy atom keeps its crystal coordinates); hydrogens are re-added with coordinates and only the changed atoms + hydrogens are relaxed by MMFF."""
    base = mols[p]; rw = Chem.RWMol(base); conf = rw.GetConformer(); changed = set(); remove = []; add_F = []
    def match(sma): return base.GetSubstructMatches(Chem.MolFromSmarts(sma))
    if n == "compound_5":                                   # N-ethyl -> N-methyl: delete the terminal CH3 of the ethyl on the ring N
        m = match("[CH3][CH2][N;R]"); assert len(m) == 1, m; remove.append(m[0][0]); changed.add(m[0][1])
    elif n == "compound_13":                                # tert-butyl urea -> tert-butyl carbamate: N(H) -> O
        m = match("[CX3](=O)([N;R])[NH][CX4]([CH3])([CH3])[CH3]"); assert len(m) == 1, m; rw.GetAtomWithIdx(m[0][3]).SetAtomicNum(8); changed.add(m[0][3])
    elif n == "compound_3":                                 # tBu -> iPr (delete one methyl) and ethyl CH3 -> CHF2
        m = match("[CX3](=O)([N;R])[NH][CX4]([CH3])([CH3])[CH3]"); assert len(m) == 1, m; remove.append(m[0][5]); changed.add(m[0][4])
        e = match("[CH3][CH2][N;R]"); assert len(e) == 1, e; add_F.append((e[0][0], e[0][1])); changed.add(e[0][0])
    newF = []
    for c, prev in add_F:
        pc = np.array(conf.GetAtomPosition(c)); d = pc - np.array(conf.GetAtomPosition(prev)); d /= np.linalg.norm(d); a = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0, 1.0, 0]); p1 = np.cross(d, a); p1 /= np.linalg.norm(p1); p2 = np.cross(d, p1)
        for vec in (0.33 * d + 0.94 * p1, 0.33 * d - 0.47 * p1 + 0.82 * p2):
            idx = rw.AddAtom(Chem.Atom(9)); rw.AddBond(c, idx, Chem.BondType.SINGLE); conf.SetAtomPosition(idx, (pc + 1.35 * vec).tolist()); newF.append(idx)
    for idx in sorted(remove, reverse=True): rw.RemoveAtom(idx)
    surv = [i for i in range(base.GetNumAtoms()) if i not in remove]; o2n = {o: k for k, o in enumerate(surv)}   # original heavy index -> index after removals
    nF = [i - sum(1 for r in remove if r < i) for i in newF]
    mol = rw.GetMol()
    for a in mol.GetAtoms():
        if a.GetIdx() in [o2n[c] for c in changed if c in o2n] or a.GetIdx() in nF or any(nb.GetIdx() in [o2n[c] for c in changed if c in o2n] + nF for nb in a.GetNeighbors()): a.SetNoImplicit(False); a.SetNumExplicitHs(0)
    Chem.SanitizeMol(mol); mh = Chem.AddHs(mol, addCoords=True)
    fixed = [o2n[o] for o in surv if o not in changed]; props = AllChem.MMFFGetMoleculeProperties(mh); ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    before = np.array([mh.GetConformer().GetAtomPosition(i) for i in fixed])
    for i in fixed: ff.AddFixedPoint(i)
    ff.Initialize(); ff.Minimize(maxIts=10000)
    after = np.array([mh.GetConformer().GetAtomPosition(i) for i in fixed]); moved = float(np.abs(before - after).max())
    m2 = Chem.RemoveHs(mh); Chem.AssignStereochemistryFrom3D(m2); return m2, moved, len(fixed)
for n, p in PARENT.items():
    tgt = Chem.MolFromSmiles(D[n]["orig_smiles"]); m, moved, nfix = edit(n, p); same = Chem.MolToSmiles(m) == Chem.MolToSmiles(tgt)
    assert same, f"graph/stereo differs from the target SMILES for {n}: {Chem.MolToSmiles(m)} vs {Chem.MolToSmiles(tgt)}"; assert moved < 1e-4, f"fixed atoms moved for {n}: {moved}"
    m.SetProp("_Name", n); m.SetProp("IDNUMBER", n); m.SetProp("origin", f"atom edit of crystal ligand of {p}: {nfix} untouched heavy atoms keep crystal coordinates; changed atoms relaxed with MMFF"); mols[n] = m
    report.append(f"{n}: derived from {p} by atom edits; {nfix} heavy atoms fixed at crystal coordinates (max movement {moved:.6f} A); graph and stereo identical to the target SMILES")
w = Chem.SDWriter(OUT)
for n in ("compound_1", "compound_5", "compound_11", "compound_13", "compound_2", "compound_3"):
    m = mols[n]; m.SetProp("ic50_nM", str(D[n]["pak1_ic50_nM"])); w.write(m)
w.close(); print("\n".join(report)); print("wrote", OUT, "with", len(mols), "compounds")
