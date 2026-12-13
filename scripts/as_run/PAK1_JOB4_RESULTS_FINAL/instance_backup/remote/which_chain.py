# Which crystal chain does each SWISS-MODEL receptor actually match? (Calpha RMSD over shared residues + ligand coordinates)
import numpy as np, json, re
def parse(path, chain=None):
    res = {}
    for l in open(path):
        if l.startswith("ATOM") and l[12:16].strip() == "CA" and (chain is None or l[21] == chain): res[int(l[22:26])] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return res
def lig(path, name, chain=None): return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(path) if l.startswith("HETATM") and l[17:20] == name and (chain is None or l[21] == chain)])
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0); U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc)); d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; return R, pc, qc
REF = "/root/molgpka/ref"
for tag, f, off in (("4zjiA", "4zjiAmodel.pdb", 246), ("4zjiD", "4zjiD.pdb", 246)):
    m = {k + off: v for k, v in parse(f"{REF}/{f}").items()}
    print(f"\n{tag}  ({f}; chain id inside the file: {sorted(set(l[21] for l in open(f'{REF}/{f}') if l.startswith('ATOM')))})")
    for ch in "ABCD":
        c = parse(f"{REF}/4ZJI.pdb", ch); com = sorted(set(m) & set(c)); P = np.array([m[r] for r in com]); Q = np.array([c[r] for r in com])
        # absolute comparison first (the models keep the crystal frame): no superposition
        raw = np.sqrt(((P - Q) ** 2).sum(1).mean()); R, pc, qc = kabsch(P, Q); fit = np.sqrt((((P - pc) @ R.T + qc - Q) ** 2).sum(1).mean())
        print(f"   vs crystal chain {ch}: {len(com)} shared residues | Calpha RMSD in the SAME frame (no fitting) {raw:7.3f} A | after best fit {fit:.3f} A")
    ml = lig(f"{REF}/{f}", "4OQ")
    for ch in "ABCD":
        cl = lig(f"{REF}/4ZJI.pdb", "4OQ", ch)
        if len(cl) == len(ml): print(f"   ligand 4OQ in the model vs crystal chain {ch} ligand, same frame: max atom distance {np.abs(ml - cl).max():.3f} A")
