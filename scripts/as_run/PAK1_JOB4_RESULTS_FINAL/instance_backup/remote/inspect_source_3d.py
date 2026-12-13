import numpy as np, collections
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
cen = np.array([42.569, 4.944, -16.727]); d = []; nh = []; badb = 0; flat = 0; n = 0; ids = []; origin = 0
for m in Chem.ForwardSDMolSupplier("/root/molgpka/work/source_6996.sdf", sanitize=False, removeHs=False):
    if m is None: continue
    P = m.GetConformer().GetPositions(); c = P.mean(0); n += 1
    d.append(np.linalg.norm(c - cen)); nh.append(sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1)); ids.append(m.GetProp("IDNUMBER"))
    if np.linalg.norm(c) < 3: origin += 1
    L = [np.linalg.norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in m.GetBonds()]
    if min(L) < 0.7 or max(L) > 2.4: badb += 1
    if np.ptp(P, axis=0).min() < 0.05: flat += 1
d = np.array(d)
print(f"{n} compounds. centroid distance from the 4zloA pocket centre: median {np.median(d):.1f} A; within 10 A: {(d<10).sum()}; within 15 A: {(d<15).sum()}; beyond 30 A: {(d>30).sum()}; centroid near the origin (<3 A): {origin}")
print(f"explicit H atoms: median {int(np.median(nh))}, compounds with none: {sum(1 for x in nh if x==0)} | molecules with an absurd bond length: {badb} | perfectly flat (2D): {flat}")
print("sample centroids (id, distance):", [(i, round(float(x), 1)) for i, x in list(zip(ids, d))[:6]])
