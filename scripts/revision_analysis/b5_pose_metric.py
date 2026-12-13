"""B5. T05 - validation of the cross-receptor pose-consistency metric against atom-mapped, symmetry-corrected RMSD (RDKit CalcRMS).
Poses: V2 'all poses, 4 receptors' SDF (all four top poses of every Tier-1 compound, heavy atoms, 4zloA frame)."""
import sys, time, itertools, pickle, os
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog('rdApp.*')
from common import *
from chk import Log
L = Log('b5'); TB = f'{OUT}/tables'
SDF = f"{V2AP}/ranking_consensus_V2_all_poses_tier1_clean.sdf"
CACHE = '<HOME>/rev/work/poses_cache2.pkl'
t0 = time.time()
if os.path.exists(CACHE):
    poses = pickle.load(open(CACHE,'rb'))
else:
    poses = {}   # ligand_id -> {receptor: (molblock-free tuple: Z, xyz, bonds)}
    sup = Chem.SDMolSupplier(SDF, sanitize=False, removeHs=False)
    n=0
    for m in sup:
        if m is None: continue
        lid, rec = m.GetProp('ligand_id'), m.GetProp('receptor')
        Z = np.array([a.GetAtomicNum() for a in m.GetAtoms()], int)
        chg = tuple(a.GetFormalCharge() for a in m.GetAtoms())
        xyz = m.GetConformer().GetPositions()
        bonds = tuple(sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), int(b.GetBondTypeAsDouble()*2)) for b in m.GetBonds()))
        poses.setdefault(lid, {})[rec] = (Z, xyz, bonds, chg)
        n+=1
    pickle.dump(poses, open(CACHE,'wb'))
print('records', sum(len(v) for v in poses.values()), 'ligands', len(poses), f'{time.time()-t0:.0f}s')
# ---- graph / atom-order consistency across the four poses of every ligand
bad = [lid for lid,d in poses.items() if len(d)!=4 or any((d[r][0].shape!=d['4zloA'][0].shape) or (d[r][0]!=d['4zloA'][0]).any() or d[r][2]!=d['4zloA'][2] or d[r][3]!=d['4zloA'][3] for r in d)]
L.add('T05','ligands whose four poses share the same atom order and bond graph (of 5,011)', len(poses)-len(bad), len(poses), 'V2 all-poses SDF', 'comparison of atomic numbers and bond lists across the four records', tol=0)
print('inconsistent ligands:', len(bad), bad[:5])

# ---- replicate the pipeline metric (nearest same-element heavy atom, both ways) from the SDF coordinates
def nn_rmsd(A, ea, B, eb):
    D = np.linalg.norm(A[:,None]-B[None], axis=2); same = ea[:,None]==eb[None,:]; D = np.where(same, D, 99.0)
    a = D.min(axis=1); b = D.min(axis=0); a=a[a<99]; b=b[b<99]
    return float(np.sqrt(0.5*((a**2).mean()+(b**2).mean())))
PAIRS = list(itertools.combinations(RECS,2))
def pair_cols(): return [f'rmsd_{a}_{b}' for a,b in PAIRS]
nn = {}
for lid,d in poses.items():
    nn[lid] = [nn_rmsd(d[a][1], d[a][0], d[b][1], d[b][0]) for a,b in PAIRS]
NN = pd.DataFrame.from_dict(nn, orient='index', columns=pair_cols()).sort_index()
ship_pairs = pd.read_csv(f'{V2}/inputs/pairs.csv').set_index('ligand_id').loc[NN.index]
dmax = float((NN - ship_pairs[pair_cols()]).abs().max().max())
L.add('T05','pipeline NN-RMSD recomputed from the SDF vs the shipped pairs.csv (max abs diff over 30,066 pair values, A)', round(dmax,4), 0.0, 'V2 inputs/pairs.csv', 'replication of pose_agreement.py sym_rmsd on SDF coordinates (3-4 decimal rounding)', tol=0.02)
print('max |NN_sdf - shipped pairs|', dmax, f'{time.time()-t0:.0f}s')

# ---- group rule of the pipeline (star: a seed receptor plus all receptors within thr of the seed)
def star_group(M, thr):
    best=1
    for i in range(4):
        mem = 1 + sum(1 for j in range(4) if j!=i and M[i,j] <= thr)
        best = max(best, mem)
    return best
def mat(vals):
    M = np.full((4,4), np.nan)
    for (a,b),v in zip(PAIRS, vals):
        i,j = RECS.index(a), RECS.index(b); M[i,j]=M[j,i]=v
    return M
df = load_v3(); ship = df.set_index('ligand_id')
agree_nn = pd.Series({lid: star_group(mat(NN.loc[lid].to_numpy()), 2.0) for lid in NN.index})
L.add('T05','pose_agree_2A recomputed from SDF NN-RMSD equals the shipped column (compounds differing, of 5,011)', int((agree_nn != ship.loc[agree_nn.index,'pose_agree_2A']).sum()), 0, 'V3 table pose_agree_2A', 'star rule on recomputed NN-RMSD', tol=0)
pickle.dump((NN, agree_nn), open('<HOME>/rev/work/nn_cache.pkl','wb'))

# ---- is the nearest-neighbor matching one-to-one?  For every pose pair: atoms of one pose that the other pose never chooses as a nearest neighbor
def nn_choice(A, ea, B, eb):
    D = np.linalg.norm(A[:,None]-B[None], axis=2); D = np.where(ea[:,None]==eb[None,:], D, 99.0)
    return D.argmin(axis=1), D.argmin(axis=0)          # for each atom of A its nearest atom of B; for each atom of B its nearest atom of A
UNUSED = {}                                            # ligand -> list over the 6 pairs of (atoms of B never chosen by A, atoms of A never chosen by B)
for lid,d in poses.items():
    row = []
    for a,b in PAIRS:
        ia, ib = nn_choice(d[a][1], d[a][0], d[b][1], d[b][0]); n = len(ia)
        row.append((n-len(set(ia.tolist())), n-len(set(ib.tolist()))))
    UNUSED[lid] = row
_bad = 0
for lid in sorted(poses)[:400]:                        # second implementation of the count (bincount instead of set) on 400 ligands = 2,400 pairs
    d = poses[lid]
    for k,(a,b) in enumerate(PAIRS):
        ia, ib = nn_choice(d[a][1], d[a][0], d[b][1], d[b][0]); n = len(ia)
        _bad += int((n-int(np.count_nonzero(np.bincount(ia, minlength=n))), n-int(np.count_nonzero(np.bincount(ib, minlength=n)))) != UNUSED[lid][k])
L.add('T05','atoms never chosen as nearest neighbor: set-based count equals bincount-based count (pairs differing, of 2,400)', _bad, 0, 'recomputation', 'two implementations of the same count', tol=0)

# ---- atom-mapped, symmetry-corrected RMSD (RDKit CalcRMS, in place: poses are already superposed in the common frame)
def mol_from(d, rec):
    Z, xyz, bonds, chg = d[rec]
    rw = Chem.RWMol()
    for z,q in zip(Z,chg):
        at = Chem.Atom(int(z)); at.SetFormalCharge(int(q)); rw.AddAtom(at)
    for a,b,o in bonds:
        bt = {2:Chem.BondType.SINGLE, 4:Chem.BondType.DOUBLE, 6:Chem.BondType.TRIPLE, 3:Chem.BondType.AROMATIC}[o]
        rw.AddBond(int(a),int(b),bt)
    m = rw.GetMol()
    conf = Chem.Conformer(len(Z))
    for i,(x,y,z) in enumerate(xyz): conf.SetAtomPosition(i,(float(x),float(y),float(z)))
    m.AddConformer(conf, assignId=True)
    return m
def mapped_rmsds(lid):
    d = poses[lid]
    mols = {r: mol_from(d,r) for r in RECS}
    # perceive aromaticity once on the first pose and copy; failures fall back to unsanitised comparison
    ok = True
    for r in RECS:
        try:
            Chem.SanitizeMol(mols[r])
        except Exception:
            ok = False
    out=[]
    for a,b in PAIRS:
        try:
            out.append(float(rdMolAlign.CalcRMS(mols[a], mols[b], maxMatches=100000)))
        except Exception:
            out.append(np.nan)
    return out, ok

final_ids = list(df[(df.tier.astype(str).str[0]=='1')&(df.rank_consensus_clean_V3<=200)].sort_values('rank_consensus_clean_V3').ligand_id)
t1s = time.time(); MAP = {}; nsan_fail = 0; nerr = 0
for i,lid in enumerate(sorted(poses)):
    vals, ok = mapped_rmsds(lid); MAP[lid] = vals; nsan_fail += (not ok); nerr += int(np.isnan(vals).any())
print(f'mapped RMSD for {len(MAP)} ligands in {time.time()-t1s:.0f}s; sanitisation failures {nsan_fail}; ligands with a failed CalcRMS {nerr}')
MAPD = pd.DataFrame.from_dict(MAP, orient='index', columns=[c.replace('rmsd_','mapped_') for c in pair_cols()]).sort_index()
pickle.dump(MAPD, open('<HOME>/rev/work/mapped_cache.pkl','wb'))
L.add('T05','ligands with a failed or non-converged atom-mapped RMSD (of 5,011)', nerr, 0, 'RDKit CalcRMS', 'count of NaN', tol=0)
# the mapped RMSD can never be smaller than the nearest-neighbor RMSD (the NN value is a lower bound): check
low = (MAPD.to_numpy() - NN.loc[MAPD.index].to_numpy())
L.add('T05','pairs where atom-mapped RMSD < nearest-neighbor RMSD by more than 1e-3 A (must be 0)', int((low < -1e-3).sum()), 0, 'both metrics', 'lower-bound property of the nearest-neighbor metric', tol=0)
# star-rule agreement classes under the mapped metric
agree_map = pd.Series({lid: star_group(mat(MAPD.loc[lid].to_numpy()), 2.0) for lid in MAPD.index})
agree_map3 = pd.Series({lid: star_group(mat(MAPD.loc[lid].to_numpy()), 3.0) for lid in MAPD.index})
agree_nn3 = pd.Series({lid: star_group(mat(NN.loc[lid].to_numpy()), 3.0) for lid in NN.index})
mis = agree_nn3[agree_nn3 != ship.loc[agree_nn3.index,'pose_agree_3A']].index.tolist()
near = [l for l in mis if np.any(np.abs(NN.loc[l].to_numpy()-3.0) < 1e-3)]
L.add('T05','pose_agree_3A recomputed from SDF NN-RMSD equals the shipped column (compounds differing that are NOT a pair value within 0.001 A of the 3.0 A cut-off)', len(mis)-len(near), 0, 'V3 table pose_agree_3A', 'star rule on recomputed NN-RMSD; SDF coordinates are rounded to 4 decimals so a pair at exactly 3.0000 can fall on either side', tol=0)
L.find('pose agreement at 3 A', f'{len(near)} of 5,011 compounds ({", ".join(near)}) sit exactly on the 3.0 A cut-off (pair value 3.0000) and fall on the other side when recomputed from the 4-decimal SDF; pose_agree_2A reproduces for all 5,011.')

def summ(ids, label):
    ids = list(ids)
    nnv = NN.loc[ids].to_numpy().ravel(); mpv = MAPD.loc[ids].to_numpy().ravel()
    d = mpv-nnv
    nb = np.array([[(u[0]>0 or u[1]>0) for u in UNUSED[l]] for l in ids]).ravel(); un = np.array([[u[0]+u[1] for u in UNUSED[l]] for l in ids]).ravel()
    return dict(population=label, n_compounds=len(ids), n_pose_pairs=len(ids)*6,
        median_NN_rmsd=round(float(np.median(nnv)),2), median_atom_mapped_rmsd=round(float(np.median(mpv)),2), median_difference=round(float(np.median(d)),2), p90_difference=round(float(np.percentile(d,90)),2), max_difference=round(float(d.max()),2),
        pairs_within_2A_NN=int((nnv<=2).sum()), pairs_within_2A_mapped=int((mpv<=2).sum()), pairs_changing_class_at_2A=int(((nnv<=2)!=(mpv<=2)).sum()),
        compounds_with_all_four_in_agreement_2A_NN=int((agree_nn.loc[ids]==4).sum()), compounds_with_all_four_in_agreement_2A_mapped=int((agree_map.loc[ids]==4).sum()),
        compounds_with_pose_agree_2A_class_changed=int((agree_nn.loc[ids]!=agree_map.loc[ids]).sum()),
        compounds_with_three_or_more_in_agreement_2A_NN=int((agree_nn.loc[ids]>=3).sum()), compounds_with_three_or_more_in_agreement_2A_mapped=int((agree_map.loc[ids]>=3).sum()),
        compounds_all_four_within_3A_NN=int((agree_nn3.loc[ids]==4).sum()), compounds_all_four_within_3A_mapped=int((agree_map3.loc[ids]==4).sum()),
        pose_pairs_with_a_nearest_neighbor_matching_that_is_not_one_to_one=int(nb.sum()), share_of_pose_pairs_not_one_to_one_pct=round(100*float(nb.mean()),1),
        median_atoms_never_chosen_per_pair_both_directions=float(np.median(un)), pairs_within_2A_NN_that_are_not_one_to_one=int((nb & (nnv<=2)).sum()))
rows = [summ(final_ids, 'final top 200'), summ(NN.index, 'all Tier-1 compounds (n=5,011)')]
T05a = pd.DataFrame(rows); T05a.to_csv(f'{TB}/T05a_pose_metric_summary.csv', index=False)
print(T05a.T.to_string())
L.ref('T05','final top 200: compounds with all four poses in agreement within 2 A, pipeline metric (manuscript: 13)', int(rows[0]['compounds_with_all_four_in_agreement_2A_NN']), 13, 'manuscript v13 Section 3.5', 'recomputed', tol=0)
L.ref('T05','final top 200: compounds with all four within 3 A, pipeline metric (earlier: 92)', int(rows[0]['compounds_all_four_within_3A_NN']), 92, 'earlier verification', 'recomputed', tol=0)
L.ref('T05','final top 200: shipped pose_agree_2A == 4 count', int((ship.loc[final_ids,'pose_agree_2A']==4).sum()), 13, 'V3 table', 'column count', tol=0)
# in-pocket receptors in the top 200
occ = ship.loc[final_ids,'geo_in_pocket_nrec'].value_counts().sort_index().to_dict(); print('geo_in_pocket_nrec in top 200:', occ)
L.ref('T05','final top 200 with a crystal-pocket pose in all four receptors (166)', int(occ.get(4,0)), 166, 'earlier verification', 'value count', tol=0)
L.ref('T05','final top 200 with a crystal-pocket pose in exactly three receptors (29)', int(occ.get(3,0)), 29, 'earlier verification', 'value count', tol=0)
L.ref('T05','final top 200 with a crystal-pocket pose in exactly two receptors (5)', int(occ.get(2,0)), 5, 'earlier verification', 'value count', tol=0)
# cross-tab NN vs mapped class (top 200 and all Tier 1)
for lab, ids in (('top200', final_ids), ('tier1', list(NN.index))):
    ct = pd.crosstab(agree_nn.loc[ids].rename('pose_agree_2A_pipeline_NN'), agree_map.loc[ids].rename('pose_agree_2A_atom_mapped'))
    ct.to_csv(f'{TB}/T05c_agreement_class_crosstab_{lab}.csv'); print(lab); print(ct)
# per-compound table for the final 200 (with occupancy shown next to agreement)
rk = ship.loc[final_ids,'rank_consensus_clean_V3'].astype(int)
T05b = pd.DataFrame({'final_rank': rk.values, 'ligand_id': final_ids, 'receptors_with_pose_in_crystal_pocket_(0-4)': ship.loc[final_ids,'geo_in_pocket_nrec'].astype(int).values,
                     'pose_agree_2A_pipeline_NN_(1-4)': agree_nn.loc[final_ids].values, 'pose_agree_2A_atom_mapped_(1-4)': agree_map.loc[final_ids].values,
                     'pose_agree_3A_pipeline_NN': agree_nn3.loc[final_ids].values, 'pose_agree_3A_atom_mapped': agree_map3.loc[final_ids].values})
for (a,b) in PAIRS:
    T05b[f'NN_{a}_{b}'] = NN.loc[final_ids, f'rmsd_{a}_{b}'].round(2).values
for (a,b) in PAIRS:
    T05b[f'mapped_{a}_{b}'] = MAPD.loc[final_ids, f'mapped_{a}_{b}'].round(2).values
T05b['max_mapped_minus_NN_over_6_pairs'] = (MAPD.loc[final_ids].to_numpy() - NN.loc[final_ids].to_numpy()).max(axis=1).round(2)
T05b.to_csv(f'{TB}/T05b_pose_metric_per_compound_top200.csv', index=False)
# ---- one-to-one statistics: reproduce the numbers of the first (ad hoc) computation
for lab_, row_, exp_ in (('final top 200', rows[0], (1141, 95.1, 23.0, 257)), ('all Tier-1 compounds', rows[1], (29434, 97.9, 27.0, 2959))):
    L.ref('T05', f'{lab_}: pose pairs whose nearest-neighbor matching is not one-to-one', row_['pose_pairs_with_a_nearest_neighbor_matching_that_is_not_one_to_one'], exp_[0], 'first computation (ad hoc script)', 'count', tol=0)
    L.ref('T05', f'{lab_}: share of pose pairs not one-to-one (%)', row_['share_of_pose_pairs_not_one_to_one_pct'], exp_[1], 'first computation (ad hoc script)', 'share', tol=0.05)
    L.ref('T05', f'{lab_}: median number of atoms never chosen per pair (both directions)', row_['median_atoms_never_chosen_per_pair_both_directions'], exp_[2], 'first computation (ad hoc script)', 'median', tol=0)
    L.ref('T05', f'{lab_}: pairs within 2 A by the pipeline distance that are not one-to-one', row_['pairs_within_2A_NN_that_are_not_one_to_one'], exp_[3], 'first computation (ad hoc script)', 'count', tol=0)
# ---- worked example (T05f): among the 15 best compounds, the pose pair within 2.0 A by the pipeline distance that has the largest atom-mapped RMSD
best = None
for lid_ in final_ids[:15]:
    for k_,(a_,b_) in enumerate(PAIRS):
        if NN.loc[lid_].iloc[k_] <= 2.0:
            mp_ = float(MAPD.loc[lid_].iloc[k_])
            if best is None or mp_ > best[0]: best = (mp_, lid_, k_, a_, b_)
mp_, lid_, k_, a_, b_ = best
d_ = poses[lid_]; Z_, xyzA_, _bonds, _chg = d_[a_]; xyzB_ = d_[b_][1]
m_ = mol_from(d_, a_); Chem.SanitizeMol(m_)
maps_ = np.array(m_.GetSubstructMatches(m_, uniquify=False, useChirality=False, maxMatches=200000))
rr_ = np.sqrt(((xyzA_[None,:,:] - xyzB_[maps_])**2).sum(axis=2).mean(axis=1)); g_ = int(rr_.argmin())
ia_, ib_ = nn_choice(xyzA_, Z_, xyzB_, Z_)
wrong_ = int((ia_ != maps_[g_]).sum())
dtrue_ = np.linalg.norm(xyzA_ - xyzB_[maps_[g_]], axis=1); dnn_ = np.linalg.norm(xyzA_ - xyzB_[ia_], axis=1)
RN = {'4zloA':'4ZLO-A', '4zjiA':'4ZJI-B', '4zjiD':'4ZJI-D', '4zjjA':'4ZJJ-A'}
T05f = pd.DataFrame([dict(example_rule='among the 15 best-ranked compounds (Appendix Table B1), the pose pair within 2.0 A by the pipeline distance that has the largest atom-mapped RMSD',
    final_rank=int(ship.loc[lid_,'rank_consensus_clean_V3']), ligand_id=lid_, receptors=f'{RN[a_]} / {RN[b_]}', heavy_atoms=int(len(Z_)), graph_automorphisms=int(len(maps_)),
    pipeline_nearest_neighbor_distance_A=round(float(NN.loc[lid_].iloc[k_]),2), atom_mapped_RMSD_A=round(mp_,2),
    atoms_whose_nearest_same_element_atom_is_not_their_counterpart=wrong_, median_distance_to_the_counterpart_A=round(float(np.median(dtrue_)),2), median_distance_to_the_chosen_neighbor_A=round(float(np.median(dnn_)),2),
    atoms_of_second_pose_never_chosen=int(len(Z_)-len(set(ia_.tolist()))), atoms_of_first_pose_never_chosen=int(len(Z_)-len(set(ib_.tolist()))))])
T05f.to_csv(f'{TB}/T05f_pose_metric_worked_example.csv', index=False); print(T05f.T.to_string())
L.add('T05','worked example: explicit best-automorphism RMSD equals RDKit CalcRMS (A)', round(float(rr_.min()),3), round(mp_,3), 'recomputation', 'explicit automorphism minimum vs rdMolAlign.CalcRMS', tol=1e-3)
L.add('T05','worked example: the selected pair is within 2.0 A by the pipeline distance (selection rule)', int(NN.loc[lid_].iloc[k_] <= 2.0), 1, 'selection rule', 'check', tol=0)
L.add('T05','worked example: it is the largest atom-mapped RMSD among the pipeline-agreeing pairs of the 15 best compounds', int(mp_ >= max(float(MAPD.loc[l].iloc[k]) for l in final_ids[:15] for k in range(6) if NN.loc[l].iloc[k] <= 2.0) - 1e-9), 1, 'selection rule', 'check', tol=0)
for what_, got_, exp_ in (('final rank', int(ship.loc[lid_,'rank_consensus_clean_V3']), 11), ('heavy atoms', int(len(Z_)), 31), ('atoms matched to a non-counterpart', wrong_, 27), ('atoms of the second pose never chosen', int(len(Z_)-len(set(ia_.tolist()))), 8), ('atoms of the first pose never chosen', int(len(Z_)-len(set(ib_.tolist()))), 9), ('graph automorphisms', int(len(maps_)), 1)):
    L.ref('T05', f'worked example: {what_}', got_, exp_, 'first computation (ad hoc script)', 'value', tol=0)
L.ref('T05','worked example: pipeline distance (A)', round(float(NN.loc[lid_].iloc[k_]),2), 1.97, 'T05b', 'value', tol=0.005)
L.ref('T05','worked example: atom-mapped RMSD (A)', round(mp_,2), 6.35, 'T05b', 'value', tol=0.005)
# ---- second, independent route for the mapped RMSD: explicit automorphism enumeration on a random sample
import random
random.seed(20261205); sample = random.sample(sorted(poses), 60)
def auto_rmsd(lid):
    d = poses[lid]; m = mol_from(d, '4zloA'); Chem.SanitizeMol(m)
    maps = np.array(m.GetSubstructMatches(m, uniquify=False, useChirality=False, maxMatches=200000))
    out=[]
    for a,b in PAIRS:
        A = d[a][1]; B = d[b][1]
        # min over automorphisms g: sqrt(mean |A_i - B_g(i)|^2)
        diff = A[None,:,:] - B[maps]            # (k, n, 3)
        out.append(float(np.sqrt((diff**2).sum(axis=2).mean(axis=1)).min()))
    return out
res = np.array([auto_rmsd(l) for l in sample]); ref = MAPD.loc[sample].to_numpy()
agree_rate = float((np.abs(res-ref)<1e-3).mean()); maxdiff = float(np.abs(res-ref).max())
print('independent automorphism route: share of pairs equal to CalcRMS within 1e-3:', agree_rate, 'max diff', maxdiff)
L.add('T05','independent automorphism-enumeration RMSD equals RDKit CalcRMS (share of 360 sampled pairs within 1e-3 A)', round(agree_rate,3), 1.0, 'recomputation on 60 random Tier-1 compounds', 'explicit graph-automorphism minimum vs rdMolAlign.CalcRMS', tol=0.03)
L.save()
