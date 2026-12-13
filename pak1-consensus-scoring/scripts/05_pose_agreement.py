"""Cross-receptor pose agreement.  The four PAK1 structures are each in their own crystal frame, so the
receptors are first superposed (iterative Kabsch on common C-alpha atoms, 4zloA as reference) and the same rigid
transform is applied to every docked pose.  Then, per ligand, the four top poses are compared with a
symmetry-tolerant RMSD (nearest same-element heavy atom both ways), so phenyl flips are not penalised and no
atom-order assumption is needed.
usage: python -I 05_pose_agreement.py POSES_DIR RAW_CRYSTAL_DIR OUT_PAIRS_CSV OUT_LIG_CSV [NPROC] [OUT_TRANSFORM_JSON]
The optional JSON holds the rotation and translation that move each receptor into the 4zloA frame (needed by 07_mmgbsa/export_poses.py).
Nothing is written next to the inputs.
"""
import sys, os, glob, csv, itertools, json
import numpy as np
from multiprocessing import Pool

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
REF = '4zloA'
EL = {'C': 'C', 'A': 'C', 'N': 'N', 'NA': 'N', 'NS': 'N', 'OA': 'O', 'OS': 'O', 'O': 'O', 'SA': 'S', 'S': 'S',
      'F': 'F', 'Cl': 'Cl', 'CL': 'Cl', 'Br': 'Br', 'BR': 'Br', 'I': 'I', 'P': 'P'}
_T = {}
_Q = {}


def ca_coords(path):
    d = {}
    for l in open(path):
        if l.startswith('ATOM') and l[12:16].strip() == 'CA':
            d[int(l[22:26])] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return d


def kabsch(P, Q):
    """rotation R and translation t such that R @ p + t ~ q"""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    Dm = np.diag([1, 1, d])
    R = Vt.T @ Dm @ U.T
    t = qc - R @ pc
    return R, t


def iter_fit(P, Q, cutoff=2.0, cycles=6):
    keep = np.ones(len(P), bool)
    for _ in range(cycles):
        R, t = kabsch(P[keep], Q[keep])
        d = np.linalg.norm((P @ R.T + t) - Q, axis=1)
        new = d < cutoff
        if new.sum() < 20 or (new == keep).all():
            keep = new if new.sum() >= 20 else keep
            break
        keep = new
    R, t = kabsch(P[keep], Q[keep])
    d = np.linalg.norm((P @ R.T + t) - Q, axis=1)
    return R, t, keep, float(np.sqrt((d[keep] ** 2).mean())), float(np.sqrt((d ** 2).mean()))


def build_transforms(raw):
    C = {r: ca_coords(f'{raw}/{r}_protein.pdb') for r in RECS}
    info = {}
    for r in RECS:
        com = sorted(set(C[r]) & set(C[REF]))
        P = np.array([C[r][k] for k in com]); Q = np.array([C[REF][k] for k in com])
        R, t, keep, rms_core, rms_all = iter_fit(P, Q)
        _T[r] = (R, t)
        info[r] = dict(n_common=len(com), n_core=int(keep.sum()), rms_core=rms_core, rms_all=rms_all, rotation=R.tolist(), translation=t.tolist())
    return info


def read_top(path):
    xyz, el = [], []
    for l in open(path):
        if l.startswith('ENDMDL'):
            break
        if l.startswith(('ATOM', 'HETATM')):
            t = l[77:79].strip()
            e = EL.get(t, EL.get(t[:1], None))
            if e is None:  # hydrogens (HD) etc.
                continue
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54]))); el.append(e)
    return np.array(xyz), np.array(el)


def init(raw):
    build_transforms(raw)


def load_ligand(task):
    lid, paths = task
    out = {}
    for r, p in paths.items():
        X, el = read_top(p)
        R, t = _T[r]
        out[r] = (X @ R.T + t, el)
    return lid, out


def sym_rmsd(A, ea, B, eb):
    D = np.linalg.norm(A[:, None] - B[None], axis=2)
    same = ea[:, None] == eb[None, :]
    D = np.where(same, D, 99.0)
    a = D.min(axis=1); b = D.min(axis=0)
    a = a[a < 99]; b = b[b < 99]
    if len(a) == 0 or len(b) == 0:
        return np.nan
    return float(np.sqrt(0.5 * ((a ** 2).mean() + (b ** 2).mean())))


def per_ligand(task):
    lid, poses = load_ligand(task)
    rs = [r for r in RECS if r in poses]
    pair = {}
    for a, b in itertools.combinations(rs, 2):
        pair[(a, b)] = sym_rmsd(poses[a][0], poses[a][1], poses[b][0], poses[b][1])
    return lid, pair


if __name__ == '__main__':
    poses, raw, out_pairs, out_lig = sys.argv[1:5]
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    info = build_transforms(raw)
    for r, v in info.items():
        print(r, {k: x for k, x in v.items() if k not in ('rotation', 'translation')}, flush=True)
    if len(sys.argv) > 6:
        json.dump({r: dict(rotation=v['rotation'], translation=v['translation'], n_ca_common=v['n_common'], n_ca_core=v['n_core'], rmsd_core_A=round(v['rms_core'], 3))
                   for r, v in info.items()}, open(sys.argv[6], 'w'), indent=1)
    ids = sorted(os.path.basename(p)[:-len('_out.pdbqt')] for p in glob.glob(f'{poses}/{REF}/*_out.pdbqt'))
    tasks = [(i, {r: f'{poses}/{r}/{i}_out.pdbqt' for r in RECS}) for i in ids]
    print('ligands', len(tasks), flush=True)
    with Pool(nproc, initializer=init, initargs=(raw,)) as pool:
        res = pool.map(per_ligand, tasks, chunksize=100)
    pairs = list(itertools.combinations(RECS, 2))
    with open(out_pairs, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['ligand_id'] + [f'rmsd_{a}_{b}' for a, b in pairs])
        for lid, pr in res:
            w.writerow([lid] + [pr.get(p, '') for p in pairs])
    rows = []
    for lid, pr in res:
        M = np.full((4, 4), np.nan)
        for (a, b), v in pr.items():
            i, j = RECS.index(a), RECS.index(b)
            M[i, j] = M[j, i] = v
        vals = np.array([v for v in pr.values()])
        row = dict(ligand_id=lid, pose_min_pair=float(np.nanmin(vals)), pose_mean_pair=float(np.nanmean(vals)),
                   pose_median_pair=float(np.nanmedian(vals)))
        for thr in (1.5, 2.0, 3.0):
            best, best_set = 1, [0]
            for i in range(4):
                mem = [i] + [j for j in range(4) if j != i and M[i, j] <= thr]
                if len(mem) > best:
                    best, best_set = len(mem), mem
            row[f'cluster{thr}'] = best
        rows.append(row)
    keys = list(rows[0].keys())
    with open(out_lig, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print('done')
