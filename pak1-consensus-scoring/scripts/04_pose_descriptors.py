"""Crystal-derived pose descriptors for every docked pose (top Vina/Uni-Dock model), no PLIP, no RDKit.
usage: python -I 04_pose_descriptors.py POSES_DIR RAW_CRYSTAL_DIR OUT_CSV [NPROC]
POSES_DIR/<receptor>/<ligand_id>_out.pdbqt ; RAW_CRYSTAL_DIR/<receptor>_protein.pdb and <receptor>_ligand_crystal.pdb
Descriptors (all geometric, thresholds in A):
  d_cent      distance between ligand heavy-atom centroid and the crystal ligand centroid of that receptor
  cov         fraction of crystal-ligand heavy atoms with a docked heavy atom within 2.0
  glu_don     1 if a ligand N/O that carries a polar H (HD) is within 3.6 of a Glu315 carboxylate O  (H-bond / salt bridge donor)
  glu_pol     1 if ANY ligand N/O is within 3.6 of Glu315 OE1/OE2
  glu_amine   1 if a protonatable aliphatic amine N (tertiary, or secondary) is within 3.6 of Glu315 OE1/OE2, whether or not the docked state carried the proton
  glu_anchor  glu_don OR glu_amine  (state-independent version of the crystallographic Glu315 donor contact)
  res_*       1 if any ligand heavy atom is within 4.0 of any heavy atom of that residue (Lys299 Glu315 Met319 Val328 Met344 Thr406 Asp407 Phe408)
"""
import sys, os, glob, csv
import numpy as np
from multiprocessing import Pool

NOV = {299: 'Lys299', 315: 'Glu315', 319: 'Met319', 328: 'Val328', 344: 'Met344', 406: 'Thr406', 407: 'Asp407', 408: 'Phe408'}
EL = {'C': 'C', 'A': 'C', 'N': 'N', 'NA': 'N', 'NS': 'N', 'OA': 'O', 'OS': 'O', 'O': 'O', 'SA': 'S', 'S': 'S', 'HD': 'H', 'HS': 'H', 'H': 'H',
      'F': 'F', 'Cl': 'Cl', 'CL': 'Cl', 'Br': 'Br', 'BR': 'Br', 'I': 'I', 'P': 'P'}
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
_G = {}


def read_pdb(path):
    atoms = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')):
            el = (l[76:78].strip() or l[12:16].strip()[0]).capitalize()
            atoms.append((int(l[22:26]), l[12:16].strip(), el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return atoms


def init(raw_dir):
    for r in RECS:
        P = read_pdb(f'{raw_dir}/{r}_protein.pdb'); L = read_pdb(f'{raw_dir}/{r}_ligand_crystal.pdb')
        res = {}
        for num in NOV:
            a = [(x[3], x[4], x[5]) for x in P if x[0] == num and x[2] != 'H']
            res[num] = np.array(a)
        glu = np.array([(x[3], x[4], x[5]) for x in P if x[0] == 315 and x[1] in ('OE1', 'OE2')])
        lig = np.array([(x[3], x[4], x[5]) for x in L if x[2] != 'H'])
        _G[r] = dict(res=res, glu=glu, lig=lig, cen=lig.mean(0))


def top_pose(path):
    heavy_xyz, heavy_el, hd, heavy_ty = [], [], [], []
    score = None
    started = False
    for l in open(path):
        if l.startswith('REMARK VINA RESULT') and score is None:
            score = float(l.split()[3])
        if l.startswith('ENDMDL'):
            break
        if l.startswith(('ATOM', 'HETATM')):
            t = l[77:79].strip()
            el = EL.get(t, EL.get(t[:1], t[:1]))
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            if el == 'H':
                hd.append(xyz)
            else:
                heavy_xyz.append(xyz); heavy_el.append(el); heavy_ty.append(t)
    return np.array(heavy_xyz), np.array(heavy_el), np.array(hd), score, np.array(heavy_ty)


def basic_amine_N(X, el, ty):
    """indices of N atoms that look like a protonatable aliphatic amine: 3 heavy neighbours (or 2 if it carries H),
    all neighbours aliphatic carbon (AutoDock type C), and none of those carbons is double-bonded to O/N/S
    (=> not amide/amidine/imine).  Independent of whether the docked state carried the proton."""
    n = len(X)
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    out = []
    for i in range(n):
        if el[i] != 'N':
            continue
        nb = [j for j in range(n) if j != i and D[i, j] <= 1.75]
        if len(nb) < 2 or len(nb) > 3:
            continue
        if any(ty[j] != 'C' for j in nb):
            continue
        ok = True
        for j in nb:
            for k in range(n):
                if k != i and k != j and el[k] in ('O', 'N', 'S') and D[j, k] < 1.32:
                    ok = False; break
            if not ok:
                break
        if ok:
            out.append(i)
    return np.array(out, dtype=int)


def one(task):
    rec, lid, path = task
    try:
        X, el, H, score, ty = top_pose(path)
        g = _G[rec]
        out = dict(ligand_id=lid, receptor=rec, vina_top=score, n_heavy=len(X))
        out['d_cent'] = float(np.linalg.norm(X.mean(0) - g['cen']))
        D = np.linalg.norm(g['lig'][:, None] - X[None], axis=2)
        out['cov'] = float((D.min(axis=1) <= 2.0).mean())
        polar = np.where((el == 'N') | (el == 'O'))[0]
        donor = np.zeros(len(X), bool)
        if len(H) and len(polar):
            dH = np.linalg.norm(X[polar][:, None] - H[None], axis=2)
            donor[polar[(dH <= 1.3).any(axis=1)]] = True
        if len(polar):
            dg = np.linalg.norm(X[polar][:, None] - g['glu'][None], axis=2).min(axis=1)
            out['glu_pol_dmin'] = float(dg.min()); out['glu_pol'] = int(dg.min() <= 3.6)
            dd = dg[donor[polar]]
            out['glu_don_dmin'] = float(dd.min()) if len(dd) else np.nan
            out['glu_don'] = int(len(dd) > 0 and dd.min() <= 3.6)
        else:
            out['glu_pol_dmin'] = out['glu_don_dmin'] = np.nan; out['glu_pol'] = out['glu_don'] = 0
        am = basic_amine_N(X, el, ty)
        if len(am):
            da = np.linalg.norm(X[am][:, None] - g['glu'][None], axis=2).min()
            out['glu_amine_dmin'] = float(da); out['glu_amine'] = int(da <= 3.6)
        else:
            out['glu_amine_dmin'] = np.nan; out['glu_amine'] = 0
        out['glu_anchor'] = int(out['glu_don'] or out['glu_amine'])
        n = 0
        for num, nm in NOV.items():
            R = g['res'][num]
            t = int(len(R) > 0 and np.linalg.norm(X[:, None] - R[None], axis=2).min() <= 4.0)
            out['res_' + nm] = t; n += t
        out['n_res8_geo'] = n
        return out
    except Exception as e:
        return dict(ligand_id=lid, receptor=rec, error=str(e)[:80])


if __name__ == '__main__':
    poses, raw, outcsv = sys.argv[1], sys.argv[2], sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    tasks = []
    for r in RECS:
        for p in glob.glob(f'{poses}/{r}/*_out.pdbqt'):
            tasks.append((r, os.path.basename(p)[:-len('_out.pdbqt')], p))
    print('poses:', len(tasks), flush=True)
    with Pool(nproc, initializer=init, initargs=(raw,)) as pool:
        rows = pool.map(one, tasks, chunksize=200)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(outcsv, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print('written', outcsv, 'errors:', sum('error' in r for r in rows))
