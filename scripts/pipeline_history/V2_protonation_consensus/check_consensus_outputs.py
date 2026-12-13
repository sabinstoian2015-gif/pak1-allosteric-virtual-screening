#!/usr/bin/env python3
"""Independent checks of ranking_consensus.csv and the two SDF files (ranking_consensus_tier1_clean.sdf, ranking_consensus_tier2_tier3.sdf) against the source tables.
Reads only; prints a report (redirect it to a file); exit status 1 if any check fails.

usage
  python3 -I check_consensus_outputs.py --out FOLDER --final-properties FINAL_properties.csv --assay-flags ASSAY_FLAGS_all_compounds.csv --ensemble-csv full_library_ensemble_ranked.csv \
      --protonation-flags protonation_flags.csv --plip full_plip_vina_interactions.csv --poses-dir POSES_DIR --raw-crystal-dir RAW_CRYSTAL_DIR --anchor anchor.csv --pairs pairs.csv \
      --ligands-agree ligands.csv --inputs inputs_rederived.csv --stability per_compound_stability.csv --rank-by-variant rank_by_variant.csv --plan cohort_assignment_DRAFT.csv \
      [--master library_ranking_master.csv] [--old-best-score-csv ranking_best_score.csv]
      [--reference-final-properties FINAL_properties_11Oct.csv --changed-ids ids24.txt]        (V2 build: Z-mean/SD and the size/logP fit are those of the 11-Oct table; the listed compounds were re-docked)

The SDF is parsed here with its own small reader. The score itself is re-computed by check_independent_score.py (a second implementation, run from here), and the CSV is
re-sorted from its own printed percentiles. Nothing is imported from the builder or from consensus_core.py; molgraph.py / minismiles.py are used only to read a pdbqt pose and a SMILES.
"""
import argparse, json, os, re, subprocess, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import minismiles as ms
import molgraph as mg

ap = argparse.ArgumentParser()
for k in ('out', 'final-properties', 'assay-flags', 'ensemble-csv', 'protonation-flags', 'plip', 'poses-dir', 'raw-crystal-dir', 'anchor', 'pairs', 'ligands-agree',
          'inputs', 'stability', 'rank-by-variant', 'plan'):
    ap.add_argument('--' + k, required=True)
ap.add_argument('--master', default=None)
ap.add_argument('--old-best-score-csv', default=None)
ap.add_argument('--reference-final-properties', default=None)
ap.add_argument('--changed-ids', default=None)
a = ap.parse_args()
out = a.out

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
AW = {'H': 1.008, 'B': 10.811, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'F': 18.998, 'Si': 28.086, 'P': 30.974, 'S': 32.065, 'Cl': 35.453, 'Se': 78.96, 'Br': 79.904, 'I': 126.904}
V0 = {'B': 3, 'C': 4, 'N': 3, 'O': 2, 'P': 3, 'S': 2, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1, 'Si': 4, 'Se': 2}
HIGHER = {'N': (3, 5), 'P': (3, 5), 'S': (2, 4, 6), 'Se': (2, 4, 6)}
CONS5 = ['res_Glu315', 'res_Met319', 'res_Val328', 'res_Thr406', 'res_Asp407']
ok_all = True


def report(name, ok, detail=''):
    global ok_all
    ok_all &= bool(ok)
    print(f'[{"PASS" if ok else "FAIL"}] {name} {detail}')


def read_sdf(path):
    recs = []
    txt = open(path).read()
    for rec in txt.split('$$$$\n'):
        if not rec.strip():
            continue
        L = rec.split('\n')
        name = L[0]
        na, nb = int(L[3][0:3]), int(L[3][3:6])
        el, X = [], []
        for l in L[4:4 + na]:
            X.append((float(l[0:10]), float(l[10:20]), float(l[20:30]))); el.append(l[31:34].strip())
        bonds = [(int(l[0:3]) - 1, int(l[3:6]) - 1, int(l[6:9])) for l in L[4 + na:4 + na + nb]]
        chg = {}
        k = 4 + na + nb
        while not L[k].startswith('M  END'):
            if L[k].startswith('M  CHG'):
                n = int(L[k][6:9]); toks = L[k][9:].split()
                for q in range(n):
                    chg[int(toks[2 * q]) - 1] = int(toks[2 * q + 1])
            k += 1
        fields = {}
        k += 1
        while k < len(L):
            if L[k].startswith('> <'):
                key = L[k][3:L[k].index('>', 3)]
                fields[key] = L[k + 1]
                k += 2
            else:
                k += 1
        recs.append(dict(name=name, header2=L[1], el=el, X=np.array(X), bonds=bonds, chg=chg, fields=fields))
    return recs


S1 = read_sdf(f'{out}/ranking_consensus_tier1_clean.sdf')
S2 = read_sdf(f'{out}/ranking_consensus_tier2_tier3.sdf')
S = S1 + S2                                  # the two files in the order of the CSV
D = pd.read_csv(f'{out}/ranking_consensus.csv', dtype=str, keep_default_na=False)
DD = pd.read_csv(f'{out}/column_dictionary.csv', dtype=str, keep_default_na=False)
F = pd.read_csv(a.final_properties, dtype=str, keep_default_na=False).set_index('ligand_id')
AF = pd.read_csv(a.assay_flags, dtype=str, keep_default_na=False).set_index('ligand_id')
LF = pd.read_csv(a.protonation_flags, dtype=str, keep_default_na=False).set_index('ligand_id')
E = pd.read_csv(a.ensemble_csv).set_index('ligand_id')
AN = pd.read_csv(a.anchor)
PR = pd.read_csv(a.pairs).set_index('ligand_id')
PA = pd.read_csv(a.ligands_agree).set_index('ligand_id')
ST = pd.read_csv(a.stability).set_index('ligand_id')
RBV = pd.read_csv(a.rank_by_variant).set_index('ligand_id')
PLAN = pd.read_csv(a.plan).set_index('ligand_id')
ids = list(D.ligand_id)
nlib = len(F)

# ================================================================ 1. structure of the files
print('--- 1. files, order, columns')
report('SDF records == CSV rows == number of library compounds', len(S) == len(D) == nlib == 6996, f'({len(S)}, {len(D)}, {nlib})')
report('SDF order and names (tier-1 file, then tier-2/3 file) == CSV order', [s['name'] for s in S] == ids)
report('tier-1 SDF holds exactly the tier-1 rows (5,011) and the other SDF the 1,985 others',
       [s['name'] for s in S1] == list(D.ligand_id[D.tier.str[0] == '1']) and [s['name'] for s in S2] == list(D.ligand_id[D.tier.str[0] != '1']), f'({len(S1)}, {len(S2)})')
report('both SDF files are under 30 MB (packaging size constraint)', all(os.path.getsize(f'{out}/{f}') < 30e6 for f in ('ranking_consensus_tier1_clean.sdf', 'ranking_consensus_tier2_tier3.sdf')))
report('ligand_id unique and the set equals the library (FINAL_properties)', D.ligand_id.is_unique and set(ids) == set(F.index))
report('rank is 1..6996 in file order', (D['rank'].astype(int).values == np.arange(1, len(D) + 1)).all())
report('column_dictionary.csv lists exactly the CSV columns, in the same order', list(DD.column) == list(D.columns))
report('no "nan"/"None" text in the CSV', not D.isin(['nan', 'NaN', 'None', 'NA']).any().any())
report('SDF header line 2 names the consensus pose', all(s['header2'].strip() == 'PAK1 consensus pose' for s in S))

# ================================================================ 2. chemistry of every SDF record
print('--- 2. chemistry of the SDF records')
bad_h, bad_mass, bad_len, bad_q = [], [], [], []
mass_dev = []
for s, r in zip(S, D.itertuples()):
    n = len(s['el'])
    bsum = np.zeros(n)
    for i, j, o in s['bonds']:
        bsum[i] += o; bsum[j] += o
    H = np.zeros(n, int)
    for i in range(n):
        e = s['el'][i]; q = s['chg'].get(i, 0)
        tv = V0[e] + (q if e in ('N', 'O', 'S', 'P', 'F', 'Cl', 'Br', 'I', 'Se') else (-q if e == 'B' else -abs(q)))
        cand = [tv] if e not in HIGHER or q != 0 else [v for v in HIGHER[e] if v >= bsum[i]] or [tv]
        tgt = next((v for v in cand if v >= bsum[i]), None)
        if tgt is None:
            bad_h.append((r.ligand_id, i, e)); break
        H[i] = int(round(tgt - bsum[i]))
    mass = sum(AW[e] for e in s['el']) + H.sum() * AW['H']
    qsum = sum(s['chg'].values())
    pq = sum(ms.parse(F.at[r.ligand_id, 'parent_neutral_smiles']).chg)         # 3 library parents carry a permanent charge (already in the parent)
    dev = mass - (qsum - pq) * AW['H'] - float(F.at[r.ligand_id, 'mw_parent'])
    mass_dev.append(dev)
    if abs(dev) > 0.03:
        bad_mass.append((r.ligand_id, round(dev, 3), qsum))
    if qsum != int(F.at[r.ligand_id, 'net_charge']):
        bad_q.append((r.ligand_id, qsum, F.at[r.ligand_id, 'net_charge']))
    d = np.array([np.linalg.norm(s['X'][i] - s['X'][j]) for i, j, o in s['bonds']])
    if len(d) and (d.min() < 0.95 or d.max() > 2.2):
        bad_len.append((r.ligand_id, round(d.min(), 2), round(d.max(), 2)))
report('no atom with impossible valence (bond orders + charge)', not bad_h, str(bad_h[:5]))
report('formal charge sum == net_charge of the docked state', not bad_q, str(bad_q[:5]))
report('mass from the SDF bonds/charges (H count by valence), corrected for the H gained/lost on ionisation, == mw_parent within 0.03', not bad_mass,
       f'(max |dev| {np.abs(mass_dev).max():.3f}; outliers {bad_mass[:6]})')
report('all bond lengths in 0.95-2.2 A', not bad_len, str(bad_len[:5]))

# ================================================================ 3. coordinates of ALL poses
print('--- 3. coordinates: every pose is a rigid copy of the top pdbqt model of pose_receptor, moved into the 4zloA frame')
tr = json.load(open(f'{out}/receptor_to_4zloA_transform.json'))
worst, worst_c, bad_el_ms, bad_sc = 0.0, 0.0, 0, 0
for s, r in zip(S, D.itertuples()):
    sc, el, X = mg.read_pose(f'{a.poses_dir}/{r.pose_receptor}/{r.ligand_id}_out.pdbqt')
    if abs(sc - float(r.pose_vina_score)) > 6e-4:
        bad_sc += 1
    if sorted(el) != sorted(s['el']):
        bad_el_ms += 1; continue
    iu = np.triu_indices(len(X), 1)
    d0 = np.sort(np.linalg.norm(X[:, None] - X[None], axis=2)[iu])
    d1 = np.sort(np.linalg.norm(s['X'][:, None] - s['X'][None], axis=2)[iu])
    worst = max(worst, np.abs(d0 - d1).max() if len(d0) else 0.0)
    R = np.array(tr[r.pose_receptor]['rotation']); t = np.array(tr[r.pose_receptor]['translation'])
    worst_c = max(worst_c, float(np.linalg.norm(s['X'].mean(0) - (R @ X.mean(0) + t))))
report('all poses: element multiset equals the pdbqt pose and the pdbqt score equals pose_vina_score', bad_el_ms == 0 and bad_sc == 0, f'({bad_el_ms} element mismatches, {bad_sc} score mismatches)')
report('all poses: every inter-atomic distance equals the pdbqt pose (rigid copy)', worst < 2e-3, f'(max deviation {worst:.4f} A)')
report('all poses: SDF centroid == R x (pdbqt centroid) + t of pose_receptor (the frame change is applied, to the right receptor)', worst_c < 2e-3, f'(max deviation {worst_c:.4f} A)')
raw = a.raw_crystal_dir
ref = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(f'{raw}/4zloA_ligand_crystal.pdb') if l.startswith(('ATOM', 'HETATM'))]).mean(0)
cen = np.array([s['X'].mean(0) for s in S])
dist = np.linalg.norm(cen - ref, axis=1)
report('pose centroids in the 4zloA frame sit near the 4zloA pocket', dist.max() < 20, f'(median {np.median(dist):.1f}, 95th pct {np.percentile(dist, 95):.1f}, max {dist.max():.1f} A from the 4zloA crystal-ligand centroid)')
for r_ in RECS:
    c = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(f'{raw}/{r_}_ligand_crystal.pdb') if l.startswith(('ATOM', 'HETATM'))]).mean(0)
    c2 = np.array(tr[r_]['rotation']) @ c + np.array(tr[r_]['translation'])
    report(f'crystal ligand of {r_} moved to the 4zloA frame lands near the 4zloA crystal ligand', np.linalg.norm(c2 - ref) < 3.0,
           f'({np.linalg.norm(c2 - ref):.2f} A centroid distance, Calpha core RMSD {tr[r_]["rmsd_core_A"]} A on {tr[r_]["n_ca_core"]} atoms)')

# ================================================================ 4. docking columns from the sources
print('--- 4. docking columns recomputed from FINAL_properties / your ensemble CSV')
Vall = F[['vina_' + r for r in RECS]].astype(float)
if a.reference_final_properties:                                              # V2: mean and SD (and, below, the size/logP fit) of the 11-Oct table stay fixed
    Vref = pd.read_csv(a.reference_final_properties, dtype=str, keep_default_na=False).set_index('ligand_id').loc[Vall.index, ['vina_' + r for r in RECS]].astype(float)
    print('    (frozen reference: mean, SD and size/logP fit of the 11-Oct table)')
else:
    Vref = Vall
Zu = (Vall - Vref.mean()) / Vref.std(ddof=0)                                  # population SD over all 6,996 compounds (of the reference)
Z5 = pd.DataFrame(np.array([[float('%.5f' % x) for x in row] for row in Zu.values]), index=Zu.index, columns=Zu.columns)
Dn = lambda cols: D[cols].astype(float).values
V = Vall.loc[ids]
report('vina_* == FINAL_properties (3 decimals)', np.allclose(Dn(['vina_' + r for r in RECS]), V.values, atol=5e-4))
report('z_* == Z recomputed from vina_* (library mean, population SD, 5 decimals; V2: mean and SD of the 11-Oct table)', np.abs(Dn(['z_' + r for r in RECS]) - Z5.loc[ids].values).max() < 1e-9)
report('z_* == z_* of your full_library_ensemble_ranked.csv', np.abs(Dn(['z_' + r for r in RECS]) - E.loc[ids, ['z_' + r for r in RECS]].values).max() < 1e-9)
bz = Z5.loc[ids].min(axis=1).values
report('bestZ == lowest of the four z_* (4 decimals)', np.abs(Dn(['bestZ'])[:, 0] - np.round(bz, 4)).max() < 1e-9)
mz = np.array([float('%.5f' % x) for x in Zu.mean(axis=1).loc[ids].values])
report('meanZ == mean of the four unrounded Z, rounded to 5 then 4 decimals (the earlier tables)', np.abs(Dn(['meanZ'])[:, 0] - np.round(mz, 4)).max() < 1e-9)
n_h = D.n_heavy_atoms.astype(float).values
lp = AF.loc[ids, 'logP'].astype(float).values
report('logP column == logP of ASSAY_FLAGS (2 decimals)', np.abs(D.logP.astype(float).values - np.round(lp, 2)).max() < 1e-9)
X = np.c_[np.ones_like(n_h), n_h, lp, n_h ** 2, lp ** 2, n_h * lp]
y = Z5.loc[ids].min(axis=1).values
if a.reference_final_properties:
    Zr = (Vref - Vref.mean()) / Vref.std(ddof=0)
    yr = np.array([min(float('%.5f' % x_) for x_ in row) for row in Zr.loc[ids].values])
    resid = y - X @ np.linalg.lstsq(X, yr, rcond=None)[0]
else:
    yr = y
    resid = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
dd = np.abs(Dn(['bestZ_sizecorrected'])[:, 0] - np.round(resid, 4))
r2_ = 1 - ((yr - X @ np.linalg.lstsq(X, yr, rcond=None)[0]) ** 2).sum() / ((yr - yr.mean()) ** 2).sum()
report('bestZ_sizecorrected == residual of the quadratic fit of best Z on heavy atoms and logP (own least-squares; V2: the fit of the 11-Oct table), 4 decimals', dd.max() < 1e-9, f'(max |diff| {dd.max():.1e}; R2 {r2_:.3f})')
iz = Z5.loc[ids].values.argmin(axis=1)
report('no exact tie between receptors for the lowest Z', ((Z5.loc[ids].values == Z5.loc[ids].values.min(axis=1, keepdims=True)).sum(axis=1) == 1).all())
report('pose_receptor == receptor with the lowest Z', list(D.pose_receptor) == [RECS[k] for k in iz])
report('pose_vina_score == vina of pose_receptor', np.allclose(D.pose_vina_score.astype(float).values, V.values[np.arange(len(V)), iz], atol=5e-4))
ib = V.values.argmin(axis=1)
report('best_raw_vina and best_raw_vina_receptor == lowest raw Vina over the four receptors (first receptor on a tie)',
       np.allclose(D.best_raw_vina.astype(float).values, V.values.min(axis=1), atol=5e-4) and list(D.best_raw_vina_receptor) == [RECS[k] for k in ib])
order_raw = sorted(zip(V.values.min(axis=1), ids))
pos_raw = {l: k + 1 for k, (_, l) in enumerate(order_raw)}
report('rank_best_raw_score == position by (lowest raw Vina score, ligand_id) over all 6,996', [int(x) for x in D.rank_best_raw_score] == [pos_raw[l] for l in ids])
if a.old_best_score_csv:
    O = pd.read_csv(a.old_best_score_csv, dtype=str, keep_default_na=False).set_index('ligand_id')
    report('... and equals the rank column of the earlier best-score-only file (job4alternate ranking)', [int(O.at[l, 'rank']) for l in ids] == [int(x) for x in D.rank_best_raw_score])
lib_order = list(pd.read_csv(a.inputs, usecols=['ligand_id']).ligand_id)           # ties of the informational ranks are resolved in the order of the library table ('first')
for col, rk in (('rank_bestZ_sizecorrected', pd.Series(resid, index=ids)), ('rank_bestZ', pd.Series(y, index=ids)), ('rank_meanZ', pd.Series(mz, index=ids))):
    exp_rank = rk.loc[lib_order].rank(method='first').astype(int).loc[ids]
    report(f'{col} == ordinal position over all 6,996 (informational column; ties in library-table order)', [int(v) for v in D[col]] == list(exp_rank))

# ================================================================ 5. the score and the ranks
print('--- 5. the score')
T1 = D.tier.str[0] == '1'
pc, pg, pcn, pd_ = (D[c].astype(float) for c in ('p_cons', 'p_geo', 'p_cont', 'p_dock'))
report('p_cons == min(p_dock, p_cont, p_geo) as printed', (np.minimum(np.minimum(pd_, pcn), pg) == pc).all())
sub = D[T1].copy()
srt = sorted(zip(-sub.p_cons.astype(float), -sub.p_geo.astype(float), -sub.p_cont.astype(float), -sub.p_dock.astype(float), sub.ligand_id))
report('rank_consensus_clean == position when the CSV is re-sorted by its own printed (p_cons, p_geo, p_cont, p_dock) then ligand_id', [t[-1] for t in srt] == list(sub.sort_values('rank_consensus_clean', key=lambda s: s.astype(int)).ligand_id))
report('tier 1: rank_consensus_clean is 1..5011 and equals the file position', (sub.rank_consensus_clean.astype(int).values == np.arange(1, 5012)).all() and (sub['rank'].astype(int).values == np.arange(1, 5012)).all())
tiers = D.tier.str[0].astype(int).values
report('file order: all tier 1, then tier 2, then tier 3', (np.diff(tiers) >= 0).all() and (tiers == 1).sum() == 5011 and (tiers == 2).sum() == 635 and (tiers == 3).sum() == 1350,
       f'(tier 1 {(tiers == 1).sum()}, tier 2 {(tiers == 2).sum()}, tier 3 {(tiers == 3).sum()})')
rall = D.rank_consensus_all.astype(int).values
report('tier 2 and tier 3 blocks are in the order of rank_consensus_all; rank_consensus_all is a permutation of 1..6996',
       sorted(rall) == list(range(1, 6997)) and all((np.diff(rall[tiers == t]) > 0).all() for t in (2, 3)))
ws = [(x, y_) for x, y_ in zip(D.rank_consensus_clean, D.rank_band)]
def band(r):
    r = int(r)
    return 'A 1-50' if r <= 50 else 'B 51-200' if r <= 200 else 'C 201-500' if r <= 500 else 'D 501-1000' if r <= 1000 else 'E 1001-2500' if r <= 2500 else 'F 2501+'
report('rank_band and top_pct_clean follow from rank_consensus_clean (empty outside tier 1)',
       all((x == '' and b == '') or (b == band(x)) for x, b in ws) and all((x == '' and t == '') or (t == f'{100 * int(x) / 5011:.2f}') for x, t in zip(D.rank_consensus_clean, D.top_pct_clean)))
for what in ('rank_consensus_clean', 'rank_consensus_balanced_clean', 'top_pct_clean', 'rank_band', 'robust_top200'):
    report(f'{what} is empty exactly outside tier 1', ((D[what] == '') == (~T1)).all())

# second implementation of the score, from the re-derived inputs
r = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'check_independent_score.py'), a.inputs, f'{out}/ranking_consensus.csv'], capture_output=True, text=True)
for l in r.stdout.strip().splitlines():
    print('    | ' + l)
report('independent re-implementation (check_independent_score.py) reproduces tier, p_dock, p_cont, p_geo, p_cons, weakest_axis and all three rank lists from the re-derived inputs', r.returncode == 0)

chg_ids = set(open(a.changed_ids).read().split()) if a.changed_ids else set()
if a.master and chg_ids:                                                       # V2 build: the 24 re-docked compounds (and the positions they shift) differ from the 13-Oct master on purpose
    M = pd.read_csv(a.master, dtype=str, keep_default_na=False).set_index('ligand_id')
    DDm = D.set_index('ligand_id')
    n1_ = int((D.tier.str[0] == '1').sum())
    report('tier-1 rows (first 5,011) in the same order as the master ranking of 13 Oct', list(M.index[:n1_]) == ids[:n1_] and set(M.index) == set(ids))
    same = {c: (DDm.loc[M.index[:n1_], c].values == M[c].values[:n1_]).all() for c in ('tier', 'exclusion_reason', 'rank_consensus_clean', 'rank_consensus_balanced_clean', 'weakest_axis')}
    tp_m = pd.to_numeric(M.top_pct_clean.replace('', np.nan)); tp_d = pd.to_numeric(DDm.loc[M.index, 'top_pct_clean'].replace('', np.nan))
    same['top_pct_clean'] = bool(((tp_m.isna() & tp_d.isna()) | ((tp_m - tp_d).abs() < 1e-9)).all())
    report('V2: for the 5,011 tier-1 compounds tier, headline and balanced rank, top_pct_clean (numerically) and weakest_axis == the master of 13 Oct', all(same.values()), str([c for c, v in same.items() if not v]))
    oth = [l for l in M.index if l not in chg_ids]
    report('V2: tier and exclusion_reason == master for all 6,996, weakest_axis == master for the 6,972 compounds that were not re-docked',
           (DDm.loc[M.index, 'tier'].values == M.tier.values).all() and (DDm.loc[M.index, 'exclusion_reason'].values == M.exclusion_reason.values).all() and (DDm.loc[oth, 'weakest_axis'].values == M.loc[oth, 'weakest_axis'].values).all())
    mx = max(np.abs(DDm.loc[oth, c].astype(float).values - M.loc[oth, c].astype(float).values).max() for c in ('p_dock', 'p_cont', 'p_geo', 'p_cons'))
    report('V2: p_dock, p_cont, p_geo, p_cons == the master for the 6,972 compounds that were not re-docked (master printed 8 decimals)', mx < 1e-8, f'(max |diff| {mx:.1e})')
    yes108 = set(D.ligand_id[D.plip_score_ge_3_5 == 'Yes'])
    report('plip_score_ge_3_5 is Yes for exactly 108 compounds, those with plipVINA_mean_n_novartis_res >= 3.5, and they are your top-108 list (master: on_user_top108_contacts); none of the 24 is among them',
           len(yes108) == 108 and yes108 == set(F.index[F.plipVINA_mean_n_novartis_res.astype(float) >= 3.5]) and yes108 == set(M.index[M.on_user_top108_contacts == '1']) and not (yes108 & chg_ids))
elif a.master:
    M = pd.read_csv(a.master, dtype=str, keep_default_na=False).set_index('ligand_id')
    report('row order == the master ranking delivered earlier (tier, then rank)', list(M.index) == ids)
    same = {c: (D.set_index('ligand_id').loc[M.index, c].values == M[c].values).all() for c in ('tier', 'exclusion_reason', 'rank_consensus_clean', 'rank_consensus_all', 'weakest_axis',
                                                                                              'rank_consensus_balanced_clean', 'rank_meanZ', 'rank_bestZ', 'rank_bestZ_sizecorrected')}
    tp_m = pd.to_numeric(M.top_pct_clean.replace('', np.nan)); tp_d = pd.to_numeric(D.set_index('ligand_id').loc[M.index, 'top_pct_clean'].replace('', np.nan))
    same['top_pct_clean'] = bool(((tp_m.isna() & tp_d.isna()) | ((tp_m - tp_d).abs() < 1e-9)).all())
    report('tier, exclusion_reason, the three consensus ranks, top_pct_clean (numerically), weakest_axis and the three informational ranks == the master delivered earlier', all(same.values()), str([c for c, v in same.items() if not v]))
    mx = max(np.abs(D.set_index('ligand_id').loc[M.index, c].astype(float).values - M[c].astype(float).values).max() for c in ('p_dock', 'p_cont', 'p_geo', 'p_cons'))
    report('p_dock, p_cont, p_geo, p_cons == the master (which printed 8 decimals)', mx < 1e-8, f'(max |diff| {mx:.1e})')
    yes108 = set(D.ligand_id[D.plip_score_ge_3_5 == 'Yes'])
    report('plip_score_ge_3_5 is Yes for exactly 108 compounds, those with plipVINA_mean_n_novartis_res >= 3.5, and they are your top-108 list (master: on_user_top108_contacts)',
           len(yes108) == 108 and yes108 == set(F.index[F.plipVINA_mean_n_novartis_res.astype(float) >= 3.5]) and yes108 == set(M.index[M.on_user_top108_contacts == '1']))

# ================================================================ 5b. the V2 update, against the 11-Oct source table
if chg_ids and a.reference_final_properties:
    print('--- 5b. V2 update: what differs from the 11-Oct source table is exactly the list of re-docked compounds')
    R_ = pd.read_csv(a.reference_final_properties, dtype=str, keep_default_na=False).set_index('ligand_id')
    DDv = D.set_index('ligand_id')
    has_ = DDv.protonation_v2_update != ''
    report(f'V2: protonation_v2_update is filled for exactly the {len(chg_ids)} re-docked compounds and empty for all others', set(DDv.index[has_]) == chg_ids and int(has_.sum()) == len(chg_ids))
    bad_ = []
    for l in sorted(chg_ids):
        m_ = re.search(r'net charge ([+-]?\d+) -> ([+-]?\d+)', DDv.at[l, 'protonation_v2_update'])
        if not m_ or int(m_.group(1)) != int(float(R_.at[l, 'net_charge'])) or int(m_.group(2)) != int(DDv.at[l, 'net_charge_docked_state']):
            bad_.append(l)
    report('V2: the text of protonation_v2_update states the net charge of the 11-Oct table and the net charge of the docked state printed in this CSV', not bad_, str(bad_[:5]))
    oth_ = [l for l in ids if l not in chg_ids]
    chg_ = sorted(chg_ids)
    report('V2: smiles_docked_state differs from the 11-Oct state for every re-docked compound and equals it for all other compounds',
           all(DDv.at[l, 'smiles_docked_state'] != R_.at[l, 'final_smiles_protonation_state'] for l in chg_) and all(DDv.at[l, 'smiles_docked_state'] == R_.at[l, 'final_smiles_protonation_state'] for l in oth_))
    report('V2: net_charge_docked_state differs from the 11-Oct net charge for every re-docked compound and equals it for all other compounds',
           all(int(DDv.at[l, 'net_charge_docked_state']) != int(float(R_.at[l, 'net_charge'])) for l in chg_) and all(int(DDv.at[l, 'net_charge_docked_state']) == int(float(R_.at[l, 'net_charge'])) for l in oth_))
    vc_ = ['vina_' + r for r in RECS]
    same_v = (DDv.loc[oth_, vc_].astype(float).values == R_.loc[oth_, vc_].astype(float).values).all()
    new_v = all((DDv.loc[l, vc_].astype(float).values != R_.loc[l, vc_].astype(float).values).any() for l in chg_)
    report('V2: the four Vina scores equal the 11-Oct table for all other compounds and differ from it (in at least one receptor) for every re-docked compound', same_v and new_v)

# ================================================================ 6. stability columns
print('--- 6. stability columns')
RBV = RBV[[c for c in RBV.columns if c == 'H' or c.startswith('S')]]           # headline + one-change specification variants (the ablations X1-X6 are not part of the stability index)
K = len(RBV.columns)
Mrk = RBV.loc[sub.ligand_id].astype(float)
report('rank_by_variant.csv: column H == rank_consensus_clean and S01 == rank_consensus_balanced_clean', (Mrk['H'].values == sub.rank_consensus_clean.astype(float).values).all() and (Mrk['S01'].values == sub.rank_consensus_balanced_clean.astype(float).values).all(), f'({K} rankings)')
need = int(np.ceil(0.8 * K))
exp = pd.DataFrame({'rank_variants_min': Mrk.min(axis=1).astype(int), 'rank_variants_median': Mrk.median(axis=1).round().astype(int), 'rank_variants_max': Mrk.max(axis=1).astype(int),
                    'n_variants_top100': (Mrk <= 100).sum(axis=1), 'n_variants_top200': (Mrk <= 200).sum(axis=1), 'n_variants_top500': (Mrk <= 500).sum(axis=1)})
exp['robust_top200'] = np.where(exp.n_variants_top200 >= need, 'Yes', 'No'); exp['robust_top500'] = np.where(exp.n_variants_top500 >= need, 'Yes', 'No')
got = sub.set_index('ligand_id')[list(exp.columns)]
report(f'stability columns recomputed from rank_by_variant.csv ({K} rankings, robust = in at least {need}) == CSV', all((got[c].astype(str).values == exp[c].astype(str).values).all() for c in exp.columns))
report('stability columns == per_compound_stability.csv', all((got[c].astype(str).values == ST.loc[got.index, c].astype(str).values).all() for c in exp.columns))

# ================================================================ 7. plan
print('--- 7. plan')
pl = D.set_index('ligand_id').plan_cohort_DRAFT
report('plan_cohort_DRAFT == cohort_assignment_DRAFT.csv for the 200 plan compounds and empty for all others', (pl[PLAN.index].values == PLAN.cohort.values).all() and (pl != '').sum() == len(PLAN) == 200)
# cohort C of the plan was picked from this score: it is the top 36 of the headline rank minus the compounds the plan's series cap (4 per vendor-ID prefix) turned away
rc = pd.to_numeric(D.set_index('ligand_id').rank_consensus_clean.replace('', np.nan))
top36 = set(rc[rc <= 36].index)
planC = set(PLAN.index[PLAN.cohort == 'C'])
skipped = top36 - planC
series_n = PLAN.series.value_counts()
report('cohort C of the plan (35) = headline ranks 1-36 minus one compound that the series cap (4 per vendor prefix, already used up in cohort D) turned away',
       planC <= top36 and len(planC) == 35 and len(skipped) == 1 and all(series_n.get(l.split('-')[0], 0) >= 4 for l in skipped), f'(skipped: {sorted(skipped)})')

# ================================================================ 8. displayed pose: PLIP, 4 A contacts, pocket geometry
print('--- 8. displayed-pose columns')
rl = [set(int(x) for x in F.at[l, 'plipVINA_novartis_res_' + rec].split(',') if x) for l, rec in zip(ids, D.pose_receptor)]
mine = [set(int(x) for x in v.split(',') if x) for v in D.plip_key_residues_pose]
report('plip_key_residues_pose == plipVINA_novartis_res_<pose_receptor> of FINAL_properties', mine == rl)
for col, num in (('glu315_plip', 315), ('lys299_plip', 299), ('thr406_plip', 406)):
    report(f'{col} == residue {num} in that list', all((num in s_) == (v == 'Yes') for s_, v in zip(rl, D[col])))
report('plip_n_key_residues_pose == size of that list', all(len(s_) == int(n_) for s_, n_ in zip(rl, D.plip_n_key_residues_pose)))
I = pd.read_csv(a.plip, usecols=['ligand_id', 'receptor', 'interaction_type', 'resnr_real'], dtype=str, keep_default_na=False)
I = I[(I.resnr_real == '315') & I.interaction_type.isin(['hydrogen_bond', 'salt_bridge'])]
polset = set(zip(I.ligand_id, I.receptor))
report('glu315_hbond_or_saltbridge_plip == PLIP hydrogen_bond/salt_bridge to residue 315 in pose_receptor', all(((l, rr) in polset) == (v == 'Yes') for l, rr, v in zip(ids, D.pose_receptor, D.glu315_hbond_or_saltbridge_plip)))
report('plip_contacts_mean8 == plipVINA_mean_n_novartis_res and == mean of the four residue-list sizes',
       np.allclose(D.plip_contacts_mean8.astype(float).values, F.loc[ids, 'plipVINA_mean_n_novartis_res'].astype(float).values) and
       np.allclose(D.plip_contacts_mean8.astype(float).values, [np.mean([len([x for x in F.at[l, 'plipVINA_novartis_res_' + r_].split(',') if x]) for r_ in RECS]) for l in ids]))
AN = AN.copy()
AN['in_pocket'] = ((AN.d_cent <= 3.5) & (AN['cov'] >= 0.5)).astype(int)
AN['n_cons5'] = AN[CONS5].sum(axis=1)
AI = AN.set_index(['ligand_id', 'receptor'])
idx = list(zip(ids, D.pose_receptor))
for col, acol in (('glu315_within_4A', 'res_Glu315'), ('lys299_within_4A', 'res_Lys299'), ('thr406_within_4A', 'res_Thr406')):
    report(f'{col} == {acol} of the anchor table (own 4.0 A computation from the pdbqt pose and the crystal receptor vs the pose tool)', ((AI.loc[idx, acol].values == 1) == (D[col] == 'Yes').values).all())
report('pose_in_pocket, pose_glu_anchor, pose_centroid_dist_A, pose_crystal_ligand_coverage, pose_n_conserved5 == the anchor table for (ligand, pose_receptor)',
       ((AI.loc[idx, 'in_pocket'].values == 1) == (D.pose_in_pocket == 'Yes').values).all() and ((AI.loc[idx, 'glu_anchor'].values == 1) == (D.pose_glu_anchor == 'Yes').values).all() and
       np.abs(AI.loc[idx, 'd_cent'].values - D.pose_centroid_dist_A.astype(float).values).max() < 5.01e-3 and np.abs(AI.loc[idx, 'cov'].values - D.pose_crystal_ligand_coverage.astype(float).values).max() < 5.01e-3 and
       (AI.loc[idx, 'n_cons5'].values == D.pose_n_conserved5.astype(int).values).all())

# ================================================================ 9. pose-trust aggregates from the per-pose tables
print('--- 9. pose-trust inputs recomputed from the per-pose tables')
g = AN.groupby('ligand_id')
agg = pd.DataFrame({'geo_in_pocket_nrec': g.in_pocket.sum(), 'geo_anchor_nrec': g.glu_anchor.sum(), 'geo_glu_donor_nrec': g.glu_don.sum(), 'geo_glu_amine_nrec': g.glu_amine.sum(),
                    'geo_all5_nrec': g.n_cons5.apply(lambda s_: int((s_ == 5).sum())), 'geo_mean_cons5': g.n_cons5.mean(), 'geo_min_centroid_dist': g.d_cent.min()}).loc[ids]
for c in agg.columns:
    tol = 5.01e-3 if c == 'geo_min_centroid_dist' else 1e-9
    report(f'{c} == aggregate over the four receptors of the per-pose table', np.abs(agg[c].values - D[c].astype(float).values).max() < tol)
pairs_cols = {(RECS[i], RECS[j]): f'rmsd_{RECS[i]}_{RECS[j]}' for i in range(4) for j in range(i + 1, 4)}


def star(row, thr):
    best = 1
    for i in range(4):
        cnt = 1
        for j in range(4):
            if j != i:
                key = (RECS[i], RECS[j]) if i < j else (RECS[j], RECS[i])
                cnt += row[pairs_cols[key]] <= thr
        best = max(best, cnt)
    return best
pa2 = [star(PR.loc[l], 2.0) for l in ids]
report('pose_agree_2A == size of the largest group of receptors within 2.0 A of a centre receptor (own count from the pairwise RMSD table)', pa2 == [int(x) for x in D.pose_agree_2A])
report('pose_agree_2A == cluster2.0 of the pose-agreement tool output', [int(PA.at[l, 'cluster2.0']) for l in ids] == [int(x) for x in D.pose_agree_2A])
report('pose_agree_3A == cluster3.0 of the tool output', [int(PA.at[l, 'cluster3.0']) for l in ids] == [int(x) for x in D.pose_agree_3A])

# ================================================================ 10. flags and tiers
print('--- 10. flags and tiers re-derived from the source tables')
rows_bad, tier_bad = 0, 0
for r in D.itertuples():
    a_, l_ = AF.loc[r.ligand_id], LF.loc[r.ligand_id]
    exp_ = {'pains': a_.pains != '', 'brenk': a_.brenk != '', 'nih': a_.nih != '', 'michael_acceptor': a_.michael_acceptor != '', 'reactive': a_.reactive != '',
            'thiol_reactive': a_.thiol_reactive != '', 'coumarin_chromone': a_.coumarin != '', 'luciferase_chemotype': a_.luciferase_chemotype != '',
            'redox_cycler': a_.redox_cycler != '', 'chelator': a_.chelator != '', 'dye_like': a_.dye_like != '', 'aggregator_risk': a_.aggregator_risk == '1',
            'large_fused_aromatic': a_.large_fused_aromatic_ge4 == '1', 'protonation_issue': l_.prot_any == '1', 'protonation_likely_wrong': l_.prot_likely_wrong == '1',
            'mw_gt_500': float(F.at[r.ligand_id, 'mw_parent']) > 500}
    if any((getattr(r, k) == 'Yes') != v for k, v in exp_.items()) or r.adpglo_verdict != a_.adpglo_verdict or r.protonation_detail != l_.prot_flag \
            or r.pains_match != a_.pains or r.brenk_match != a_.brenk or r.nih_match != a_.nih or r.michael_acceptor_match != a_.michael_acceptor:
        rows_bad += 1
    base = a_.adpglo_verdict != 'HIGH_RISK' and float(F.at[r.ligand_id, 'mw_parent']) <= 500 and l_.prot_likely_wrong == '0'
    t_ = 1 if (base and l_.prot_any == '0') else 2 if base else 3
    why = '; '.join(w for w, c in (('assay HIGH_RISK', a_.adpglo_verdict == 'HIGH_RISK'), ('MW>500', float(F.at[r.ligand_id, 'mw_parent']) > 500), ('protonation likely wrong', l_.prot_likely_wrong == '1')) if c)
    if int(r.tier[0]) != t_ or r.exclusion_reason != why:
        tier_bad += 1
report('alert, verdict, protonation and MW flags (and match texts) re-derived from the source tables for every row', rows_bad == 0, f'({rows_bad} rows differ)')
report('tier and exclusion_reason re-derived from verdict, MW and protonation flags for every row', tier_bad == 0, f'({tier_bad} rows differ)')
report('mw == mw_parent, net_charge_docked_state == net_charge, smiles columns == FINAL_properties', all(
    D.at[k, 'mw'] == f'{float(F.at[l, "mw_parent"]):.2f}' and int(D.at[k, 'net_charge_docked_state']) == int(F.at[l, 'net_charge']) and D.at[k, 'smiles_docked_state'] == F.at[l, 'final_smiles_protonation_state']
    and D.at[k, 'smiles_parent'] == F.at[l, 'parent_neutral_smiles'] for k, l in enumerate(ids)))

# ================================================================ 11. CSV == SDF
print('--- 11. SDF data fields')
mism = 0
for s, (_, r) in zip(S, D.iterrows()):
    for k, v in r.items():
        if v != '' and s['fields'].get(k) != v:
            mism += 1
        if v == '' and k in s['fields']:
            mism += 1
report('every non-empty CSV value is in the SDF record with the same text (empty values are omitted)', mism == 0, f'({mism} differences)')
print('\nALL CHECKS PASSED' if ok_all else '\nSOME CHECKS FAILED')
sys.exit(0 if ok_all else 1)
