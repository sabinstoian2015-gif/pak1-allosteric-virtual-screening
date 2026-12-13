#!/usr/bin/env python
"""Collect result.json of every complex of one tag into tables.
usage: 07_collect.py <workdir> <tag> <outdir>
 all_complexes_<tag>.csv   one row per complex: status, relaxation metrics, docked-pose descriptors and EVERY energy term
                           (complex_*, receptor_*, ligand_* and delta_* for GB and, if present, PB), kcal/mol
 gates_<tag>.csv           long table of every gate of every complex (pass / fail / hard)
 deltaG_<tag>.csv          one row per ligand: delta TOTAL on each receptor, mean, min (GB)
 collect_report_<tag>.txt  counts and the failures
"""
import sys, os, json, glob, csv, collections, statistics as st

W, TAG, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
files = sorted(glob.glob(f'{W}/complexes/{TAG}/*/*/result.json'))
rows, gates = [], []
cols_meta = ['ligand_id', 'receptor', 'ok', 'n_hard_gate_fail', 'failed_gates', 'warnings', 'q_complex', 'q_receptor', 'q_ligand', 'natoms_complex', 'natoms_ligand',
             'docked_min_heavy_dist', 'docked_receptor_atoms_within_4.5A', 'docked_mean_neighbors_per_ligand_atom', 'stage1_E_first', 'stage1_E_last', 'stage1_rms_last',
             'stage2_E_first', 'stage2_E_last', 'stage2_rms_last', 'relax_backbone_rmsd', 'relax_ligand_heavy_rmsd', 'relax_ligand_centroid_shift', 'relaxed_min_heavy_dist', 't_total_s']
eterms = collections.OrderedDict()
for f in files:
    r = json.load(open(f))
    row = {k: r.get(k, '') for k in cols_meta}
    fails = [g['gate'] for g in r['gates'] if not g['pass'] and g['hard']]
    row['ok'] = r['ok']; row['n_hard_gate_fail'] = len(fails); row['failed_gates'] = ' | '.join(fails); row['warnings'] = ' | '.join(r['warnings'])
    for sfx in ('_GB', '_PB'):
        for k, v in r.get('energies' + sfx, {}).items():
            col = f'{sfx[1:]}_{k}'.replace('delta_DELTA ', 'delta_')
            row[col] = v; eterms[col] = 1
    rows.append(row)
    for g in r['gates']:
        gates.append({'ligand_id': r['ligand_id'], 'receptor': r['receptor'], 'gate': g['gate'], 'pass': g['pass'], 'hard': g['hard'], 'detail': g['detail']})
cols = cols_meta + sorted(eterms, key=lambda c: (c.split('_')[0], ['complex', 'receptor', 'ligand', 'delta'].index(c.split('_')[1]), c))
with open(f'{OUT}/all_complexes_{TAG}.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction='ignore'); w.writeheader(); w.writerows(rows)
with open(f'{OUT}/gates_{TAG}.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['ligand_id', 'receptor', 'gate', 'pass', 'hard', 'detail']); w.writeheader(); w.writerows(gates)
by = collections.defaultdict(dict)
for r in rows:
    if r['ok'] and 'GB_delta_TOTAL' in r: by[r['ligand_id']][r['receptor']] = r['GB_delta_TOTAL']
with open(f'{OUT}/deltaG_{TAG}.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['ligand_id'] + [f'dG_GB_{x}' for x in RECS] + ['n_receptors', 'dG_GB_mean', 'dG_GB_min'])
    for l, d in sorted(by.items()):
        v = [d[x] for x in RECS if x in d]
        w.writerow([l] + [f'{d[x]:.4f}' if x in d else '' for x in RECS] + [len(v), f'{st.mean(v):.4f}', f'{min(v):.4f}'])
nok = sum(1 for r in rows if r['ok'])
fc = collections.Counter(g for r in rows for g in r['failed_gates'].split(' | ') if g)
wc = collections.Counter(w.split(':')[0] for r in rows for w in r['warnings'].split(' | ') if w)
with open(f'{OUT}/collect_report_{TAG}.txt', 'w') as fh:
    fh.write(f'tag {TAG}: {len(rows)} complexes, {nok} passed all hard gates, {len(rows)-nok} failed\n')
    fh.write(f'ligands with GB deltaG on all 4 receptors: {sum(1 for d in by.values() if len(d)==4)} of {len(by)}\n')
    fh.write('failed gates:\n' + ''.join(f'  {n:5d}  {g}\n' for g, n in fc.most_common()))
    fh.write('warnings (soft gates):\n' + ''.join(f'  {n:5d}  {g}\n' for g, n in wc.most_common()))
print(open(f'{OUT}/collect_report_{TAG}.txt').read())
