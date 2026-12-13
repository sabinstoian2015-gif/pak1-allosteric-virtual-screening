#!/usr/bin/env python
"""Whole-dataset consistency gates on the collected main table. usage: 10_final_checks.py <results_main> <manifest.csv> <out.txt>"""
import csv, sys, math, collections, statistics as st
d, man, out = sys.argv[1:4]
rows = list(csv.DictReader(open(f'{d}/all_complexes_main.csv')))
M = {r['ligand_id']: r for r in csv.DictReader(open(man))}
L = []; bad = 0
def g(ok, msg):
    global bad
    L.append(('PASS ' if ok else 'FAIL ') + msg); bad += (not ok)
keys = [(r['ligand_id'], r['receptor']) for r in rows]
g(len(keys) == len(set(keys)), f'no duplicate (ligand, receptor) rows ({len(keys)} rows)')
exp = {(l, rc) for l in M for rc in ['4zloA', '4zjiA', '4zjiD', '4zjjA']}
g(set(keys) == exp, f'row set equals the manifest x 4 receptors ({len(exp)} expected; missing {len(exp-set(keys))}, extra {len(set(keys)-exp)})')
ok = [r for r in rows if r['ok'] == 'True']
g(len(ok) == len(rows), f'complexes passing every hard gate: {len(ok)} of {len(rows)}')
for r in rows:
    if r['ok'] != 'True': L.append(f'   failed {r["ligand_id"]} {r["receptor"]}: {r["failed_gates"]}')
f = lambda r, k: float(r[k])
g(all(math.isfinite(f(r, 'GB_delta_TOTAL')) for r in ok), 'every passed complex has a finite GB delta TOTAL')
g(all(abs(f(r, 'GB_delta_TOTAL') - (f(r, 'GB_delta_G gas') + f(r, 'GB_delta_G solv'))) < 0.01 for r in ok), 'delta TOTAL = delta G gas + delta G solv for every complex')
comp = ['VDWAALS', 'EEL', '1-4 VDW', '1-4 EEL', 'EGB', 'ESURF', 'BOND', 'ANGLE', 'DIHED']
g(all(abs(f(r, 'GB_delta_TOTAL') - sum(f(r, f'GB_delta_{c}') for c in comp)) < 0.01 for r in ok), 'delta TOTAL = sum of its listed component deltas for every complex')
g(all(abs(f(r, 'q_complex') - f(r, 'q_receptor') - f(r, 'q_ligand')) < 1e-3 for r in ok), 'charge bookkeeping complex = receptor + ligand for every complex')
g(all(abs(f(r, 'q_ligand') - float(M[r['ligand_id']]['net_charge_docked_state'])) < 2e-3 for r in ok), 'ligand charge in topology = net_charge_docked_state for every complex')
g(max(f(r, 'relax_backbone_rmsd') for r in ok) < 0.8 and max(f(r, 'relax_ligand_heavy_rmsd') for r in ok) < 2.5, f'relaxation limits: max backbone RMSD {max(f(r,"relax_backbone_rmsd") for r in ok):.3f} A, max ligand heavy-atom RMSD {max(f(r,"relax_ligand_heavy_rmsd") for r in ok):.3f} A')
by = collections.defaultdict(dict)
for r in ok: by[r['ligand_id']][r['receptor']] = f(r, 'GB_delta_TOTAL')
g(all(len(v) == 4 for v in by.values()), f'ligands with all 4 receptors scored: {sum(len(v)==4 for v in by.values())} of {len(M)}')
L.append('\nGB delta TOTAL (kcal/mol) by receptor, all passed complexes:')
for rc in ['4zloA', '4zjiA', '4zjiD', '4zjjA']:
    v = [f(r, 'GB_delta_TOTAL') for r in ok if r['receptor'] == rc]
    if v: L.append(f'  {rc}: n={len(v)} min {min(v):.1f} Q1 {st.quantiles(v,n=4)[0]:.1f} median {st.median(v):.1f} Q3 {st.quantiles(v,n=4)[2]:.1f} max {max(v):.1f}')
    mu, sd = st.mean(v), st.pstdev(v)
    out_ = [(r['ligand_id'], round(f(r, 'GB_delta_TOTAL'), 1)) for r in ok if r['receptor'] == rc and abs(f(r, 'GB_delta_TOTAL') - mu) > 4 * sd]
    L.append(f'    outliers beyond 4 SD ({len(out_)}): {out_[:12]}')
L.append('\nby net charge of the ligand (mean GB delta TOTAL, kcal/mol; compare only within a class):')
for q in sorted({M[r["ligand_id"]]["net_charge_docked_state"] for r in ok}):
    v = [f(r, 'GB_delta_TOTAL') for r in ok if M[r['ligand_id']]['net_charge_docked_state'] == q]
    L.append(f'  charge {q:>2}: n={len(v)} mean {st.mean(v):.1f} SD {st.pstdev(v):.1f}')
open(out, 'w').write('\n'.join(L) + f'\n\nRESULT: {"ALL FINAL CHECKS PASSED" if not bad else str(bad) + " FINAL CHECK(S) FAILED"}\n'); print('\n'.join(L)); sys.exit(1 if bad else 0)
