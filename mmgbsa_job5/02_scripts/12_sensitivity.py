#!/usr/bin/env python3
"""Sensitivity of the main GB dG to protocol choices, on the 200 pre-selected complexes (seed 20261015), plus determinism and controls.
usage: 12_sensitivity.py <JOB5 folder>   -> 05_analysis/SENSITIVITY_AND_CONTROLS_REPORT.txt"""
import csv, sys, math, statistics as st, collections, os
J = sys.argv[1]; R = []
P = lambda s='': R.append(s)
def load(path): return {(r['ligand_id'], r['receptor']): r for r in csv.DictReader(open(path))}
def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r
def sp(a, b):
    a, b = ranks(a), ranks(b); ma, mb = st.mean(a), st.mean(b)
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
M = load(f'{J}/01_results_main/all_complexes_main.csv')
P('SENSITIVITY, DETERMINISM AND POSITIVE CONTROLS'); P('All dG in kcal/mol, GB unless stated. "main" = igb=2, stage-2 backbone restraint 5 kcal/mol/A^2.\n')
rep = load(f'{J}/06_sensitivity/results_repeat/all_complexes_repeat.csv')
d = [abs(float(rep[k]['GB_delta_TOTAL']) - float(M[k]['GB_delta_TOTAL'])) for k in rep]
P(f'1. DETERMINISM: {len(d)} complexes re-run from scratch (new topology, relaxation and scoring): max |difference| in dG_GB = {max(d):.6f}, mean {st.mean(d):.6f}\n')
P('2. SENSITIVITY on the 200 complexes (50 per receptor, random, cohort A): each variant vs main')
P('   variant                        n   rho(all)  rho per receptor (4zloA 4zjiA 4zjiD 4zjjA)   mean shift  SD of shift  max|shift|  top-quartile overlap')
base = None
for tag, lab in [('sens_igb5', 'GB-OBC2 igb=5 (relax+score)'), ('sens_wt1', 'stage-2 restraint 1 kcal/mol/A2'), ('sens_wt10', 'stage-2 restraint 10 kcal/mol/A2')]:
    f = f'{J}/06_sensitivity/results_{tag}/all_complexes_{tag}.csv'
    if not os.path.exists(f): P(f'   {lab}: MISSING'); continue
    S = load(f); ks = [k for k in S if S[k]['ok'] == 'True' and k in M]
    a = [float(M[k]['GB_delta_TOTAL']) for k in ks]; b = [float(S[k]['GB_delta_TOTAL']) for k in ks]
    per = ' '.join(f"{sp([float(M[k]['GB_delta_TOTAL']) for k in ks if k[1]==rc], [float(S[k]['GB_delta_TOTAL']) for k in ks if k[1]==rc]):.2f}" for rc in ['4zloA', '4zjiA', '4zjiD', '4zjjA'])
    sh = [y - x for x, y in zip(a, b)]; q = len(ks) // 4
    ta = set(sorted(range(len(a)), key=lambda i: a[i])[:q]); tb = set(sorted(range(len(b)), key=lambda i: b[i])[:q])
    P(f'   {lab:30s} {len(ks):3d}   {sp(a, b):.3f}    {per}                 {st.mean(sh):7.2f}    {st.pstdev(sh):7.2f}     {max(abs(x) for x in sh):7.2f}     {len(ta & tb)}/{q}')
pb = f'{J}/06_sensitivity/results_sens_pb/all_complexes_sens_pb.csv'
if os.path.exists(pb):
    S = load(pb); ks = list(S); g = [float(S[k]['GB_delta_TOTAL']) for k in ks]; p = [float(S[k]['PB_delta_TOTAL']) for k in ks]
    P(f'\n3. GB vs PB (MMPBSA.py internal solver, indi=1, exdi=80, istrng=150 mM, inp=2 cavity+dispersion) on the same relaxed structures, n={len(ks)}')
    P(f'   Spearman rho {sp(g, p):.3f}; mean dG_GB {st.mean(g):.1f}, mean dG_PB {st.mean(p):.1f}; PB range {min(p):.1f} .. {max(p):.1f}')
    for rc in ['4zloA', '4zjiA', '4zjiD', '4zjjA']:
        kk = [k for k in ks if k[1] == rc]; P(f'   {rc}: rho {sp([float(S[k]["GB_delta_TOTAL"]) for k in kk], [float(S[k]["PB_delta_TOTAL"]) for k in kk]):.3f} (n={len(kk)})')
    for t in ['EPB', 'ENPOLAR', 'EDISPER', 'VDWAALS', 'EEL']:
        v = [float(S[k][f'PB_delta_{t}']) for k in ks]; P(f'   PB delta {t:8s} mean {st.mean(v):7.1f} SD {st.pstdev(v):5.1f}')
    for t in ['EGB', 'ESURF']:
        v = [float(S[k][f'GB_delta_{t}']) for k in ks]; P(f'   GB delta {t:8s} mean {st.mean(v):7.1f} SD {st.pstdev(v):5.1f}')
C = load(f'{J}/07_controls/results_controls/all_complexes_main.csv')
pot = {'NVS_c1': 12000, 'NVS_c5': 900, 'NVS_c11': 323, 'NVS_c13': 190, 'NVS_c2': 18, 'NVS_c3': 5.2}
chg = {'NVS_c1': 1, 'NVS_c5': 1, 'NVS_c11': 1, 'NVS_c13': 0, 'NVS_c2': 0, 'NVS_c3': 0}
P(f'\n4. POSITIVE CONTROLS: the six Novartis binders (Karpov 2015; PAK1 IC50 on dephosphorylated enzyme), V2 protonation, Job-4 docking poses, identical pipeline. {sum(1 for r in C.values() if r["ok"]=="True")} of {len(C)} complexes passed all gates.')
P('   ligand   charge  IC50 nM   dG_GB 4zloA 4zjiA 4zjiD 4zjjA    mean     dG_PB mean')
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
for l in sorted(pot, key=lambda x: -pot[x]):
    g = [float(C[(l, rc)]['GB_delta_TOTAL']) for rc in RECS]; p = [float(C[(l, rc)]['PB_delta_TOTAL']) for rc in RECS]
    P(f'   {l:8s} {chg[l]:+d}   {pot[l]:8.1f}   ' + ' '.join(f'{x:6.1f}' for x in g) + f'   {st.mean(g):7.1f}   {st.mean(p):7.1f}')
ls = list(pot); y = [-math.log10(pot[l] * 1e-9) for l in ls]
P('   Spearman rho between pIC50 and -dG_GB (n=6; |rho| must exceed 0.89 for p<0.05, so none of these is significant):')
for rc in RECS + ['mean']:
    g = [st.mean([float(C[(l, r)]['GB_delta_TOTAL']) for r in RECS]) if rc == 'mean' else float(C[(l, rc)]['GB_delta_TOTAL']) for l in ls]
    P(f'     {rc:6s} {sp(y, [-x for x in g]):+.2f}')
neu = [l for l in ls if chg[l] == 0]
g = [st.mean([float(C[(l, r)]['GB_delta_TOTAL']) for r in RECS]) for l in neu]
P(f'   neutral ligands only (c13 190 nM, c2 18 nM, c3 5.2 nM): mean dG_GB {", ".join(f"{l} {x:.1f}" for l, x in zip(neu, g))} -> the order of dG is {"the same as" if sp([-math.log10(pot[l]*1e-9) for l in neu], [-x for x in g]) > 0.99 else "NOT the same as"} the order of potency')
open(f'{J}/05_analysis/SENSITIVITY_AND_CONTROLS_REPORT.txt', 'w').write('\n'.join(R) + '\n'); print('\n'.join(R))
