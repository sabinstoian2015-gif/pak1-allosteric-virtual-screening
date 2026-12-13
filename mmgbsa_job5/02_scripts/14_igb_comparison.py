#!/usr/bin/env python3
"""Full igb=2 (GB-OBC1, primary) vs igb=5 (GB-OBC2) comparison on all 4,096 complexes + controls.
usage: 14_igb_comparison.py <JOB5 folder>   -> 09_igb5_full/COMPARISON_igb2_vs_igb5.txt, MMGBSA_per_compound_igb2_vs_igb5.csv"""
import csv, sys, math, os, statistics as st, collections
J = sys.argv[1]; O = f'{J}/09_igb5_full'
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
def load(p): return {(r['ligand_id'], r['receptor']): r for r in csv.DictReader(open(p))}
A = load(f'{J}/01_results_main/all_complexes_main.csv')                    # igb=2
B = load(f'{O}/results_main_igb5/all_complexes_main_igb5.csv')              # igb=5
RK = {r['ligand_id']: r for r in csv.DictReader(open('<PROJECT_ROOT>/job4alternate ranking consensus V2 protonation/ranking_consensus.csv', encoding='utf-8'))}
MAN = {r['ligand_id']: r for r in csv.DictReader(open(f'{J}/04_inputs_record/cohort_manifest.csv'))}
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
R = []; P = lambda s='': R.append(s)
g = lambda D, k, t='GB_delta_TOTAL': float(D[k][t])
keys = sorted(set(A) & set(B)); assert len(keys) == 4096 and all(A[k]['ok'] == 'True' and B[k]['ok'] == 'True' for k in keys)
L = sorted({k[0] for k in keys})
P('igb=2 (GB-OBC1, primary result) versus igb=5 (GB-OBC2): all 4,096 complexes, relaxation AND scoring in the respective model. dG in kcal/mol.')
P('Same poses, receptors, ligand parameters, restraints and gates; only igb differs (mbondi2 radii in both).\n')
P('1. Per receptor: agreement of the two models over the 1,024 compounds')
P('   receptor  rho    mean(igb5-igb2)  SD of difference  max|difference|   top-100 overlap   top-10% overlap')
for rc in RECS:
    a = [g(A, (l, rc)) for l in L]; b = [g(B, (l, rc)) for l in L]; d = [y - x for x, y in zip(a, b)]
    t100 = len(set(sorted(range(len(a)), key=lambda i: a[i])[:100]) & set(sorted(range(len(b)), key=lambda i: b[i])[:100]))
    q = len(a) // 10; t10 = len(set(sorted(range(len(a)), key=lambda i: a[i])[:q]) & set(sorted(range(len(b)), key=lambda i: b[i])[:q]))
    P(f'   {rc}   {sp(a, b):.3f}   {st.mean(d):8.2f}          {st.pstdev(d):6.2f}          {max(abs(x) for x in d):6.2f}          {t100:3d}/100          {t10:3d}/{q}')
P('\n2. Mean per-term shift (igb5 - igb2), all complexes of the receptor')
for rc in RECS:
    P(f'   {rc}: ' + '  '.join(f'd{t} {st.mean([g(B,(l,rc),"GB_delta_"+t)-g(A,(l,rc),"GB_delta_"+t) for l in L]):+.2f}' for t in ['VDWAALS', 'EEL', 'EGB', 'ESURF', 'TOTAL']))
P('   (igb changes only the solvation terms EGB and ESURF directly; VDWAALS and EEL shift because the relaxed geometries differ.)')
P('\n3. Where the models disagree: relation of the difference (igb5 - igb2) to ligand properties (Spearman rho)')
nh = {l: float(RK[l]['n_heavy_atoms']) for l in L}; ch = {l: float(RK[l]['net_charge_docked_state']) for l in L}
for rc in RECS:
    d = [g(B, (l, rc)) - g(A, (l, rc)) for l in L]
    P(f'   {rc}: with heavy-atom count {sp(d, [nh[l] for l in L]):+.2f}; with net charge {sp(d, [ch[l] for l in L]):+.2f}')
P('   mean difference by net charge (igb5 - igb2, over compounds and receptors):')
for q in (-1, 0, 1):
    v = [g(B, (l, rc)) - g(A, (l, rc)) for l in L if ch[l] == q for rc in RECS]; P(f'     charge {q:+d}: n={len(v)} mean {st.mean(v):+.2f} SD {st.pstdev(v):.2f}')
big = sorted(keys, key=lambda k: -abs(g(B, k) - g(A, k)))[:10]
P('   ten largest differences (ligand, receptor, dG igb2, dG igb5, charge): ' + '; '.join(f'{k[0]} {k[1]} {g(A,k):.1f}/{g(B,k):.1f} ({int(ch[k[0]]):+d})' for k in big))
P('\n4. Compound-level: mean dG over the four receptors')
m2 = {l: st.mean(g(A, (l, rc)) for rc in RECS) for l in L}; m5 = {l: st.mean(g(B, (l, rc)) for rc in RECS) for l in L}
P(f'   Spearman rho igb2 vs igb5 (1,024 compounds): {sp([m2[l] for l in L], [m5[l] for l in L]):.3f}')
for n in (50, 100, 200, 500):
    s2 = set(sorted(L, key=lambda l: m2[l])[:n]); s5 = set(sorted(L, key=lambda l: m5[l])[:n]); P(f'   overlap of the {n} best compounds: {len(s2 & s5)}')
A_ = [l for l in L if MAN[l]['cohort'].startswith('A')]
for nm, m in (('igb2', m2), ('igb5', m5)):
    P(f'   {nm}: rho(mean dG, heavy atoms) {sp([m[l] for l in L], [nh[l] for l in L]):+.3f}; rho(mean dG, rank_consensus_clean, cohort A) {sp([m[l] for l in A_], [float(RK[l]["rank_consensus_clean"]) for l in A_]):+.3f}; top-50 overlap with consensus rank 1-50: {len(set(sorted(A_, key=lambda l: m[l])[:50]) & {l for l in A_ if int(RK[l]["rank_consensus_clean"]) <= 50})}')
P('   agreement between receptors (Spearman rho, 6 pairs): igb2 ' + ' '.join(f'{sp([g(A,(l,a)) for l in L],[g(A,(l,b)) for l in L]):.2f}' for i, a in enumerate(RECS) for b in RECS[i + 1:]) + ' | igb5 ' + ' '.join(f'{sp([g(B,(l,a)) for l in L],[g(B,(l,b)) for l in L]):.2f}' for i, a in enumerate(RECS) for b in RECS[i + 1:]))
P('   by net charge, mean dG over compounds and receptors: ' + '; '.join(f'charge {q:+d}: igb2 {st.mean([g(A,(l,rc)) for l in L if ch[l]==q for rc in RECS]):.1f} / igb5 {st.mean([g(B,(l,rc)) for l in L if ch[l]==q for rc in RECS]):.1f}' for q in (-1, 0, 1)))
P('\n5. Top 15 by mean dG, igb5 (with the igb2 rank of the same compound)')
r2 = {l: i + 1 for i, l in enumerate(sorted(L, key=lambda l: m2[l]))}
for i, l in enumerate(sorted(L, key=lambda l: m5[l])[:15], 1):
    P(f'   {i:2d}. {l:11s} charge {int(ch[l]):+d}  igb5 {m5[l]:.1f}  igb2 {m2[l]:.1f}  igb2 rank {r2[l]}  consensus rank {RK[l]["rank_consensus_clean"] or "-"}')
# controls
cp = f'{O}/results_controls_igb5/all_complexes_main_igb5.csv'
if os.path.exists(cp):
    C5 = load(cp); C2 = load(f'{J}/07_controls/results_controls/all_complexes_main.csv')
    pot = {'NVS_c1': 12000, 'NVS_c5': 900, 'NVS_c11': 323, 'NVS_c13': 190, 'NVS_c2': 18, 'NVS_c3': 5.2}
    P(f'\n6. Controls (six Novartis binders): {sum(1 for r in C5.values() if r["ok"]=="True")} of {len(C5)} igb5 complexes passed all gates')
    P('   ligand   IC50 nM   igb5: 4zloA 4zjiA 4zjiD 4zjjA   mean   | igb2 mean')
    for l in sorted(pot, key=lambda x: -pot[x]):
        v5 = [g(C5, (l, rc)) for rc in RECS]; v2 = [g(C2, (l, rc)) for rc in RECS]
        P(f'   {l:8s} {pot[l]:8.1f}        ' + ' '.join(f'{x:6.1f}' for x in v5) + f'  {st.mean(v5):6.1f}  | {st.mean(v2):6.1f}')
    ls = list(pot); y = [-math.log10(pot[l] * 1e-9) for l in ls]
    P('   Spearman rho (pIC50 vs -dG), n=6, |rho| > 0.89 needed for p<0.05: igb5 ' + ' '.join(f'{rc} {sp(y,[-g(C5,(l,rc)) for l in ls]):+.2f}' for rc in RECS) + f' mean {sp(y,[-st.mean(g(C5,(l,rc)) for rc in RECS) for l in ls]):+.2f}')
    neu = [l for l in ls if l in ('NVS_c13', 'NVS_c2', 'NVS_c3')]
    P('   neutral ligands (190, 18, 5.2 nM) mean dG igb5: ' + ', '.join(f'{l} {st.mean(g(C5,(l,rc)) for rc in RECS):.1f}' for l in neu))
open(f'{O}/COMPARISON_igb2_vs_igb5.txt', 'w').write('\n'.join(R) + '\n'); print('\n'.join(R))
with open(f'{O}/MMGBSA_per_compound_igb2_vs_igb5.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['ligand_id', 'cohort', 'rank_consensus_clean', 'net_charge', 'n_heavy_atoms'] + [f'dG_igb2_{rc}' for rc in RECS] + [f'dG_igb5_{rc}' for rc in RECS] + ['dG_igb2_mean4', 'dG_igb5_mean4', 'rank_igb2_mean4', 'rank_igb5_mean4'])
    r5 = {l: i + 1 for i, l in enumerate(sorted(L, key=lambda l: m5[l]))}
    for l in sorted(L, key=lambda l: m5[l]):
        w.writerow([l, MAN[l]['cohort'], RK[l]['rank_consensus_clean'], int(ch[l]), int(nh[l])] + [f'{g(A,(l,rc)):.4f}' for rc in RECS] + [f'{g(B,(l,rc)):.4f}' for rc in RECS] + [f'{m2[l]:.4f}', f'{m5[l]:.4f}', r2[l], r5[l]])
