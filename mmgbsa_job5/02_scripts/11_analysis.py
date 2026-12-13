#!/usr/bin/env python3
"""Merge MM-GBSA energies with the V2 ranking (per pose and per compound) and compute the analyses likely to be asked for.
usage: 11_analysis.py <JOB5 folder>      (uses 01_results_main/all_complexes_main.csv; writes 05_analysis/)
Pure standard library (csv, statistics, math)."""
import csv, sys, os, math, statistics as st, collections
J = sys.argv[1]
B = "<PROJECT_ROOT>/"
AP = B + "job4alternate ranking consensus V2 protonation all poses 4 receptors/ranking_consensus_V2_all_poses.csv"
RK = B + "job4alternate ranking consensus V2 protonation/ranking_consensus.csv"
OUT = f'{J}/05_analysis'; os.makedirs(OUT, exist_ok=True)
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
E = {(r['ligand_id'], r['receptor']): r for r in csv.DictReader(open(f'{J}/01_results_main/all_complexes_main.csv'))}
AP_ = {(r['ligand_id'], r['receptor']): r for r in csv.DictReader(open(AP, encoding='utf-8'))}
RK_ = {r['ligand_id']: r for r in csv.DictReader(open(RK, encoding='utf-8'))}
MAN = {r['ligand_id']: r for r in csv.DictReader(open(f'{J}/04_inputs_record/cohort_manifest.csv'))}
T = ['VDWAALS', 'EEL', '1-4 VDW', '1-4 EEL', 'EGB', 'ESURF', 'BOND', 'ANGLE', 'DIHED']
f = lambda x: float(x)

def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r
def pearson(a, b):
    ma, mb = st.mean(a), st.mean(b); num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)); return num / den if den else float('nan')
spearman = lambda a, b: pearson(ranks(a), ranks(b))

# ---- per-pose master table: ranking fields + every energy term
keep_ap = ['pose_no', 'rank', 'tier', 'rank_consensus_clean', 'p_cons', 'weakest_axis', 'plan_cohort_DRAFT', 'adpglo_verdict', 'net_charge_docked_state', 'mw', 'n_heavy_atoms', 'logP',
           'pose_vina_score', 'pose_z', 'pose_in_pocket', 'pose_centroid_dist_A', 'pose_glu_anchor', 'pose_n_conserved5', 'pose_n_key8_within_4A', 'is_consensus_pose', 'is_best_raw_vina', 'pose_source']
ecols = [c for c in next(iter(E.values())) if c.startswith('GB_') or c.startswith('PB_')]
meta = ['n_hard_gate_fail', 'warnings', 'natoms_ligand', 'docked_min_heavy_dist', 'docked_mean_neighbors_per_ligand_atom', 'relax_backbone_rmsd', 'relax_ligand_heavy_rmsd', 'relax_ligand_centroid_shift', 'relaxed_min_heavy_dist', 'stage1_E_first', 'stage1_E_last', 'stage2_E_first', 'stage2_E_last']
hdr = ['ligand_id', 'receptor', 'cohort'] + [k for k in keep_ap] + meta + ecols
rows = []
for (l, rc), e in E.items():
    a = AP_.get((l, rc), {})
    rows.append([l, rc, MAN[l]['cohort']] + [a.get(k, '') for k in keep_ap] + [e.get(k, '') for k in meta] + [e.get(k, '') for k in ecols])
rows.sort(key=lambda r: (MAN[r[0]]['cohort'], int(RK_[r[0]]['rank']), RECS.index(r[1])))
with open(f'{OUT}/MMGBSA_master_per_pose.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(hdr); w.writerows(rows)

# ---- per-compound table
L = collections.defaultdict(dict)
for (l, rc), e in E.items(): L[l][rc] = e
pc = []
for l, d in L.items():
    g = {rc: f(d[rc]['GB_delta_TOTAL']) for rc in RECS}
    nh = f(RK_[l]['n_heavy_atoms'])
    pc.append({'ligand_id': l, 'cohort': MAN[l]['cohort'], 'rank_consensus_clean': RK_[l]['rank_consensus_clean'], 'rank_all': RK_[l]['rank'], 'p_cons': RK_[l]['p_cons'], 'tier': RK_[l]['tier'],
               'net_charge': RK_[l]['net_charge_docked_state'], 'n_heavy_atoms': int(nh), 'mw': RK_[l]['mw'],
               **{f'dG_GB_{rc}': g[rc] for rc in RECS}, 'dG_GB_mean4': st.mean(g.values()), 'dG_GB_min4': min(g.values()), 'dG_GB_best_receptor': min(g, key=g.get),
               'dG_GB_mean4_per_heavy_atom': st.mean(g.values()) / nh,
               'n_receptors_in_pocket': sum(1 for rc in RECS if AP_[(l, rc)]['pose_in_pocket'] == 'Yes'),
               'glu315_plip': RK_[l]['glu315_plip'], 'lys299_plip': RK_[l]['lys299_plip'], 'thr406_within_4A': RK_[l]['thr406_within_4A']})
for rc in RECS:
    r = ranks([p[f'dG_GB_{rc}'] for p in pc])
    for p, x in zip(pc, r): p[f'rank_dG_GB_{rc}'] = int(x)
for key in ('dG_GB_mean4', 'dG_GB_mean4_per_heavy_atom', 'dG_GB_min4'):
    r = ranks([p[key] for p in pc])
    for p, x in zip(pc, r): p[f'rank_{key}'] = int(x)
pc.sort(key=lambda p: p['rank_dG_GB_mean4'])
with open(f'{OUT}/MMGBSA_per_compound_summary.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(pc[0])); w.writeheader(); w.writerows(pc)

# ---- report
R = []
P = lambda s='': R.append(s)
P('MM-GBSA analysis of the top-1000 clean compounds + 24 V2 compounds on 4 receptors (single-point, relaxed with pmemd.cuda)')
P('All energies kcal/mol. dG = DELTA TOTAL = complex - receptor - ligand, single trajectory (one relaxed structure), NO entropy term.\n')
P('1. Per-term delta (mean +/- SD over all %d complexes), by receptor' % len(E))
for rc in RECS:
    P(f'  {rc}:')
    for t in ['VDWAALS', 'EEL', '1-4 EEL', 'EGB', 'ESURF', 'G gas', 'G solv', 'TOTAL']:
        k = f'GB_delta_{t}'; v = [f(e[k]) for (l, r), e in E.items() if r == rc]
        P(f'    delta {t:8s} mean {st.mean(v):8.2f}  SD {st.pstdev(v):6.2f}  min {min(v):8.2f}  max {max(v):8.2f}')
P('\n2. Agreement between receptors (Spearman rho of dG_GB over the 1024 compounds)')
for i, a in enumerate(RECS):
    for b in RECS[i + 1:]:
        P(f'  {a} vs {b}: rho {spearman([p[f"dG_GB_{a}"] for p in pc], [p[f"dG_GB_{b}"] for p in pc]):.3f}')
P('\n3. dG_GB vs the docking score of the same pose (Spearman rho; a negative-negative relation gives a positive rho)')
for rc in RECS:
    xs = [(f(E[(l, rc)]['GB_delta_TOTAL']), f(AP_[(l, rc)]['pose_vina_score'])) for l in L]
    P(f'  {rc}: rho {spearman([x[0] for x in xs], [x[1] for x in xs]):.3f}')
P('\n4. Size confound: Spearman rho of dG_GB with heavy-atom count (dG is extensive; a strongly negative rho means large ligands score best because they are large)')
for rc in RECS:
    P(f'  {rc}: rho {spearman([p[f"dG_GB_{rc}"] for p in pc], [p["n_heavy_atoms"] for p in pc]):.3f}')
P(f'  mean over receptors: rho {spearman([p["dG_GB_mean4"] for p in pc], [p["n_heavy_atoms"] for p in pc]):.3f}; per-heavy-atom value: rho {spearman([p["dG_GB_mean4_per_heavy_atom"] for p in pc], [p["n_heavy_atoms"] for p in pc]):.3f}')
P('\n5. Net-charge class (compare dG only within a class; Born self-energy terms differ between charged and neutral ligands)')
for q in sorted({p['net_charge'] for p in pc}):
    v = [p['dG_GB_mean4'] for p in pc if p['net_charge'] == q]
    P(f'  charge {q:>2}: n={len(v):4d} mean dG {st.mean(v):7.2f} SD {st.pstdev(v):5.2f}')
P('\n6. Pose in the allosteric pocket (flag of the ranking table) vs dG_GB, per receptor')
for rc in RECS:
    y = [f(E[(l, rc)]['GB_delta_TOTAL']) for l in L if AP_[(l, rc)]['pose_in_pocket'] == 'Yes']; n_ = [f(E[(l, rc)]['GB_delta_TOTAL']) for l in L if AP_[(l, rc)]['pose_in_pocket'] != 'Yes']
    P(f'  {rc}: in pocket n={len(y)} mean {st.mean(y):.2f} | not in pocket n={len(n_)} mean {st.mean(n_) if n_ else float("nan"):.2f}')
P('\n7. Agreement with the consensus ranking (rank_consensus_clean, cohort A only): Spearman rho')
A_ = [p for p in pc if p['cohort'].startswith('A')]
for key in ('dG_GB_mean4', 'dG_GB_mean4_per_heavy_atom', 'dG_GB_min4'):
    P(f'  {key} vs rank_consensus_clean: rho {spearman([p[key] for p in A_], [float(p["rank_consensus_clean"]) for p in A_]):.3f}   (a positive rho means a better consensus rank goes with a more negative dG)')
for n in (50, 100, 200):
    top_c = {p['ligand_id'] for p in A_ if int(p['rank_consensus_clean']) <= n}
    top_g = {p['ligand_id'] for p in sorted(A_, key=lambda p: p['dG_GB_mean4'])[:n]}
    P(f'  overlap of the {n} best by consensus rank and the {n} best by mean dG_GB: {len(top_c & top_g)}')
P('\n8. Top 15 by mean dG_GB over the four receptors (all %d compounds)' % len(pc))
P('  %-11s %-5s %7s %7s %7s %7s %8s %6s %s' % ('ligand', 'chg', *[f'{rc}' for rc in RECS], 'mean', 'rank_c', 'cohort'))
for p in pc[:15]:
    P('  %-11s %-5s %7.1f %7.1f %7.1f %7.1f %8.1f %6s %s' % (p['ligand_id'], p['net_charge'], *[p[f'dG_GB_{rc}'] for rc in RECS], p['dG_GB_mean4'], p['rank_consensus_clean'] or '-', p['cohort'][:1]))
P('\n9. Cohort B (24 V2 re-docked compounds): mean dG_GB and where they sit among all 1024 mean values')
allm = sorted(p['dG_GB_mean4'] for p in pc)
for p in sorted([p for p in pc if p['cohort'].startswith('B')], key=lambda p: p['dG_GB_mean4'])[:24]:
    P('  %-11s mean dG %7.1f  position %4d of %d' % (p['ligand_id'], p['dG_GB_mean4'], allm.index(p['dG_GB_mean4']) + 1, len(allm)))
open(f'{OUT}/ANALYSIS_REPORT.txt', 'w').write('\n'.join(R) + '\n'); print('\n'.join(R))
