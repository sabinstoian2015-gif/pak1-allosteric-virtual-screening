#!/usr/bin/env python3
"""Does the checker actually catch errors? Corrupt copies of the built files in 14 different ways (V2 build: 19, five of them about the 24 re-docked compounds) and run check_consensus_outputs.py on each copy.

usage
  python3 -I -B mutation_tests.py --built FOLDER_WITH_THE_BUILT_FILES --work NEW_TEMP_FOLDER  <the same input arguments as check_consensus_outputs.py>
      (--out is replaced by each corrupted copy; --work must not exist; it is left in place so that the copies can be inspected)

FOLDER_WITH_THE_BUILT_FILES holds ranking_consensus.csv, the two SDF files and column_dictionary.csv.
V2 build: also pass --reference-final-properties (the 11-Oct FINAL_properties.csv), --changed-ids (the 24 re-docked compounds) and --stale-folder (the 11-Oct delivery folder, whose SDF records are the "stale" ones);
with them the corruptions M15-M19 (a V2 update that was only half applied) are run as well. The unmodified copy (control) must pass; every corrupted copy must fail at
least one check (exit status 1). Exit status 0 only if the control passes and all corruptions are caught.
"""
import argparse, os, re, shutil, subprocess, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument('--built', required=True)
ap.add_argument('--work', required=True)
for k in ('final-properties', 'assay-flags', 'ensemble-csv', 'protonation-flags', 'plip', 'poses-dir', 'raw-crystal-dir', 'anchor', 'pairs', 'ligands-agree',
          'inputs', 'stability', 'rank-by-variant', 'plan'):
    ap.add_argument('--' + k, required=True)
ap.add_argument('--master', default=None)
ap.add_argument('--old-best-score-csv', default=None)
ap.add_argument('--reference-final-properties', default=None)
ap.add_argument('--changed-ids', default=None)
ap.add_argument('--stale-folder', default=None)
a = ap.parse_args()
V2MODE = bool(a.reference_final_properties and a.changed_ids and a.stale_folder)
CHG = sorted(open(a.changed_ids).read().split()) if V2MODE else []
REF = pd.read_csv(a.reference_final_properties, dtype=str, keep_default_na=False).set_index('ligand_id') if V2MODE else None
if os.path.exists(a.work):
    sys.exit(f'{a.work} exists; give a new folder')
os.makedirs(a.work)

FILES = ['ranking_consensus.csv', 'ranking_consensus_tier1_clean.sdf', 'ranking_consensus_tier2_tier3.sdf', 'column_dictionary.csv', 'receptor_to_4zloA_transform.json']
SDF1, SDF2 = FILES[1], FILES[2]


def load():
    d = {f: open(f'{a.built}/{f}', newline='').read() for f in FILES if f.endswith('.sdf')}
    d['csv'] = pd.read_csv(f'{a.built}/ranking_consensus.csv', dtype=str, keep_default_na=False)
    d['dict'] = open(f'{a.built}/column_dictionary.csv', newline='').read()
    return d


def sdf_records(txt):
    recs = txt.split('$$$$\n')
    assert recs[-1] == ''
    return recs[:-1]


def sdf_join(recs):
    return '$$$$\n'.join(recs) + '$$$$\n'


# ------------------------------------------------------------------------------------------------ the corruptions (each takes and returns the dict from load())
def m_control(d):
    return d


def m_swap_ranks(d):                         # two compounds exchange their headline ranks
    c = d['csv']; i, j = 9, 10
    c.loc[[i, j], 'rank_consensus_clean'] = c.loc[[j, i], 'rank_consensus_clean'].values
    return d


def m_sdf_coord(d):                          # one atom of one structure moved by 0.05 A
    recs = sdf_records(d[SDF1]); L = recs[0].split('\n'); k = 4 + 4
    x = float(L[k][0:10]) + 0.05
    L[k] = f'{x:10.4f}' + L[k][10:]; recs[0] = '\n'.join(L); d[SDF1] = sdf_join(recs)
    return d


def m_flag_flip(d):                          # an alert flag turned over in the CSV
    c = d['csv']; i = c.index[c.aggregator_risk == 'Yes'][0]
    c.at[i, 'aggregator_risk'] = 'No'
    return d


def m_z_value(d):                            # a Z-score changed in the 3rd decimal
    c = d['csv']; c.at[0, 'z_4zjiD'] = f'{float(c.at[0, "z_4zjiD"]) + 0.001:.5f}'
    return d


def m_vina_value(d):                         # a Vina score changed by 0.01 kcal/mol
    c = d['csv']; c.at[5, 'vina_4zjiA'] = f'{float(c.at[5, "vina_4zjiA"]) + 0.01:.3f}'
    return d


def m_drop_row(d):                           # a compound missing from the CSV
    d['csv'] = d['csv'].drop(index=100).reset_index(drop=True)
    return d


def m_pcons(d):                              # the score of one compound changed in the 4th decimal
    c = d['csv']; c.at[20, 'p_cons'] = f'{float(c.at[20, "p_cons"]) + 0.0001:.12f}'
    return d


def m_plan(d):                               # a plan cohort label changed
    c = d['csv']; i = c.index[c.plan_cohort_DRAFT == 'C'][0]; c.at[i, 'plan_cohort_DRAFT'] = 'B'
    return d


def m_bond(d):                               # a bond order changed in one structure
    recs = sdf_records(d[SDF1]); L = recs[2].split('\n'); na = int(L[3][0:3]); k = 4 + na
    o = int(L[k][6:9]); L[k] = L[k][:6] + f'{2 if o == 1 else 1:3d}' + L[k][9:]; recs[2] = '\n'.join(L); d[SDF1] = sdf_join(recs)
    return d


def m_element(d):                            # an atom of one structure given another element
    recs = sdf_records(d[SDF1]); L = recs[1].split('\n'); k = 4 + 2
    L[k] = L[k][:31] + ('N  ' if L[k][31:34].strip() != 'N' else 'O  ') + L[k][34:]; recs[1] = '\n'.join(L); d[SDF1] = sdf_join(recs)
    return d


def m_sdf_field(d):                          # one data field of one structure differs from the CSV
    recs = sdf_records(d[SDF1]); r = recs[5]
    assert '> <rank_band>\n' in r
    recs[5] = re.sub(r'(> <rank_band>\n)[^\n]*', r'\1F 2501+', r, count=1); d[SDF1] = sdf_join(recs)
    return d


def m_sdf_order(d):                          # two structures swapped in the SDF
    recs = sdf_records(d[SDF1]); recs[0], recs[1] = recs[1], recs[0]; d[SDF1] = sdf_join(recs)
    return d


def m_smiles(d):                             # a SMILES string altered
    c = d['csv']; c.at[3, 'smiles_docked_state'] = c.at[3, 'smiles_docked_state'] + 'C'
    return d


def m_stability(d):                          # a stability count off by one
    c = d['csv']; i = c.index[c.n_variants_top200 != ''][7]; c.at[i, 'n_variants_top200'] = str(int(c.at[i, 'n_variants_top200']) + 1)
    return d


def m_v2_stale_vina(d):                      # a re-docked compound still shows its 11-Oct Vina score in one receptor
    c = d['csv']; l = CHG[3]; i = c.index[c.ligand_id == l][0]
    assert f'{float(c.at[i, "vina_4zjiA"]):.3f}' != REF.at[l, 'vina_4zjiA']
    c.at[i, 'vina_4zjiA'] = REF.at[l, 'vina_4zjiA']
    return d


def m_v2_stale_state(d):                     # a re-docked compound shows its 11-Oct protonation state (SMILES and charge) in the CSV
    c = d['csv']; l = CHG[5]; i = c.index[c.ligand_id == l][0]
    c.at[i, 'smiles_docked_state'] = REF.at[l, 'final_smiles_protonation_state']; c.at[i, 'net_charge_docked_state'] = str(int(float(REF.at[l, 'net_charge'])))
    return d


def m_v2_text_missing(d):                    # the V2 note of one re-docked compound is missing
    c = d['csv']; i = c.index[c.ligand_id == CHG[8]][0]; c.at[i, 'protonation_v2_update'] = ''
    return d


def m_v2_text_extra(d):                      # a compound that was not re-docked carries a V2 note
    c = d['csv']; i = c.index[(c.protonation_v2_update == '') & (c.tier.str[0] == '2')][0]
    c.at[i, 'protonation_v2_update'] = c.at[c.index[c.ligand_id == CHG[0]][0], 'protonation_v2_update']
    return d


def m_v2_stale_sdf(d):                       # CSV updated but the SDF record of one re-docked compound is still the 11-Oct one
    l = CHG[10]
    old = [r for r in sdf_records(open(f'{a.stale_folder}/{SDF2}', newline='').read()) if r.split('\n')[0] == l]
    assert len(old) == 1
    recs = sdf_records(d[SDF2]); k = [r.split('\n')[0] for r in recs].index(l)
    assert recs[k] != old[0]
    recs[k] = old[0]; d[SDF2] = sdf_join(recs)
    return d


MUTS = [('M0', 'control: unmodified copy (must pass)', m_control),
        ('M1', 'two compounds exchange their headline ranks (CSV)', m_swap_ranks),
        ('M2', 'one atom coordinate moved by 0.05 A (SDF)', m_sdf_coord),
        ('M3', 'an alert flag (aggregator_risk Yes -> No) changed in the CSV only', m_flag_flip),
        ('M4', 'a Z-score changed by 0.001 (CSV)', m_z_value),
        ('M5', 'a Vina score changed by 0.01 kcal/mol (CSV)', m_vina_value),
        ('M6', 'one compound row deleted (CSV)', m_drop_row),
        ('M7', 'p_cons of one compound changed by 0.0001 (CSV)', m_pcons),
        ('M8', 'a plan cohort label changed (CSV)', m_plan),
        ('M9', 'a bond order changed in one structure (SDF)', m_bond),
        ('M10', 'an element symbol changed in one structure (SDF)', m_element),
        ('M11', 'a data field of one structure differs from the CSV (SDF)', m_sdf_field),
        ('M12', 'two structures swapped in the SDF', m_sdf_order),
        ('M13', 'a SMILES string altered (CSV)', m_smiles),
        ('M14', 'a stability count changed by one (CSV)', m_stability)]
if V2MODE:
    MUTS += [('M15', 'V2: a re-docked compound keeps its 11-Oct Vina score in one receptor (CSV)', m_v2_stale_vina),
             ('M16', 'V2: a re-docked compound keeps its 11-Oct protonation state, SMILES and charge (CSV)', m_v2_stale_state),
             ('M17', 'V2: the V2 note (protonation_v2_update) of one re-docked compound is missing (CSV)', m_v2_text_missing),
             ('M18', 'V2: a compound that was not re-docked carries a V2 note (CSV)', m_v2_text_extra),
             ('M19', 'V2: the SDF record of one re-docked compound is still the 11-Oct record (CSV updated, SDF not)', m_v2_stale_sdf)]

passed_all = True
print(f'{"id":4s} {"corruption":72s} {"exit":>4s} {"FAILs":>5s}  {"verdict":22s}first failing checks')
for mid, desc, fn in MUTS:
    d = fn(load())
    mdir = f'{a.work}/{mid}'
    os.makedirs(mdir)
    d['csv'].to_csv(f'{mdir}/ranking_consensus.csv', index=False, lineterminator='\n')
    open(f'{mdir}/{SDF1}', 'w', newline='').write(d[SDF1])
    open(f'{mdir}/{SDF2}', 'w', newline='').write(d[SDF2])
    open(f'{mdir}/column_dictionary.csv', 'w', newline='').write(d['dict'])
    shutil.copy(f'{a.built}/receptor_to_4zloA_transform.json', f'{mdir}/receptor_to_4zloA_transform.json')
    cmd = [sys.executable, '-I', '-B', f'{HERE}/check_consensus_outputs.py', '--out', mdir]
    for k in ('final-properties', 'assay-flags', 'ensemble-csv', 'protonation-flags', 'plip', 'poses-dir', 'raw-crystal-dir', 'anchor', 'pairs', 'ligands-agree',
              'inputs', 'stability', 'rank-by-variant', 'plan'):
        cmd += ['--' + k, getattr(a, k.replace('-', '_'))]
    if a.master:
        cmd += ['--master', a.master]
    if a.old_best_score_csv:
        cmd += ['--old-best-score-csv', a.old_best_score_csv]
    if V2MODE:
        cmd += ['--reference-final-properties', a.reference_final_properties, '--changed-ids', a.changed_ids]
    p = subprocess.run(cmd, capture_output=True, text=True)
    fails = [l[7:].strip() for l in p.stdout.splitlines() if l.startswith('[FAIL]')]
    passed = 'ALL CHECKS PASSED' in p.stdout and p.returncode == 0
    failed = 'SOME CHECKS FAILED' in p.stdout and p.returncode == 1 and len(fails) >= 1
    aborted = not passed and not failed and p.returncode != 0 and len(fails) >= 1      # FAIL lines were printed, then the checker stopped on the corrupted file (traceback)
    crashed = not passed and not failed and not aborted       # the checker died without reporting any failed check: not a detection
    if mid == 'M0':
        ok = passed
        verdict = 'passes (control)' if ok else 'CONTROL FAILED'
    else:
        ok = failed or aborted
        verdict = 'caught' if failed else ('caught, then aborted' if aborted else ('CRASHED, not accepted' if crashed else 'MISSED'))
    passed_all &= ok
    short = '; '.join(f[:80] for f in fails[:2]) if fails else ('(none)' if mid == 'M0' else (p.stderr.strip().splitlines()[-1][:100] if (crashed or aborted) and p.stderr.strip() else '(none)'))
    print(f'{mid:4s} {desc:72s} {p.returncode:4d} {len(fails):5d}  {verdict:22s}{short}', flush=True)
print('\nALL CORRUPTIONS CAUGHT AND THE CONTROL PASSES' if passed_all else '\nSOMETHING WAS MISSED (or the control failed)')
sys.exit(0 if passed_all else 1)
