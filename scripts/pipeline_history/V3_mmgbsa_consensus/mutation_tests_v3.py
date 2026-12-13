#!/usr/bin/env python3
"""Deliberate corruptions of the V3 folder and of the build; each must be caught by scripts/verify_v3.py.

usage: python3 -I mutation_tests_v3.py --folder "<V3 folder>" --v2-folder "<V2 folder>" --job5 "<Job 5 folder>" --work "<new folder, must not exist>" [--out report.txt] [--jobs 2] [--keep]

A. Corruptions of the outputs. A copy of the folder is changed, MANIFEST.sha256 of the copy is rewritten (so that the hash check is not what catches it; M23 and M24 are about the
   manifest itself and leave it alone), and verify_v3.py of the copy is run. The unmodified copy (M0) is the control and must pass. M52 to M61 corrupt the viewer
   (filter_viewer.html).
B. Wrong builds (B1 to B7). One rule of the build is changed in a copy of scripts/, the build is run from it into a new folder, and the delivered verify_v3.py is run on the result.
The report lists, for every test, the exit status, the number of failing checks and the first failing checks. Exit status 1 if a corruption is not caught or the control fails.
Takes about 10 minutes with 2 jobs and needs about 1 GB of disk space per job while it runs; the work folder is removed at the end unless --keep is given.
"""
import argparse
import concurrent.futures as cf
import csv
import json
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v3_common as C       # noqa: E402

RUN = [sys.executable, '-I']


# ------------------------------------------------------------------------------------------------ helpers
def copy_folder(src, dst):
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns('__pycache__'))


def write_manifest(folder):
    rels = []
    for root, dirs, files in os.walk(folder):
        dirs[:] = [d for d in dirs if d != '__pycache__']
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), folder).replace(os.sep, '/')
            if rel not in ('MANIFEST.sha256', 'FREEZE.txt'):
                rels.append(rel)
    rels.sort()
    with open(os.path.join(folder, 'MANIFEST.sha256'), 'w', encoding='utf-8', newline='\n') as fh:
        for r in rels:
            fh.write(f'{C.sha256_file(os.path.join(folder, *r.split("/")))}  {r}\n')


def load(d, rel='ranking_consensus.csv'):
    cols, rows = C.read_csv_text(os.path.join(d, rel))
    return cols, rows


def save(d, cols, rows, rel='ranking_consensus.csv'):
    C.write_csv(os.path.join(d, rel), cols, rows)


def row_of_rank(rows, rank):
    return next(r for r in rows if r['rank_consensus_clean_V3'] == str(rank))


def bump(x, delta, nd=None):
    v = float(x) + delta
    return f'{v:.{nd}f}' if nd is not None else repr(v)


def read_text(p):
    with open(p, encoding='utf-8', newline='') as fh:
        return fh.read()


def write_text(p, t):
    with open(p, 'w', encoding='utf-8', newline='') as fh:
        fh.write(t)


def replace_once(t, a, b):
    assert t.count(a) == 1, (t.count(a), a[:80])
    return t.replace(a, b)


# ------------------------------------------------------------------------------------------------ A: corruptions of the outputs (each changes one thing in a copy of the folder)
def m_csv_cell(rank, col, fn):
    def f(d):
        cols, rows = load(d)
        r = row_of_rank(rows, rank)
        r[col] = fn(r[col])
        save(d, cols, rows)
    return f


def m_p_gbsa(d):
    m_csv_cell(5, 'p_gbsa', lambda x: bump(x, 0.001))(d)


def m_swap_rank_cells(d):
    cols, rows = load(d)
    a, b = row_of_rank(rows, 3), row_of_rank(rows, 4)
    a['rank_consensus_clean_V3'], b['rank_consensus_clean_V3'] = b['rank_consensus_clean_V3'], a['rank_consensus_clean_V3']
    save(d, cols, rows)


def m_swap_rows(d):
    cols, rows = load(d)
    rows[9], rows[10] = rows[10], rows[9]
    save(d, cols, rows)


def m_scored_outside_swap(d):
    cols, rows = load(d)
    a, b = row_of_rank(rows, 1500), row_of_rank(rows, 1501)
    a['rank_consensus_clean_V3'], b['rank_consensus_clean_V3'] = b['rank_consensus_clean_V3'], a['rank_consensus_clean_V3']
    save(d, cols, rows)


def m_tier(d):
    m_csv_cell(1, 'tier', lambda x: '2 protonation-flagged')(d)


def m_plan_label(d):
    cols, rows = load(d)
    r = next(r for r in rows if r['plan_cohort_DRAFT'] == 'C')
    r['plan_cohort_DRAFT'] = 'A1'
    save(d, cols, rows)


def m_cohortB_pcons(d):
    cols, rows = load(d)
    r = next(r for r in rows if r['gbsa_status'].startswith('scored ('))
    r['p_cons_V3'] = bump(r['p_cons_V3'], 0.001)
    save(d, cols, rows)


def m_pergpose_z(d):
    cols, rows = load(d, 'mmgbsa/gbsa_per_pose.csv')
    r = next(r for r in rows if r['eligible'] == 'Yes' and r['receptor'] == '4zloA')
    r['z'] = bump(r['z'], 0.01, 4)
    save(d, cols, rows, 'mmgbsa/gbsa_per_pose.csv')


def m_fit(d):
    cols, rows = load(d, 'mmgbsa/gbsa_model_fit.csv')
    r = next(r for r in rows if r['receptor'] == '4zjjA')
    r['per_heavy_atom'] = bump(r['per_heavy_atom'], 0.01, 6)
    save(d, cols, rows, 'mmgbsa/gbsa_model_fit.csv')


def m_cohortB_wouldsit(d):
    cols, rows = load(d, 'V2_vs_V3/cohort_B_24_V2_state.csv')
    rows[0]['would_sit_V3'] = str(int(rows[0]['would_sit_V3']) + 1)
    save(d, cols, rows, 'V2_vs_V3/cohort_B_24_V2_state.csv')


def m_sdf_coord(d):
    p = os.path.join(d, 'ranking_consensus_tier1_clean.sdf')
    lines = read_text(p).split('\n')
    x = float(lines[4][:10])
    lines[4] = f'{x + 0.05:10.4f}' + lines[4][10:]
    write_text(p, '\n'.join(lines))


def m_sdf_field(d):
    p = os.path.join(d, 'ranking_consensus_tier1_clean.sdf')
    t = read_text(p)
    i = t.index('> <p_cons_V3>\n') + len('> <p_cons_V3>\n')
    j = t.index('\n', i)
    t = t[:i] + bump(t[i:j], 0.0001) + t[j:]
    write_text(p, t)


def m_sdf_swap(d):
    p = os.path.join(d, 'ranking_consensus_tier1_clean.sdf')
    parts = read_text(p).split('$$$$\n')
    parts[0], parts[1] = parts[1], parts[0]
    write_text(p, '$$$$\n'.join(parts))


def m_top200_drop(d):
    cols, rows = load(d, 'V2_vs_V3/top200_changes.csv')
    i = next(i for i, r in enumerate(rows) if r['change'].startswith('enters'))
    del rows[i]
    save(d, cols, rows, 'V2_vs_V3/top200_changes.csv')


def m_variants_overview(d):
    cols, rows = load(d, 'sensitivity/variants_overview.csv')
    r = next(r for r in rows if r['id'] == 'G05')
    r['top200_overlap_V3'] = str(int(r['top200_overlap_V3']) + 1)
    save(d, cols, rows, 'sensitivity/variants_overview.csv')


def m_rank_by_variant(d):
    cols, rows = load(d, 'sensitivity/rank_by_variant.csv')
    rows[0]['G07'], rows[1]['G07'] = rows[1]['G07'], rows[0]['G07']
    save(d, cols, rows, 'sensitivity/rank_by_variant.csv')


def m_stats(d):
    p = os.path.join(d, 'stats.json')
    t = read_text(p)
    i = t.index('"overlap"')
    j = t.index('"200": ', i) + len('"200": ')
    k = j
    while t[k].isdigit():
        k += 1
    t = t[:j] + str(int(t[j:k]) + 1) + t[k:]
    write_text(p, t)














def m_input_copy(d):
    p = os.path.join(d, 'inputs', 'job5', sorted(os.listdir(os.path.join(d, 'inputs', 'job5')))[0])
    with open(p, 'ab') as fh:
        fh.write(b' ')


def m_controls(d):
    cols, rows = load(d, 'mmgbsa/controls_six_binders.csv')
    r = next(r for r in rows if r['ligand'] == 'NVS_c3')
    r['S_all_logP3.6'] = bump(r['S_all_logP3.6'], 0.01, 5)
    save(d, cols, rows, 'mmgbsa/controls_six_binders.csv')


def m_plan_pick(d):
    cols, rows = load(d, 'plan_impact/plan_picks_with_V3.csv')
    r = next(r for r in rows if r['V3_rank'] != '')
    r['V3_rank'] = str(int(float(r['V3_rank'])) + 1)
    save(d, cols, rows, 'plan_impact/plan_picks_with_V3.csv')


def m_dictionary(d):
    cols, rows = load(d, 'column_dictionary.csv')
    rows[0]['n_nonempty'] = str(int(rows[0]['n_nonempty']) + 1)
    save(d, cols, rows, 'column_dictionary.csv')


def m_add_file(d):
    write_text(os.path.join(d, 'notes.txt'), 'added after the manifest was written\n')


def m_edit_no_manifest(d):
    p = os.path.join(d, 'column_dictionary.csv')
    with open(p, 'ab') as fh:
        fh.write(b'\n')


def m_csv_cell_where(rel, pred, col, fn):
    """change one cell of the first row of a table that satisfies pred"""
    def f(d):
        cols, rows = load(d, rel)
        r = next(r for r in rows if pred(r))
        r[col] = fn(r[col])
        save(d, cols, rows, rel)
    return f


def m_unscored_filled(d):
    cols, rows = load(d)
    r = row_of_rank(rows, 1500)
    assert r['gbsa_status'] == 'not scored'
    r['gbsa_score'] = '0.5'
    save(d, cols, rows)


def m_sdf_line3(d):
    p = os.path.join(d, 'ranking_consensus_tier1_clean.sdf')
    t = read_text(p)
    assert t.count('\nconsensus rank V3 1 1 pose') == 1
    write_text(p, t.replace('\nconsensus rank V3 1 1 pose', '\nconsensus rank V3 2 1 pose', 1))


def m_flip_pocket(d):
    cols, rows = load(d)
    r = row_of_rank(rows, 30)
    r['gbsa_pocket_4zjiA'] = 'No' if r['gbsa_pocket_4zjiA'] == 'Yes' else 'Yes'
    save(d, cols, rows)


def m_source_bytes(d):
    p = os.path.join(d, 'inputs', 'SOURCE_FILES_SHA256.txt')
    t = read_text(p)
    assert t.count('4001220 bytes') == 1
    write_text(p, t.replace('4001220 bytes', '4001221 bytes'))


def m_transform(d):
    with open(os.path.join(d, 'receptor_to_4zloA_transform.json'), 'ab') as fh:
        fh.write(b' ')


def m_delete_cohortB(d):
    os.remove(os.path.join(d, 'V2_vs_V3', 'cohort_B_24_V2_state.csv'))


def toggle(x, a, b):
    return b if x == a else a


VIEWER = 'filter_viewer.html'
VIEWER_TEMPLATE = os.path.join('scripts', 'viewer_template_v3.html')


def viewer_block(t):
    """(the data of the page, start and end of its JSON text)"""
    key = 'const DATA = '
    i0 = t.index(key) + len(key)
    data, j0 = json.JSONDecoder().raw_decode(t, i0)
    return data, i0, j0


def viewer_dump(data):
    return json.dumps(data, separators=(',', ':'), ensure_ascii=True, allow_nan=False).replace('</', '<\\/')


def m_viewer_data(fn):
    """change the data inside the page; fn(data) edits it"""
    def f(d):
        p = os.path.join(d, VIEWER)
        t = read_text(p)
        data, i0, j0 = viewer_block(t)
        assert viewer_dump(data) == t[i0:j0]
        fn(data)
        write_text(p, t[:i0] + viewer_dump(data) + t[j0:])
    return f


def m_both(a, b, in_page=True, in_template=True):
    """the same text replacement in the page and in the template (so that the two stay identical outside the data)"""
    def f(d):
        for use, rel in ((in_page, VIEWER), (in_template, VIEWER_TEMPLATE)):
            if use:
                p = os.path.join(d, rel)
                write_text(p, replace_once(read_text(p), a, b))
    return f


def _datum(data):
    k = data['cols'].index('p_cons_V3')
    data['rows'][0][k] = round(data['rows'][0][k] + 0.001, 12)


def _meta(data):
    data['meta']['k3'] += 1


def _as_text(data):
    k = data['cols'].index('p_cons_V3')
    data['rows'][0][k] = repr(data['rows'][0][k])


def _flag_text(data):
    k = data['cols'].index('pains')
    r = next(r for r in data['rows'] if r[k] is not None)
    r[k] = 'Yes' if r[k] == 1 else 'No'


def m_delete_viewer(d):
    os.remove(os.path.join(d, VIEWER))




OUTPUT_TESTS = [
    ('M1', 'p_gbsa of one scored compound changed by 0.001 (CSV)', m_p_gbsa, True),
    ('M2', 'two compounds exchange their V3 ranks (CSV cells)', m_swap_rank_cells, True),
    ('M3', 'two table rows (positions 10 and 11) exchanged (CSV)', m_swap_rows, True),
    ('M4', 'a V2 column (p_dock) of one compound changed by 0.0001 (CSV)', m_csv_cell(7, 'p_dock', lambda x: bump(x, 0.0001, 12)), True),
    ('M5', 'a Job 5 energy (gbsa_dG_4zjiA) of one compound changed by 0.1 kcal/mol (CSV)', m_csv_cell(20, 'gbsa_dG_4zjiA', lambda x: bump(x, 0.1, 3)), True),
    ('M6', 'a per-receptor z of one complex changed by 0.01 (mmgbsa/gbsa_per_pose.csv)', m_pergpose_z, True),
    ('M7', 'a fit coefficient changed by 0.01 (mmgbsa/gbsa_model_fit.csv)', m_fit, True),
    ('M8', 'would_sit_V3 of one re-docked compound changed by one (V2_vs_V3/cohort_B_24_V2_state.csv)', m_cohortB_wouldsit, True),
    ('M9', 'one atom coordinate moved by 0.05 A (SDF)', m_sdf_coord, True),
    ('M10', 'a data field of one structure differs from the CSV (SDF, p_cons_V3)', m_sdf_field, True),
    ('M11', 'one compound deleted from V2_vs_V3/top200_changes.csv', m_top200_drop, True),
    ('M12', 'one overlap of sensitivity/variants_overview.csv changed by one', m_variants_overview, True),
    ('M13', 'two ranks of one variant exchanged in sensitivity/rank_by_variant.csv', m_rank_by_variant, True),
    ('M14', 'an overlap figure of stats.json changed by one', m_stats, True),
    ('M16', 'one byte appended to a copy of a Job 5 file in inputs/job5/', m_input_copy, True),
    ('M17', 'a score of mmgbsa/controls_six_binders.csv (known binder) changed by 0.01', m_controls, True),
    ('M18', 'a V3 rank in plan_impact/plan_picks_with_V3.csv changed by one', m_plan_pick, True),
    ('M19', 'n_gbsa_variants_top200 of one compound changed by one (CSV)', m_csv_cell(5, 'n_gbsa_variants_top200', lambda x: str(int(x) - 1)), True),
    ('M20', 'weakest_axis_V3 of one compound changed (CSV)', m_csv_cell(5, 'weakest_axis_V3', lambda x: 'docking+mmgbsa'), True),
    ('M21', 'the tier of the best compound changed (CSV)', m_tier, True),
    ('M22', 'a count of column_dictionary.csv changed by one', m_dictionary, True),
    ('M23', 'a file added to the folder and not listed in the manifest', m_add_file, False),
    ('M24', 'a file changed without rewriting the manifest', m_edit_no_manifest, False),
    ('M28', 'two tier-1 compounds outside the scored set exchange their ranks (CSV cells)', m_scored_outside_swap, True),
    ('M29', 'two structures swapped in the SDF', m_sdf_swap, True),
    ('M30', 'p_cons_V3 of one re-docked compound changed by 0.001 (CSV)', m_cohortB_pcons, True),
    ('M31', 'gbsa_score of the second compound changed in sign (CSV)', m_csv_cell(2, 'gbsa_score', lambda x: str(-float(x))), True),
    ('M32', 'a plan cohort label changed (CSV)', m_plan_label, True),
    ('M33', 'an MM-GBSA column (gbsa_score) filled for a compound that was not scored (CSV)', m_unscored_filled, True),
    ('M34', 'line 3 of the first structure names a wrong V3 rank (SDF)', m_sdf_line3, True),
    ('M35', 'a pocket flag (gbsa_pocket_4zjiA) of one scored compound flipped (CSV)', m_flip_pocket, True),
    ('M36', 'a byte count in inputs/SOURCE_FILES_SHA256.txt changed by one', m_source_bytes, True),
    ('M37', 'the eligibility of one complex flipped in mmgbsa/gbsa_per_pose.csv', m_csv_cell_where('mmgbsa/gbsa_per_pose.csv', lambda r: r['eligible'] == 'Yes', 'eligible', lambda x: 'No'), True),
    ('M38', 'the random-axis mean of the top 200 changed by 0.5 (sensitivity/null_random_axis.csv)', m_csv_cell_where('sensitivity/null_random_axis.csv', lambda r: r['top_n'] == '200', 'random_axis_mean', lambda x: bump(x, 0.5, 2)), True),
    ('M39', 'a split-half Spearman changed by 0.01 (sensitivity/receptor_halves.csv)', m_csv_cell_where('sensitivity/receptor_halves.csv', lambda r: True, 'spearman', lambda x: bump(x, 0.01, 4)), True),
    ('M40', 'an energy of a known binder (dG_4zloA of NVS_c3) changed by 0.01 (mmgbsa/controls_six_binders.csv)', m_csv_cell_where('mmgbsa/controls_six_binders.csv', lambda r: r['ligand'] == 'NVS_c3', 'dG_4zloA', lambda x: bump(x, 0.01, 5)), True),
    ('M41', 'the assay verdict of one compound changed (V2_vs_V3/scored_1000_V2_and_V3.csv)', m_csv_cell_where('V2_vs_V3/scored_1000_V2_and_V3.csv', lambda r: r['V3_rank'] == '5', 'adpglo_verdict', lambda x: toggle(x, 'CLEAN', 'CAUTION')), True),
    ('M42', 'the MM-GBSA support of one pick changed (plan_impact/plan_picks_with_V3.csv)', m_csv_cell_where('plan_impact/plan_picks_with_V3.csv', lambda r: r['gbsa_support'] == 'upper third', 'gbsa_support', lambda x: 'lower third'), True),
    ('M43', 'the plan label of the V3 number 1 changed (plan_impact/V3_top100_and_plan.csv)', m_csv_cell_where('plan_impact/V3_top100_and_plan.csv', lambda r: r['V3_rank'] == '1', 'in_DRAFT_plan', lambda x: 'no'), True),
    ('M44', 'the mean energy of one re-docked compound changed by 0.5 (V2_vs_V3/cohort_B_24_V2_state.csv)', m_csv_cell_where('V2_vs_V3/cohort_B_24_V2_state.csv', lambda r: True, 'gbsa_dG_mean4', lambda x: bump(x, 0.5, 3)), True),
    ('M45', 'one byte appended to receptor_to_4zloA_transform.json (a V2 file carried unchanged)', m_transform, True),
    ('M46', 'the number of poses fitted changed by one (mmgbsa/gbsa_model_fit.csv)', m_csv_cell_where('mmgbsa/gbsa_model_fit.csv', lambda r: r['receptor'] == '4zloA', 'poses_fitted', lambda x: str(int(x) + 1)), True),
    ('M47', 'a fitted energy changed by 0.001 (mmgbsa/gbsa_per_pose.csv)', m_csv_cell_where('mmgbsa/gbsa_per_pose.csv', lambda r: r['eligible'] == 'Yes', 'fitted_dG', lambda x: bump(x, 0.001, 4)), True),
    ('M48', 'a "change" label flipped (V2_vs_V3/top200_changes.csv)', m_csv_cell_where('V2_vs_V3/top200_changes.csv', lambda r: r['change'].startswith('leaves'), 'change', lambda x: 'enters the top 200'), True),
    ('M49', 'the meaning of a V2 column altered (column_dictionary.csv, n_heavy_atoms)', m_csv_cell_where('column_dictionary.csv', lambda r: r['column'] == 'n_heavy_atoms', 'meaning', lambda x: 'Number of atoms.'), True),
    ('M50', 'V3_n_variants_top200 of one compound changed by one (sensitivity/rank_by_variant.csv)', m_csv_cell_where('sensitivity/rank_by_variant.csv', lambda r: True, 'V3_n_variants_top200', lambda x: str(int(x) - 1)), True),
    ('M51', 'a required file deleted (V2_vs_V3/cohort_B_24_V2_state.csv)', m_delete_cohortB, True),
    ('M52', 'one number inside the viewer changed (p_cons_V3 of the first row, +0.001; filter_viewer.html)', m_viewer_data(_datum), True),
    ('M53', 'the program of the viewer edited (a ">=" filter compares with ">"), the template left as it was', m_both("if(op==='ge'&&!(x>=v)) return false;", "if(op==='ge'&&!(x>v)) return false;", in_template=False), True),
    ('M54', 'filter_viewer.html deleted', m_delete_viewer, True),
    ('M55', 'an external style sheet linked in the viewer and its template (identical edit in both)', m_both('<title>PAK1 consensus ranking, V3 MM-GBSA</title>', '<title>PAK1 consensus ranking, V3 MM-GBSA</title><link rel="stylesheet" href="https://fonts.example.org/f.css">'), True),
    ('M56', 'the number of rankings shown in the header of the viewer changed by one (data block)', m_viewer_data(_meta), True),
    ('M57', 'the viewer and its template name a column that the table does not have (identical edit in both)', m_both("'smiles_docked_state']", "'smiles_docked_stateX']"), True),
    ('M58', 'the status banner removed from the viewer and its template (identical edit in both)', m_both('Exploratory. The MM-GBSA family has not been validated: ', ''), True),
    ('M60', 'a number held as text inside the viewer (p_cons_V3 of the first row)', m_viewer_data(_as_text), True),
    ('M61', 'a Yes/No value held as text inside the viewer (the "pains" flag of one compound)', m_viewer_data(_flag_text), True),
]

# ------------------------------------------------------------------------------------------------ B, C: wrong generators and wrong builds
BUILD_BUGS = [
    ('B1', 'build bug: the pocket flag is ignored (every pose is eligible)', 'gbsa_core.py', "    P['eligible'] = (P.pose_in_pocket == 'Yes') if spec['pocket'] == 'in_pocket' else True",
     "    P['eligible'] = True"),
    ('B2', 'build bug: the sign of S is reversed', 'gbsa_core.py', "            s = -np.nanmean(A, axis=1)", "            s = np.nanmean(A, axis=1)"),
    ('B3', 'build bug: the percentile is taken over all charges, not inside the charge class', 'gbsa_core.py', "    classes = sorted(out.charge.unique()) if spec['class_rank'] else [None]", "    classes = [None]"),
    ('B4', 'build bug: C = 0.5 instead of the lowest p_cons of the scored set', 'gbsa_core.py', "(c + (1 - c) * out.p_within).where(out.S.notna(), c).round(12)",
     "(0.5 + 0.5 * out.p_within).where(out.S.notna(), 0.5).round(12)"),
    ('B5', 'build bug: one eligible receptor is enough (instead of two)', 'gbsa_core.py', "PRIMARY = dict(igb=2, pocket='in_pocket', min_receptors=2,", "PRIMARY = dict(igb=2, pocket='in_pocket', min_receptors=1,"),
    ('B6', 'build bug: the four percentiles are averaged instead of taking their minimum', 'gbsa_core.py', "               scale='map_c', combine='min')", "               scale='map_c', combine='mean')"),
    ('B7', 'build bug: z uses the sample SD (n - 1) instead of the population SD', 'gbsa_core.py', "            sd = e.std()\n", "            sd = e.std(ddof=1)\n"),
]


def run_verify(scripts, folder, v2, j5, extra=()):
    r = subprocess.run(RUN + [os.path.join(scripts, 'verify_v3.py'), '--folder', folder, '--v2-folder', v2, '--job5', j5, *extra], capture_output=True, text=True)
    fails = [ln[6:].split('   [')[0].strip() for ln in r.stdout.splitlines() if ln.startswith('FAIL')]
    note = ''
    if r.returncode and not fails:
        err = [ln for ln in r.stderr.splitlines() if ln.strip()]
        note = 'verifier aborted: ' + (err[-1] if err else 'no output')
    return r.returncode, fails, note


def verdict(code, fails, note, is_control=False):
    if is_control:
        return ('passes (control)' if code == 0 else 'CONTROL FAILS'), code == 0
    if code == 0:
        return 'NOT CAUGHT', False
    return ('caught' if fails else 'caught, verifier aborted'), True


def first_fails(fails, note):
    if not fails:
        return note or '(none)'
    return '; '.join(f[:70] for f in fails[:2])


def one_test(spec, a):
    tid, desc, kind = spec[0], spec[1], spec[-1]
    work = os.path.join(a.work, tid)
    os.makedirs(work)
    scripts = os.path.join(a.folder, 'scripts')
    try:
        if kind == 'out':
            d = os.path.join(work, 'folder')
            copy_folder(a.folder, d)
            fn, rewrite = spec[2], spec[3]
            if fn is not None:
                fn(d)
            if rewrite:
                write_manifest(d)
            code, fails, note = run_verify(scripts, d, a.v2_folder, a.job5)
        else:                                                    # wrong build
            s2 = os.path.join(work, 'scripts')
            copy_folder(scripts, s2)
            p = os.path.join(s2, spec[2])
            write_text(p, replace_once(read_text(p), spec[3], spec[4]))
            d = os.path.join(work, 'out')
            r = subprocess.run(RUN + [os.path.join(s2, 'build_v3.py'), '--v2-folder', a.v2_folder, '--job5', a.job5, '--out', d], capture_output=True, text=True)
            if r.returncode:
                return tid, desc, 1, [], 'the changed build did not run: ' + r.stderr.strip().splitlines()[-1], False
            write_manifest(d)
            code, fails, note = run_verify(scripts, d, a.v2_folder, a.job5)
    finally:
        if not a.keep:
            shutil.rmtree(work, ignore_errors=True)
    return tid, desc, code, fails, note, True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--folder', required=True)
    ap.add_argument('--v2-folder', required=True)
    ap.add_argument('--job5', required=True)
    ap.add_argument('--work', required=True)
    ap.add_argument('--out')
    ap.add_argument('--jobs', type=int, default=2)
    ap.add_argument('--keep', action='store_true')
    a = ap.parse_args()
    assert not os.path.exists(a.work), 'refusing to use an existing work folder: ' + a.work
    os.makedirs(a.work)
    specs = [('M0', 'control: unmodified copy (must pass)', None, True, 'out')]
    specs += [(t, d, f, w, 'out') for t, d, f, w in OUTPUT_TESTS]
    specs += [(t, d, f, x, y, 'build_bug') for t, d, f, x, y in BUILD_BUGS]
    results = {}
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(one_test, s, a): s[0] for s in specs}
        for fu in cf.as_completed(futs):
            res = fu.result()
            results[res[0]] = res
            print(res[0], 'done', flush=True)
    lines = []
    all_ok = True
    w_id = 4
    for s in specs:
        tid, desc, code, fails, note, ran = results[s[0]]
        v, ok = verdict(code, fails, note, is_control=(tid == 'M0')) if ran else ('DID NOT RUN', False)
        all_ok &= ok
        lines.append((tid, desc, str(code), str(len(fails)), v, first_fails(fails, note)))
    wd = max(len(x[1]) for x in lines)
    head = f'{"id":<{w_id}} {"corruption":<{wd}} exit FAILs  {"verdict":<24} first failing checks'
    out = [
        '# scripts/mutation_tests_v3.py: each test changes one thing in a copy of this folder (A), or in a copy of the build (B), then scripts/verify_v3.py is run.',
        '# A: the manifest of the copy is rewritten after the change (except M23 and M24, which are about the manifest), so the hash check is not what catches it. M0 is the unmodified copy.',
        '# B: the changed build is run into a new folder; the delivered verifier is run on the result. First failing checks = the first two checks that failed. A damaged input can make a check raise an exception: the verifier then records a FAILED check that says so (and goes on), or stops with a final failed check Z0.',
        '# The copy used here holds the four report files of checks/ as empty placeholders (they are written after this run).',
        head]
    for tid, desc, code, nf, v, ff in lines:
        out.append(f'{tid:<{w_id}} {desc:<{wd}} {code:>4} {nf:>5}  {v:<24} {ff}')
    out.append('')
    out.append('ALL CORRUPTIONS CAUGHT AND THE CONTROL PASSES' if all_ok else 'NOT ALL CORRUPTIONS WERE CAUGHT, OR THE CONTROL FAILED')
    text = '\n'.join(out) + '\n'
    print(text)
    if a.out:
        with open(a.out, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(text)
    if not a.keep:
        shutil.rmtree(a.work, ignore_errors=True)
    sys.exit(0 if all_ok else 1)


if __name__ == '__main__':
    main()
