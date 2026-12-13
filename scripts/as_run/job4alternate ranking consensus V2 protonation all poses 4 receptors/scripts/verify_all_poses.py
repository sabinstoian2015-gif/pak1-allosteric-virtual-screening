#!/usr/bin/env python3
"""Re-checks the all-poses folder from its files (does not use the builder's memory).

usage
  python3 -I verify_all_poses.py --folder NEW_FOLDER --v2-folder 'job4alternate ranking consensus V2 protonation' --tar vina_poses.tar.gz \
      --poses-v1 DIR/full_out --poses-v2 DIR/redock24/v2/dock
Checks
  1  record counts, order (the order of ranking_consensus.csv, receptors 4zloA, 4zjiA, 4zjiD, 4zjjA), 4 records per compound
  2  every SDF record parses (counts line, atom and bond blocks, M CHG, M END); coordinates are finite
  3  every SDF field equals the CSV value, and the CSV equals the V2 table for the columns it copies
  4  the record of the consensus pose equals the record of ranking_consensus_tier*.sdf (atom and bond blocks, character for character)
  5  formula, bond count and charge of every record equal those of the docked-state SMILES
  6  coordinates are a rigid copy of the pose file: sorted pairwise distances equal those of the heavy atoms of the pdbqt (<= 1e-3 A)
  7  pose files used = the members of vina_poses.tar.gz (sha256) or, for the 24, the V2 files listed in V2_POSE_FILES_SHA256.txt
  8  the four poses of a compound sit in one frame: for pairs of poses that are both in the pocket, centroid separation <= d_cent_a + d_cent_b + 2.0 A
"""
import argparse, csv, hashlib, json, os, sys, tarfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import minismiles as ms
import molgraph as mg

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
LOG = []


def say(s=''):
    print(s, flush=True)
    LOG.append(s)


def parse_sdf(path):
    txt = open(path, newline='').read()
    assert '\r' not in txt
    parts = txt.split('$$$$\n')
    assert parts[-1] == '', 'file must end with $$$$'
    recs = []
    for ch in parts[:-1]:
        L = ch.split('\n')
        n, m = int(L[3][0:3]), int(L[3][3:6])
        assert L[3].endswith('V2000')
        atoms = L[4:4 + n]
        bonds = L[4 + n:4 + n + m]
        k = 4 + n + m
        chg = {}
        while L[k].startswith('M  CHG'):
            cnt = int(L[k][6:9])
            toks = L[k][9:].split()
            assert len(toks) == 2 * cnt
            for a_, q_ in zip(toks[0::2], toks[1::2]):
                chg[int(a_)] = int(q_)
            k += 1
        assert L[k] == 'M  END', (L[0], L[k])
        end = k
        props = {}
        i = end + 1
        while i < len(L):
            if L[i].startswith('> <'):
                name = L[i][3:L[i].index('>', 3)]
                props[name] = L[i + 1]
                assert L[i + 2] == '' , (L[0], name)
                i += 3
            else:
                assert L[i] == '', (L[0], L[i])
                i += 1
        X = np.array([[float(a[0:10]), float(a[10:20]), float(a[20:30])] for a in atoms])
        el = [a[31:34].strip() for a in atoms]
        recs.append(dict(name=L[0], tag=L[1], comment=L[2], n=n, m=m, X=X, el=el, bonds=bonds, chg=chg, core='\n'.join(L[3:end + 1]), props=props))
    return recs


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('folder', 'v2-folder', 'tar', 'poses-v1', 'poses-v2'):
        ap.add_argument('--' + k, required=True)
    ap.add_argument('--report', default=None)
    a = ap.parse_args()
    F, V2 = a.folder, a.v2_folder
    bad = 0

    def check(cond, msg):
        nonlocal bad
        if not cond:
            bad += 1
            say('  FAIL: ' + msg)
        return cond

    T = pd.read_csv(f'{V2}/ranking_consensus.csv', dtype=str, keep_default_na=False)
    C = pd.read_csv(f'{F}/ranking_consensus_V2_all_poses.csv', dtype=str, keep_default_na=False)
    s1 = parse_sdf(f'{F}/ranking_consensus_V2_all_poses_tier1_clean.sdf')
    s2 = parse_sdf(f'{F}/ranking_consensus_V2_all_poses_tier2_tier3.sdf')
    S = s1 + s2

    say('1  counts and order')
    say(f'   SDF records: tier-1 file {len(s1):,}, tier-2/3 file {len(s2):,}, total {len(S):,}; CSV rows {len(C):,}')
    check(len(s1) == 4 * 5011 and len(s2) == 4 * 1985 and len(C) == 27984, 'counts')
    exp_ids = np.repeat(T.ligand_id.values, 4)
    exp_rec = np.tile(RECS, len(T))
    check((C.ligand_id.values == exp_ids).all() and (C.receptor.values == exp_rec).all(), 'CSV order differs from ranking_consensus.csv x receptor order')
    check([r['name'] for r in S] == list(exp_ids) and [r['props']['receptor'] for r in S] == list(exp_rec), 'SDF order differs from CSV order')
    check((C.pose_no.astype(int).values == np.arange(1, 27985)).all(), 'pose_no is not 1..27984')
    check(all(r['props']['tier'][0] == '1' for r in s1) and all(r['props']['tier'][0] != '1' for r in s2), 'tier split')
    check(C.groupby('ligand_id').receptor.apply(lambda s: list(s) == RECS).all(), 'a compound lacks one of the four receptors')

    say('2  parse: every record has consistent counts, a charge block and M END (parse_sdf asserts); coordinates finite')
    check(all(np.isfinite(r['X']).all() for r in S), 'non-finite coordinates')

    say('3  SDF fields = CSV row; CSV columns copied from the V2 table = the table')
    nbad = 0
    cols = list(C.columns)
    for r, (_, row) in zip(S, C.iterrows()):
        for c in cols:
            v = row[c]
            if v == '':
                if c in r['props']:
                    nbad += 1
            elif r['props'].get(c) != v:
                nbad += 1
    check(nbad == 0, f'{nbad} SDF/CSV field mismatches')
    Tq = T.set_index('ligand_id')
    Cq = C.drop_duplicates('ligand_id').set_index('ligand_id')
    same = ['rank', 'tier', 'rank_consensus_clean', 'rank_consensus_all', 'p_cons', 'weakest_axis', 'p_dock', 'p_cont', 'p_geo', 'plan_cohort_DRAFT', 'adpglo_verdict',
            'protonation_issue', 'protonation_likely_wrong', 'net_charge_docked_state', 'mw', 'n_heavy_atoms', 'vina_4zloA', 'vina_4zjiA', 'vina_4zjiD', 'vina_4zjjA',
            'smiles_docked_state', 'protonation_v2_update']
    for c in same:
        check((Cq[c].reindex(Tq.index).values == Tq[c].values).all(), f'column {c} differs from ranking_consensus.csv')
    # per record: score, z, consensus flag
    sc_bad = z_bad = fl_bad = 0
    for _, row in C.iterrows():
        t = Tq.loc[row.ligand_id]
        rec = row.receptor
        sc_bad += abs(float(row.pose_vina_score) - float(t['vina_' + rec])) > 6e-4
        z_bad += row.pose_z != t['z_' + rec]
        fl_bad += (row.is_consensus_pose == 'Yes') != (rec == t['pose_receptor'])
    check(sc_bad == 0 and z_bad == 0 and fl_bad == 0, f'score/z/consensus flag mismatches: {sc_bad}/{z_bad}/{fl_bad}')
    say(f'   consensus-pose flag set on {(C.is_consensus_pose == "Yes").sum():,} records (one per compound: {C[C.is_consensus_pose == "Yes"].ligand_id.is_unique})')

    say('4  consensus-pose record = record of the delivered ranking_consensus_tier*.sdf (counts line .. M END, character for character)')
    D = parse_sdf(f'{V2}/ranking_consensus_tier1_clean.sdf') + parse_sdf(f'{V2}/ranking_consensus_tier2_tier3.sdf')
    Dq = {r['name']: r for r in D}
    check(len(Dq) == 6996, 'delivered SDF has 6,996 compounds')
    n_eq = 0
    for r in S:
        if r['props']['is_consensus_pose'] == 'Yes':
            d = Dq[r['name']]
            n_eq += d['core'] == r['core'] and d['comment'] == r['comment'] and d['props']['pose_receptor'] == r['props']['receptor']
    check(n_eq == 6996, f'only {n_eq} of 6,996 consensus-pose records are identical')
    say(f'   identical: {n_eq:,} of 6,996')

    say('5  chemistry of every record = docked-state SMILES (formula, bonds, charge)')
    nb = 0
    for r in S:
        smi = r['props']['smiles_docked_state']
        m = ms.parse(smi)
        kek = mg.kekulize(m)
        order, _ = kek
        okc = sorted(r['el']) == sorted(m.el) and r['m'] == len(order) and sum(r['chg'].values()) == int(r['props']['net_charge_docked_state']) == sum(m.chg) \
            and r['n'] == int(r['props']['n_heavy_atoms'])
        nb += not okc
    check(nb == 0, f'{nb} records disagree with their SMILES')

    say('6  coordinates are a rigid copy of the pose file (sorted pairwise distances, max difference over all records)')
    worst = 0.0
    iu = {}
    for r in S:
        lid, rec = r['name'], r['props']['receptor']
        src = a.poses_v2 if r['props']['pose_source'] == 'V2_redock24' else a.poses_v1
        sc, el, X = mg.read_pose(f'{src}/{rec}/{lid}_out.pdbqt')
        n = len(el)
        if n not in iu:
            iu[n] = np.triu_indices(n, 1)
        i, j = iu[n]
        d0 = np.sort(np.linalg.norm(X[i] - X[j], axis=1))
        d1 = np.sort(np.linalg.norm(r['X'][i] - r['X'][j], axis=1))
        worst = max(worst, float(np.abs(d0 - d1).max()))
    check(worst <= 1e-3, f'pairwise distances differ by up to {worst:.4f} A')
    say(f'   max |difference| = {worst:.5f} A')

    say('7  pose files used')
    P = pd.read_csv(f'{F}/inputs/pose_files_sha256.csv', dtype=str)
    check(len(P) == 27984 and (P.ligand_id.values == C.ligand_id.values).all() and (P.receptor.values == C.receptor.values).all(), 'provenance table order')
    check((P.pose_source.values == C.pose_source.values).all(), 'pose_source differs between provenance table and CSV')
    tarh = {}
    with tarfile.open(a.tar, 'r:gz') as tf:
        for mem in tf:
            if mem.isfile() and mem.name.endswith('_out.pdbqt'):
                _, rec, fn = mem.name.split('/')
                tarh[(fn[:-len('_out.pdbqt')], rec)] = sha256_bytes(tf.extractfile(mem).read())
    check(len(tarh) == 27984, f'tar has {len(tarh)} pose files, expected 27,984')
    v2h = {}
    for line in open(f'{V2}/inputs/V2_POSE_FILES_SHA256.txt'):
        if line.startswith('#') or not line.strip():
            continue
        h, p = line.split(None, 1)
        p = p.strip()
        if '/redock24/v2/dock/' in p:
            parts = p.split('/')
            v2h[(parts[-1][:-len('_out.pdbqt')], parts[-2])] = h
    check(len(v2h) == 96, f'{len(v2h)} V2 hashes listed, expected 96')
    n_tar = n_v2 = 0
    for _, row in P.iterrows():
        key = (row.ligand_id, row.receptor)
        if row.pose_source == 'V2_redock24':
            n_v2 += v2h.get(key) == row.sha256_of_pdbqt_used
        else:
            n_tar += tarh.get(key) == row.sha256_of_pdbqt_used
    say(f'   {n_tar:,} pose files equal their member of vina_poses.tar.gz; {n_v2} equal the V2 files of V2_POSE_FILES_SHA256.txt')
    check(n_tar == 27984 - 96 and n_v2 == 96, 'pose file hashes')
    ch = pd.read_csv(f'{V2}/V2_changes/changes_24_compounds.csv')
    n_ch = 0
    for _, c in ch.iterrows():
        rr = C[(C.ligand_id == c.ligand_id) & (C.receptor == c.pose_receptor_V2)]
        n_ch += len(rr) == 1 and abs(float(rr.pose_vina_score.iloc[0]) - float(c.pose_vina_score_V2)) < 6e-4 and rr.is_consensus_pose.iloc[0] == 'Yes'
    check(n_ch == 24, f'{n_ch} of 24 V2 compounds agree with changes_24_compounds.csv')
    say(f'   the 24 V2 compounds: consensus pose and score agree with V2_changes/changes_24_compounds.csv: {n_ch}/24')

    say('8  one frame: pairs of in-pocket poses of a compound, centroid separation against d_cent_a + d_cent_b')
    cen = np.array([r['X'].mean(axis=0) for r in S]).reshape(-1, 4, 3)
    inp = (C.pose_in_pocket.values == 'Yes').reshape(-1, 4)
    dc = C.pose_centroid_dist_A.astype(float).values.reshape(-1, 4)
    tot = viol = 0
    seps = {}
    for k in range(len(cen)):
        for x in range(4):
            for y in range(x + 1, 4):
                if inp[k, x] and inp[k, y]:
                    s = float(np.linalg.norm(cen[k, x] - cen[k, y]))
                    tot += 1
                    viol += s > dc[k, x] + dc[k, y] + 2.0
                    seps.setdefault((RECS[x], RECS[y]), []).append(s)
    say(f'   {tot:,} in-pocket pairs; {viol} exceed the bound ({100 * viol / max(tot, 1):.2f} %)')
    for (x, y), v in sorted(seps.items()):
        say(f'   {x}-{y}: n={len(v):,}  median {np.median(v):.2f} A  99th pct {np.percentile(v, 99):.2f} A  max {max(v):.2f} A')
    check(viol / max(tot, 1) < 0.005, 'too many pairs violate the one-frame bound')

    tj = json.load(open(f'{F}/receptor_to_4zloA_transform.json'))
    check(tj == json.load(open(f'{V2}/receptor_to_4zloA_transform.json')), 'transform differs from the delivered one')
    say('9  receptor_to_4zloA_transform.json is the delivered file' if tj else '')
    say()
    say('RESULT: ' + ('ALL CHECKS PASSED' if bad == 0 else f'{bad} CHECK(S) FAILED'))
    if a.report:
        open(a.report, 'w').write('\n'.join(LOG) + '\n')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
