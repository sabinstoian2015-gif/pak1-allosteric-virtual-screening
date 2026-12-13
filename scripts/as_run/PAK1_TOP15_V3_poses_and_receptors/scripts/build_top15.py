#!/usr/bin/env python3
"""Build PAK1_TOP15_V3_poses_and_receptors: top 15 of V3 consensus, one SDF per receptor (native receptor frame) + prepped receptors."""
import csv, json, os, sys, shutil, hashlib
import numpy as np

B = "<PROJECT_ROOT>/"
V3 = B + "job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv"
AP = B + "job4alternate ranking consensus V2 protonation all poses 4 receptors/"
TR = AP + "receptor_to_4zloA_transform.json"
DP = B + "dockprep/"
OUT = sys.argv[1]
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
PDB = {'4zloA': '4zloAdockprep.pdb', '4zjiA': '4zjiAdockprep.pdb',
       '4zjiD': '4zjiDdockprepglnchangedtoala.pdb', '4zjjA': '4zjjAdockprep.pdb'}
PQT = {'4zloA': '4zloA_receptor_H.pdbqt', '4zjiA': '4zjiA_receptor_H.pdbqt',
       '4zjiD': '4zjiD_Gln413Ala_receptor_H.pdbqt', '4zjjA': '4zjjA_receptor_H.pdbqt'}

# ---- 1. top 15 by V3 consensus, recomputed independently -------------------
rows = [x for x in csv.DictReader(open(V3)) if x['rank_V3'].isdigit()]
for x in rows:
    if x['p_gbsa'] != '' and x['rank_V3']:
        pass
tier1 = [x for x in rows if x['tier'].startswith('1') and x['p_gbsa'] != '']
for x in tier1:
    m = min(float(x['p_dock']), float(x['p_cont']), float(x['p_geo']), float(x['p_gbsa']))
    assert abs(m - float(x['p_cons_V3'])) < 1e-9, x['ligand_id']
rows.sort(key=lambda x: int(x['rank_V3']))
top = rows[:15]
assert [int(x['rank_V3']) for x in top] == list(range(1, 16))
# cross-check: ordering by recomputed min (ties are broken by the V3 rule, so only the set and the values are compared)
rec = sorted(((min(float(x['p_dock']), float(x['p_cont']), float(x['p_geo']), float(x['p_gbsa'])), x['ligand_id']) for x in tier1), reverse=True)
assert [v for v, _ in rec[:15]] == [round(float(x['p_cons_V3']), 12) if False else float(x['p_cons_V3']) for x in top] or \
    all(abs(a - float(x['p_cons_V3'])) < 1e-9 for (a, _), x in zip(rec[:15], top))
assert float(top[14]['p_cons_V3']) > float(rows[15]['p_cons_V3']) - 1e-12  # rank 16 not above rank 15
ids = [x['ligand_id'] for x in top]
print("top15:", ids)
print("tie at rank 15/16?", top[14]['p_cons_V3'], rows[15]['p_cons_V3'], rows[15]['ligand_id'])

# ---- 2. read poses ----------------------------------------------------------
def blocks(path):
    cur = []
    for line in open(path):
        cur.append(line.rstrip('\n'))
        if line.startswith('$$$$'):
            yield cur
            cur = []

def fields(b):
    d = {}; i = 0
    while i < len(b):
        if b[i].startswith('> <'):
            k = b[i][3:b[i].index('>', 3)]
            d[k] = b[i + 1]; i += 2
        else:
            i += 1
    return d

pose = {}  # (lig, rec) -> block
for b in blocks(AP + "ranking_consensus_V2_all_poses_tier1_clean.sdf"):
    if b[0] in ids:
        f = fields(b)
        assert f['ligand_id'] == b[0]
        pose[(b[0], f['receptor'])] = (b, f)
assert len(pose) == 60, len(pose)

T = json.load(open(TR))
def to_native(xyz, rec):
    R = np.array(T[rec]['rotation']); t = np.array(T[rec]['translation'])
    return (xyz - t) @ R          # X = R^T (X' - t), row-vector form

os.makedirs(OUT + "/receptors", exist_ok=True)
for rec in RECS:
    shutil.copy2(DP + PDB[rec], OUT + "/receptors/" + PDB[rec])
    shutil.copy2(DP + "pdbqt_H/" + PQT[rec], OUT + "/receptors/" + PQT[rec])
shutil.copy2(TR, OUT + "/receptor_to_4zloA_transform.json")

for rec in RECS:
    out = []
    for x in top:
        lig = x['ligand_id']
        b, f = pose[(lig, rec)]
        nat = int(b[3][0:3]); nb = int(b[3][3:6])
        xyz = np.array([[float(b[4 + i][0:10]), float(b[4 + i][10:20]), float(b[4 + i][20:30])] for i in range(nat)])
        new = to_native(xyz, rec)
        lines = list(b[:4])
        for i in range(nat):
            l = b[4 + i]
            lines.append("%10.4f%10.4f%10.4f" % tuple(new[i]) + l[30:])
        mend = b.index('M  END')
        lines += b[4 + nat:mend + 1]
        lines[2] = "V3 consensus rank %s | %s | frame: native %s (dockprep receptor)" % (x['rank_V3'], rec, rec)
        add = [
            ('V3_rank', x['rank_V3']), ('ligand_id', lig), ('receptor', rec),
            ('p_cons_V3', x['p_cons_V3']), ('weakest_axis_V3', x['weakest_axis_V3']),
            ('p_dock', x['p_dock']), ('p_cont', x['p_cont']), ('p_geo', x['p_geo']), ('p_gbsa', x['p_gbsa']),
            ('rank_V2_consensus_clean', x['rank_consensus_clean']),
            ('pose_vina_score', f['pose_vina_score']), ('pose_in_pocket', f['pose_in_pocket']),
            ('pose_centroid_dist_A', f['pose_centroid_dist_A']),
            ('gbsa_dG_this_receptor_igb2', x['gbsa_dG_' + rec]), ('gbsa_pocket_this_receptor', x['gbsa_pocket_' + rec]),
            ('is_consensus_pose_V2', f['is_consensus_pose']), ('is_best_raw_vina', f['is_best_raw_vina']),
            ('net_charge_docked_state', f['net_charge_docked_state']), ('smiles_docked_state', f['smiles_docked_state']),
            ('pose_source', f['pose_source']), ('pose_frame', 'native ' + rec + ' (dockprep receptor)'),
        ]
        for k, v in add:
            lines += ['> <%s>' % k, v, '']
        lines.append('$$$$')
        out += lines
    open("%s/top15_V3_%s_poses.sdf" % (OUT, rec), "w", newline="\n").write("\n".join(out) + "\n")

# ---- 3. table ---------------------------------------------------------------
cols = ['rank_V3', 'ligand_id', 'p_cons_V3', 'weakest_axis_V3', 'p_dock', 'p_cont', 'p_geo', 'p_gbsa', 'rank_consensus_clean',
        'gbsa_dG_4zloA', 'gbsa_dG_4zjiA', 'gbsa_dG_4zjiD', 'gbsa_dG_4zjjA', 'gbsa_pocket_4zloA', 'gbsa_pocket_4zjiA', 'gbsa_pocket_4zjiD', 'gbsa_pocket_4zjjA',
        'vina_4zloA', 'vina_4zjiA', 'vina_4zjiD', 'vina_4zjjA']
w = csv.writer(open(OUT + "/top15_V3_table.csv", "w", newline=""))
w.writerow(cols)
for x in top:
    w.writerow([x[c] for c in cols])
