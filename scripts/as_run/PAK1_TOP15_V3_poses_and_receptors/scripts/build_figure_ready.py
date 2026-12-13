#!/usr/bin/env python3
"""figure_ready/: all four receptors superposed in the 4zloA frame, residue numbers shifted to real PAK1/4ZLO numbering, poses in the same frame."""
import json, os, sys, numpy as np
O = sys.argv[1]; B = "<PROJECT_ROOT>/"
AP = B + "job4alternate ranking consensus V2 protonation all poses 4 receptors/ranking_consensus_V2_all_poses_tier1_clean.sdf"
T = json.load(open(O + "/receptor_to_4zloA_transform.json"))
OFF = {'4zloA': 248, '4zjiA': 246, '4zjiD': 246, '4zjjA': 246}
PDB = {'4zloA': '4zloAdockprep.pdb', '4zjiA': '4zjiAdockprep.pdb', '4zjiD': '4zjiDdockprepglnchangedtoala.pdb', '4zjjA': '4zjjAdockprep.pdb'}
F = O + "/figure_ready"; os.makedirs(F)
for rec, fn in PDB.items():
    R = np.array(T[rec]['rotation']); t = np.array(T[rec]['translation'])
    out = ["REMARK  FIGURE VERSION of %s: coordinates moved into the 4zloA frame (receptor_to_4zloA_transform.json); residue numbers + %d = real PAK1 / 4ZLO numbering." % (fn, OFF[rec])]
    for l in open(O + "/receptors/" + fn):
        l = l.rstrip('\n')
        if l.startswith(('ATOM', 'HETATM')):
            assert l[26] == ' '
            xyz = R @ np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) + t
            n = int(l[22:26]) + OFF[rec]; assert n < 10000
            l = l[:22] + "%4d" % n + l[26:30] + "%8.3f%8.3f%8.3f" % tuple(xyz) + l[54:]
        elif l.startswith(('TER',)) and len(l) >= 26 and l[22:26].strip():
            l = l[:22] + "%4d" % (int(l[22:26]) + OFF[rec]) + l[26:]
        out.append(l)
    open("%s/%s_receptor_4zloAframe_realnumbering.pdb" % (F, rec), "w").write("\n".join(out) + "\n")
# poses: straight from the all-poses SDF (4zloA frame), same 15 compounds / order as the native files
for rec in OFF:
    ids = [l.split()[0] for l in open(O + "/top15_V3_table.csv").read().split("\n")[1:] if l]
    ids = [i.split(',')[1] for i in ids]
    nat = open("%s/top15_V3_%s_poses.sdf" % (O, rec)).read().split("$$$$\n")[:-1]
    src = {}; cur = []
    for l in open(AP):
        cur.append(l)
        if l.startswith('$$$$'):
            if cur[0].strip() in ids and cur[2].rstrip().endswith(rec): src[cur[0].strip()] = cur
            cur = []
    assert len(src) == 15
    res = []
    for blk in nat:
        L = blk.split("\n"); lig = L[0]; s = src[lig]
        n = int(L[3][:3]); assert int(s[3][:3]) == n
        new = L[:4] + [x.rstrip("\n") for x in s[4:4 + n]] + L[4 + n:]
        new[2] = new[2].replace("native " + rec + " (dockprep receptor)", "4zloA frame (use %s_receptor_4zloAframe_realnumbering.pdb)" % rec)
        res.append("\n".join(new).replace("native " + rec + " (dockprep receptor)", "4zloA frame") + "\n$$$$\n")
    open("%s/top15_V3_%s_poses_4zloAframe.sdf" % (F, rec), "w").write("".join(res))
