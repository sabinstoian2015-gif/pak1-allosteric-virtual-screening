#!/usr/bin/env python3
"""Crystal waters that bridge the ligand and the protein in 4ZLO / 4ZJI / 4ZJJ (distance criterion only, 3.5 A; not a full H-bond geometry analysis).
usage: 13_crystal_bridging_waters.py <folder with 4ZLO.pdb 4ZJI.pdb 4ZJJ.pdb>   (real PDB numbering: Lys299, Glu315, Asp407)"""
import math, collections, sys
D = sys.argv[1]
def load(f):
    prot = []; lig = collections.defaultdict(list); wat = []
    for l in open(f):
        if l.startswith('ATOM'): prot.append((l[21], int(l[22:26]), l[17:20], l[12:16].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])))
        elif l.startswith('HETATM'):
            rn = l[17:20].strip(); c = (l[21], int(l[22:26]), rn, l[12:16].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54]))
            if rn == 'HOH': wat.append(c)
            elif rn not in ('GOL', 'SO4', 'EDO', 'PEG', 'CL', 'NA', 'MG', 'ZN', 'K', 'PO4', 'ACT', 'DMS', 'FMT', 'TRS', 'MPD', 'BME', 'TPO'): lig[(l[21], rn, int(l[22:26]))].append(c)
    return prot, lig, wat
d = lambda a, b: math.dist(a[4:7], b[4:7])
for f in ['4ZLO.pdb', '4ZJI.pdb', '4ZJJ.pdb']:
    prot, lig, wat = load(f'{D}/{f}'); print(f'== {f}: protein atoms {len(prot)}, waters {len(wat)}')
    for key, L in lig.items():
        if len(L) < 15: continue
        ch = key[0]; P = [a for a in prot if a[0] == ch]
        lys = [a for a in P if a[1] == 299 and a[3] == 'NZ']; asp = [a for a in P if a[1] == 407 and a[3] in ('OD1', 'OD2')]
        wl = [w for w in wat if w[0] == ch and min(d(w, x) for x in L) <= 3.5]; br = []
        for w in wl:
            tl = [x for x in L if d(w, x) <= 3.5 and x[3][0] in 'NO']; pl = [(a[2] + str(a[1]), a[3], round(d(w, a), 2)) for a in P if a[3][0] in 'NO' and d(w, a) <= 3.5]
            if tl and pl: br.append((w[1], [(x[3], round(d(w, x), 2)) for x in tl], pl[:4], any(d(w, a) <= 3.5 for a in lys + asp)))
        print(f'  ligand {key} ({len(L)} atoms): waters within 3.5 A of the ligand {len(wl)}; bridging (water within 3.5 A of a ligand N/O and of a protein N/O) {len(br)}')
        for b in br: print(f'     water {b[0]}: ligand {b[1]} protein {b[2]} near Lys299 NZ / Asp407 carboxylate: {b[3]}')
