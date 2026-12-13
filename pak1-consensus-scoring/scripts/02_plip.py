#!/usr/bin/env python3
"""PLIP interaction profile of the top Uni-Dock pose of every compound in every receptor.

usage
  python 02_plip.py --poses POSE_DIR --receptors RECEPTOR_PDB_DIR --ids ids.txt --out PREFIX [--plip plip] [--procs 40]

POSE_DIR holds <receptor>/<ligand_id>_out.pdbqt (output of 01_dock.py). For each pair a complex PDB is built from the
receptor PDB (hydrogens kept) and the pose (hydrogens kept, residue LIG, chain Z, number 900); PLIP builds the bonds
itself. Writes PREFIX_interactions.csv (one row per interaction, with the real 4ZLO residue number) and
PREFIX_status.csv (one row per pair).
PLIP 3.0.1 flags: -x -q --nohydro --nofix --nofixfile --maxthreads 1
"""
import argparse
import csv
import glob
import multiprocessing as mp
import os
import shutil
import subprocess
import tempfile
import time
import xml.etree.ElementTree as ET

import config

ELEMENT = {'A': 'C', 'NA': 'N', 'OA': 'O', 'SA': 'S', 'HD': 'H'}      # AutoDock atom types
INTERACTION_COLUMNS = ['ligand_id', 'receptor', 'interaction_type', 'resname', 'resnr_model', 'resnr_real', 'chain', 'distance', 'protisdon', 'ligcoo']
STATUS_COLUMNS = ['ligand_id', 'receptor', 'n_atoms', 'n_sites', 'n_interactions', 'status']
ARGS = None
RECEPTOR_ATOMS = {}


def top_pose_atoms(path):
    atoms = []
    for line in open(path):
        if line.startswith('ENDMDL'):
            break
        if line.startswith(('ATOM', 'HETATM')):
            t = line[77:79].strip()
            atoms.append((ELEMENT.get(t, t), float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return atoms


def write_complex(receptor, lig, path):
    atoms = top_pose_atoms(f'{ARGS.poses}/{receptor}/{lig}_out.pdbqt')
    if not atoms:
        return 0
    count = {}
    lines = RECEPTOR_ATOMS[receptor] + ['TER']
    for k, (el, x, y, z) in enumerate(atoms):
        count[el] = count.get(el, 0) + 1
        name = f'{el}{count[el]}'[:4]
        name = name.rjust(4) if len(el) == 1 else name.ljust(4)
        lines.append(f'HETATM{k + 1 + 9000:5d} {name} LIG Z 900    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}')
    lines.append('END')
    open(path, 'w').write('\n'.join(lines) + '\n')
    return len(atoms)


def run_pair(task):
    receptor, lig = task
    work = tempfile.mkdtemp(prefix='plip_', dir='/dev/shm' if os.path.isdir('/dev/shm') else None)
    rows, status = [], dict(ligand_id=lig, receptor=receptor, n_atoms=0, n_sites=0, n_interactions=0, status='OK')
    try:
        status['n_atoms'] = write_complex(receptor, lig, f'{work}/c.pdb')
        if status['n_atoms'] == 0:
            status['status'] = 'NO_POSE'
            return rows, status
        subprocess.run([ARGS.plip, '-f', f'{work}/c.pdb', '-x', '-o', work, '-q', '--nohydro', '--nofix', '--nofixfile', '--maxthreads', '1'],
                       capture_output=True, text=True, timeout=240)
        reports = glob.glob(f'{work}/*report.xml')
        if not reports:
            status['status'] = 'NO_REPORT'
            return rows, status
        sites = ET.parse(reports[0]).getroot().findall('bindingsite')
        status['n_sites'] = len(sites)
        for site in sites:
            ident = site.find('identifiers')
            if ident is None or ident.findtext('hetid') != 'LIG':
                continue
            inter = site.find('interactions')
            if inter is None:
                continue
            for group in inter:
                for e in group:
                    d = {c.tag: (c.text or '') for c in e}
                    resnr = d.get('resnr', '')
                    rows.append(dict(ligand_id=lig, receptor=receptor, interaction_type=e.tag, resname=d.get('restype', ''), resnr_model=resnr,
                                     resnr_real=int(resnr) + config.RESIDUE_OFFSET[receptor] if resnr.isdigit() else '', chain=d.get('reschain', ''),
                                     distance=d.get('dist') or d.get('dist_h-a') or d.get('dist_d-a') or '', protisdon=d.get('protisdon', ''), ligcoo=d.get('ligcoo', '')))
        status['n_interactions'] = len(rows)
    except Exception as exc:
        status['status'] = 'ERROR ' + str(exc)[:80]
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return rows, status


def main():
    global ARGS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--poses', required=True)
    ap.add_argument('--receptors', required=True)
    ap.add_argument('--ids', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--plip', default='plip')
    ap.add_argument('--procs', type=int, default=40)
    ARGS = ap.parse_args()
    for r, f in config.RECEPTOR_PDB.items():
        RECEPTOR_ATOMS[r] = [l.rstrip('\n') for l in open(f'{ARGS.receptors}/{f}') if l.startswith('ATOM')]

    ids = [l.strip() for l in open(ARGS.ids) if l.strip()]
    tasks = [(r, i) for i in ids for r in config.RECEPTORS]
    t0 = time.time()
    with mp.get_context('fork').Pool(ARGS.procs) as pool:
        results = list(pool.imap(run_pair, tasks, chunksize=8))
    with open(f'{ARGS.out}_interactions.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=INTERACTION_COLUMNS)
        w.writeheader()
        for rows, _ in results:
            w.writerows(rows)
    with open(f'{ARGS.out}_status.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=STATUS_COLUMNS)
        w.writeheader()
        for _, status in results:
            w.writerow(status)
    bad = sum(1 for _, s in results if s['status'] != 'OK')
    print(f'{len(results)} complexes in {time.time() - t0:.0f} s, {bad} not OK, {sum(len(r) for r, _ in results)} interactions')


if __name__ == '__main__':
    main()
