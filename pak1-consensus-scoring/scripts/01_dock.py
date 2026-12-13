#!/usr/bin/env python3
"""Dock every ligand into every receptor with Uni-Dock (Vina scoring), several GPUs in parallel.

usage
  python 01_dock.py --ligands LIG_PDBQT_DIR --receptors RECEPTOR_DIR --out OUT_DIR [--unidock PATH] [--gpus 8]

LIG_PDBQT_DIR holds <ligand_id>.pdbqt. Poses are written to OUT_DIR/<receptor>/<ligand_id>_out.pdbqt.

The ligand list is cut into chunks of about 250 and the chunks are handed out to one worker per GPU. Every chunk
has a time limit. A ligand whose output file is already complete is skipped, so the script can be restarted, and
whatever is still missing at the end is docked again in small chunks (two rounds).
Settings (box, exhaustiveness, modes, seed) are in config.py.
"""
import argparse
import math
import os
import queue
import subprocess
import sys
import threading
import time

import config


def log(msg):
    print(time.strftime('%H:%M:%S'), msg, flush=True)


def finished(out_dir, receptor, lig):
    try:
        text = open(f'{out_dir}/{receptor}/{lig}_out.pdbqt').read()
    except OSError:
        return False
    return 'REMARK VINA RESULT' in text and 'ENDMDL' in text


def dock_chunk(args, gpu, receptor, ligands, tag, timeout):
    ligands = [i for i in ligands if not finished(args.out, receptor, i)]
    if not ligands:
        return 0
    cx, cy, cz = config.BOX_CENTRES[receptor]
    cmd = [args.unidock, '--receptor', f'{args.receptors}/{config.RECEPTOR_PDBQT[receptor]}', '--gpu_batch'] \
        + [f'{args.ligands}/{i}.pdbqt' for i in ligands] \
        + ['--center_x', str(cx), '--center_y', str(cy), '--center_z', str(cz),
           '--size_x', str(config.BOX_SIZE), '--size_y', str(config.BOX_SIZE), '--size_z', str(config.BOX_SIZE),
           '--scoring', 'vina', '--exhaustiveness', str(config.EXHAUSTIVENESS), '--num_modes', str(config.NUM_MODES),
           '--seed', str(config.SEED), '--dir', f'{args.out}/{receptor}', '--verbosity', '1']
    try:
        with open(f'{args.out}/logs/{tag}.log', 'w') as fh:
            return subprocess.run(cmd, env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu)), stdout=fh, stderr=subprocess.STDOUT, timeout=timeout).returncode
    except subprocess.TimeoutExpired:
        log(f'timeout: {tag} on GPU {gpu} after {timeout} s')
        return -9


def run_tasks(args, tasks, timeout):
    todo = queue.Queue()
    for t in tasks:
        todo.put(t)

    def worker(gpu):
        while True:
            try:
                receptor, ligands, tag = todo.get_nowait()
            except queue.Empty:
                return
            rc = dock_chunk(args, gpu, receptor, ligands, tag, timeout)
            if rc != 0:
                log(f'chunk {tag} exited with {rc}')

    threads = [threading.Thread(target=worker, args=(g,)) for g in range(args.gpus)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ligands', required=True)
    ap.add_argument('--receptors', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--unidock', default='unidock')
    ap.add_argument('--gpus', type=int, default=8)
    ap.add_argument('--chunk', type=int, default=250)
    ap.add_argument('--timeout', type=int, default=2400, help='seconds per chunk')
    args = ap.parse_args()

    os.makedirs(f'{args.out}/logs', exist_ok=True)
    for r in config.RECEPTORS:
        os.makedirs(f'{args.out}/{r}', exist_ok=True)
    ids = sorted(f[:-6] for f in os.listdir(args.ligands) if f.endswith('.pdbqt'))
    log(f'{len(ids)} ligands x {len(config.RECEPTORS)} receptors, seed {config.SEED}, exhaustiveness {config.EXHAUSTIVENESS}')

    # big ligands first, dealt out round-robin so that every chunk has a similar load
    ids.sort(key=lambda i: -os.path.getsize(f'{args.ligands}/{i}.pdbqt'))
    n_chunks = math.ceil(len(ids) / args.chunk)
    chunks = [ids[j::n_chunks] for j in range(n_chunks)]
    run_tasks(args, [(r, chunks[j], f'{r}_c{j:03d}') for j in range(n_chunks) for r in config.RECEPTORS], args.timeout)

    for rnd in (1, 2):
        missing = {r: [i for i in ids if not finished(args.out, r, i)] for r in config.RECEPTORS}
        n_missing = sum(len(v) for v in missing.values())
        log(f'repair round {rnd}: {n_missing} missing')
        if n_missing == 0:
            break
        run_tasks(args, [(r, v[k:k + 40], f'{r}_repair{rnd}_{k:05d}') for r, v in missing.items() for k in range(0, len(v), 40)], 900)

    n_missing = sum(1 for r in config.RECEPTORS for i in ids if not finished(args.out, r, i))
    log(f'done, {n_missing} outputs still missing')
    sys.exit(0 if n_missing == 0 else 1)


if __name__ == '__main__':
    main()
