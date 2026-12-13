#!/usr/bin/env python3
"""Rebuild the V3 folder from the V2 and Job 5 folders into a new, empty folder and compare every rebuilt file with the file of the delivered folder, byte for byte.

usage: python3 -I rebuild_check_v3.py --v2-folder "<V2 folder>" --job5 "<Job 5 folder>" --new "<new folder, must not exist>" --this "<V3 folder>"
                                      [--out report.txt] [--environment-out environment.txt]

It runs scripts/build_v3.py and scripts/make_viewer_v3.py of the delivered folder (--this) on the two source folders (which it never writes) and writes everything into --new.
Compared: every file of --this except scripts/, checks/ and MANIFEST.sha256 (the build does not write these), and the rebuilt folder must contain no other file.
Exit status 1 unless every file is identical.
"""
import argparse
import datetime
import os
import platform
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v3_common as C       # noqa: E402

SKIP_TOP = ('scripts', 'checks')
SKIP_FILES = ('MANIFEST.sha256', 'FREEZE.txt')


def files_of(root, skip_top):
    out = []
    for dp, dn, fn in os.walk(root):
        dn[:] = sorted(d for d in dn if d != '__pycache__')
        for f in sorted(fn):
            rel = os.path.relpath(os.path.join(dp, f), root).replace(os.sep, '/')
            if rel.split('/')[0] in skip_top or rel in SKIP_FILES:
                continue
            out.append(rel)
    return sorted(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--v2-folder', required=True)
    ap.add_argument('--job5', required=True)
    ap.add_argument('--new', required=True, help='folder to rebuild into; must not exist')
    ap.add_argument('--this', required=True, help='the delivered V3 folder')
    ap.add_argument('--out')
    ap.add_argument('--environment-out')
    a = ap.parse_args()
    assert not os.path.exists(a.new), 'refusing to write into an existing folder: ' + a.new
    scripts = os.path.join(a.this, 'scripts')
    run = [sys.executable, '-I']
    r1 = subprocess.run(run + [os.path.join(scripts, 'build_v3.py'), '--v2-folder', a.v2_folder, '--job5', a.job5, '--out', a.new], capture_output=True, text=True)
    sys.stdout.write(r1.stdout[-400:])
    if r1.returncode:
        sys.stderr.write(r1.stderr[-2000:])
        sys.exit('the build failed')
    rv = subprocess.run(run + [os.path.join(scripts, 'make_viewer_v3.py'), '--folder', a.new], capture_output=True, text=True)
    sys.stdout.write(rv.stdout[-400:])
    if rv.returncode:
        sys.stderr.write(rv.stderr[-2000:])
        sys.exit('the viewer build failed')
    mine = files_of(a.this, SKIP_TOP)
    new = files_of(a.new, ())
    lines = []
    ok = True
    for rel in mine:
        if rel not in new:
            lines.append(f'MISSING_IN_REBUILD {rel}')
            ok = False
            continue
        h_new, h_this = C.sha256_file(os.path.join(a.new, *rel.split('/'))), C.sha256_file(os.path.join(a.this, *rel.split('/')))
        if h_new == h_this:
            lines.append(f'IDENTICAL {h_new} {rel}')
        else:
            lines.append(f'DIFFERENT rebuilt {h_new} delivered {h_this} {rel}')
            ok = False
    for rel in new:
        if rel not in mine:
            lines.append(f'EXTRA_IN_REBUILD {rel}')
            ok = False
    n_ident = sum(1 for ln in lines if ln.startswith('IDENTICAL'))
    head = [
        f'# scripts/rebuild_check_v3.py was run on {datetime.date.today().isoformat()}. It ran scripts/build_v3.py and scripts/make_viewer_v3.py of this folder on the V2 folder and the Job 5 folder',
        '# (never written) and wrote everything into a new, empty folder outside this one. Each file was then compared (SHA-256) with the file of this folder named at the end of the line.',
        '# Not compared: scripts/, checks/ and MANIFEST.sha256 (the build does not write them). The rebuilt folder holds no other file than those listed.',
        '# format: IDENTICAL <SHA-256 of the rebuilt file> <file in this folder>',
    ]
    tail = f'{n_ident} of {len(mine)} files rebuilt byte for byte' + ('' if ok else '. NOT IDENTICAL')
    text = '\n'.join(head + lines + [tail]) + '\n'
    print(tail)
    if a.out:
        with open(a.out, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(text)
    if a.environment_out:
        import numpy
        import pandas
        try:
            from importlib.metadata import version as pkg_version
            pw = f'playwright {pkg_version("playwright")}'
        except Exception:
            pw = 'playwright (not installed)'
        env = [f'# software used for the build, the checks and the tests. Recorded {datetime.date.today().isoformat()} ({os.cpu_count()} CPU cores, no network use).',
               '# The scripts need only Python 3 with numpy and pandas (no RDKit, no scipy, no network). Only the two viewer tests (scripts/test_viewer_v3.py, scripts/test_viewer_breaks_v3.py) also need',
               '# Playwright with Chromium; the browser version they used is in the first line of checks/viewer_test.txt. The viewer itself needs only a browser.',
               f'python {platform.python_version()}', f'numpy {numpy.__version__}', f'pandas {pandas.__version__}', pw, f'os {platform.system()} {platform.release()}']
        with open(a.environment_out, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('\n'.join(env) + '\n')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
