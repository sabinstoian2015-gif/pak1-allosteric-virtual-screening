#!/usr/bin/env python3
"""Check that every file of this folder is exactly the file that was frozen (needs only Python 3, no extra packages, works on Windows).

usage
  python verify_manifest.py [FOLDER]        (default: the folder above scripts/)

What it does
  1. recomputes the SHA-256 of every file listed in MANIFEST.sha256 and compares it with the listed value;
  2. lists files that are in the folder but not in the manifest (anything you added later, for example your own analysis; this is not an error, only reported);
  3. if the folder has a FREEZE.txt (the V2 folder has none; it is optional): recomputes the SHA-256 of the files named there and compares them with the values printed there.
Exit status 0 only if all listed files match (1) and, when a FREEZE.txt exists, its values match (3).
"""
import hashlib, os, re, sys

folder = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def read_lines(name):
    with open(os.path.join(folder, name), encoding='utf-8', newline='') as fh:
        return fh.read().splitlines()


ok = True
listed = {}
for line in read_lines('MANIFEST.sha256'):
    m = re.match(r'^([0-9a-f]{64}) [ *](.+)$', line)
    if m:
        listed[m.group(2)] = m.group(1)
bad = []
for rel, h in listed.items():
    p = os.path.join(folder, *rel.split('/'))
    if not os.path.isfile(p):
        bad.append(f'MISSING    {rel}')
    elif sha(p) != h:
        bad.append(f'DIFFERENT  {rel}')
for b in bad:
    print(b)
ok &= not bad
print(f'manifest: {len(listed) - len(bad)} of {len(listed)} listed files match')

present = set()
for root, dirs, files in os.walk(folder):
    dirs[:] = [d for d in dirs if d != '__pycache__']
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), folder).replace(os.sep, '/')
        present.add(rel)
extra = sorted(present - set(listed) - {'MANIFEST.sha256', 'FREEZE.txt'})
if extra:
    print(f'not in the manifest ({len(extra)}; added after the freeze or not part of it):')
    for e in extra:
        print('   ' + e)

if os.path.isfile(os.path.join(folder, 'FREEZE.txt')):
    n = 0
    for line in read_lines('FREEZE.txt'):
        m = re.match(r'^([0-9a-f]{64}) [ *](.+)$', line)
        if m:
            n += 1
            p = os.path.join(folder, *m.group(2).split('/'))
            good = os.path.isfile(p) and sha(p) == m.group(1)
            ok &= good
            print(('ok         ' if good else 'DIFFERENT  ') + f'FREEZE.txt value for {m.group(2)}')
    ok &= n > 0
    print(f'FREEZE.txt: {n} hash values compared')
else:
    print('no FREEZE.txt in this folder (not required)')
print('ALL FILES MATCH THE MANIFEST' if ok else 'SOMETHING DIFFERS FROM THE MANIFEST')
sys.exit(0 if ok else 1)
