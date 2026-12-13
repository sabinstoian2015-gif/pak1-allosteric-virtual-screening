#!/usr/bin/env python3
"""Check that your source files are the ones this folder was built from (needs only Python 3, works on Windows).

usage
  python verify_sources.py "<PROJECT_ROOT>          (the folder that holds PAK1_JOB4_RESULTS_FINAL, PAK1_JOB4_PROTONATION_V2, ...)
  python verify_sources.py FOLDER [FOLDER_OF_THIS_DELIVERY]

It recomputes the SHA-256 of every file listed in inputs/SOURCE_FILES_SHA256.txt and of the 192 docking poses in inputs/V2_POSE_FILES_SHA256.txt
and compares them with the listed values (paths are relative to your project folder (<PROJECT_ROOT>)). Nothing is written. Exit status 0 only if all match.
The .tar.gz archives are hashed as files (the build used their extracted content; the archive hash identifies them).
"""
import hashlib, os, re, sys

src = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else sys.exit(__doc__)
here = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


ok, n_ok, bad = True, 0, []
for name in ('SOURCE_FILES_SHA256.txt', 'V2_POSE_FILES_SHA256.txt'):
    for line in open(os.path.join(here, 'inputs', name), encoding='utf-8'):
        m = re.match(r'^([0-9a-f]{64})\s+(.+?)\s*$', line)
        if not m:
            continue
        p = os.path.join(src, *m.group(2).split('/'))
        if not os.path.isfile(p):
            bad.append('MISSING    ' + m.group(2))
        elif sha(p) != m.group(1):
            bad.append('DIFFERENT  ' + m.group(2))
        else:
            n_ok += 1
for b in bad:
    print(b)
print(f'{n_ok} files match, {len(bad)} do not')
print('ALL SOURCE FILES MATCH' if not bad else 'SOMETHING DIFFERS')
sys.exit(0 if not bad else 1)
