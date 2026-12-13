"""Small helpers shared by the V3 build, the checker and the tests: number formats of the V2 table, SHA-256, CSV and SDF reading."""
import csv
import hashlib
import math
import os

# rank bands of the headline rank (the same as V2's consensus_core.BANDS)
BANDS = [(1, 50, 'A 1-50'), (51, 200, 'B 51-200'), (201, 500, 'C 201-500'), (501, 1000, 'D 501-1000'), (1001, 2500, 'E 1001-2500'), (2501, 10 ** 6, 'F 2501+')]
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']


def band_of(rank):
    if rank is None or rank == '' or (isinstance(rank, float) and math.isnan(rank)):
        return ''
    for lo, hi, nm in BANDS:
        if lo <= int(rank) <= hi:
            return nm
    return ''


def isnan(v):
    return v is None or (isinstance(v, float) and math.isnan(v))


def fx(v, nd):
    """fixed decimals; '' for missing; no negative zero (as in V2)"""
    return '' if isnan(v) else f'{round(float(v), nd) + 0.0:.{nd}f}'


def fe(v):
    """the shortest text that reads back as the same float; '' for missing (as in V2)"""
    return '' if isnan(v) else repr(float(v))


def fi(v):
    return '' if isnan(v) else str(int(v))


def yn(b):
    return 'Yes' if b else 'No'


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_csv_text(path):
    """(columns, list of dicts of str) exactly as written"""
    with open(path, newline='', encoding='utf-8') as fh:
        rd = csv.DictReader(fh)
        rows = list(rd)
        return list(rd.fieldnames), rows


def write_csv(path, cols, rows):
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def parse_manifest(path):
    """{relative path: sha256} of a '<sha256>  <path>' file (a leading './' is dropped)"""
    out = {}
    for line in open(path, encoding='utf-8'):
        line = line.rstrip('\n')
        if not line:
            continue
        h, p = line.split('  ', 1)
        out[p[2:] if p.startswith('./') else p] = h
    return out


def read_sdf(path):
    """list of (molblock up to and including 'M  END', [(field, value), ...]) in file order"""
    txt = open(path, encoding='utf-8', newline='').read()
    recs = []
    for part in txt.split('$$$$\n'):
        if part == '':
            continue
        i = part.index('\nM  END\n')
        mb = part[:i + len('\nM  END')]
        rest = part[i + len('\nM  END\n'):]
        fields = []
        for blk in rest.split('\n\n'):
            if blk == '':
                continue
            assert blk.startswith('> <'), blk[:40]
            head, val = blk.split('\n', 1)
            fields.append((head[3:-1], val))
        recs.append((mb, fields))
    return recs
