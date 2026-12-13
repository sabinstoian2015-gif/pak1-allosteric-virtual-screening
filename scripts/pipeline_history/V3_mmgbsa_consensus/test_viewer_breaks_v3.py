#!/usr/bin/env python3
"""Put one deliberate fault at a time into a copy of filter_viewer.html and run scripts/test_viewer_v3.py on the copy. Every fault must make the test fail.

usage: python3 -I -B test_viewer_breaks_v3.py --folder "<V3 folder>" [--only B1 B2 ...] [--jobs 2] [--out report.txt]

Needs what test_viewer_v3.py needs: Python 3 with pandas and Playwright (with its Chromium). Nothing in the folder is written; the faulty copies are made in a temporary folder
and removed. B0 is the control: the unmodified page must pass the whole test. Each fault is an exact text replacement in the page (the script stops if the text to replace is
not found exactly once, so a fault cannot silently be left out); B6 changes one number inside the embedded data.
Every line of the report needs one complete run of the test (the page is opened and compared with the table, about 2.5 minutes), so a full run of the control and the 23 faults
takes about an hour with --jobs 1 (about 40 minutes with --jobs 2 on a machine with two processors).
Exit status 1 if a fault is not caught or the control fails.
"""
import argparse
import concurrent.futures as cf
import datetime
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.join(HERE, 'test_viewer_v3.py')
DATA_FILES = ('ranking_consensus.csv', 'stats.json', 'column_dictionary.csv')


def sub(a, b):
    def f(t):
        assert t.count(a) == 1, f'the text to replace occurs {t.count(a)} times (must be once): {a[:70]}'
        return t.replace(a, b)
    return f


def change_one_datum(t):
    """p_cons_V3 of the first row of the embedded table is raised by 0.001"""
    key = 'const DATA = '
    i0 = t.index(key) + len(key)
    data, j0 = json.JSONDecoder().raw_decode(t, i0)

    def dump(d):
        return json.dumps(d, separators=(',', ':'), ensure_ascii=True, allow_nan=False).replace('</', '<\\/')
    assert dump(data) == t[i0:j0], 'the data block could not be written back unchanged'
    k = data['cols'].index('p_cons_V3')
    data['rows'][0][k] = round(data['rows'][0][k] + 0.001, 12)
    return t[:i0] + dump(data) + t[j0:]


FAULTS = [
    ('B1', 'a ">=" filter compares with ">"', sub("if(op==='ge'&&!(x>=v)) return false;", "if(op==='ge'&&!(x>v)) return false;")),
    # (removing the tie-break of the sort altogether is not a fault: the rows are stored in V3 order and the sort is stable, so ties come out in V3 order anyway)
    ('B2', 'compounds with equal values are ordered by V3 rank in the wrong direction', sub("return rows[a][ix.rank_V3]-rows[b][ix.rank_V3];});", "return rows[b][ix.rank_V3]-rows[a][ix.rank_V3];});")),
    ('B3', 'the MM-GBSA status filter is inverted', sub("if(!showStat[r[ix.gbsa_status]]) return false;", "if(showStat[r[ix.gbsa_status]]) return false;")),
    ('B4', 'p_gbsa is displayed with 2 decimals', sub("f:pcell('p_gbsa','mmgbsa')", "f:r=>{const v=r[ix.p_gbsa]; return v===null?'':v.toFixed(2);}")),
    ('B5', 'the CSV download leaves out the last column',
     sub("lines.push(rows[i].map((v,j)=>csvCell(cellText(cols[j],v))).join(','));", "lines.push(rows[i].slice(0,-1).map((v,j)=>csvCell(cellText(cols[j],v))).join(','));")),
    ('B6', 'one number of the embedded data is changed (p_cons_V3 of the first row, +0.001)', change_one_datum),
    ('B7', 'the Rank and ID columns are no longer sticky', sub("th.s0,td.s0{position:sticky;", "th.s0,td.s0{position:static;")),
    ('B8', 'the bold marking of the weakest family is removed', sub("return weak ? `<b>${v.toFixed(3)}</b>` : v.toFixed(3);", "return v.toFixed(3);")),
    ('B9', 'the "moves down" filter tests the wrong sign', sub("if(op==='dn'&&!(x<=-v)) return false;", "if(op==='dn'&&!(x>=v)) return false;")),
    ('B10', 'the CSV download writes whole numbers of the percentile columns without the decimal', sub("(Number.isInteger(v) ? v.toFixed(1) : String(v))", "String(v)")),
    ('B11', 'empty values are sorted first instead of last',
     sub("if(x===null&&y!==null) return 1; if(y===null&&x!==null) return -1;", "if(x===null&&y!==null) return -1; if(y===null&&x!==null) return 1;")),
    ('B12', 'the plan filter loses the compounds that are not in the plan', sub("const planOf = r => r[ix.plan_cohort_DRAFT] || '—';", "const planOf = r => r[ix.plan_cohort_DRAFT];")),
    ('B13', 'the mean dG is displayed with 2 decimals', sub("f:d('gbsa_dG_mean4',1)", "f:d('gbsa_dG_mean4',2)")),
    ('B14', 'a Yes/No selector set to "No" also lets through compounds that have no value',
     sub("if(v==='no'&&x!==0) return false;}\n  for(const f of PK)", "if(v==='no'&&x===1) return false;}\n  for(const f of PK)")),
    ('B15', 'the status chip of the V2 re-docked compounds says "scored"',
     sub("return `<span class=\"chip info\" title=\"${esc(s)}\">scored, V2 state</span>`;", "return `<span class=\"chip info\" title=\"${esc(s)}\">scored</span>`;")),
    ('B16', 'the filters on numbers let through compounds that have no value',
     sub("const x=r[ix[NF[id][0]]]; if(x===null) return false; const op=NF[id][1];", "const x=r[ix[NF[id][0]]]; const op=NF[id][1];")),
    ('B17', 'an MM-GBSA pocket selector set to "No" also lets through compounds that have no value',
     sub("if(v==='no'&&x!==0) return false;}\n  for(const id in NF)", "if(v==='no'&&x===1) return false;}\n  for(const id in NF)")),
    ('B18', 'a stability selector set to "Yes" also lets through compounds that have no value',
     sub("const x=r[ix[k]]; if(v==='yes'&&x!==1) return false;", "const x=r[ix[k]]; if(v==='yes'&&x===0) return false;")),
    ('B19', 'a "<=" filter compares with "<"', sub("if(op==='le'&&!(x<=v)) return false;", "if(op==='le'&&!(x<v)) return false;")),
    ('B20', 'the page is not reset when a filter leaves fewer rows than the start of the page', sub("if(page*pageSize>=view.length) page=0;", "")),
    ('B21', '"Next" goes one page beyond the last when the last page is exactly full', sub("if((page+1)*pageSize<view.length){page++; render();}", "if((page+1)*pageSize<=view.length){page++; render();}")),
    ('B22', '"Copy shown IDs" copies only the rows of the page shown',
     sub("const txt=view.map(i=>rows[i][ix.ligand_id]).join('\\n');", "const txt=view.slice(page*pageSize,(page+1)*pageSize).map(i=>rows[i][ix.ligand_id]).join('\\n');")),
    ('B23', 'the number of alerts is replaced by 1 for every compound with alerts', sub("if(r[ix[a]]===1) n++; return n;", "if(r[ix[a]]===1) n=1; return n;")),
]


def run_one(tid, desc, fn, base, folder):
    with tempfile.TemporaryDirectory() as d:
        for f in DATA_FILES:
            shutil.copy(os.path.join(folder, f), os.path.join(d, f))
        with open(os.path.join(d, 'filter_viewer.html'), 'w', encoding='utf-8', newline='') as fh:
            fh.write(fn(base) if fn else base)
        r = subprocess.run([sys.executable, '-I', '-B', TEST, d], capture_output=True, text=True)
    lines = r.stdout.splitlines()
    fails = [ln for ln in lines if ln.startswith('FAIL')]
    summ = [ln for ln in lines if 'checks passed' in ln]
    npass = nall = None
    if summ:
        words = summ[0].split()
        npass, nall = int(words[0]), int(words[2])
    err = ''
    if r.returncode not in (0, 1):
        e = [ln for ln in r.stderr.splitlines() if ln.strip()]
        err = 'test aborted: ' + (e[-1][:150] if e else 'no output')
    return tid, desc, r.returncode, npass, nall, fails, err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--folder', required=True)
    ap.add_argument('--only', nargs='*', default=[])
    ap.add_argument('--jobs', type=int, default=1)
    ap.add_argument('--out')
    a = ap.parse_args()
    with open(os.path.join(a.folder, 'filter_viewer.html'), encoding='utf-8', newline='') as fh:
        base = fh.read()
    specs = [('B0', 'control: the page as delivered (must pass)', None)] + FAULTS
    specs = [s for s in specs if not a.only or s[0] in a.only]
    for tid, desc, fn in specs:                  # every replacement must apply before the long runs start
        if fn:
            fn(base)
    res = {}
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(run_one, tid, desc, fn, base, a.folder) for tid, desc, fn in specs]
        for fu in cf.as_completed(futs):
            x = fu.result()
            res[x[0]] = x
            print(x[0], 'done', flush=True)
    ok = True
    rows = []
    for tid, desc, fn in specs:
        _, _, code, npass, nall, fails, err = res[tid]
        if fn is None:
            good = code == 0
            verdict = 'passes (control)' if good else 'CONTROL FAILS'
            first = '(none)' if good else (fails[0][:150] if fails else err or 'no output')
        else:
            good = code == 1 and bool(fails)
            verdict = 'caught' if good else ('NOT CAUGHT' if code == 0 else 'test aborted')
            first = fails[0][:150] if fails else (err or '(none)')
        ok &= good
        nfail = 'stopped' if nall is None else str(nall - npass)
        rows.append((tid, desc, str(code), nfail, verdict, first))
    wd = max(len(r[1]) for r in rows)
    out = [
        f'# scripts/test_viewer_breaks_v3.py was run on {datetime.date.today().isoformat()}. Each line: one deliberate fault put into a copy of filter_viewer.html (exact text replacement; B6 changes one number',
        '# of the embedded data), then scripts/test_viewer_v3.py was run on the copy (headless Chromium, compared with ranking_consensus.csv). "failed" = number of lines of the test that failed.',
        '# B0 is the page as delivered. First failing line = the first line of the test that failed (got = what the page showed, expected = what the table says). "stopped" = the page was so',
        '# broken that the test could not go on after its first failing line and wrote no summary.',
        f'{"id":<4} {"fault":<{wd}} exit  failed  {"verdict":<17} first failing line of the test']
    for tid, desc, code, nfail, verdict, first in rows:
        out.append(f'{tid:<4} {desc:<{wd}} {code:>4} {nfail:>7}  {verdict:<17} {first}')
    out.append('')
    out.append('ALL FAULTS CAUGHT AND THE CONTROL PASSES' if ok else 'NOT ALL FAULTS WERE CAUGHT, OR THE CONTROL FAILED')
    text = '\n'.join(out) + '\n'
    print(text)
    if a.out:
        with open(a.out, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(text)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
