"""B22. Excel workbooks with every table of the folder (one with all sheets = INTERNAL because some sheets contain library supplier identifiers, one without those sheets),
plus a Word copy of FIX_LOG.md. The workbooks are read back and compared cell by cell with the CSV files (check log b22)."""
import sys, os, re, glob, subprocess
sys.path.insert(0, '<HOME>/rev/scripts')
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from common import OUT
from chk import Log
L = Log('b22')
TB = f'{OUT}/tables'
FONT = 'Arial'
ID_FULL = re.compile(r'^(?:[A-Z]\d{3}|\d{4})-\d{4}$'); ID_IN = re.compile(r'\b[A-Z]\d{3}-\d{4}\b')

def tkey(p):
    m = re.match(r'T(\d+)([a-z]?)', os.path.basename(p)); return (m.group(1).zfill(3), m.group(2), os.path.basename(p))
files = sorted(glob.glob(f'{TB}/T*.csv'), key=tkey)
# T17 (status of all revision requests) goes first
files = [f for f in files if os.path.basename(f).startswith('T17_')] + [f for f in files if not os.path.basename(f).startswith('T17_')]

# ---- suggested supplementary-table numbers: parsed from the numbering line of FIX_LOG.md (the single source)
line = [l for l in open(f'{OUT}/FIX_LOG.md', encoding='utf-8') if l.startswith('**Suggested numbering of new supplementary tables**')][0]
body = line.split('):', 1)[1].split('Supplementary Table S1')[0].strip().rstrip('.')
SUPP = {}
for part in body.split(';'):
    m = re.match(r'\s*Table (S\d+) = (.*)', part.strip())
    sno, rest = m.group(1), m.group(2)
    for mm in re.finditer(r'T(\d\d)([a-z])?(?:-([a-z]))?', rest):
        n, a, b = mm.group(1), mm.group(2) or '', mm.group(3)
        for ch in ([a] if not b else [chr(c) for c in range(ord(a), ord(b) + 1)]):
            SUPP[f'T{n}{ch}'] = sno
SUPP['T13a'] = SUPP['T13b'] = 'S1 (list of the 200; see FIX_LOG item 16)'
SUPP['T17'] = 'none (internal status table)'

info, used = [], set()
for p in files:
    b = os.path.basename(p)[:-4]; m = re.match(r'(T\d+[a-z]?)_(.*)', b); tid, slug = m.group(1), m.group(2)
    name = tid
    if name in used: name = f'{tid} {slug.split("_")[-1]}'[:31]
    used.add(name)
    d = pd.read_csv(p)
    dd = d[[c for c in d.columns if not re.search(r'range|position', c, re.I)]].astype(str).map(str)
    has_id = bool(any(ID_FULL.match(x) or ID_IN.search(x) for x in dd.to_numpy().ravel()))
    info.append(dict(sheet=name, tid=tid, file=os.path.basename(p), description=slug.replace('_', ' '), rows=len(d), columns=d.shape[1], identifiers='yes' if has_id else 'no', supp=SUPP.get(tid, ''), df=d))
missing = [i['sheet'] for i in info if not i['supp']]
assert not missing, f'no supplementary number for {missing}'

HDR_FILL = PatternFill('solid', start_color='1F4E5F'); HDR_FONT = Font(name=FONT, bold=True, color='FFFFFF', size=10); BODY = Font(name=FONT, size=10)
def build(path, items, internal):
    wb = Workbook(); ws = wb.active; ws.title = 'README'
    lines = [('PAK1 revision: tables of the review response', True),
             ('Prepared 5 December 2026. Based on manuscript and the V2/V3 release files; no original file was modified.', False), ('', False),
             ('Sheet "Index" lists every table: sheet name = table ID, the CSV file of the same name in tables/, size, whether it contains library supplier identifiers, and the suggested supplementary table number. Sheet T17 (first table sheet) gives the status of every revision request.', False),
             ('Values are exported from the CSV tables written by scripts/ (not live formulas); every number is checked in checks/CHECKS.csv. Column names are those of the CSV files.', False),
             ('Request numbering: R1, R2 and R3 follow the comments received on the first submission.', False),
             ('The suggested numbering of the new supplementary tables (S2 to S15) is the one given at the top of FIX_LOG.md; renumber to match the submission.', False), ('', False)]
    if internal: lines += [('INTERNAL workbook: sheets with red tabs contain library supplier identifiers (what may be released is still to be decided: requests R1.5 and R3.2b). Do not attach this file to the submission.', True)]
    else: lines += [('This workbook contains only the sheets without library supplier identifiers (the de-identified versions of the 200-compound and first-test-panel tables, T13b and T13d, are included).', True)]
    for i, (t, bold) in enumerate(lines, 1):
        c = ws.cell(row=i, column=1, value=t); c.font = Font(name=FONT, size=12 if i == 1 else 10, bold=bold); c.alignment = Alignment(wrap_text=True, vertical='top')
    ws.column_dimensions['A'].width = 120
    wi = wb.create_sheet('Index')
    cols = ['Sheet', 'File (tables/)', 'Description', 'Rows', 'Columns', 'Contains library identifiers', 'Suggested supplementary table']
    for j, h in enumerate(cols, 1):
        c = wi.cell(row=1, column=j, value=h); c.font = HDR_FONT; c.fill = HDR_FILL; c.alignment = Alignment(wrap_text=True, vertical='center')
    for r, it in enumerate(items, 2):
        vals = [it['sheet'], it['file'], it['description'], it['rows'], it['columns'], it['identifiers'], it['supp']]
        for j, v in enumerate(vals, 1):
            c = wi.cell(row=r, column=j, value=v); c.font = BODY
        wi.cell(row=r, column=1).hyperlink = f"#'{it['sheet']}'!A1"; wi.cell(row=r, column=1).font = Font(name=FONT, size=10, color='0563C1', underline='single')
    for j, w in enumerate([18, 62, 72, 8, 9, 16, 34], 1): wi.column_dimensions[get_column_letter(j)].width = w
    wi.freeze_panes = 'A2'; wi.auto_filter.ref = f'A1:G{len(items) + 1}'
    for it in items:
        d = it['df']; s = wb.create_sheet(it['sheet'])
        for j, h in enumerate(d.columns, 1):
            c = s.cell(row=1, column=j, value=str(h)); c.font = HDR_FONT; c.fill = HDR_FILL; c.alignment = Alignment(wrap_text=True, vertical='center')
        for i_, row in enumerate(d.itertuples(index=False), 2):
            for j, v in enumerate(row, 1):
                if pd.isna(v): continue
                c = s.cell(row=i_, column=j, value=(v.item() if hasattr(v, 'item') else v)); c.font = BODY
        wide = it['tid'] == 'T17'
        for j, h in enumerate(d.columns, 1):
            sample = [len(str(x)) for x in d.iloc[:200, j - 1].tolist()] + [len(str(h))]
            w = min(max(sample) + 2, 55 if wide else 60); s.column_dimensions[get_column_letter(j)].width = max(w, 8)
            if wide:
                for i_ in range(2, len(d) + 2): s.cell(row=i_, column=j).alignment = Alignment(wrap_text=True, vertical='top')
        s.freeze_panes = 'B2' if len(d.columns) > 1 else 'A2'; s.auto_filter.ref = f"A1:{get_column_letter(d.shape[1])}{len(d) + 1}"
        if internal and it['identifiers'] == 'yes': s.sheet_properties.tabColor = 'C00000'
        elif it['tid'] == 'T17': s.sheet_properties.tabColor = '1F4E5F'
    wb.save(path)

P_ALL, P_NOID = f'{OUT}/PAK1_review_tables_INTERNAL.xlsx', f'{OUT}/PAK1_review_tables_no_identifiers.xlsx'
items_all = info; items_noid = [i for i in info if i['identifiers'] == 'no']
build(P_ALL, items_all, True); build(P_NOID, items_noid, False)
print('sheets with identifiers:', [i['sheet'] for i in info if i['identifiers'] == 'yes'])
print('written:', len(items_all), 'and', len(items_noid), 'table sheets')

# ------------------------------------------------------------------ read back and compare every cell with the CSV
def same(v, w):
    if pd.isna(v): return w is None
    if isinstance(v, (int, float)) and not isinstance(v, bool): return w is not None and abs(float(w) - float(v)) <= 1e-12 * max(1.0, abs(float(v)))
    return str(w) == str(v)
for P, label in ((P_ALL, 'INTERNAL workbook'), (P_NOID, 'workbook without identifiers')):
    wb = load_workbook(P); idx = wb['Index']; n_sheet = 0; bad = 0; cells = 0
    names = wb.sheetnames
    L.add(label, 'sheet names unique and <= 31 characters', int(len(set(names)) == len(names) and max(map(len, names)) <= 31), 1, P, 'read back with openpyxl')
    L.add(label, 'first table sheet is T17 (status of the requests)', names[2], 'T17', P, 'read back with openpyxl')
    for r in range(2, idx.max_row + 1):
        sheet, fn = idx.cell(r, 1).value, idx.cell(r, 2).value
        csv = pd.read_csv(f'{TB}/{fn}'); ws = wb[sheet]; n_sheet += 1
        ok = (ws.max_row - 1 == len(csv) == idx.cell(r, 4).value) and (ws.max_column == csv.shape[1] == idx.cell(r, 5).value)
        if ok:
            for i, row in enumerate(csv.itertuples(index=False), 2):
                for j, v in enumerate(row, 1):
                    cells += 1
                    if not same(v, ws.cell(i, j).value): ok = False
        bad += (not ok)
        L.add(label, f'sheet {sheet} equals tables/{fn} (rows, columns and every cell)', int(ok), 1, P, 'cell-by-cell comparison with the CSV read back with pandas')
    L.add(label, 'number of table sheets', n_sheet, len(items_all) if 'INTERNAL' in label else len(items_noid), P, 'count of Index rows vs tables selected')
    fonts = {c.font.name for ws in wb.worksheets for row in ws.iter_rows(min_row=1, max_row=min(ws.max_row, 30)) for c in row if c.value is not None}
    L.add(label, 'font of all non-empty cells (first 30 rows of every sheet)', ';'.join(sorted(fonts)), 'Arial', P, 'read back with openpyxl')
    print(label, '| sheets', n_sheet, '| cells compared', cells, '| mismatching sheets', bad)
# the workbook without identifiers must not contain any identifier in any cell (all sheets, all cells)
wb = load_workbook(P_NOID); n_id = 0
for ws in wb.worksheets:
    if ws.title in ('README', 'Index'): continue
    hdr = [str(c.value) for c in ws[1]]
    for row in ws.iter_rows(min_row=2):
        for c, h in zip(row, hdr):
            if c.value is not None and not re.search(r'range|position', h, re.I) and (ID_FULL.match(str(c.value)) or ID_IN.search(str(c.value))): n_id += 1
L.add('workbook without identifiers', 'cells that look like a library identifier', n_id, 0, P_NOID, 'regular expression over every cell of every table sheet')

# ------------------------------------------------------------------ Word copy of FIX_LOG.md (pandoc)
md, dx = f'{OUT}/FIX_LOG.md', f'{OUT}/FIX_LOG.docx'
subprocess.run(['pandoc', md, '-f', 'markdown', '-o', dx], check=True)
def words(p, fmt):
    t = subprocess.run(['pandoc', p, '-f', fmt, '-t', 'plain', '--wrap=none'], capture_output=True, text=True, check=True).stdout
    return len(t.split()), t
nm, tm = words(md, 'markdown'); nd, td = words(dx, 'docx')
L.add('FIX_LOG.docx', 'word count of the Word copy equals the Markdown source (both through pandoc plain text)', nd, nm, dx, 'pandoc -t plain on both files')
for q, lab in [('[AUTHORS:', '[AUTHORS:'), ('\u201c', 'the opening curly quotation mark'), ('P_cons,2', 'P_cons,2'), ('Appendix. Found while checking', 'Appendix. Found while checking')]:
    L.add('FIX_LOG.docx', f'occurrences of {lab} in the Word copy equal the Markdown source', td.count(q), tm.count(q), dx, 'string count in pandoc plain text of both files')
    assert tm.count(q) > 0, q
print('FIX_LOG words:', nm, 'md /', nd, 'docx')
L.save()
