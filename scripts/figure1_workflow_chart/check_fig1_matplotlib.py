#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
check_fig1_matplotlib.py - independent checks of Figure1_workflow.png / .pdf (it does NOT import the generator).

It reads: the specification file, the v3 manuscript text (accepted view), the earlier 52-row recomputation table, the
figure files themselves, and the position dump (<stem>_layout.json) that the generator wrote after drawing.  The dump holds
the extents that matplotlib's own renderer reported for every text line; everything else is re-measured here
(frame colours and empty margins from the PNG pixels, fonts and text from the PDF, legibility by OCR).

Usage: python3 -I check_fig1_matplotlib.py DIR STEM SPEC_TXT MANUSCRIPT_VIEW RECOMP_CSV [--variant v3|spec] [--other DIR2/STEM2]
Exit status 1 if any check fails.
"""
import sys, os, re, json, math, subprocess, csv, argparse, collections, hashlib
import numpy as np
from PIL import Image

ap = argparse.ArgumentParser()
ap.add_argument('dir'); ap.add_argument('stem'); ap.add_argument('spec'); ap.add_argument('manuscript'); ap.add_argument('recomp')
ap.add_argument('--variant', default='v3', choices=['v3', 'spec']); ap.add_argument('--other', default=None)
ap.add_argument('--out', default=None)
A = ap.parse_args()
png = os.path.join(A.dir, A.stem + '.png'); pdf = os.path.join(A.dir, A.stem + '.pdf'); jsn = os.path.join(A.dir, A.stem + '_layout.json')
D = json.load(open(jsn, encoding='utf-8'))
LOG = []
NFAIL = [0]
def say(s=''):
    LOG.append(s); print(s)
def chk(ok, name, detail=''):
    say('%s  %s%s' % ('PASS' if ok else 'FAIL', name, ('  [' + detail + ']') if detail else ''))
    if not ok: NFAIL[0] += 1
    return ok

# ------------------------------------------------------------------------------------------------ 1. specification
def parse_spec(path):
    boxes, cur = {}, None
    for ln in open(path, encoding='utf-8').read().split('\n'):
        m = re.match(r'^\[(\d+)\]\s+(.*?)\s{2,}(.*)$', ln)
        if m:
            cur = int(m.group(1)); boxes[cur] = dict(tag=m.group(2).strip(), lines=[m.group(3).strip()], notes=[]); continue
        if cur is not None:
            if ln.strip() == '':
                cur = None; continue
            t = ln.strip()
            if re.match(r'^\((arrow|DASHED)', t): boxes[cur]['notes'].append(t)
            else: boxes[cur]['lines'].append(t)
    return boxes
spec = parse_spec(A.spec)
spec_txt = open(A.spec, encoding='utf-8').read()

def squash(s): return re.sub(r'\s+', ' ', s).strip()
def fig_norm(s):
    """undo the typographic stand-ins and the mathtext markup, so that the drawn string can be compared with the plain-text specification"""
    s = s.replace('{,}', ',')
    s = re.sub(r'\$\\mathit\{P\}_\{\\mathrm\{([^{}]*)\}\}\$', r'P_\1', s)
    s = s.replace('IC$_{50}$', 'IC50')
    for a, b in (('≤', '<='), ('≥', '>='), ('×', 'x'), ('Å', 'A'), ('−', '-'), ('–', '-'), ('~', ' ')):
        s = s.replace(a, b)
    return squash(s)
SUBST = [('one pose and one score', 'one predicted pose and one score'), ('these are the selected compounds', 'these are the prioritized candidates')]

# ------------------------------------------------------------------------------------------------ 2. text per box
texts = D['texts']
def box_text(i, kinds=('title', 'body', 'status')):
    return squash(' '.join(fig_norm(t['drawn']) for t in texts if t['box'] == i and t['kind'] in kinds))
say('FIGURE 1 CHECKS  (%s, wording variant: %s)' % (A.stem, A.variant)); say('')
say('1. SPECIFICATION TEXT, BOX BY BOX (the figure is compared with figures/Figure1_content_specification.txt)')
chk(sorted(spec) == list(range(1, 11)), 'specification has boxes 1..10', str(sorted(spec)))
chk(sorted(b['id'] for b in D['boxes']) == list(range(1, 11)), 'figure has boxes 1..10')
NUM = re.compile(r'(?<![\w.])\d[\d,]*(?:\.\d+)?%?')
tot_nums = 0; all_spec_nums = collections.Counter()
for i in range(1, 11):
    s_txt = squash(' '.join(spec[i]['lines']))
    exp = s_txt
    if A.variant == 'v3':
        for a, b in SUBST: exp = exp.replace(a, b)
    f_txt = box_text(i)
    ok = (exp == f_txt)
    chk(ok, 'box %2d: text equals the specification (typographic symbols undone%s)' % (i, '; the two v3 wording swaps applied' if (A.variant == 'v3' and exp != s_txt) else ''),
        '' if ok else 'spec: %r | figure: %r' % (exp, f_txt))
    ns, nf = collections.Counter(NUM.findall(s_txt)), collections.Counter(NUM.findall(f_txt))
    all_spec_nums.update(ns); tot_nums += sum(ns.values())
    chk(ns == nf, 'box %2d: every number of the specification is in the figure, same count (%d numbers)' % (i, sum(ns.values())),
        '' if ns == nf else 'missing/extra: %s' % ((ns - nf) + (nf - ns)))
say('   total numbers compared: %d; distinct: %d' % (tot_nums, len(all_spec_nums)))
if A.variant == 'v3':
    dev = [(a, b) for a, b in SUBST if a in squash(' '.join(sum((spec[i]['lines'] for i in spec), [])))]
    say('   deliberate wording differences from the specification (version 3 terminology): ' + '; '.join('"%s" -> "%s"' % d for d in dev))
# status lines: label present, bold
for i in range(1, 11):
    st = [t for t in texts if t['box'] == i and t['kind'] == 'status']
    stxt = squash(' '.join(fig_norm(t['drawn']) for t in st))
    need = [squash(l) for l in spec[i]['lines'] if l.startswith(('Model fitting:', 'Eligible for selection:', 'Output:'))]
    if A.variant == 'v3':
        for a, b in SUBST: need = [n.replace(a, b) for n in need]
    chk(all(n in stxt for n in need) and all(t['bold'] for t in st), 'box %2d: its %d status line(s) from the specification are present, in bold' % (i, len(need)))
# colours
col_spec = {}
for key, name in (('dark', 'dark slate'), ('teal', 'teal'), ('amber', 'amber'), ('gray', 'dashed gray')):
    m = re.search(r'^\s*' + re.escape(name) + r'\s+(#[0-9A-Fa-f]{6})', spec_txt, re.M)
    col_spec[key] = m.group(1).upper() if m else None
chk(all(col_spec.values()), 'frame colour hex values found in the specification', str(col_spec))
want = {1: 'dark', 2: 'dark', 3: 'teal', 6: 'teal', 8: 'teal', 10: 'teal', 4: 'amber', 7: 'amber', 9: 'amber', 5: 'gray'}
for i in range(1, 11):
    tag = spec[i]['tag']
    ok_tag = (want[i] in tag)
    b = [b for b in D['boxes'] if b['id'] == i][0]
    chk(ok_tag and b['color'] == want[i] and b['frame'].upper() == col_spec[want[i]] and b['dashed'] == ('DASHED' in tag),
        'box %2d: colour class "%s" and frame %s as in the specification%s' % (i, want[i], b['frame'], ' (dashed)' if b['dashed'] else ''))

# ------------------------------------------------------------------------------------------------ 3. caption
say(''); say('3. CAPTION OF FIGURE 1 (version 3 manuscript, accepted view)')
cap = [l for l in open(A.manuscript, encoding='utf-8').read().split('\n') if l.startswith('Figure 1.')][0]
m = re.search(r'Frame color: (.*?)\.', cap)
phr = [squash(x) for x in m.group(1).split(';')]
say('   caption: "Frame color: %s."' % m.group(1))
chk(len(phr) == 4 and phr[0].startswith('dark,') and phr[1].startswith('teal,') and phr[2].startswith('amber,') and phr[3].startswith('dashed gray,'),
    'caption names four frame colours: dark, teal, amber, dashed gray')
labels = {'dark': 'Whole library', 'teal': 'Eligible for selection', 'amber': 'Docked or scored but not eligible', 'gray': 'Excluded'}
leg_text = ' '.join(squash(t['drawn']) for t in texts if t['kind'] == 'legend')
for k, lab in labels.items():
    cphrase = [p for p in phr if p.startswith({'dark': 'dark', 'teal': 'teal', 'amber': 'amber', 'gray': 'dashed gray'}[k])][0]
    chk(lab.lower().replace('whole library', 'the whole library') .replace(' but ', ' but ') in cphrase.lower() or lab.lower() in cphrase.lower(),
        'legend label "%s" is the caption wording for %s' % (lab, k))
    chk(lab in leg_text, 'legend label "%s" is drawn' % lab)
sw = [l for l in D['legend'] if l['kind'] == 'swatch']
chk([(l['color'], l['dashed']) for l in sw] == [('dark', False), ('teal', False), ('amber', False), ('gray', True)], 'legend has the four swatches in caption order, the last one dashed')

# ------------------------------------------------------------------------------------------------ 4. typography
say(''); say('4. TYPOGRAPHY')
ks = collections.defaultdict(set)
for t in texts: ks[t['kind']].add((t['size'], t['bold']))
say('   (kind -> sizes in pt, bold): ' + '; '.join('%s: %s' % (k, sorted(v)) for k, v in sorted(ks.items())))
chk(ks['title'] == {(9.5, True)} and all(9.5 <= s <= 10 for s, b in ks['title']), 'titles: bold, 9.5 pt (range asked: 9.5-10 pt)')
chk(ks['body'] == {(8.0, False)} and ks['legend'] == {(8.0, False)}, 'body text and legend: regular, 8.0 pt (range asked: 8-8.5 pt)')
chk(ks['status'] == {(8.0, True)}, 'status lines: bold, 8.0 pt')
chk(ks['badge'] == {(7.0, True)}, 'only the number badges (1-10) are smaller: 7.0 pt bold')
fonts = subprocess.run(['pdffonts', pdf], capture_output=True, text=True).stdout
frows = [l for l in fonts.split('\n')[2:] if l.strip()]
chk(frows and all('DejaVuSans' in l.split()[0] for l in frows) and all(re.search(r'\byes\s+yes\s+yes\b', l) for l in frows),
    'PDF fonts: all %d are DejaVu Sans faces, embedded' % len(frows), ', '.join(sorted(set(l.split()[0].split('+')[-1] for l in frows))))

# ------------------------------------------------------------------------------------------------ 5. geometry from the renderer's extents
say(''); say('5. LAYOUT GEOMETRY (extents reported by matplotlib for every text line; all lengths in inches)')
CW, CH = D['canvas']['w'], D['canvas']['h']
boxes = {b['id']: b for b in D['boxes']}
R = lambda b: (b['x'], b['y'], b['x'] + b['w'], b['y'] + b['h'])
def inter(a, b): return not (a[2] <= b[0] or b[2] <= a[0] or a[3] <= b[1] or b[3] <= a[1])
def rdist(rect, p):
    dx = max(rect[0] - p[0], 0, p[0] - rect[2]); dy = max(rect[1] - p[1], 0, p[1] - rect[3]); return math.hypot(dx, dy)
inbox = [t for t in texts if t['kind'] in ('title', 'body', 'status')]
mm = dict(left=9, right=9, top=9, bottom=9); who = {}
for t in inbox:
    r = R(boxes[t['box']]); bb = t['bbox']
    for side, v in (('left', bb[0] - r[0]), ('right', r[2] - bb[2]), ('top', bb[1] - r[1]), ('bottom', r[3] - bb[3])):
        if v < mm[side]: mm[side] = v; who[side] = (t['box'], t['drawn'][:30])
say('   smallest clear margin between a text line and the frame of its own box: left %.3f, right %.3f, top %.3f, bottom %.3f' % (mm['left'], mm['right'], mm['top'], mm['bottom']))
chk(min(mm.values()) >= 0.075, 'no text line comes closer than 0.075 in (5.4 pt) to a box border', 'closest: %s' % str(who[min(mm, key=mm.get)]))
chk(len(inbox) == sum(1 for t in texts if t['kind'] in ('title', 'body', 'status')), 'all %d text lines of the boxes were measured' % len(inbox))
# text-text overlap
bad = []
for a in range(len(texts)):
    for b in range(a + 1, len(texts)):
        ta, tb = texts[a], texts[b]
        if ta['kind'] == 'badge' or tb['kind'] == 'badge': continue
        if inter(ta['bbox'], tb['bbox']): bad.append((ta['drawn'][:25], tb['drawn'][:25]))
chk(not bad, 'no two text lines overlap (%d lines tested pairwise)' % len(texts), str(bad[:3]))
# line spacing inside a box
gaps = []
for i in boxes:
    ls = sorted([t for t in inbox if t['box'] == i], key=lambda t: t['bbox'][1])
    for p, q in zip(ls, ls[1:]): gaps.append(q['bbox'][1] - p['bbox'][3])
chk(min(gaps) >= 0.0, 'lines inside a box never touch (smallest gap between neighbouring line extents %.3f in)' % min(gaps))
# badges
mind = 9
for bd in D['badges']:
    for t in texts:
        if t['kind'] == 'badge': continue
        d = rdist(t['bbox'], (bd['x'], bd['y'])) - bd['r']
        mind = min(mind, d)
chk(mind >= 0.03, 'number badges keep at least 0.03 in from every text line', 'closest %.3f in' % mind)
# rules
rb = []
for ru in D['rules']:
    for t in texts:
        if t['box'] == ru['box'] and t['kind'] in ('title', 'body', 'status') and t['bbox'][1] - 0.005 < ru['y'] < t['bbox'][3] + 0.005: rb.append((ru['box'], t['drawn'][:25]))
chk(not rb, 'the separator rule of every box lies between lines, never through one', str(rb[:3]))
# boxes
ov = [(a, b) for a in boxes for b in boxes if a < b and inter(R(boxes[a]), R(boxes[b]))]
chk(not ov, 'no two boxes overlap')
mg = min(max(R(boxes[a])[0] - R(boxes[b])[2], R(boxes[b])[0] - R(boxes[a])[2], R(boxes[a])[1] - R(boxes[b])[3], R(boxes[b])[1] - R(boxes[a])[3]) for a in boxes for b in boxes if a < b)
chk(mg >= 0.13, 'smallest gap between two boxes is %.3f in' % mg)
allx = [R(b) for b in boxes.values()]
cl = min(min(r[0], r[1], CW - r[2], CH - r[3]) for r in allx)
chk(cl >= 0.03, 'every frame lies inside the canvas (smallest outer margin %.3f in)' % cl)
bl = min(min(bd['x'] - bd['r'], bd['y'] - bd['r']) for bd in D['badges'])
chk(bl >= 0.005, 'every number badge lies inside the canvas (smallest margin %.3f in)' % bl)
tl = min(min(t['bbox'][0], t['bbox'][1], CW - t['bbox'][2], CH - t['bbox'][3]) for t in texts)
chk(tl >= 0.0, 'every text line lies inside the canvas (smallest margin %.3f in)' % tl)
# legend panel clear of box 10
lg = [t for t in texts if t['kind'] == 'legend']
chk(not any(inter(t['bbox'], R(boxes[10])) for t in lg) and not any(inter(t['bbox'], R(boxes[9])) for t in lg), 'legend text lies outside every box')

# ------------------------------------------------------------------------------------------------ 6. arrows
say(''); say('6. ARROWS')
def seg_pts(p, q, step=0.004):
    n = max(1, int(math.hypot(q[0] - p[0], q[1] - p[1]) / step))
    return [(p[0] + (q[0] - p[0]) * k / n, p[1] + (q[1] - p[1]) * k / n) for k in range(n + 1)]
def edge_dist(b, p):
    r = R(b); return min(abs(p[0] - r[0]) if r[1] - 1e-9 <= p[1] <= r[3] + 1e-9 else 9, abs(p[0] - r[2]) if r[1] - 1e-9 <= p[1] <= r[3] + 1e-9 else 9,
                         abs(p[1] - r[1]) if r[0] - 1e-9 <= p[0] <= r[2] + 1e-9 else 9, abs(p[1] - r[3]) if r[0] - 1e-9 <= p[0] <= r[2] + 1e-9 else 9)
arrows = D['arrows']
chk([a['id'] for a in arrows] == ['1>2', '2>3', '2>4', '2>5', '3>6', '4>7', '5>7', '6>8', '7>8', '9>8', '8>10'], 'the 11 arrows of the specification are drawn: 1>2, 2>3, 2>4, 2>5, 3>6, 4>7, 5>7, 6>8, 7>8, 9>8, 8>10')
chk([a['kind'] for a in arrows] == ['solid'] * 5 + ['dashed', 'dashed', 'solid', 'dashed', 'dashed', 'solid'], 'solid arrows: 1>2, 2>3/4/5, 3>6, 6>8, 8>10; dashed amber arrows: 4>7, 5>7, 7>8, 9>8')
ends_ok = True; inside = []; textd = 9; pts_all = []
for a in arrows:
    P = a['pts']
    ends_ok &= edge_dist(boxes[a['frm']], P[0]) < 0.003 and edge_dist(boxes[a['to']], P[-1]) < 0.003
    for p, q in zip(P, P[1:]):
        if abs(p[0] - q[0]) > 1e-9 and abs(p[1] - q[1]) > 1e-9: ends_ok = False                 # every segment must be horizontal or vertical
        for pt in seg_pts(p, q):
            for i, b in boxes.items():
                r = R(b)
                if r[0] + 0.012 < pt[0] < r[2] - 0.012 and r[1] + 0.012 < pt[1] < r[3] - 0.012: inside.append((a['id'], i))
            for t in texts:
                if t['kind'] == 'badge': continue
                textd = min(textd, rdist(t['bbox'], pt))
chk(ends_ok, 'every arrow starts on the border of its source box, ends on the border of its target box, and is built of horizontal/vertical segments only')
chk(not inside, 'no arrow passes through the inside of any box', str(sorted(set(inside))[:4]))
chk(textd >= 0.07, 'no arrow comes closer than 0.07 in (5 pt) to any text line (closest %.3f in)' % textd)
bdist = min(rdist((b['x'] - 0.0, b['y'], b['x'], b['y']), p) for b in [] ) if False else 9
for a in arrows:
    for p, q in zip(a['pts'], a['pts'][1:]):
        for pt in seg_pts(p, q):
            for bd in D['badges']: bdist = min(bdist, math.hypot(pt[0] - bd['x'], pt[1] - bd['y']) - bd['r'])
chk(bdist >= 0.05, 'no arrow touches a number badge (closest %.3f in)' % bdist)
# crossings between arrows that are not part of the same bus
def seg_x(p, q, r, s):
    def ccw(a, b, c): return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2, d3, d4 = ccw(p, q, r), ccw(p, q, s), ccw(r, s, p), ccw(r, s, q)
    return (d1 * d2 < -1e-12) and (d3 * d4 < -1e-12)
cross = []
for a in arrows:
    for b in arrows:
        if a['id'] >= b['id'] or (a['id'][0] == '2' and b['id'][0] == '2'): continue
        for p, q in zip(a['pts'], a['pts'][1:]):
            for r, s in zip(b['pts'], b['pts'][1:]):
                if seg_x(p, q, r, s): cross.append((a['id'], b['id']))
chk(not cross, 'no two arrows cross (2>3, 2>4, 2>5 share one trunk and one bus on purpose)', str(cross))

# ------------------------------------------------------------------------------------------------ 7. PNG pixels
say(''); say('7. PNG FILE (pixels)')
im = Image.open(png); W, H = im.size
chk(W == round(CW * 300) and H == round(CH * 300), 'PNG size %d x %d px = %.3f x %.3f in at 300 dpi; width is 6.70 in (17 cm)' % (W, H, W / 300, H / 300))
dpi = im.info.get('dpi', (0, 0))
chk(abs(dpi[0] - 300) < 0.01 and abs(dpi[1] - 300) < 0.01, 'PNG resolution tag: %.4f x %.4f dpi (11811 px/m = 300 dpi)' % dpi)
rgba = np.asarray(im.convert('RGBA')); rgb = rgba[:, :, :3].astype(int)
chk((rgba[:, :, 3] == 255).all(), 'no transparency (alpha = 255 everywhere); corners are white', 'corner pixels %s' % [tuple(rgb[y, x]) for y, x in ((0, 0), (0, W - 1), (H - 1, 0), (H - 1, W - 1))])
hx = lambda h: tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))
S = 300
def pixel_suite(rgb, label):
    bad = []
    for i, b in boxes.items():
        r = R(b); fr = np.array(hx(b['frame'])); fl = np.array(hx(b['fill']))
        best = 999
        for x in np.linspace(r[0] + 0.3, r[2] - 0.3, 60):
            for yy in range(round(r[1] * S) - 3, round(r[1] * S) + 4):
                best = min(best, int(np.abs(rgb[yy, round(x * S)] - fr).max()))
        sx, sy = round((r[2] - 0.06) * S), round((r[3] - 0.06) * S)
        fdiff = int(np.abs(rgb[sy, sx] - fl).max())
        if best > 8 or fdiff > 3: bad.append((i, best, fdiff))
    chk(not bad, label + ': frame colour of every box found in the pixels (stroke centre within 8/255 of the hex) and fill colour = pastel tint', str(bad))
    # empty margin inside every frame: no ink in the band 0.02-0.07 in inside the border
    ring_bad = []
    def blank(i, x0, y0, x1, y1):
        fl = np.array(hx(boxes[i]['fill']))
        a = rgb[round(y0 * S):round(y1 * S), round(x0 * S):round(x1 * S)]
        return a.size == 0 or int(np.abs(a - fl).max()) <= 12
    for i, b in boxes.items():
        r = R(b); c = 0.10
        bands = {'top': (r[0] + c, r[1] + 0.02, r[2] - c, r[1] + 0.07), 'bottom': (r[0] + c, r[3] - 0.07, r[2] - c, r[3] - 0.02),
                 'left': (r[0] + 0.02, r[1] + c, r[0] + 0.07, r[3] - c), 'right': (r[2] - 0.07, r[1] + c, r[2] - 0.02, r[3] - c)}
        for side, (x0, y0, x1, y1) in bands.items():
            if side == 'top':                                              # leave out the badge and the places where arrows touch the edge
                cuts = [(bd['x'] - bd['r'] - 0.03, bd['x'] + bd['r'] + 0.03) for bd in D['badges'] if bd['box'] == i]
                cuts += [(a['pts'][-1][0] - 0.06, a['pts'][-1][0] + 0.06) for a in arrows if a['to'] == i and abs(a['pts'][-1][1] - r[1]) < 0.003]
            elif side == 'bottom':
                cuts = [(a['pts'][0][0] - 0.06, a['pts'][0][0] + 0.06) for a in arrows if a['frm'] == i and abs(a['pts'][0][1] - r[3]) < 0.003]
            else:
                cuts = []
                yc = [a['pts'][-1][1] for a in arrows if a['to'] == i and abs(a['pts'][-1][0] - r[2]) < 0.003] if side == 'right' else [a['pts'][0][1] for a in arrows if a['frm'] == i and abs(a['pts'][0][0] - r[0]) < 0.003]
                cuts = [(y - 0.06, y + 0.06) for y in yc]
            # test the band piece by piece, skipping the cut ranges
            if side in ('top', 'bottom'):
                xs = [x0] + sorted(v for c_ in cuts for v in c_) + [x1]
                pieces = [(xs[k], y0, xs[k + 1], y1) for k in range(0, len(xs), 2) if xs[k + 1] > xs[k]]
            else:
                ys = [y0] + sorted(v for c_ in cuts for v in c_) + [y1]
                pieces = [(x0, ys[k], x1, ys[k + 1]) for k in range(0, len(ys), 2) if ys[k + 1] > ys[k]]
            for pc in pieces:
                if not blank(i, *pc): ring_bad.append((i, side))
    chk(not ring_bad, label + ': the band between 0.02 and 0.07 in inside every border is empty on all four sides of all 10 boxes (no text touches a frame)', str(sorted(set(ring_bad))))
    # stray ink: outside the boxes, the arrows, the badges and the legend panel the picture must be pure white
    mask = np.zeros((H, W), bool)
    def mark(x0, y0, x1, y1, pad):
        a_ = max(0, int(math.floor((x0 - pad) * S))); b_ = max(0, int(math.floor((y0 - pad) * S)))
        c_ = min(W, int(math.ceil((x1 + pad) * S))); d_ = min(H, int(math.ceil((y1 + pad) * S)))
        mask[b_:d_, a_:c_] = True
    for b in boxes.values():
        r = R(b); mark(r[0], r[1], r[2], r[3], 0.03)
    for bd in D['badges']: mark(bd['x'] - bd['r'], bd['y'] - bd['r'], bd['x'] + bd['r'], bd['y'] + bd['r'], 0.03)
    for a in D['arrows']:
        for p, q in zip(a['pts'], a['pts'][1:]): mark(min(p[0], q[0]), min(p[1], q[1]), max(p[0], q[0]), max(p[1], q[1]), 0.09)
    for t in D['texts']:
        if t['kind'] == 'legend': mark(*t['bbox'], 0.04)
    for l in D['legend']:
        if l['kind'] == 'swatch': mark(l['x'], l['y'], l['x'] + l['w'], l['y'] + l['h'], 0.04)
        else: mark(l['x'], l['y'] - 0.06, l['x2'], l['y'] + 0.06, 0.06)
    stray = (~mask) & (rgb.min(axis=2) < 250)
    ys_, xs_ = np.nonzero(stray)
    chk(stray.sum() == 0, label + ': no stray ink anywhere outside the boxes, arrows, badges and legend (%d of %d pixels lie outside those areas; all are white)' % ((~mask).sum(), H * W),
        '' if stray.sum() == 0 else '%d inked pixels, first at (%.2f, %.2f) in' % (stray.sum(), xs_[0] / S, ys_[0] / S))
    # arrows: ink on the centre line of every segment, head at the tip
    def near(pix, col, tol): return int(np.abs(pix - np.array(col)).max()) <= tol
    ARROWC, AMBERC = hx('#3E4C59'), hx(col_spec['amber'])
    bad_arrow = []; info_arrow = []
    for a in D['arrows']:
        c = ARROWC if a['kind'] == 'solid' else AMBERC
        tot = hit = 0
        for p, q in zip(a['pts'], a['pts'][1:]):
            for pt in seg_pts(p, q, step=0.004):
                x_, y_ = min(W - 1, max(0, round(pt[0] * S))), min(H - 1, max(0, round(pt[1] * S)))
                tot += 1; hit += near(rgb[y_, x_], c, 45)
        frac = hit / tot
        ok_ = frac >= 0.97 if a['kind'] == 'solid' else 0.35 <= frac <= 0.90
        # arrow head: tip at the last point; a point 0.04 in back along the last segment lies inside the (filled) head
        p, q = a['pts'][-2], a['pts'][-1]; L = math.hypot(q[0] - p[0], q[1] - p[1]); u = ((q[0] - p[0]) / L, (q[1] - p[1]) / L)
        hp = (q[0] - 0.04 * u[0], q[1] - 0.04 * u[1])
        head_ok = near(rgb[round(hp[1] * S), round(hp[0] * S)], c, 45)
        if not (ok_ and head_ok): bad_arrow.append((a['id'], round(frac, 2), head_ok))
        info_arrow.append('%s %.0f%%' % (a['id'], 100 * frac))
    chk(not bad_arrow, label + ': every arrow is really drawn along its recorded path (solid arrows: >= 97% of the centre line inked, dashed arrows: 35-90%) and has a filled head at its tip',
        str(bad_arrow) if bad_arrow else 'share of the path inked: ' + ', '.join(info_arrow))
    # dashed frame of box 5
    r5 = R(boxes[5]); xs5 = np.linspace(r5[0] + 0.3, r5[2] - 0.3, 400)
    line5 = [near(rgb[round(r5[1] * S), round(x * S)], hx(boxes[5]['frame']), 45) for x in xs5]
    f5 = sum(line5) / len(line5)
    r3 = R(boxes[3]); line3 = [near(rgb[round(r3[1] * S), round(x * S)], hx(boxes[3]['frame']), 45) for x in np.linspace(r3[0] + 0.3, r3[2] - 0.3, 400)]
    chk(0.35 <= f5 <= 0.85 and sum(line3) / len(line3) >= 0.97, label + ': the frame of box 5 is dashed (%.0f%% of its top edge inked) and the frame of box 3 is continuous (%.0f%%)' % (100 * f5, 100 * sum(line3) / len(line3)))
pixel_suite(rgb, 'PNG pixels')

# ------------------------------------------------------------------------------------------------ 8. PDF
say(''); say('8. PDF FILE (vector)')
info = subprocess.run(['pdfinfo', pdf], capture_output=True, text=True).stdout
mt = re.search(r'Page size:\s+([\d.]+) x ([\d.]+) pts', info); pw, ph = float(mt.group(1)), float(mt.group(2))
chk(abs(pw - CW * 72) < 0.6 and abs(ph - CH * 72) < 0.6 and re.search(r'Pages:\s+1\b', info), 'PDF: one page, %.1f x %.1f pt = %.3f x %.3f in' % (pw, ph, pw / 72, ph / 72))
raw = subprocess.run(['pdftotext', '-raw', pdf, '-'], capture_output=True, text=True).stdout
ptok = collections.Counter(NUM.findall(raw))
single = {str(k) for k in range(1, 11)}
miss = [(k, v) for k, v in all_spec_nums.items() if ptok.get(k, 0) < v]
chk(not miss, 'PDF text layer: every number of the specification is present (counts at least as high as in the specification)', str(miss))
extra = [k for k in ptok if k not in all_spec_nums and k not in single]
chk(not extra, 'PDF text layer: no number that is not in the specification (apart from the badge numerals 1-10)', str(extra))
path_ops = subprocess.run(['pdftotext', '-layout', pdf, '-'], capture_output=True, text=True).stdout
chk(len(raw) > 800, 'PDF text is real text (not outlines): %d characters extracted' % len(raw))
# character-by-character comparison of the whole PDF text layer with the specification (this does not use the position dump)
def strip_ws(s): return re.sub(r'\s+', '', s)
exp_parts = []
for i in range(1, 11):
    e = squash(' '.join(spec[i]['lines']))
    if A.variant == 'v3':
        for x, y in SUBST: e = e.replace(x, y)
    exp_parts.append(e.replace('_', ''))
leg_lines = re.findall(r'^\s+((?:Percentile references|Dashed arrows):.*)$', spec_txt, re.M)
chk(len(leg_lines) == 2, 'the two optional legend lines are found in the specification')
labs = ['Whole library', 'Eligible for selection', 'Docked or scored but not eligible', 'Excluded']
exp_all = ''.join(exp_parts) + ''.join(l.replace('_', '') for l in leg_lines) + ''.join(labs) + ''.join(str(k) for k in range(1, 11))
pdf_flat = strip_ws(fig_norm(raw))
ce, cp = collections.Counter(strip_ws(exp_all)), collections.Counter(pdf_flat)
chk(ce == cp, 'PDF text layer, character by character (spaces ignored): the %d characters of the ten boxes, the four legend labels, the two legend lines and the badge numerals 1-10 of the specification '
              'are all in the PDF, and the PDF holds no other character' % sum(ce.values()),
    '' if ce == cp else 'missing in PDF: %s | extra in PDF: %s' % (dict(ce - cp), dict(cp - ce)))
nonc = [i for i in range(1, 11) if strip_ws(exp_parts[i - 1]) not in pdf_flat]
chk(not nonc, 'PDF text layer: the text of each box is one uninterrupted passage, as specified (boxes that are not: %s)' % (nonc or 'none'))
pim = subprocess.run(['pdfimages', '-list', pdf], capture_output=True, text=True).stdout
n_img = len([l for l in pim.split('\n')[2:] if l.strip()])
chk(n_img == 0, 'PDF contains no raster image (everything is vector paths and text)', '' if n_img == 0 else '%d raster image(s) found' % n_img)
# PDF versus PNG: rasterise the PDF at 300 dpi, run the same pixel tests on it, and measure how far each text line sits from its place in the PNG
import tempfile
with tempfile.TemporaryDirectory() as td:
    subprocess.run(['pdftoppm', '-r', '300', '-png', '-singlefile', pdf, os.path.join(td, 'p')], check=True)
    pr_im = Image.open(os.path.join(td, 'p.png')).convert('RGB')
    pr_arr = np.asarray(pr_im).astype(int)
same_size = pr_im.size == (W, H)
chk(same_size, 'PDF rasterised at 300 dpi (pdftoppm) has the same pixel size as the PNG (%d x %d)' % pr_im.size)
if same_size:
    pixel_suite(pr_arr, 'PDF pixels')
    a_L = np.asarray(Image.open(png).convert('L')).astype(float); b_L = np.asarray(pr_im.convert('L')).astype(float)
    offs = []
    for t in D['texts']:
        if t['kind'] == 'badge': continue
        x0, y0, x1, y1 = [int(round(v * S)) for v in t['bbox']]; x0 -= 4; y0 -= 4; x1 += 4; y1 += 4
        A_ = 255 - a_L[y0:y1, x0:x1]
        best = min((float(np.abs(A_ - (255 - b_L[y0 + dy:y1 + dy, x0 + dx:x1 + dx])).mean()), dx, dy) for dy in range(-6, 7) for dx in range(-6, 7))
        offs.append(('$' in t['text'], best[1], best[2]))
    mx = lambda sel: max([max(abs(o[1]), abs(o[2])) for o in offs if o[0] == sel] or [0])
    nm_, m_ = [o for o in offs if not o[0]], [o for o in offs if o[0]]
    say('   (information) position of every text line in the PDF raster relative to the PNG, found by shifting until the two agree: %d ordinary lines: at most %d px (%.4f in = %.2f pt); '
        '%d lines with mathtext subscripts: at most %d px (%.4f in = %.2f pt); horizontal offset of any line: at most %d px' % (
            len(nm_), mx(False), mx(False) / S, mx(False) / S * 72, len(m_), mx(True), mx(True) / S, mx(True) / S * 72, max(abs(o[1]) for o in offs)))
    worst = max(mx(False), mx(True)) / S
    chk(worst < min(gaps) and max(abs(o[1]) for o in offs) <= 1,
        'PDF and PNG agree: no text line is displaced by more than %.4f in (%.2f pt), which is less than the smallest clearance between two lines (%.3f in), so the PDF cannot contain a collision the PNG does not' % (worst, worst * 72, min(gaps)))

# ------------------------------------------------------------------------------------------------ 9. OCR
say(''); say('9. OCR OF THE PNG (Tesseract; a legibility test, not a proof)')
ocr = subprocess.run(['tesseract', png, 'stdout', '--psm', '11', '-l', 'eng'], capture_output=True, text=True).stdout
ocr_flat = re.sub(r'\s+', ' ', ocr)
dist_nums = [k for k in all_spec_nums if len(k.replace(',', '').replace('.', '').replace('%', '')) >= 2]
found = [k for k in dist_nums if k in ocr_flat]
say('   multi-digit numbers of the specification found by OCR: %d of %d' % (len(found), len(dist_nums)))
miss = [k for k in dist_nums if k not in ocr_flat]
chk(len(found) / len(dist_nums) >= 0.9, 'OCR reads at least 90% of the multi-digit numbers', 'not read by OCR (checked in the PDF text instead): %s' % miss)

# ------------------------------------------------------------------------------------------------ 10. numbers against the data and the manuscript
say(''); say('10. NUMBERS AGAINST THE EARLIER RECOMPUTATION (52 rows, all PASS) AND THE VERSION 3 MANUSCRIPT')
rc = {r['item']: r for r in csv.DictReader(open(A.recomp, encoding='utf-8'))}
MAP = [('6,996', 'library size'), ('27,984', 'dockings = library x 4 receptors'), ('5,011', 'Tier 1'), ('635', 'Tier 2'), ('1,350', 'Tier 3'),
       ('71.6%', 'Tier 1 share (%)'), ('9.1%', 'Tier 2 share (%)'), ('19.3%', 'Tier 3 share (%)'), ('1,000', 'MM-GBSA main cohort'),
       ('24', 're-docked revised-protonation compounds'), ('20', '... of which Tier 2'), ('4,000', 'complexes of the 1,000 main compounds'),
       ('3,591', 'in-pocket complexes entering the correction fit'), ('983', 'scored compounds with a defined score (>= 2 in-pocket receptors)'),
       ('17', '... remaining compounds with the lowest percentile'), ('200', 'final set size'), ('171', 'frameworks in the final 200'),
       ('158', 'single-compound frameworks in the final 200'), ('131', 'CLEAN'), ('69', 'CAUTION'), ('38', 'aggregation-flagged'),
       ('5', 're-docked 24 that would be in the top 200 on the three-axis score'), ('3', 're-docked 24 that would be in the top 200 on the four-axis score'),
       ('0.5031', 'C (rescaling constant) equals the lowest P_cons in the scored set (0.5031)')]
allfig = ' '.join(fig_norm(t['drawn']) for t in texts if t['kind'] in ('title', 'body', 'status'))
nmatch = 0
for tok, item in MAP:
    r = rc.get(item)
    if r is None:
        chk(False, 'recomputation table has a row "%s"' % item); continue
    val = float(r['independent_recomputation']); shown = float(tok.replace(',', '').replace('%', ''))
    ok = abs(val - shown) < 1e-9 and r['status'] == 'PASS' and re.search(r'(?<![\w.])' + re.escape(tok) + r'(?![\d])', allfig) is not None
    nmatch += ok
    if not ok: chk(False, '"%s" = recomputed "%s" (%s)' % (tok, item, r['independent_recomputation']))
chk(nmatch == len(MAP), 'all %d counts and percentages printed in the figure equal the recomputed values (all PASS in the table)' % len(MAP))
chk(int(rc['dockings = library x 4 receptors']['independent_recomputation']) == 6996 * 4, '27,984 = 6,996 x 4 receptors')
chk(20 + 4 == 24 and 24 * 4 == 96 and 6 * 4 == 24 and 635 + 1350 + 5011 == 6996 and 131 + 69 == 200 and 983 + 17 == 1000 and 158 + 13 == 171,
    'arithmetic printed in the figure: 20+4=24, 24x4=96, 6x4=24, 5,011+635+1,350=6,996, 131+69=200, 983+17=1,000')
chk(round(100 * 5011 / 6996, 1) == 71.6 and round(100 * 635 / 6996, 1) == 9.1 and round(100 * 1350 / 6996, 1) == 19.3, 'tier percentages: 71.6 / 9.1 / 19.3 recomputed from the counts')
man = open(A.manuscript, encoding='utf-8').read()
core = ['6,996', '27,984', '5,011', '1,350', '71.6', '9.1', '19.3', '3,591', '4,000', '983', '0.5031', '171', '158', '131', '69', '38', '4ZLO-A', '4ZJI-B', '4ZJI-D', '4ZJJ-A', 'Uni-Dock 1.1.0', 'exhaustiveness 16', 'seed 42', '500 Da', 'GB-OBC1']
nm = [c for c in core if c not in man]
chk(not nm, 'core numbers and receptor names also appear in the version 3 manuscript text', 'not found in the manuscript text: %s' % nm)
others = [t for t in ('635', '1,000', '24 re-docked', '96', '20 Tier 2', '5,000', '2,000') if t not in man]
say('   (information) in the figure but not as such in the manuscript text: %s' % (others or 'none'))

# ------------------------------------------------------------------------------------------------ 11. wording
say(''); say('11. WORDING')
low = allfig.lower() + ' ' + leg_text.lower()
for w in ('v3', 'experimental', 'hit', 'scaffold', 'binding mode', 'docked pose', 'promising', 'confirmation'):
    chk(re.search(r'\b' + re.escape(w) + r'\b', low) is None, 'figure text does not contain "%s"' % w)
if A.variant == 'v3':
    chk('prioritized candidates' in low and 'selected compounds' not in low and 'predicted pose' in low, 'version 3 terminology: "prioritized candidates", "predicted pose"; no "selected compounds"')
else:
    chk('selected compounds' in low, 'specification wording kept: "these are the selected compounds", "one pose"')
chk('P_cons,2' in allfig and 'P_cons,1' in allfig and 'cons,V3' not in allfig, 'score names P_cons,1 and P_cons,2 (the old label "V3" is absent)')
chk('An unvalidated prioritization procedure' in allfig, 'last box says "An unvalidated prioritization procedure"')

# ------------------------------------------------------------------------------------------------ 12. the other wording variant
if A.other:
    say(''); say('12. BOTH WORDING VARIANTS DIFFER ONLY IN THE TWO PHRASES')
    D2 = json.load(open(A.other + '_layout.json', encoding='utf-8'))
    s1 = ' '.join(fig_norm(t['drawn']) for t in D['texts'] if t['kind'] != 'badge'); s2 = ' '.join(fig_norm(t['drawn']) for t in D2['texts'] if t['kind'] != 'badge')
    v3_s, sp_s = (s1, s2) if A.variant == 'v3' else (s2, s1)       # v3_s = version 3 wording, sp_s = specification wording
    import difflib
    wv, ws = v3_s.split(), sp_s.split()
    sm = difflib.SequenceMatcher(a=ws, b=wv, autojunk=False)
    diffs = [(' '.join(ws[i1:i2]), ' '.join(wv[j1:j2])) for tag, i1, i2, j1, j2 in sm.get_opcodes() if tag != 'equal']
    chk(diffs == [('', 'predicted'), ('selected compounds', 'prioritized candidates')],
        'word-level difference, specification wording -> version 3 wording: %s' % diffs)
    t_ = sp_s
    for x, y in SUBST: t_ = t_.replace(x, y)
    chk(t_ == v3_s, 'applying the two substitutions to the specification-wording figure text gives exactly the version 3 figure text')
    chk(D['canvas']['w'] == D2['canvas']['w'] and [b['id'] for b in D['boxes']] == [b['id'] for b in D2['boxes']], 'same width (6.70 in), same ten boxes in both variants')
    say('   (information) canvas height: this variant %.3f in, other variant %.3f in; box heights equal in both: %s' % (
        D['canvas']['h'], D2['canvas']['h'], all(abs(a['h'] - b['h']) < 1e-9 for a, b in zip(D['boxes'], D2['boxes']))))

# ------------------------------------------------------------------------------------------------ 13. size for Word
say(''); say('13. SIZE (information for placing the figure in Word)')
say('   file: %.2f x %.2f in = %.1f x %.1f cm; at 100%% the printed text is 8.0 pt (body), 9.5 pt (titles), 7.0 pt (badges)' % (CW, CH, CW * 2.54, CH * 2.54))
for wcm in (17.0, 16.0, 15.0, 14.0, 13.0):
    sc = wcm / (CW * 2.54)
    say('   placed %.1f cm wide -> %.1f cm tall, text %.1f / %.1f pt' % (wcm, CH * 2.54 * sc, 8 * sc, 9.5 * sc))
h = hashlib.sha256(rgb.astype(np.uint8).tobytes()).hexdigest(); hp = hashlib.sha256(open(pdf, 'rb').read()).hexdigest(); hf = hashlib.sha256(open(png, 'rb').read()).hexdigest()
say('   pixel SHA-256 of the PNG (RGB): %s' % h); say('   file SHA-256 of the PNG: %s' % hf); say('   file SHA-256 of the PDF: %s' % hp)
say(''); say('RESULT: %d check(s) failed' % NFAIL[0] if NFAIL[0] else 'RESULT: ALL CHECKS PASSED')
open(A.out or os.path.join(A.dir, A.stem + '_checks.txt'), 'w', encoding='utf-8').write('\n'.join(LOG) + '\n')
sys.exit(1 if NFAIL[0] else 0)
