#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# VERSION 3.2: this is make_fig1_matplotlib.py of version 3.1 with ONE change. The three bottom lines of box 10 ("An unvalidated
# prioritization procedure" / "Eligible for selection:" / "yes - these are the prioritized candidates") are replaced by the single bold
# status line "Output: 200 prioritized candidates for experimental validation". To keep that line on ONE line, the legend column
# (GRID wleg) is 0.10 in narrower (2.40 -> 2.30), which makes box 10 0.10 in wider. Nothing else differs.
# Run: python3 -I make_fig1_matplotlib_v3_2.py OUTDIR --stem Figure1_workflow_v3_2   (the --wording spec variant is not used).
"""
make_fig1_matplotlib.py  -  Figure 1 (screening workflow and role of each compound group), drawn with matplotlib only
(no Graphviz).  Content = figures/Figure1_content_specification.txt (written 7 December 2026), box by box.

Everything is placed on an explicit coordinate grid in inches (1 data unit = 1 inch, origin at the top-left corner of
the canvas, y pointing down in the tables; the drawing code flips y).  Nothing is positioned by an automatic graph layout:
  * the column widths and gaps are the numbers in GRID below,
  * line breaks inside a box are found once, by a minimum-raggedness search on the MEASURED width of every word
    (same font file and size as the drawing), so no line is wider than the box allows and no last line is a stub,
  * the height of a box is the sum of its measured lines plus fixed padding; all boxes of a row get the height of the
    tallest one of that row,
  * every arrow is a polyline of explicit points that runs only in the gaps between boxes.
After drawing, the script writes the position of every box, text line, arrow and rule to JSON/CSV so that a separate
program (check_fig1_matplotlib.py) can measure text against borders and arrows without trusting this script.

Typography: DejaVu Sans, titles 9.5 pt bold, body 8 pt regular, status lines 8 pt bold.  Mathtext (DejaVu Sans fontset)
gives the italic P with an upright subscript and the subscript 50 of IC50, as the specification asks.
Typographic stand-ins of the plain-text specification are set as real symbols: <= >= -> (<=, >=), x -> (multiplication sign),
"25 A" -> 25 angstrom, "(1 - C)" -> minus sign, spaced hyphen used as a dash -> en dash.  '~' in the strings below is a tie
(non-breaking space); it is drawn as an ordinary space.

Usage:   python3 -I make_fig1_matplotlib.py OUTDIR [--wording v3|spec] [--stem Figure1_workflow]
  --wording v3   (default) two phrases follow the revised terminology of version 3:
                    "Output: one predicted pose ..."  and  "... these are the prioritized candidates"
  --wording spec the literal wording of the specification file: "one pose" and "these are the selected compounds"
Nothing else differs between the two.
"""
import sys, os, json, csv, math, argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle
from matplotlib.path import Path

# ------------------------------------------------------------------------------------------------ 0. constants
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'mathtext.fontset': 'dejavusans',
    'pdf.fonttype': 42, 'ps.fonttype': 42,                       # real (TrueType) text in the PDF
    'text.hinting': 'none', 'text.hinting_factor': 1,            # same metrics in every backend
    'savefig.facecolor': 'white', 'figure.facecolor': 'white', 'axes.facecolor': 'white',
})
DPI = 300
W_IN = 6.70                      # figure width = 17 cm (full journal width)
MARGIN = 0.045                   # blank space between the canvas edge and the outermost frame: left, right, bottom (in)
MARGIN_TOP = 0.10                # same at the top: the number badges sit half above the first row of frames (in)
X0, X1 = MARGIN, W_IN - MARGIN   # left and right edge of the drawing (in)
TOTAL = X1 - X0                  # 6.61 in
GX = 0.14                        # gap between boxes of the same row (in)
GY = 0.27                        # gap between rows = room for the arrows (in)
GB = 0.42                        # gap between row 1 and the tier row (holds the bus that splits into the three tiers)
G12 = 0.42                       # gap between box 1 and box 2 (holds the horizontal arrow)
G89 = 0.42                       # gap between box 8 and box 9 (holds the horizontal dashed arrow)
PADX, PADT, PADB = 0.115, 0.125, 0.105   # inner padding of a box (in)
FT, FB = 9.5, 8.0                # font sizes (pt): titles, body/status/legend
PITCH_T, PITCH_B = 12.2, 10.8    # line pitch (pt)
GAP_TB, GAP_PP, GAP_BS, GAP_SS = 3.5, 2.5, 6.5, 2.2   # title->body, paragraph->paragraph, body->status, status->status (pt)
RULE_LW, FRAME_LW, ARROW_LW = 0.6, 1.4, 1.2
HEAD_L, HEAD_W, MUT = 0.9, 0.34, 8.0     # arrow head: length, half-width (x mutation scale, pt)
HEAD_IN = HEAD_L * MUT / 72.0            # head length in inches (0.100)
ASC, DESC = 0.76, 0.236                  # DejaVu Sans ascender / descender (em)
BADGE_R = 0.088                          # radius of the number badge on the corner of each box (in)

# the four frame colours of the caption: dark, teal, amber, dashed gray (hex values: specification file, "FRAME COLOURS")
COL = {'dark': '#323F4B', 'teal': '#0B7285', 'amber': '#B45F06', 'gray': '#616E7C'}
def tint(hexc, t):
    r, g, b = (int(hexc[i:i + 2], 16) for i in (1, 3, 5))
    return '#%02X%02X%02X' % tuple(round(255 - t * (255 - v)) for v in (r, g, b))
TINT = {'dark': 0.13, 'teal': 0.16, 'amber': 0.17, 'gray': 0.12}     # pastel fill = this share of the frame colour + white
FILL = {k: tint(COL[k], TINT[k]) for k in COL}
INK, BODY, ARROW = '#1F2933', '#323F4B', '#3E4C59'

# explicit grid: widths of the columns (in).  Rows 3 and 4 share the three tier columns, row 5 has its own split.
GRID = dict(w1=3.00, w3=2.11, w4=2.11, w8=3.80, wleg=2.30)   # w2 = rest of row 1; w5 = rest of the tier row; w9 = rest of row 4; box 10 = row 5 minus legend

# ------------------------------------------------------------------------------------------------ 1. content
def P(sub):
    return r'$\mathit{P}_{\mathrm{%s}}$' % sub.replace(',', '{,}')

def build_content(wording):
    PD, PC, PG, PB, PC1, PC2 = P('dock'), P('contact'), P('geo'), P('gbsa'), P('cons,1'), P('cons,2')
    out_pose = 'one pose' if wording == 'spec' else 'one predicted pose'
    final_el = 'these are the selected compounds' if wording == 'spec' else 'these are the prioritized candidates'
    MF = 'Model~fitting: '
    EL = 'Eligible~for~selection: '
    B = []
    B.append(dict(id=1, color='dark', title='Screening library: 6,996 compounds',
                  body=['5,000-compound diversity set + 2,000-compound cysteine-protease-focused set, merged, duplicates removed'],
                  status=[MF + 'yes~– all 6,996 (docking Z-scores; size and logP regression of the docking score)',
                          EL + 'Tier~1~only (below)']))
    B.append(dict(id=2, color='dark', title='Ensemble docking: 27,984 dockings (6,996~compounds × 4~receptors)',
                  body=['4ZLO-A, 4ZJI-B, 4ZJI-D (Gln413~modeled~as~Ala), 4ZJJ-A; Uni-Dock~1.1.0 (Vina scoring), exhaustiveness~16, '
                        'seed~42, 25~Å~box; highest-ranked pose and score kept per compound and receptor'],
                  status=['Output: %s and one score per compound and receptor' % out_pose]))
    B.append(dict(id=3, color='teal', title='Tier~1: 5,011 (71.6%)',
                  body=['MW~≤~500~Da, no high-risk alert, no unresolved protonation warning; percentile reference of '
                        '%s, %s and %s' % (PD, PC, PG)],
                  status=[MF + 'yes~– docking fit only', EL + 'yes']))
    B.append(dict(id=4, color='amber', title='Tier~2: 635 (9.1%)',
                  body=['borderline protonation assignment; docked, not ranked; 20~of~them re-docked (box~7)'],
                  status=[MF + 'yes~– docking fit only', EL + 'no']))
    B.append(dict(id=5, color='gray', dashed=True, title='Tier~3: 1,350 (19.3%)',
                  body=['high-risk alert, MW~>~500~Da or implausible formal charge; excluded from prioritization; '
                        '4~of~them re-docked (box~7)'],
                  status=[MF + 'yes~– docking fit only', EL + 'no~(excluded)']))
    B.append(dict(id=6, color='teal', title='Stage~1: three-axis consensus (Tier~1)',
                  body=['%s~=~min(%s, %s, %s);' % (PC1, PD, PC, PG), '5,011~ranked; the best 1,000 pass to MM-GBSA'],
                  status=[MF + 'no~new~model (percentiles~within~Tier~1)']))
    B.append(dict(id=7, color='amber', title='24~re-docked compounds (20~Tier~2, 4~Tier~3)',
                  body=['revised protonation state; 96~complexes scored with the same correction, placed against the percentile '
                        'distribution of the 983~main-cohort scores; if they had been eligible, 5~would reach the top~200 on the '
                        'three-axis score and 3~on the four-axis score'],
                  status=[MF + 'no (outside~the~MM-GBSA~fit)', EL + 'no (never~ranked)']))
    B.append(dict(id=8, color='teal', title='MM-GBSA rescoring: best 1,000 Tier-1 compounds',
                  body=['4,000~complexes (GB-OBC1, one minimized structure each); 3,591~in-pocket complexes fit the per-receptor '
                        'correction; 983~compounds have a score (≥~2~in-pocket receptors), the other 17~get the lowest '
                        'percentile; percentiles are taken within each net-charge class'],
                  status=[MF + 'yes (correction, charge-class~percentiles)', EL + 'yes']))
    B.append(dict(id=9, color='amber', title='6~reference inhibitors (dibenzodiazepines)',
                  body=['24~complexes scored with the same correction; energies compared with reported IC$_{50}$ values (n~=~6)'],
                  status=[MF + 'no (outside~the~MM-GBSA~fit)', EL + 'no (never~ranked)']))
    B.append(dict(id=10, color='teal', title='Final four-axis score and the 200~prioritized candidates',
                  body=['%s~=~min(%s, %s, %s, %s); %s~=~C~+~(1~−~C)~× within-class percentile, C~=~0.5031'
                        % (PC2, PD, PC, PG, PB, PB),
                        'selected only from the 1,000~MM-GBSA-scored Tier-1 compounds (the re-docked 24 and the references cannot enter)',
                        '171~Bemis-Murcko frameworks (158~with a single compound); 131~CLEAN and 69~CAUTION annotations, '
                        '38~of the CAUTION set aggregation-flagged'],
                  status=['Output: 200~prioritized candidates for experimental validation']))   # v3.2: replaces the three lines "An unvalidated prioritization procedure / Eligible for selection: / yes – these are the prioritized candidates"
    legend = dict(
        swatches=[('dark', 'Whole library', False), ('teal', 'Eligible for selection', False),
                  ('amber', 'Docked or scored but not eligible', False), ('gray', 'Excluded', True)],
        dashed='Dashed arrows: groups that are re-docked or scored but cannot be selected.',
        percentile='Percentile references: Tier~1 for the three first-stage axes; the 983~compounds with a defined MM-GBSA score, '
                   'within each net-charge class, for %s.' % PB)
    return B, legend

# ------------------------------------------------------------------------------------------------ 2. measuring and wrapping
class Measurer:
    """width of a string in inches, from the same renderer, font and size as the final drawing"""
    def __init__(self):
        self.fig = plt.figure(figsize=(W_IN, 3.0), dpi=DPI)
        self.r = self.fig.canvas.get_renderer()
        self.cache = {}
    def w(self, s, size, bold):
        key = (s, size, bold)
        if key not in self.cache:
            prop = FontProperties(family='DejaVu Sans', size=size, weight='bold' if bold else 'normal')
            txt = s.replace('~', ' ')
            wpx, _, _ = self.r.get_text_width_height_descent(txt, prop, '$' in txt)
            self.cache[key] = wpx / DPI
        return self.cache[key]
    def space(self, size, bold):
        return self.w('a a', size, bold) - self.w('aa', size, bold)

def wrap(M, text, size, bold, max_w):
    """line breaking on measured widths: fewest lines first, then the most even lines (sum of squared slack of ALL lines,
    the last one included), so short boxes never end in a one-word stub."""
    toks = text.split(' ')
    n = len(toks)
    sp = M.space(size, bold)
    ww = [M.w(t, size, bold) for t in toks]
    def lw(i, j):
        return sum(ww[i:j]) + sp * (j - i - 1)
    INF = (10 ** 9, 1e18)
    best = [INF] * (n + 1); best[0] = (0, 0.0); prv = [0] * (n + 1)
    for j in range(1, n + 1):
        for i in range(j - 1, -1, -1):
            w = lw(i, j)
            if w > max_w and i < j - 1:
                break
            if best[i] == INF:
                continue
            cost = 1e6 if w > max_w else ((max_w - w) / max_w) ** 2      # a single token wider than the box: flagged by the checks
            cand = (best[i][0] + 1, best[i][1] + cost)
            if cand < best[j]:
                best[j] = cand; prv[j] = i
    lines, j = [], n
    while j > 0:
        i = prv[j]; lines.append(' '.join(toks[i:j])); j = i
    return lines[::-1]

def wrap_status(M, text, size, bold, max_w):
    """status lines ("Model fitting: ...", "Eligible for selection: ..."): one line if it fits; otherwise the label stands on
    its own line and the value follows underneath, as long as that needs no more lines than a plain even break would."""
    generic = wrap(M, text, size, bold, max_w)
    if len(generic) == 1 or ': ' not in text:
        return generic
    label, value = text.split(': ', 1)
    split = [label + ':'] + wrap(M, value, size, bold, max_w)
    return split if len(split) <= len(generic) else generic

def layout_box(M, spec, width):
    """lines of one box with their offsets (inches from the box top) and the box height"""
    inner = width - 2 * PADX
    pt = 1.0 / 72.0
    y = PADT
    lines = []
    def add(kind, text, size, bold, pitch, color):
        nonlocal y
        base = y + ((pitch - (ASC + DESC) * size) / 2 + ASC * size) * pt       # baseline, from the top of the box
        lines.append(dict(kind=kind, text=text, size=size, bold=bold, color=color, base=base, slot_top=y, slot_h=pitch * pt))
        y += pitch * pt
    for s in wrap(M, spec['title'], FT, True, inner):
        add('title', s, FT, True, PITCH_T, INK)
    body, status = spec.get('body', []), spec.get('status', [])
    if body:
        y += GAP_TB * pt
        for k, par in enumerate(body):
            if k: y += GAP_PP * pt
            for s in wrap(M, par, FB, False, inner):
                add('body', s, FB, False, PITCH_B, BODY)
    rule = None
    if status:
        rule = y + GAP_BS * pt / 2
        y += GAP_BS * pt
        for k, par in enumerate(status):
            if k: y += GAP_SS * pt
            for s in wrap_status(M, par, FB, True, inner):
                add('status', s, FB, True, PITCH_B, INK)
    return dict(lines=lines, rule=rule, h=y + PADB)

# ------------------------------------------------------------------------------------------------ 3. legend panel
def legend_panel(M, legend, w):
    """legend as a vertical panel of width w; y offsets (inches) are relative to the top of the panel"""
    items = []
    pt = 1.0 / 72.0
    sw_w, sw_h, g_sw = 0.30, 0.15, 0.07
    tx = sw_w + g_sw
    y = 0.0
    for key, label, dashed in legend['swatches']:
        lines = wrap(M, label, FB, False, w - tx)
        h = max(0.19, len(lines) * PITCH_B * pt)
        items.append(dict(kind='swatch', color=key, dashed=dashed, dx=0.0, dy=y + (h - sw_h) / 2, w=sw_w, h=sw_h))
        for k, ln in enumerate(lines):
            items.append(dict(kind='text', text=ln, size=FB, bold=False, dx=tx,
                              dbase=y + (h - len(lines) * PITCH_B * pt) / 2 + (k + 0.5) * PITCH_B * pt + (ASC - DESC) / 2 * FB * pt))
        y += h + 0.035
    y += 0.05
    lines = wrap(M, legend['dashed'], FB, False, w - 0.50)
    h = max(0.19, len(lines) * PITCH_B * pt)
    items.append(dict(kind='darrow', dx=0.0, dx2=0.40, dy=y + h / 2))
    for k, ln in enumerate(lines):
        items.append(dict(kind='text', text=ln, size=FB, bold=False, dx=0.50,
                          dbase=y + (h - len(lines) * PITCH_B * pt) / 2 + (k + 0.5) * PITCH_B * pt + (ASC - DESC) / 2 * FB * pt))
    y += h + 0.085
    for k, ln in enumerate(wrap(M, legend['percentile'], FB, False, w)):
        items.append(dict(kind='text', text=ln, size=FB, bold=False, dx=0.0,
                          dbase=y + (k + 0.5) * PITCH_B * pt + (ASC - DESC) / 2 * FB * pt))
        yend = y + (k + 1) * PITCH_B * pt
    return items, yend

# ------------------------------------------------------------------------------------------------ 4. grid
ROWS = [(1, 2), (3, 4, 5), (6, 7), (8, 9), (10, 'leg')]
def compute_grid(M, B, legend, grid=GRID):
    spec = {b['id']: b for b in B}
    w1 = grid['w1']; w2 = TOTAL - w1 - G12
    w3, w4 = grid['w3'], grid['w4']; w5 = TOTAL - w3 - w4 - 2 * GX
    w8 = grid['w8']; w9 = TOTAL - w8 - G89
    wl = grid['wleg']; w10 = TOTAL - wl - GX
    x3, x4, x5 = X0, X0 + w3 + GX, X0 + w3 + GX + w4 + GX
    cols = {1: (X0, w1), 2: (X0 + w1 + G12, w2), 3: (x3, w3), 4: (x4, w4), 5: (x5, w5), 6: (X0, w3), 7: (x4, w4 + GX + w5),
            8: (X0, w8), 9: (X0 + w8 + G89, w9), 10: (X0, w10)}
    lay = {i: layout_box(M, spec[i], cols[i][1]) for i in cols}
    litems, lh = legend_panel(M, legend, wl)
    rh = []
    for r in ROWS:
        rh.append(max((lay[i]['h'] if i != 'leg' else lh + 0.02) for i in r))
    gaps = [GB, GY, GY, GY]
    tops, y = [], MARGIN_TOP
    for k, h in enumerate(rh):
        tops.append(y); y += h + (gaps[k] if k < len(gaps) else 0.0)
    pos = {}
    for r, top, h in zip(ROWS, tops, rh):
        for i in r:
            if i != 'leg':
                pos[i] = dict(x=cols[i][0], y=top, w=cols[i][1], h=h)
    return dict(spec=spec, lay=lay, pos=pos, rh=rh, tops=tops, litems=litems, lh=lh, lx=X0 + w10 + GX, lw=wl,
                H=tops[-1] + rh[-1] + MARGIN)

# ------------------------------------------------------------------------------------------------ 5. drawing
def arrow_artists(ax, pts, kind, label, head=True):
    """one arrow = polyline of explicit points; solid arrow = one FancyArrowPatch with a head;
    dashed arrow = dashed shaft (FancyArrowPatch without head) + a short solid FancyArrowPatch that carries the head;
    head=False draws a plain line (used for the trunk and the bus that several arrows share)"""
    col = ARROW if kind == 'solid' else COL['amber']
    out = []
    kw = dict(mutation_scale=MUT, lw=ARROW_LW, color=col, shrinkA=0, shrinkB=0, joinstyle='miter', capstyle='butt', zorder=4)
    style = '-|>,head_length=%g,head_width=%g' % (HEAD_L, HEAD_W)
    codes = lambda p: [Path.MOVETO] + [Path.LINETO] * (len(p) - 1)
    if not head:
        out.append(FancyArrowPatch(path=Path(pts, codes(pts)), arrowstyle='-', **kw))
    elif kind == 'solid':
        out.append(FancyArrowPatch(path=Path(pts, codes(pts)), arrowstyle=style, **kw))
    else:
        (xa, ya), (xb, yb) = pts[-2], pts[-1]
        L = math.hypot(xb - xa, yb - ya); ux, uy = (xb - xa) / L, (yb - ya) / L
        hl = HEAD_IN + 0.03                                            # head patch: head + 0.03 in of solid stub
        sx, sy = xb - ux * hl, yb - uy * hl
        shaft = list(pts[:-1]) + [(sx, sy)]
        out.append(FancyArrowPatch(path=Path(shaft, codes(shaft)), arrowstyle='-', linestyle=(0, (3.0, 2.2)), **kw))
        out.append(FancyArrowPatch(path=Path([(sx, sy), (xb, yb)], [Path.MOVETO, Path.LINETO]), arrowstyle=style, **kw))
    for a in out:
        ax.add_patch(a)
    return out

def arrow_table(G):
    """all arrows as explicit polylines (inches from the top-left corner of the canvas)"""
    pos = G['pos']
    cx = lambda i: pos[i]['x'] + pos[i]['w'] / 2
    bot = lambda i: pos[i]['y'] + pos[i]['h']
    top = lambda i: pos[i]['y']
    right = lambda i: pos[i]['x'] + pos[i]['w']
    left = lambda i: pos[i]['x']
    ybus = bot(2) + 0.17                                                       # bus level in the gap under row 1
    xs = cx(2)                                                                 # trunk: middle of box 2
    xd = (pos[7]['x'] + 0.25 + right(8) - 0.25) / 2                            # dashed 7>8: middle of the x-range shared by boxes 7 and 8
    ya = pos[9]['y'] + 0.58                                                    # height of the dashed 9>8 arrow (inside both boxes)
    y12 = pos[1]['y'] + pos[1]['h'] / 2
    return [
        ('1>2', 1, 2, 'solid', [(right(1), y12), (left(2), y12)]),
        ('2>3', 2, 3, 'solid', [(xs, bot(2)), (xs, ybus), (cx(3), ybus), (cx(3), top(3))]),
        ('2>4', 2, 4, 'solid', [(xs, bot(2)), (xs, ybus), (cx(4), ybus), (cx(4), top(4))]),
        ('2>5', 2, 5, 'solid', [(xs, bot(2)), (xs, ybus), (cx(5), ybus), (cx(5), top(5))]),
        ('3>6', 3, 6, 'solid', [(cx(3), bot(3)), (cx(3), top(6))]),
        ('4>7', 4, 7, 'dashed', [(cx(4), bot(4)), (cx(4), top(7))]),
        ('5>7', 5, 7, 'dashed', [(cx(5), bot(5)), (cx(5), top(7))]),
        ('6>8', 6, 8, 'solid', [(cx(6), bot(6)), (cx(6), top(8))]),
        ('7>8', 7, 8, 'dashed', [(xd, bot(7)), (xd, top(8))]),
        ('9>8', 9, 8, 'dashed', [(left(9), ya), (right(8), ya)]),
        ('8>10', 8, 10, 'solid', [(cx(8), bot(8)), (cx(8), top(10))]),
    ], ybus, xs

def draw(G, H, outdir, stem, wording):
    fig = plt.figure(figsize=(W_IN, H), dpi=DPI)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W_IN); ax.set_ylim(0, H); ax.axis('off')
    ax.add_patch(Rectangle((0, 0), W_IN, H, fc='none', ec='none', zorder=0))      # keeps bbox_inches='tight' = the full 6.7 in canvas
    Y = lambda y: H - y                                                           # table coordinates (from top) -> axes coordinates
    dump = dict(canvas=dict(w=W_IN, h=H, dpi=DPI), boxes=[], texts=[], arrows=[], rules=[], legend=[], badges=[], wording=wording)
    texts = []                                                                    # (artist, record)
    for i, p in G['pos'].items():
        sp = G['spec'][i]; lay = G['lay'][i]
        dashed = bool(sp.get('dashed'))
        ax.add_patch(FancyBboxPatch((p['x'], Y(p['y'] + p['h'])), p['w'], p['h'], boxstyle='round,pad=0,rounding_size=0.07',
                                    fc=FILL[sp['color']], ec=COL[sp['color']], lw=FRAME_LW,
                                    ls=(0, (3.6, 2.4)) if dashed else '-', zorder=2))
        dump['boxes'].append(dict(id=i, color=sp['color'], frame=COL[sp['color']], fill=FILL[sp['color']], dashed=dashed,
                                  x=p['x'], y=p['y'], w=p['w'], h=p['h']))
        for ln in lay['lines']:
            t = ax.text(p['x'] + PADX, Y(p['y'] + ln['base']), ln['text'].replace('~', ' '), fontsize=ln['size'],
                        fontweight='bold' if ln['bold'] else 'normal', color=ln['color'], ha='left', va='baseline',
                        clip_on=False, zorder=5)
            texts.append((t, dict(box=i, kind=ln['kind'], text=ln['text'], bold=ln['bold'], size=ln['size'])))
        if lay['rule'] is not None:
            yr = p['y'] + lay['rule']
            ax.plot([p['x'] + PADX, p['x'] + p['w'] - PADX], [Y(yr), Y(yr)], color=COL[sp['color']], lw=RULE_LW, alpha=0.55,
                    solid_capstyle='butt', zorder=3)
            dump['rules'].append(dict(box=i, y=yr, x0=p['x'] + PADX, x1=p['x'] + p['w'] - PADX))
        # number badge on the top-left corner (keeps "box 7" in the text of boxes 4 and 5 meaningful)
        bx, by = p['x'] + 0.17, p['y']                       # centre on the top border line, just right of the rounded corner
        ax.add_patch(Circle((bx, Y(by)), BADGE_R, fc=COL[sp['color']], ec='white', lw=0.8, zorder=6))
        tb = ax.text(bx, Y(by) - 0.002, str(i), fontsize=7.0, fontweight='bold', color='white', ha='center', va='center_baseline',
                     zorder=7, clip_on=False)
        texts.append((tb, dict(box=i, kind='badge', text=str(i), bold=True, size=7.0)))
        dump['badges'].append(dict(box=i, x=bx, y=by, r=BADGE_R))
    # ---- arrows
    arrows, ybus, xs = arrow_table(G)
    Yp = lambda pts: [(x, Y(y)) for x, y in pts]
    for aid, a, b, kind, pts in arrows:
        dump['arrows'].append(dict(id=aid, frm=a, to=b, kind=kind, pts=pts))
        if aid in ('2>3', '2>4', '2>5'):
            arrow_artists(ax, Yp([pts[2], pts[3]]), kind, aid)                 # drop with its head (the trunk and the bus are drawn once, below)
        else:
            arrow_artists(ax, Yp(pts), kind, aid)
    x2 = [p[2][0] for (aid, a, b, k, p) in arrows if aid in ('2>3', '2>4', '2>5')]
    pos2 = G['pos'][2]
    arrow_artists(ax, Yp([(xs, pos2['y'] + pos2['h']), (xs, ybus)]), 'solid', 'trunk', head=False)
    arrow_artists(ax, Yp([(min(x2), ybus), (max(x2), ybus)]), 'solid', 'bus', head=False)
    # ---- legend panel (to the right of box 10)
    ly = G['pos'][10]['y']
    for it in G['litems']:
        it = dict(it)
        if it['kind'] == 'swatch':
            it.update(x=G['lx'] + it['dx'], y=ly + it['dy'])
            ax.add_patch(FancyBboxPatch((it['x'], Y(it['y'] + it['h'])), it['w'], it['h'], boxstyle='round,pad=0,rounding_size=0.035',
                                        fc=FILL[it['color']], ec=COL[it['color']], lw=FRAME_LW,
                                        ls=(0, (3.0, 2.0)) if it['dashed'] else '-', zorder=2))
            dump['legend'].append(it)
        elif it['kind'] == 'darrow':
            it.update(x=G['lx'] + it['dx'], x2=G['lx'] + it['dx2'], y=ly + it['dy'])
            arrow_artists(ax, [(it['x'], Y(it['y'])), (it['x2'], Y(it['y']))], 'dashed', 'legend')
            dump['legend'].append(it)
        else:
            it.update(x=G['lx'] + it['dx'], base=ly + it['dbase'])
            t = ax.text(it['x'], Y(it['base']), it['text'].replace('~', ' '), fontsize=it['size'], color=BODY, ha='left',
                        va='baseline', clip_on=False, zorder=5)
            texts.append((t, dict(box='legend', kind='legend', text=it['text'], bold=False, size=it['size'])))
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for t, rec in texts:
        x0, y0, x1, y1 = t.get_window_extent(r).extents
        rec.update(bbox=[x0 / DPI, H - y1 / DPI, x1 / DPI, H - y0 / DPI], drawn=t.get_text())         # inches, table coordinates
        dump['texts'].append(rec)
    os.makedirs(outdir, exist_ok=True)
    png, pdf = os.path.join(outdir, stem + '.png'), os.path.join(outdir, stem + '.pdf')
    fig.savefig(png, dpi=DPI, bbox_inches='tight', pad_inches=0, facecolor='white')
    fig.savefig(pdf, bbox_inches='tight', pad_inches=0, facecolor='white')
    plt.close(fig)
    return png, pdf, dump

# ------------------------------------------------------------------------------------------------ 6. main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir'); ap.add_argument('--wording', default='v3', choices=['v3', 'spec']); ap.add_argument('--stem', default='Figure1_workflow')
    a = ap.parse_args()
    B, legend = build_content(a.wording)
    M = Measurer()
    G = compute_grid(M, B, legend)
    H = math.ceil(G['H'] * DPI - 1e-9) / DPI                              # whole number of pixels at 300 dpi
    png, pdf, dump = draw(G, H, a.outdir, a.stem, a.wording)
    json.dump(dump, open(os.path.join(a.outdir, a.stem + '_layout.json'), 'w'), indent=1, ensure_ascii=False)
    with open(os.path.join(a.outdir, a.stem + '_layout.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['box', 'colour', 'dashed', 'x_in', 'y_top_in', 'w_in', 'h_in', 'text_lines'])
        for b in dump['boxes']:
            n = sum(1 for t in dump['texts'] if t['box'] == b['id'] and t['kind'] != 'badge')
            w.writerow([b['id'], b['color'], int(b['dashed']), round(b['x'], 3), round(b['y'], 3), round(b['w'], 3), round(b['h'], 3), n])
    print('wording:', a.wording, ' canvas: %.3f x %.3f in  (%d x %d px)' % (W_IN, H, round(W_IN * DPI), round(H * DPI)))
    for b in dump['boxes']:
        print('  box %2d  x=%.3f  y=%.3f  w=%.3f  h=%.3f' % (b['id'], b['x'], b['y'], b['w'], b['h']))
    print('wrote', png, pdf)

if __name__ == '__main__':
    main()
