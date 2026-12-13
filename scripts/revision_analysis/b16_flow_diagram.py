"""B16. Workflow flow diagram : every count and percentage is recomputed from the shipped tables;
each box states whether the group is used to fit a model and whether it is eligible for selection."""
import sys
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from common import *
from chk import Log
L = Log('b16'); FG = f'{OUT}/figures'; TB = f'{OUT}/tables'
df = load_v3(); P = pd.read_csv(f"{V3}/mmgbsa/gbsa_per_pose.csv"); CT = pd.read_csv(f"{V3}/mmgbsa/controls_six_binders.csv")
T06 = pd.read_csv(f'{TB}/T06_the_24_compounds.csv'); SC = pd.read_csv('<HOME>/rev/work/scaffolds.csv').fillna('').set_index('ligand_id')
tier = df.tier.astype(str).str[0]; n_lib = len(df); nt = tier.value_counts().sort_index().to_dict()
st = df.gbsa_status.astype(str); A = df[st == 'scored']; B = df[st.str.startswith('scored (V2')]
n24_t2 = int((B.tier.astype(str).str[0]=='2').sum()); n24_t3 = int((B.tier.astype(str).str[0]=='3').sum())
fitc = int(((P.pose_in_pocket=='Yes') & P.ligand_id.isin(A.ligand_id)).sum()); defined = int(A.gbsa_score.notna().sum())
ref_cx = int(CT[['dG_4zloA','dG_4zjiA','dG_4zjiD','dG_4zjjA']].notna().sum().sum()); lib_cx = len(P)
top = df[df.rank_consensus_clean_V3<=200]; n_fw = int(SC.loc[top.ligand_id,'scaffold'].nunique())
n_single = int((SC.loc[top.ligand_id,'scaffold'].value_counts()==1).sum())
n_clean = int((top.adpglo_verdict=='CLEAN').sum()); n_cau = int((top.adpglo_verdict=='CAUTION').sum()); n_agg = int((top.aggregator_risk=='Yes').sum())
agg_in_cau = int(((top.aggregator_risk=='Yes') & (top.adpglo_verdict=='CAUTION')).sum())
w3 = int((T06.position_if_eligible_recomputed_V2<=200).sum()); w4 = int((T06.position_if_eligible_recomputed_V3<=200).sum())
C_ = float(A.p_cons.min()) if 'p_cons' in A else None
def add(what, got, exp, src, how, tol=0): L.add('FLOW', what, got, exp, src, how, tol=tol)
add('library size', n_lib, 6996, 'manuscript Sec 2.1', 'count'); add('dockings = library x 4 receptors', n_lib*4, 27984, 'arithmetic', 'product')
add('Tier 1', nt['1'], 5011, 'manuscript Sec 3.1', 'count'); add('Tier 2', nt['2'], 635, 'manuscript Sec 3.1', 'count'); add('Tier 3', nt['3'], 1350, 'manuscript Sec 3.1', 'count')
add('Tier 1 share (%)', round(100*nt['1']/n_lib,1), 71.6, 'manuscript Sec 3.1', 'percentage', 0.05); add('Tier 2 share (%)', round(100*nt['2']/n_lib,1), 9.1, 'manuscript Sec 3.1', 'percentage', 0.05); add('Tier 3 share (%)', round(100*nt['3']/n_lib,1), 19.3, 'manuscript Sec 3.1', 'percentage', 0.05)
add('MM-GBSA main cohort', len(A), 1000, 'manuscript Sec 2.6', 'count'); add('all main-cohort compounds are Tier 1', int((A.tier.astype(str).str[0]=='1').all()), 1, 'recomputation', 'check')
add('re-docked revised-protonation compounds', len(B), 24, 'manuscript Sec 2.6', 'count'); add('... of which Tier 2', n24_t2, 20, 'T06', 'count'); add('... of which Tier 3', n24_t3, 4, 'T06', 'count')
add('library complexes in the per-pose table = (1,000 + 24) x 4', lib_cx, 4096, 'manuscript Sec 2.6', 'count'); add('library complexes recomputed from compound counts', (len(A)+len(B))*4, 4096, 'arithmetic', 'product')
add('reference-inhibitor complexes (6 x 4, controls file)', ref_cx, 24, 'manuscript Sec 2.6', 'count'); add('all MM-GBSA complexes', lib_cx+ref_cx, 4120, 'manuscript Sec 2.6', 'sum')
add('complexes of the 1,000 main compounds', int(P.ligand_id.isin(A.ligand_id).sum()), 4000, 'manuscript Sec 3.4', 'count'); add('in-pocket complexes entering the correction fit', fitc, 3591, 'manuscript Sec 2.6', 'count')
add('scored compounds with a defined score (>= 2 in-pocket receptors)', defined, 983, 'manuscript Sec 3.4', 'count'); add('... remaining compounds with the lowest percentile', len(A)-defined, 17, 'manuscript Sec 3.4', 'count')
# independent, data-derived evidence that cohort B (24) and the six references are outside the MM-GBSA fit and the percentile reference
FIT = pd.read_csv(f"{V3}/mmgbsa/gbsa_model_fit.csv"); inpocket = P.pose_in_pocket=='Yes'
n_fit_shipped = int(FIT.poses_fitted.sum()); n_inpocket_A = int((inpocket & P.ligand_id.isin(A.ligand_id)).sum()); n_inpocket_AB = int((inpocket & P.ligand_id.isin(list(A.ligand_id)+list(B.ligand_id))).sum())
add('shipped correction fit uses 3,591 poses = in-pocket poses of the 1,000 main compounds only', n_fit_shipped, n_inpocket_A, 'gbsa_model_fit.csv vs per-pose table', 'count')
add('... and that number differs from the count that would include the 24 re-docked compounds (so they are outside the fit)', int(n_inpocket_AB > n_fit_shipped), 1, 'per-pose table', f'{n_inpocket_AB} vs {n_fit_shipped}')
add('the six reference ligands do not occur in the per-pose table that feeds the fit', int(CT.ligand.isin(P.ligand_id).sum()), 0, 'controls file vs per-pose table', 'count')
import importlib.util
spec_ = importlib.util.spec_from_file_location('gbsa_core_vendor', '<HOME>/rev/scripts/vendor/gbsa_core.py'); gc_ = importlib.util.module_from_spec(spec_); spec_.loader.exec_module(gc_)
defA = A[A.gbsa_score.notna()]; worst = 0.0; nexact = 0; nB = 0
for _, r in B[B.gbsa_score.notna()].iterrows():
    ref_vals = defA.gbsa_score[defA.net_charge_docked_state == r.net_charge_docked_state].to_numpy(float)
    if len(ref_vals) == 0: continue
    p_ = float(gc_.pct_vs(ref_vals, np.array([float(r.gbsa_score)]))[0]); d_ = abs(p_ - float(r.p_gbsa_within_class)); worst = max(worst, d_); nexact += int(d_ < 1e-9); nB += 1
add('the 24 re-docked compounds are placed against the distribution of the 983 defined main-cohort scores (shipped p_within reproduced; max |diff| <= 3 ranks of rounding)', int(worst <= 3/len(defA)+1e-9), 1, 'vendored gbsa_core.pct_vs', f'{nexact} of {nB} exact, max |diff| {worst:.4f}')
add('24 re-docked compounds are all ineligible (T06 column)', int(T06.eligible_for_ranking_and_final_selection.str.startswith('No').all()), 1, 'T06', 'check')
add('final 200 are all in the scored main cohort (24 and references excluded)', int(top.ligand_id.isin(A.ligand_id).all()), 1, 'recomputation', 'check'); add('final set size', len(top), 200, 'manuscript', 'count')
add('frameworks in the final 200', n_fw, 171, 'manuscript', 'count'); add('single-compound frameworks in the final 200', n_single, 158, 'T08a', 'count'); add('CLEAN', n_clean, 131, 'manuscript Sec 3.7', 'count'); add('CAUTION', n_cau, 69, 'manuscript Sec 3.7', 'count')
add('aggregation-flagged', n_agg, 38, 'manuscript Sec 3.7', 'count'); add('aggregation-flagged compounds that are CAUTION (so "of which" is valid)', agg_in_cau, 38, 'recomputation', 'count')
add('re-docked 24 that would be in the top 200 on the three-axis score', w3, 5, 'T06 position_if_eligible_recomputed_V2', 'count'); add('re-docked 24 that would be in the top 200 on the four-axis score', w4, 3, 'T06 position_if_eligible_recomputed_V3', 'count')
add('C (rescaling constant) equals the lowest P_cons in the scored set (0.5031)', round(float(df.loc[A.index,'p_cons'].min()),4), 0.5031, 'manuscript Sec 2.6', 'min', 0.00005)
L.save()
# ---------------------------------------------------------------- drawing (7.2 in wide = the printed text width, so the point sizes below are the printed sizes)
INK='#1f2933'; MUTE='#3e4c59'; C_ELIG='#0b7285'; C_FIT='#b45f06'; C_OUT='#616e7c'; C_ALL='#323f4b'
def lum(h):
    r,g,b = [int(h[i:i+2],16)/255 for i in (1,3,5)]; f=lambda c: c/12.92 if c<=0.03928 else ((c+0.055)/1.055)**2.4
    return 0.2126*f(r)+0.7152*f(g)+0.0722*f(b)
for nm,c in (('teal',C_ELIG),('amber',C_FIT),('grey',C_OUT),('dark',C_ALL)):
    cr = 1.05/(lum(c)+0.05); add(f'frame color {nm} has contrast >= 3:1 against white', int(cr>=3.0), 1, 'WCAG 1.4.11 (graphical objects)', f'contrast ratio {cr:.2f}')
W = 7.2; FS, FT = 6.9, 7.9; LH = FS*1.32/72
def hgt(nb, nf): return 0.44 + (nb+nf)*LH
# ---- content (all numbers come from the variables computed above)
C_TXT = {
 'A': (f'Screening library: {n_lib:,} compounds', ['5,000-compound diversity set + 2,000-compound cysteine-protease-focused set, merged, duplicates removed'],
       ['Model fitting: ✓ all 6,996 (docking Z-scores; size and logP regression of the docking score)', 'Eligible for selection: Tier 1 only (below)'], C_ALL, False),
 'B': (f'Ensemble docking: {n_lib*4:,} dockings ({n_lib:,} compounds × 4 receptors)', ['4ZLO-A, 4ZJI-B, 4ZJI-D (Gln413 modeled as Ala), 4ZJJ-A;  Uni-Dock 1.1.0 (Vina scoring),', 'exhaustiveness 16, seed 42, 25 Å box;  highest-ranked pose and score kept per compound and receptor'],
       ['Output: one pose and one score per compound and receptor'], C_ALL, False),
 'T1': (f'Tier 1: {nt["1"]:,} ({100*nt["1"]/n_lib:.1f}%)', ['MW ≤ 500 Da, no high-risk alert,', 'no unresolved protonation warning;', 'percentile reference of P_dock,', 'P_contact and P_geo'], ['Model fitting: ✓ docking fit only', 'Eligible for selection: ✓ yes'], C_ELIG, False),
 'T2': (f'Tier 2: {nt["2"]:,} ({100*nt["2"]/n_lib:.1f}%)', ['borderline protonation assignment;', 'docked, not ranked;', f'{n24_t2} of them re-docked (box below)'], ['Model fitting: ✓ docking fit only', 'Eligible for selection: ✗ no'], C_FIT, False),
 'T3': (f'Tier 3: {nt["3"]:,} ({100*nt["3"]/n_lib:.1f}%)', ['high-risk alert, MW > 500 Da or', 'implausible formal charge;', f'excluded from prioritization;', f'{n24_t3} of them re-docked (box below)'], ['Model fitting: ✓ docking fit only', 'Eligible for selection: ✗ no (excluded)'], C_OUT, True),
 'S1': ('Stage 1: three-axis consensus (Tier 1)', ['P_cons,1 = min(P_dock, P_contact, P_geo);  5,011 ranked;', 'the best 1,000 pass to MM-GBSA'], ['Model fitting: no new model (percentiles within Tier 1)'], C_ELIG, False),
 'M': ('MM-GBSA rescoring: best 1,000 Tier-1 compounds', [f'{len(A)*4:,} complexes (GB-OBC1, one minimized structure each);', f'{fitc:,} in-pocket complexes fit the per-receptor correction;', f'{defined} compounds have a score (≥ 2 in-pocket receptors),', f'the other {len(A)-defined} get the lowest percentile;', 'percentiles are taken within each net-charge class'],
       ['Model fitting: ✓ yes (correction, charge-class percentiles)', 'Eligible for selection: ✓ yes'], C_ELIG, False),
 'R24': (f'{len(B)} re-docked compounds ({n24_t2} Tier 2, {n24_t3} Tier 3)', ['revised protonation state; 96 complexes scored with', 'the same correction, placed against the percentile', f'distribution of the {defined} main-cohort scores;', f'if they had been eligible, {w3} would reach the top 200 on', f'the three-axis score and {w4} on the four-axis score'],
       ['Model fitting: ✗ no (outside the MM-GBSA fit)', 'Eligible for selection: ✗ no (never ranked)'], C_FIT, False),
 'REF': ('6 reference inhibitors (dibenzodiazepines)', [f'{ref_cx} complexes scored with the same correction;', 'energies compared with reported IC50 values (n = 6)'], ['Model fitting: ✗ no (outside the MM-GBSA fit)', 'Eligible for selection: ✗ no (never ranked)'], C_FIT, False),
 'F': ('Final four-axis score and the 200 prioritized candidates', ['P_cons,V3 = min(P_dock, P_contact, P_geo, P_gbsa);  P_gbsa = C + (1 − C) × within-class percentile,  C = 0.5031', f'selected only from the {len(A):,} MM-GBSA-scored Tier-1 compounds (the re-docked 24 and the references cannot enter)',
       f'{n_fw} Bemis–Murcko frameworks ({n_single} with a single compound);  {n_clean} CLEAN and {n_cau} CAUTION annotations, {n_agg} of the CAUTION set aggregation-flagged'],
       ['No experimental activity data: an unvalidated, hypothesis-generating prioritization', 'Eligible for selection: ✓ these are the selected compounds'], C_ELIG, False),
}
_f = plt.figure(figsize=(W, 5), dpi=300); _a = _f.add_axes([0,0,1,1]); _a.set_xlim(0, W); _a.set_ylim(0, 5); _f.canvas.draw(); _r = _f.canvas.get_renderer()
def th(lines, bold, size):
    t = _a.text(0.1, 2, '\n'.join(lines), fontsize=size, linespacing=1.32, fontweight='bold' if bold else 'normal'); h = t.get_window_extent(_r).height/300.0; t.remove(); return h
HT = {k: 0.27 + th(v[1], False, FS) + 0.11 + th(v[2], True, FS) + 0.08 for k, v in C_TXT.items()}; plt.close(_f)
tier_h = max(HT['T1'], HT['T2'], HT['T3'])
# ---- vertical layout, top to bottom
TOP = 0.62; g1, g_bus, g_row, g_final = 0.2, 0.34, 0.24, 0.28
y = {}; cur = 0.0           # measured downwards from the top margin
y['A'] = cur; cur += HT['A'] + g1
y['B'] = cur; cur += HT['B'] + g_bus
y['T'] = y['T1'] = y['T2'] = y['T3'] = cur; cur += tier_h + g_row
y['S1'] = cur; y['R24'] = cur; cur += HT['S1'] + 0.2
y['M'] = cur
y['REF'] = y['R24'] + HT['R24'] + 0.12
bottom_left = y['M'] + HT['M']; bottom_right = y['REF'] + HT['REF']; cur = max(bottom_left, bottom_right) + g_final
y['F'] = cur; cur += HT['F']
foot_h = 0.66; H = TOP + cur + foot_h
fig = plt.figure(figsize=(W, H), dpi=300); ax = fig.add_axes([0,0,1,1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis('off')
Y = lambda k: H - TOP - y[k]          # top edge of a box in axes coordinates
boxes = []; frees = []
def box(key, x, w, hh=None, ytop=None):
    ti, ln, ft, ec, dsh = C_TXT[key]; h = HT[key] if hh is None else hh; yt = Y(key) if ytop is None else ytop; yb = yt - h
    ax.add_patch(FancyBboxPatch((x, yb), w, h, boxstyle='round,pad=0,rounding_size=0.07', fc='white', ec=ec, lw=1.5, ls=(0,(4,2)) if dsh else '-'))
    t0 = ax.text(x+0.09, yt-0.08, ti, fontsize=FT, fontweight='bold', color=INK, va='top', ha='left')
    t1 = ax.text(x+0.09, yt-0.27, '\n'.join(ln), fontsize=FS, color=MUTE, va='top', ha='left', linespacing=1.32)
    t2 = ax.text(x+0.09, yb+0.07, '\n'.join(ft), fontsize=FS, color=INK, va='bottom', ha='left', linespacing=1.32, fontweight='bold')
    boxes.append((key, (x, yb, w, h), [t0, t1, t2])); return dict(x=x, w=w, top=yt, bot=yb, cx=x+w/2)
def arrow(x1, y1, x2, y2, ls='-', c=INK, head=True):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2), arrowstyle='-|>' if head else '-', mutation_scale=9, lw=1.1, color=c, ls=ls, shrinkA=0, shrinkB=0))
frees.append(ax.text(0.1, H-0.1, 'Screening workflow and the role of each compound group', fontsize=9.6, fontweight='bold', color=INK, va='top'))
frees.append(ax.text(0.1, H-0.34, 'Frame color:  dark = whole library;  teal = eligible for selection;  amber = docked or scored but not eligible;  gray dashed = excluded.', fontsize=6.3, color=MUTE, va='top'))
frees.append(ax.text(0.1, H-0.47, 'Every box also states, in words, whether the group is used to fit a model and whether it can be selected.', fontsize=6.3, color=MUTE, va='top'))
bA = box('A', 0.9, 5.4); arrow(bA['cx'], bA['bot'], bA['cx'], bA['bot']-g1)
bB = box('B', 0.9, 5.4)
tw = 2.27; xs = [0.1, 2.465, 4.83]; bT = [box(k, x, tw, hh=tier_h) for k, x in zip(('T1','T2','T3'), xs)]
bus_y = bB['bot'] - g_bus/2
arrow(bB['cx'], bB['bot'], bB['cx'], bus_y, head=False); arrow(bT[0]['cx'], bus_y, bT[2]['cx'], bus_y, head=False)
for b in bT: arrow(b['cx'], bus_y, b['cx'], b['top'])
bS1 = box('S1', 0.1, 3.5); arrow(bT[0]['cx'], bT[0]['bot'], bT[0]['cx'], bS1['top'])
bM = box('M', 0.1, 3.5); arrow(bS1['cx'], bS1['bot'], bS1['cx'], bM['top'])
bR = box('R24', 3.8, 3.3); bF = None
bRef = box('REF', 3.8, 3.3)
for b in (bT[1], bT[2]): arrow(b['cx'] if b is bT[2] else b['cx']+0.55, b['bot'], b['cx'] if b is bT[2] else b['cx']+0.55, bR['top'], ls=(0,(3,2)), c=C_FIT)
y_in_R = (bM['top'] + bR['bot'])/2; arrow(bR['x'], y_in_R, bM['x']+bM['w'], y_in_R, ls=(0,(3,2)), c=C_FIT)
y_in_Ref = (max(bM['bot'], bRef['bot']) + min(bM['top'], bRef['top']))/2; arrow(bRef['x'], y_in_Ref, bM['x']+bM['w'], y_in_Ref, ls=(0,(3,2)), c=C_FIT)
bF = box('F', 0.1, 7.0); arrow(bM['cx'], bM['bot'], bM['cx'], bF['top'])
frees.append(ax.text(0.1, 0.40, 'Percentile references: Tier 1 for the three first-stage axes;', fontsize=5.9, color=MUTE, va='bottom'))
frees.append(ax.text(0.1, 0.24, f'the {defined} compounds with a defined MM-GBSA score, within each net-charge class, for P_gbsa.  Dashed arrows: groups that are re-docked or scored but cannot be selected.', fontsize=5.9, color=MUTE, va='bottom'))
# ---- automatic geometry checks (rendered extents)
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = ax.transData.inverted(); bad = []
ext = lambda t: inv.transform(t.get_window_extent(rend).get_points())
for key, (x, yb, w, h), texts in boxes:
    for t in texts:
        (x0,y0),(x1,y1) = ext(t)
        if x0 < x+0.03 or x1 > x+w-0.03 or y0 < yb+0.02 or y1 > yb+h-0.02: bad.append((key, 'text outside box', round(x0-x,2), round(x+w-x1,2), round(y0-yb,2), round(yb+h-y1,2)))
    b1 = ext(texts[1]); b2 = ext(texts[2]); b0 = ext(texts[0])
    if b1[0][1] < b2[1][1] + 0.03: bad.append((key, 'body overlaps footer', round(b1[0][1]-b2[1][1],3)))
    if b0[0][1] < b1[1][1] + 0.01: bad.append((key, 'title overlaps body', round(b0[0][1]-b1[1][1],3)))
for t in frees:
    (x0,y0),(x1,y1) = ext(t)
    if x0 < 0.05 or x1 > W-0.05 or y0 < 0.02 or y1 > H-0.02: bad.append(('free text outside the figure', t.get_text()[:40], round(x0,2), round(W-x1,2)))
for t in frees:
    (x0,y0),(x1,y1) = ext(t)
    for key, (x, yb, w, h), _ in boxes:
        if x0 < x+w and x < x1 and y0 < yb+h and yb < y1: bad.append(('free text touches box', t.get_text()[:30], key))
for i in range(len(boxes)):
    for j in range(i+1, len(boxes)):
        (x,yb,w,h) = boxes[i][1]; (x2,y2,w2,h2) = boxes[j][1]
        if x < x2+w2 and x2 < x+w and yb < y2+h2 and y2 < yb+h: bad.append(('boxes overlap', boxes[i][0], boxes[j][0]))
add('all box texts lie inside their boxes, bodies/footers/titles do not overlap, free text stays on the page, and no two boxes overlap', int(len(bad)==0), 1, 'rendered geometry', f'{len(boxes)} boxes, {len(frees)} free texts')
add('the dashed arrows from the 24 and the references end on the MM-GBSA box edge (their y lies inside its span)', int(bM['bot'] < y_in_R < bM['top'] and bM['bot'] < y_in_Ref < bM['top']), 1, 'layout', 'coordinates')
add('the dashed arrows start inside the vertical span of the 24-box / reference box', int(bR['bot'] < y_in_R < bR['top'] and bRef['bot'] < y_in_Ref < bRef['top']), 1, 'layout', 'coordinates')
L.save(); print('geometry problems:', bad); print('figure height (in):', round(H,2))
fig.savefig(f'{FG}/F1_workflow_flow_diagram.png', dpi=300, facecolor='white'); fig.savefig(f'{FG}/F1_workflow_flow_diagram.svg', facecolor='white'); fig.savefig(f'{FG}/F1_workflow_flow_diagram.pdf', facecolor='white'); plt.close(fig)
print('saved; boxes:', len(boxes))
