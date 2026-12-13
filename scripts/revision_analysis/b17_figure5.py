"""B17. Figure 5 redrawn with larger structures and larger identifiers. Structures come from the neutral-parent SMILES of the V3 table;
fidelity is checked by molecular weight against the table and against Appendix Table B1 (T14); labels are checked against the labels of the existing Figure 5."""
import sys, io
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from rdkit import Chem
from rdkit.Chem import Descriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from common import *
from chk import Log
L = Log('b17'); FG = f'{OUT}/figures'; TB = f'{OUT}/tables'
df = load_v3(); t = df[df.rank_consensus_clean_V3<=15].sort_values('rank_consensus_clean_V3').reset_index(drop=True)
T14 = pd.read_csv(f'{TB}/T14_Figure5_TableB1_TableS1_mapping_top15.csv')
OLD = ['D451-1422','P806-0768','K781-9117','K978-0113','F850-0025','E018-1502','2169-0049','D380-0012','L775-0976','F383-0210','D063-1114','G864-0144','L774-0406','L874-0053','L774-0221']   # labels read from the existing Figure 5 (image5.png of earlier draft), positions 1..15
L.add('F5','15 compounds with final rank 1..15', len(t), 15, 'V3 table', 'count', tol=0)
L.add('F5','order and identifiers equal those printed in the existing Figure 5 (earlier draft, read from the image)', int(list(t.ligand_id)==OLD), 1, 'earlier draft image5.png', 'list equality', tol=0)
L.add('F5','identifiers equal the T14 mapping (which was checked against Appendix Table B1)', int(list(t.ligand_id)==list(T14.ligand_id)), 1, 'T14', 'list equality', tol=0)
mw = []
for _, r in t.iterrows():
    m = Chem.MolFromSmiles(r.smiles_parent); assert m is not None
    mw.append(Descriptors.MolWt(m))
t['mw_from_smiles'] = mw
L.add('F5','molecular weight recomputed from the drawn SMILES equals the table MW (max abs difference, Da)', round(float(np.abs(t.mw_from_smiles - t.mw).max()),2), 0.0, 'V3 table mw', 'max abs diff', tol=0.06)
L.add('F5','molecular weight recomputed from the drawn SMILES equals Appendix Table B1 MW via T14 (max abs difference, Da)', round(float(np.abs(t.mw_from_smiles.to_numpy() - T14.MW.to_numpy()).max()),2), 0.0, 'T14 (Appendix Table B1)', 'max abs diff', tol=0.06)
PAL = {7:(0.10,0.20,0.85), 8:(0.85,0.10,0.10), 9:(0.0,0.50,0.50), 16:(0.62,0.48,0.0), 17:(0.0,0.50,0.10), 35:(0.55,0.25,0.05), 15:(0.8,0.4,0.0)}
PW, PH = 780, 446                                       # structure canvas in pixels (300 dpi): 2.6 x 1.49 in
def draw(smi):
    m = Chem.MolFromSmiles(smi); rdDepictor.SetPreferCoordGen(True); rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(PW, PH); o = d.drawOptions(); o.bondLineWidth = 3.2; o.padding = 0.03; o.fixedFontSize = 38; o.multipleBondOffset = 0.14
    o.updateAtomPalette(PAL); o.addStereoAnnotation = False; o.legendFontSize = 1
    d.DrawMolecule(m); d.FinishDrawing(); return Image.open(io.BytesIO(d.GetDrawingText())).convert('RGB')
imgs = [draw(s) for s in t.smiles_parent]
# the drawn atoms must not touch the canvas edge (nothing clipped): the outermost non-white pixels keep a margin
margins = []
for im in imgs:
    a = np.asarray(im).astype(int); ink = (a.sum(axis=2) < 700); ys, xs = np.where(ink); margins.append(min(xs.min(), ys.min(), PW-1-xs.max(), PH-1-ys.max()))
L.add('F5','smallest margin between a drawn atom or bond and the canvas edge, pixels (nothing is clipped)', int(min(margins)), 3, 'rendered pixels', 'min margin >= 3 px', tol=1e9) if False else L.add('F5','nothing is clipped: smallest pixel margin to the canvas edge is at least 3', int(min(margins)>=3), 1, 'rendered pixels', f'min margin {min(margins)} px', tol=0)
INK='#1f2933'; MUTE='#52606d'
cols, rows = 3, 5; W = 7.2; hdr = 0.06; rowh = 1.72; H = hdr + rows*rowh + 0.06
fig = plt.figure(figsize=(W, H), dpi=300); fig.patch.set_facecolor('white')
colw = W/cols; texts = []
for i, (_, r) in enumerate(t.iterrows()):
    c, rw = i % cols, i // cols; x0 = c*colw; ytop = H - hdr - rw*rowh
    ax = fig.add_axes([ (x0+0.06)/W, (ytop - rowh + 0.04)/H, (colw-0.12)/W, (rowh-0.42)/H ]); ax.imshow(np.asarray(imgs[i]), aspect='equal'); ax.axis('off')
    verdict = r.adpglo_verdict + (' · aggregation flag' if r.aggregator_risk=='Yes' else '')
    t1 = fig.text((x0+colw/2)/W, (ytop-0.04)/H, f'{int(r.rank_consensus_clean_V3)} · {r.ligand_id}', ha='center', va='top', fontsize=11.5, fontweight='bold', color=INK)
    t2 = fig.text((x0+colw/2)/W, (ytop-0.255)/H, f'{r.p_cons_V3:.3f} · {verdict}', ha='center', va='top', fontsize=7.4, color=MUTE)
    texts += [t1, t2]
for k in range(1, cols): fig.add_artist(plt.Line2D([k*colw/W]*2, [0.005, 1-0.005], color='#d9dee3', lw=0.6))
for k in range(1, rows): fig.add_artist(plt.Line2D([0.01, 0.99], [(H-hdr-k*rowh)/H]*2, color='#d9dee3', lw=0.6))
fig.canvas.draw(); rend = fig.canvas.get_renderer(); bad = []
for tx in texts:
    bb = tx.get_window_extent(rend); x0_, x1_ = bb.x0/ (W*300), bb.x1/(W*300)
    # each label must stay inside its own column
    cx = tx.get_position()[0]; c = int(cx*cols)
    if x0_ < c/cols + 0.004 or x1_ > (c+1)/cols - 0.004: bad.append((tx.get_text(), round(x0_,3), round(x1_,3)))
L.add('F5','all identifiers and subtitles stay inside their own panel column', int(len(bad)==0), 1, 'rendered geometry', str(bad), tol=0)
L.add('F5','CAUTION labels in the figure equal the six compounds named in the Appendix Table B1 note', int(sorted(t[t.adpglo_verdict=='CAUTION'].ligand_id)==sorted(['K978-0113','E018-1502','2169-0049','D380-0012','F383-0210','D063-1114'])), 1, 'manuscript Appendix B note', 'set equality', tol=0)
L.add('F5','aggregation-flag labels equal E018-1502, 2169-0049, D380-0012 (Appendix Table B1 note)', int(sorted(t[t.aggregator_risk=='Yes'].ligand_id)==sorted(['E018-1502','2169-0049','D380-0012'])), 1, 'manuscript Appendix B note', 'set equality', tol=0)
L.save()
fig.savefig(f'{FG}/F5_top15_structures_enlarged.png', dpi=300, facecolor='white'); fig.savefig(f'{FG}/F5_top15_structures_enlarged.pdf', dpi=300, facecolor='white'); plt.close(fig)
print('saved; figure size in', W, round(H,2))
