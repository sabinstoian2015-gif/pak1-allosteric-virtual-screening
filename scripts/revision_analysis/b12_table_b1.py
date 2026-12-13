"""B12. T14 - Appendix Table B1 / Figure 5 / Table S1: every number of Table B1 recomputed from the data, and the explicit rank mapping."""
import sys, re
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from common import *
from chk import Log
L = Log('b12'); TB = f'{OUT}/tables'
df = load_v3().set_index('ligand_id'); sc = pd.read_csv('<HOME>/rev/work/scaffolds.csv').fillna('').set_index('ligand_id'); df['scaffold'] = sc.scaffold
txt = open('<HOME>/rev/work/v13.txt', encoding='utf-8').read().replace('−','-')
blk = txt.rsplit('Appendix Table B1.',1)[1].split('Note: All 15')[0]
pat = re.compile(r'^\s+(\d+)\s+(\S+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+(-?[0-9.]+) \((.*?)\)\s+(-?[0-9.]+)\s+([0-9.]+)\s+([0-9.]+) / ([0-9.]+)\s*$', re.M)
rows = [m.groups() for m in pat.finditer(blk)]
B1 = pd.DataFrame(rows, columns=['rank','ligand_id','p_cons','p_dock','p_cont','p_geo','p_gbsa','best_vina','best_vina_rec','mean_dG','plip','mw','logP'])
for c in B1.columns:
    if c not in ('ligand_id','best_vina_rec'): B1[c] = B1[c].astype(float)
B1['rank'] = B1['rank'].astype(int)
L.add('T14','rows parsed from Appendix Table B1', len(B1), 15, 'manuscript v13', 'regex on the table text', tol=0)
recmap = {'4zloA':'4ZLO-A','4zjiA':'4ZJI-B','4zjiD':'4ZJI-D','4zjjA':'4ZJJ-A'}
out=[]
for r in B1.itertuples():
    d = df.loc[r.ligand_id]
    pocket = [rc for rc in RECS if d[f'gbsa_pocket_{rc}']=='Yes']; mean_inpocket = float(np.mean([d[f'gbsa_dG_{rc}'] for rc in pocket]))
    rec = {}
    rec['rank'] = r.rank; rec['ligand_id'] = r.ligand_id
    chk = [('final rank (rank_consensus_clean_V3)', int(d.rank_consensus_clean_V3), r.rank, 0),
           ('P_cons,V3', round(d.p_cons_V3,3), r.p_cons, 0.0006), ('P_dock', round(d.p_dock,3), r.p_dock, 0.0006), ('P_contact', round(d.p_cont,3), r.p_cont, 0.0006), ('P_geo', round(d.p_geo,3), r.p_geo, 0.0006), ('P_gbsa', round(d.p_gbsa,3), r.p_gbsa, 0.0006),
           ('best raw Vina (kcal/mol)', round(d.best_raw_vina,2), r.best_vina, 0.0051), ('mean dG over in-pocket receptors', round(mean_inpocket,2), r.mean_dG, 0.0051), ('PLIP contacts (mean of 8 residues)', round(d.plip_contacts_mean8,2), r.plip, 0.0051), ('MW', round(d.mw,1), r.mw, 0.051), ('logP (Wildman-Crippen)', round(d.logP,2), r.logP, 0.0051)]
    for lab, val, ref, tol in chk:
        L.ref('T14', f'B1 rank {r.rank} {r.ligand_id}: {lab}', float(val), float(ref), 'Appendix Table B1 (manuscript v13)', 'recomputed from V3 table', tol=tol)
    L.add('T14', f'B1 rank {r.rank} {r.ligand_id}: receptor of the best Vina score', int(recmap[d.best_raw_vina_receptor]==r.best_vina_rec), 1, 'Appendix Table B1', 'receptor label map 4zjiA = 4ZJI-B', tol=0)
    # limiting percentile equals P_cons
    L.add('T14', f'B1 rank {r.rank}: P_cons,V3 equals the minimum of the four percentiles', round(min(d.p_dock,d.p_cont,d.p_geo,d.p_gbsa),3), r.p_cons, 'Appendix Table B1', 'min rule', tol=0.0006)
    out.append(dict(final_rank=r.rank, ligand_id=r.ligand_id, in_Figure_5='yes (position %d)' % r.rank, in_Appendix_Table_B1='yes (row %d)' % r.rank, in_Supplementary_Table_S1='yes if S1 is ordered by final rank (row %d) - confirm against the submitted file' % r.rank,
        P_cons_V3=round(d.p_cons_V3,3), limiting_axis=d.weakest_axis_V3, n_receptors_in_pocket=len(pocket), receptors_in_pocket=';'.join(recmap[x] for x in pocket), mean_dG_in_pocket_receptors=round(mean_inpocket,2), mean_dG_all_four=round(float(d.gbsa_dG_mean4),2),
        best_raw_vina=round(d.best_raw_vina,2), best_raw_vina_receptor=recmap[d.best_raw_vina_receptor], PLIP_contacts_mean8=round(d.plip_contacts_mean8,2), MW=round(d.mw,1), logP_Crippen=round(d.logP,2), net_charge_docked=int(d.net_charge_docked_state), assay_verdict=d.adpglo_verdict,
        aggregation_flag=d.aggregator_risk, PAINS=d.pains, framework_smiles=d.scaffold))
MAP = pd.DataFrame(out); MAP.to_csv(f'{TB}/T14_Figure5_TableB1_TableS1_mapping_top15.csv', index=False)
# --- statements in the B1 note and in Section 3.5
t15 = df.loc[B1.ligand_id]
L.add('T14','all 15 compounds are Tier 1', int(t15.tier.astype(str).str[0].eq('1').sum()), 15, 'B1 note', 'count', tol=0)
L.add('T14','all 15 compounds are neutral in the docked state', int((t15.net_charge_docked_state==0).sum()), 15, 'B1 note', 'count', tol=0)
L.add('T14','zero PAINS alerts among the 15', int((t15.pains=='Yes').sum()), 0, 'B1 note', 'count', tol=0)
caut = sorted(t15[t15.adpglo_verdict=='CAUTION'].index); L.add('T14','number of CAUTION compounds among the 15', len(caut), 6, 'B1 note', 'count', tol=0)
L.add('T14','the six CAUTION IDs equal the list in the B1 note', int(set(caut)=={'K978-0113','E018-1502','2169-0049','D380-0012','F383-0210','D063-1114'}), 1, 'B1 note', 'set equality', tol=0)
agg = sorted(t15[t15.aggregator_risk=='Yes'].index); L.add('T14','aggregation-flagged IDs among the 15 equal E018-1502, 2169-0049, D380-0012', int(set(agg)=={'E018-1502','2169-0049','D380-0012'}), 1, 'B1 note', 'set equality', tol=0)
L.add('T14','consensus scores of the 15 range from 0.771 to 0.831', f"{t15.p_cons_V3.min():.3f}-{t15.p_cons_V3.max():.3f}" == '0.771-0.831', True, 'manuscript Section 3.5', 'min/max', tol=0) if False else L.add('T14','consensus score minimum of the 15 (0.771)', round(float(t15.p_cons_V3.min()),3), 0.771, 'manuscript v13', 'min', tol=0.0006)
L.add('T14','consensus score maximum of the 15 (0.831)', round(float(t15.p_cons_V3.max()),3), 0.831, 'manuscript v13', 'max', tol=0.0006)
L.add('T14','distinct Bemis-Murcko frameworks among the 15 (manuscript: all distinct)', int(t15.scaffold.nunique()), 15, 'manuscript v13', 'count', tol=0)
k = df.loc['K978-0113']; pocket = [rc for rc in RECS if k[f'gbsa_pocket_{rc}']=='Yes']
L.add('T14','K978-0113 qualifies in three receptors (4ZLO-A, 4ZJI-D, 4ZJJ-A)', int(sorted(pocket)==sorted(['4zloA','4zjiD','4zjjA'])), 1, 'B1 note', 'set equality', tol=0)
L.add('T14','K978-0113 mean over the three receptors (-31.93) ', round(float(np.mean([k[f'gbsa_dG_{rc}'] for rc in pocket])),2), -31.93, 'B1 note', 'mean', tol=0.0051)
L.add('T14','K978-0113 mean over all four receptors (-32.10)', round(float(np.mean([k[f'gbsa_dG_{rc}'] for rc in RECS])),2), -32.10, 'B1 note', 'mean', tol=0.0051)
# the other 14 qualify in four receptors
others = [i for i in B1.ligand_id if i!='K978-0113']; L.add('T14','the other 14 compounds qualify in four receptors', int(sum(all(df.loc[i,f'gbsa_pocket_{rc}']=='Yes' for rc in RECS) for i in others)), 14, 'B1 note', 'count', tol=0)
# the three package files agree with each other
a = pd.read_csv('/mnt/user-data/uploads/PAK1_manuscript_package/top15_consensus_V3.csv').set_index('ligand_id'); b = pd.read_csv(f'{UP}/PAK1_TOP15_V3_poses_and_receptors/top15_V3_table.csv').set_index('ligand_id')
common = ['p_cons_V3','p_dock','p_cont','p_geo','p_gbsa']
L.add('T14','package top-15 CSV vs V3 table: max abs diff of the five scores (15 compounds)', float(max((a.loc[B1.ligand_id,c]-df.loc[B1.ligand_id,c]).abs().max() for c in common)), 0.0, 'PAK1_manuscript_package/top15_consensus_V3.csv', 'comparison', tol=1e-9)
L.add('T14','top-15 pose package table vs V3 table: max abs diff of the five scores', float(max((b.loc[B1.ligand_id,c]-df.loc[B1.ligand_id,c]).abs().max() for c in common)), 0.0, 'PAK1_TOP15_V3_poses_and_receptors/top15_V3_table.csv', 'comparison', tol=1e-9)
L.add('T14','Figure 5 / Table B1 / package order identical (rank_V3 of B1 rows = 1..15)', int(list(df.loc[B1.ligand_id,'rank_consensus_clean_V3'])==list(range(1,16))), 1, 'V3 table', 'order', tol=0)

# --- formatting in the submitted docx: bold = P_cons,V3 ; underline = limiting component (Table B1 note)
import docx
dd = docx.Document('/mnt/user-data/attachments/e29465c6-2e45-51d7-b3a4-2e88b405b982/63eb98e6-PAK1_in_silico_screen_manuscript_v13.docx')
tb = [t for t in dd.tables if t.rows[0].cells[0].text.strip()=='Rank' and len(t.columns)>=11][0]
axmap = {3:'docking', 4:'contacts', 5:'pose', 6:'mmgbsa'}
nbad = 0
for r in tb.rows[1:]:
    cells = r.cells; lid = cells[1].text.strip()
    und = [axmap[i] for i in axmap if any(ru.underline for pa in cells[i].paragraphs for ru in pa.runs)]
    bold_ok = any(ru.bold for pa in cells[2].paragraphs for ru in pa.runs)
    lim = df.loc[lid,'weakest_axis_V3']
    ok = (und==[lim]) and bold_ok; nbad += (not ok)
    if not ok: print('formatting mismatch', lid, und, lim, bold_ok)
L.add('T14','Table B1 formatting: underlined cell = limiting axis and P_cons,V3 bold in all 15 rows (rows failing)', nbad, 0, 'manuscript v13 docx run formatting vs weakest_axis_V3', 'python-docx', tol=0)

L.save(); print('done')
