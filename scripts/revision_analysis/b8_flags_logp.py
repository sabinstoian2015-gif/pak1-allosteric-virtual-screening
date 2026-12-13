"""B8. T10 - operational definitions and counts for CLEAN / CAUTION / HIGH_RISK, tier definitions, and logP provenance ('Physicochemical descriptors and alerts')."""
import sys, ast, shutil, hashlib, importlib.util, io, contextlib, collections, time
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, rdMolDescriptors, Descriptors
RDLogger.DisableLog('rdApp.*')
from common import *
from chk import Log
L = Log('b8'); TB = f'{OUT}/tables'
SRC = f'{REL}/scripts/03_assay_flags.py'; DST = '<HOME>/rev/scripts/vendor/03_assay_flags.py'
shutil.copy(SRC, DST)
sha = lambda p: hashlib.sha256(open(p,'rb').read()).hexdigest()
L.add('T10','vendor copy of 03_assay_flags.py is byte-identical to the release script (SHA-256 equal; 1 = yes)', int(sha(SRC)==sha(DST)), 1, SRC, 'SHA-256', tol=0)
spec = importlib.util.spec_from_file_location('assay_flags', DST); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
buf = io.StringIO()
with contextlib.redirect_stdout(buf): bad = M.selftest()
L.add('T10','selftest of the release script (failures)', bad, 0, '03_assay_flags.py --selftest', 'run unmodified under RDKit ' + __import__('rdkit').__version__, tol=0)
print(buf.getvalue().splitlines()[-1])
# --- extract rules as written in the source
tree = ast.parse(open(DST).read()); custom = None
for node in tree.body:
    if isinstance(node, ast.Assign) and getattr(node.targets[0],'id','')=='CUSTOM' and isinstance(node.value, ast.Dict): custom = ast.literal_eval(node.value); break
rules = pd.DataFrame([dict(rule=k, category=v[1], weight=v[2], smarts=' | '.join(v[0])) for k,v in custom.items()])
rules.to_csv(f'{TB}/T10b_custom_SMARTS_rules_as_implemented.csv', index=False); print(len(rules), 'custom rules;', rules.category.value_counts().to_dict())
L.add('T10','number of custom SMARTS rules in the script (all compile)', len(rules), len(M.CUSTOM), 'script', 'AST parse vs compiled dictionary', tol=0)
# --- run the script's flags() on all 6,996 parent structures
fl2 = pd.read_csv(f"{V2}/inputs/library_flags_and_pose_metrics_all_6996.csv")[['ligand_id','parent_neutral_smiles']]
t0=time.time(); out=[]
for r in fl2.itertuples():
    m = Chem.MolFromSmiles(r.parent_neutral_smiles); f = M.flags(m); f['ligand_id'] = r.ligand_id; f['n_arom_rings'] = rdMolDescriptors.CalcNumAromaticRings(m); f['crippen_logP_full'] = Crippen.MolLogP(m); out.append(f)
RUN = pd.DataFrame(out).set_index('ligand_id'); print(f'flags computed for {len(RUN)} compounds in {time.time()-t0:.0f}s')
RUN.to_csv('<HOME>/rev/work/flags_rerun.csv')
df = load_v3().set_index('ligand_id'); yes = lambda s: s.astype(str).str.lower().isin(['yes','1','true'])
cmp = {}
cmp['verdict'] = int((RUN.adpglo_verdict != df.loc[RUN.index,'adpglo_verdict']).sum()); cmp['score'] = int((RUN.adpglo_risk_score != df.loc[RUN.index,'adpglo_risk_score']).sum())
for col, dcol in (('pains','pains'),('brenk','brenk'),('nih','nih'),('michael_acceptor','michael_acceptor'),('reactive','reactive'),('thiol_reactive','thiol_reactive'),('coumarin','coumarin_chromone'),('luciferase_chemotype','luciferase_chemotype'),('redox_cycler','redox_cycler'),('chelator','chelator'),('dye_like','dye_like')):
    cmp[col] = int(((RUN[col].fillna('').astype(str)!='') != yes(df.loc[RUN.index,dcol])).sum())
cmp['aggregator_risk'] = int((RUN.aggregator_risk.astype(int).astype(bool) != yes(df.loc[RUN.index,'aggregator_risk'])).sum())
cmp['large_fused_aromatic'] = int((RUN.large_fused_aromatic_ge4.astype(int).astype(bool) != yes(df.loc[RUN.index,'large_fused_aromatic'])).sum())
print('compounds whose re-run differs from the shipped value:', cmp)
for k,v in cmp.items(): L.add('T10',f're-run of 03_assay_flags.py vs shipped table: compounds differing in {k} (of 6,996)', v, 0, 'V3 ranking_consensus.csv', 'unmodified script re-run on parent_neutral_smiles', tol=0)
vc = RUN.adpglo_verdict.value_counts().to_dict(); print('verdict counts re-run:', vc, '| shipped:', df.adpglo_verdict.value_counts().to_dict())
# --- Crippen logP: which logP is in the table?
cr = RUN.crippen_logP_full; tl = df.loc[RUN.index,'logP']
print('table logP vs Crippen(parent): max abs diff', float((tl-cr).abs().max()), 'mean', float((tl-cr).mean()), 'rounded-to-2 equal share', float((np.round(cr,2)==tl).mean()))
L.add('T10','table logP equals RDKit Wildman-Crippen logP of the neutral parent (max abs diff, log units)', float((tl-cr).abs().max()), 0.0, 'V3 ranking_consensus.csv logP', 'RDKit Crippen.MolLogP on parent_neutral_smiles', tol=0.011)
cr_dock = pd.Series({lid: Crippen.MolLogP(Chem.MolFromSmiles(s)) for lid,s in df.smiles_docked_state.items()})
print('Crippen of docked (charged) state vs parent: max abs diff', float((cr_dock-cr.reindex(cr_dock.index)).abs().max()))
# aggregator flag uses the same Crippen value
aggc = ((cr>5)&(RUN.n_arom_rings>=3)); L.add('T10','aggregation flag = Crippen logP > 5 and >= 3 aromatic rings, recomputed independently (compounds differing from shipped aggregator_risk)', int((aggc != yes(df.loc[RUN.index,'aggregator_risk'])).sum()), 0, 'V3 table', 'independent recomputation', tol=0)
# --- the counts: library / Tier 1 / final 200
df['verdict'] = df.adpglo_verdict; df['aggflag'] = yes(df.aggregator_risk)
pop = {'library (6,996)': df, 'Tier 1 (5,011)': df[df.tier.astype(str).str[0]=='1'], 'final top 200': df[df.rank_consensus_clean_V3<=200]}
rows=[]
for k,d in pop.items():
    d = d.copy(); r = dict(population=k, n=len(d), CLEAN=int((d.verdict=='CLEAN').sum()), CAUTION=int((d.verdict=='CAUTION').sum()), HIGH_RISK=int((d.verdict=='HIGH_RISK').sum()),
        aggregation_flag_logP_gt5_and_3plus_aromatic_rings=int(d.aggflag.sum()), PAINS=int(yes(d.pains).sum()), Brenk=int(yes(d.brenk).sum()), NIH_recorded_not_scored=int(yes(d.nih).sum()), michael_acceptor=int(yes(d.michael_acceptor).sum()), reactive=int(yes(d.reactive).sum()),
        coumarin_chromone=int(yes(d.coumarin_chromone).sum()), luciferase_chemotype=int(yes(d.luciferase_chemotype).sum()), redox_cycler=int(yes(d.redox_cycler).sum()), chelator=int(yes(d.chelator).sum()), dye_like=int(yes(d.dye_like).sum()), thiol_reactive=int(yes(d.thiol_reactive).sum()),
        large_fused_aromatic_4plus_rings=int(yes(d.large_fused_aromatic).sum()), MW_gt_500=int(yes(d.mw_gt_500).sum()))
    rows.append(r)
CT = pd.DataFrame(rows); CT.to_csv(f'{TB}/T10c_alert_counts_library_Tier1_top200.csv', index=False); print(CT.T.to_string())
t200 = CT[CT.population=='final top 200'].iloc[0]
L.ref('T10','final top 200: CLEAN', int(t200.CLEAN), 131, 'manuscript', 'verdict count', tol=0)
L.ref('T10','final top 200: CAUTION', int(t200.CAUTION), 69, 'manuscript', 'verdict count', tol=0)
L.ref('T10','final top 200: with an aggregation flag', int(t200.aggregation_flag_logP_gt5_and_3plus_aromatic_rings), 38, 'manuscript', 'flag count', tol=0)
L.ref('T10','final top 200: HIGH_RISK (must be 0 by construction)', int(t200.HIGH_RISK), 0, 'Tier-1 definition', 'verdict count', tol=0)
L.add('T10','library: aggregation flags recomputed vs the dictionary count of the release (972)', int(CT.iloc[0].aggregation_flag_logP_gt5_and_3plus_aromatic_rings), 972, 'column_dictionary.csv n_yes', 'count', tol=0)
# --- CAUTION composition in the top 200 (which alert drives the CAUTION annotation)
t = pop['final top 200'].copy(); cau = t[t.verdict=='CAUTION'].copy()
def reasons(r):
    rs=[]
    if r.aggflag: rs.append('aggregation flag')
    if str(r.brenk)=='Yes': rs.append('Brenk alert')
    for c,lab in (('coumarin_chromone','coumarin/chromone'),('chelator','chelator'),('reactive','reactive group'),('nih','NIH alert (not scored)')):
        if str(r[c])=='Yes': rs.append(lab)
    return ' + '.join(rs) if rs else '(other custom rule)'
cau['caution_driver'] = cau.apply(reasons, axis=1)
comp = cau.caution_driver.value_counts().rename_axis('alerts_present_on_CAUTION_compounds').reset_index(name='compounds'); comp.to_csv(f'{TB}/T10e_CAUTION_composition_in_top200.csv', index=False); print(comp.to_string(index=False))
L.add('T10','CAUTION composition table sums to 69', int(comp.compounds.sum()), 69, 'recomputation', 'sum', tol=0)
L.add('T10','all 38 aggregation-flagged top-200 compounds are CAUTION (none CLEAN)', int((t[t.aggflag].verdict=='CAUTION').sum()), 38, 'recomputation', 'cross-tab', tol=0)
# --- tier definitions: counts by exclusion reason and by verdict
tier = df.copy(); tier['tier_short'] = tier.tier.astype(str).str[:1]
_redock = tier[tier.gbsa_status.astype(str).str.startswith('scored (V2')].tier_short.value_counts().to_dict(); n_rd2, n_rd3 = int(_redock.get('2',0)), int(_redock.get('3',0))
L.add('T10','re-docked revised-protonation compounds that are Tier 2', n_rd2, 20, 'recomputation (V3 table gbsa_status)', 'count', tol=0)
L.add('T10','re-docked revised-protonation compounds that are Tier 3', n_rd3, 4, 'recomputation (V3 table gbsa_status)', 'count', tol=0)
tt = tier.groupby('tier_short').agg(n=('ligand_id','size')).T if False else None
rows=[]
for tr, d in tier.reset_index().groupby('tier_short'):
    rows.append(dict(tier=tr, definition={'1':'MW <= 500 Da, verdict not HIGH_RISK, no unresolved protonation warning; eligible for ranking','2':f'borderline protonation assignment; docked but not eligible for the primary ranking ({n_rd2} of them were re-docked after the protonation-rule update)','3':f'verdict HIGH_RISK, or MW > 500 Da, or an implausible formal charge (protonation likely wrong); excluded from prioritization ({n_rd3} of them were re-docked after the protonation-rule update)'}[tr],
                     n=len(d), CLEAN=int((d.verdict=='CLEAN').sum()), CAUTION=int((d.verdict=='CAUTION').sum()), HIGH_RISK=int((d.verdict=='HIGH_RISK').sum()), MW_gt_500=int(yes(d.mw_gt_500).sum()), protonation_likely_wrong=int(yes(d.protonation_likely_wrong).sum())))
TD = pd.DataFrame(rows); TD.to_csv(f'{TB}/T10d_tier_definitions_and_counts.csv', index=False); print(TD.to_string(index=False))
L.ref('T10','Tier 1 compounds', int(TD.loc[TD.tier=='1','n'].iloc[0]), 5011, 'manuscript', 'count', tol=0)
L.ref('T10','Tier 2 compounds', int(TD.loc[TD.tier=='2','n'].iloc[0]), 635, 'manuscript', 'count', tol=0)
L.ref('T10','Tier 3 compounds', int(TD.loc[TD.tier=='3','n'].iloc[0]), 1350, 'manuscript', 'count', tol=0)
# --- logP provenance & consistency
lp = pd.DataFrame({'crippen_parent': cr, 'crippen_docked_state': cr_dock.reindex(cr.index)}); lp['tier'] = df.loc[lp.index,'tier'].astype(str).str[:1]; lp['top200'] = df.loc[lp.index,'rank_consensus_clean_V3']<=200
def ms(s): return f'{s.mean():.2f} +- {s.std():.2f}'
rowsl=[]
for k, mask in (('library (6,996)', slice(None)), ('Tier 1 (5,011)', lp.tier=='1'), ('final top 200', lp.top200)):
    d = lp.loc[mask]; rowsl.append(dict(population=k, n=len(d), RDKit_Wildman_Crippen_parent_mean_SD=ms(d.crippen_parent), median=round(d.crippen_parent.median(),2), share_logP_le_5_pct=round(100*(d.crippen_parent<=5).mean(),1), RDKit_Crippen_docked_state_mean_SD=ms(d.crippen_docked_state)))
LP = pd.DataFrame(rowsl)
LP['DataWarrior_mean_SD_reported_in_manuscript_(not_recomputable_here)'] = ['3.14 +- 1.17 (Table 1; 95.2% <= 5)', 'not reported', '3.34 (Section 3.5, mean)']
LP.to_csv(f'{TB}/T10f_logP_by_calculation_and_population.csv', index=False); print(LP.to_string(index=False))
prov = pd.DataFrame([
 dict(use_in_workflow='Tier-1 filtering (alert verdict, HIGH_RISK exclusion)', where_in_manuscript='Section 2.1 (library curation: structural alerts and tiers)', logP_source='RDKit Wildman-Crippen (Crippen.MolLogP) of the neutral parent structure; only enters through the aggregation alert (logP > 5 and >= 3 aromatic rings, +2 to the alert score); logP alone never excludes a compound', evidence='03_assay_flags.py lines 89-90; re-run reproduces all 6,996 aggregation flags'),
 dict(use_in_workflow='Size/lipophilicity regression of the docking score (P_dock)', where_in_manuscript='Section 2.5', logP_source='RDKit Wildman-Crippen of the neutral parent (the table column logP)', evidence='table logP equals Crippen of the parent to rounding (see CHECKS)'),
 dict(use_in_workflow='MM-GBSA correction (heavy atoms + logP + charge class)', where_in_manuscript='Section 2.6', logP_source='the same table column (RDKit Wildman-Crippen of the neutral parent)', evidence='gbsa_per_pose.csv logP column equals the table logP'),
 dict(use_in_workflow='Aggregation flag', where_in_manuscript='Section 2.1', logP_source='RDKit Wildman-Crippen of the neutral parent', evidence='as above'),
 dict(use_in_workflow='Descriptive comparisons (Table 1, library vs top 200: 3.14 vs 3.34), Appendix Table B1', where_in_manuscript='Sections 2.7, 3.1, 3.5; Table 1; Appendix B', logP_source='DataWarrior calculated logP (different algorithm; about 0.6 log units lower on average than Wildman-Crippen in this library)', evidence='library mean 3.14 (DataWarrior, reported) vs 3.75 (Crippen, recomputed)')])
prov.to_csv(f'{TB}/T10g_logP_provenance_by_use.csv', index=False)
# the per-compound table logP equals the per-pose table logP
P = pd.read_csv(f"{V3}/mmgbsa/gbsa_per_pose.csv", usecols=['ligand_id','logP']).drop_duplicates('ligand_id').set_index('ligand_id')
common = P.index.intersection(df.index); L.add('T10','MM-GBSA per-pose table logP equals the ranking-table logP (max abs diff over the scored compounds)', float((P.loc[common,'logP']-df.loc[common,'logP']).abs().max()), 0.0, 'gbsa_per_pose.csv vs ranking_consensus.csv', 'comparison', tol=1e-9)
L.ref('T10','library: mean Wildman-Crippen logP (recomputed; Table 1 reports the DataWarrior value 3.14)', round(float(lp.crippen_parent.mean()),2), 3.75, 'recomputation (table mean 3.75)', 'Crippen', tol=0.006)
L.save()
