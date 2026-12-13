"""B7. T09 - robustness of the MM-GBSA correction across charge classes and verification of the Section 3.4 numbers / Figure 3."""
import sys
sys.path.insert(0, '<HOME>/rev/scripts/vendor'); sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy import stats as st
import gbsa_core as G
from common import *
from chk import Log
L = Log('b7'); TB = f'{OUT}/tables'
df = load_v3()
T = df.set_index('ligand_id')[['tier','n_heavy_atoms','logP','net_charge_docked_state','p_dock','p_cont','p_geo','p_cons','gbsa_status','rank_consensus_clean','rank_consensus_clean_V3','p_gbsa','p_gbsa_within_class','gbsa_score','gbsa_n_receptors_used']].copy()
A = T[T.gbsa_status=='scored'].sort_values('rank_consensus_clean').index.tolist()
B = sorted(T[T.gbsa_status.astype(str).str.startswith('scored (V2')].index.tolist())
P = pd.read_csv(f"{V3}/mmgbsa/gbsa_per_pose.csv").rename(columns={'dG_igb2':'dG','dG_igb5':'dG5','net_charge':'charge'})
P = P[['ligand_id','receptor','pose_in_pocket','dG','dG5','n_heavy_atoms','logP','charge']]
fitfile = pd.read_csv(f"{V3}/mmgbsa/gbsa_model_fit.csv"); print(fitfile.columns.tolist()); print(fitfile.round(4).to_string(index=False))
Pa = P[P.ligand_id.isin(A)].copy(); Pa['elig'] = Pa.pose_in_pocket=='Yes'; fit = Pa[Pa.elig].copy()
CL = {-1:'anionic (-1)', 0:'neutral (0)', 1:'cationic (+1)'}
# ---------------- counts and raw medians
L.ref('T09','complexes entering the correction fit (of 4,000)', len(fit), 3591, 'manuscript Section 3.4', 'in-pocket poses of the 1,000 scored compounds', tol=0)
cnt = fit.charge.value_counts().to_dict()
L.ref('T09','anionic complexes in the fit', cnt.get(-1,0), 116, 'manuscript', 'count', tol=0)
L.ref('T09','neutral complexes in the fit', cnt.get(0,0), 3437, 'manuscript', 'count', tol=0)
L.ref('T09','cationic complexes in the fit', cnt.get(1,0), 38, 'manuscript', 'count', tol=0)
med = (-fit.groupby('charge').dG.median()).round(1).to_dict()
L.ref('T09','median -dG anionic (kcal/mol), four-receptor pool', med[-1], 27.3, 'manuscript', 'median of -dG over the in-pocket complexes', tol=0.05)
L.ref('T09','median -dG neutral', med[0], 34.4, 'manuscript', 'same', tol=0.05)
L.ref('T09','median -dG cationic', med[1], 36.9, 'manuscript', 'same', tol=0.05)
# compounds by class in the scored set and in the final top 200 / Tier 1
cls_A = T.loc[A,'net_charge_docked_state'].value_counts().to_dict()
L.ref('T09','scored set (1,000 compounds): anionic compounds', cls_A.get(-1,0), 32, 'earlier verification', 'count', tol=0)
L.ref('T09','scored set: cationic compounds', cls_A.get(1,0), 13, 'earlier verification', 'count', tol=0)
top200 = T[T.rank_consensus_clean_V3<=200]; assert len(top200)==200
cls_top = top200.net_charge_docked_state.value_counts().to_dict(); cls_t1 = T[T.tier.astype(str).str[0]=='1'].net_charge_docked_state.value_counts().to_dict()
print('classes: scored', cls_A, '| top200', cls_top, '| tier1', cls_t1)
# ---------------- per-receptor OLS with standard errors, nested R2
rows=[]; dec=[]
def ols(X,y):
    b, *_ = np.linalg.lstsq(X,y,rcond=None); e = y - X@b; n,p = X.shape; s2 = (e@e)/(n-p); cov = s2*np.linalg.inv(X.T@X); return b, np.sqrt(np.diag(cov)), e, n-p
def r2(X,y):
    b, *_ = np.linalg.lstsq(X,y,rcond=None); e = y-X@b; return 1-(e@e)/(((y-y.mean())**2).sum())
mf = fitfile.set_index('receptor') if 'receptor' in fitfile.columns else None
manu_r2 = {'4zloA':32.7,'4zjiA':39.2,'4zjiD':34.5,'4zjjA':49.0}
spearman_rows=[]
for r in RECS:
    d = fit[fit.receptor==r]; y = d.dG.to_numpy(float)
    X = G.design(d, ('HA','logP','charge')); b, se, e, dfree = ols(X,y)
    tcrit = st.t.ppf(0.975, dfree)
    names = ['intercept','heavy_atoms','logP','charge_minus1','charge_plus1']
    full_r2 = r2(X,y)
    r2_HA = r2(G.design(d,('HA',)),y); r2_HAlogP = r2(G.design(d,('HA','logP')),y); r2_HAcharge = r2(G.design(d,('HA','charge')),y)
    r2_charge = r2(np.column_stack([np.ones(len(d)),(d.charge==-1).astype(float),(d.charge==1).astype(float)]),y)
    r2_logP = r2(G.design(d,('logP',)),y)
    row = dict(receptor=r, n_complexes=len(d), n_anionic=int((d.charge==-1).sum()), n_neutral=int((d.charge==0).sum()), n_cationic=int((d.charge==1).sum()), R2_full=round(full_r2,4), R2_manuscript_pct=manu_r2[r], residual_SD_population=round(float(e.std()),4), resid_df=dfree)
    for nm,bb,ss in zip(names,b,se): row.update({f'coef_{nm}':round(float(bb),4), f'se_{nm}':round(float(ss),4), f'ci95_lo_{nm}':round(float(bb-tcrit*ss),4), f'ci95_hi_{nm}':round(float(bb+tcrit*ss),4)})
    row.update(dict(R2_heavy_atoms_only=round(r2_HA,4), R2_logP_only=round(r2_logP,4), R2_charge_class_only=round(r2_charge,4), R2_HA_plus_logP=round(r2_HAlogP,4), R2_HA_plus_charge=round(r2_HAcharge,4),
                    unique_R2_of_charge_after_HA_logP=round(full_r2-r2_HAlogP,4), unique_R2_of_logP_after_HA_charge=round(full_r2-r2_HAcharge,4), unique_R2_of_HA_after_logP_charge=round(full_r2-r2(G.design(d,('logP','charge')),y),4)))
    rows.append(row)
    L.ref('T09',f'R2 of the correction model, {r} (%)', round(100*full_r2,1), manu_r2[r], 'manuscript Section 3.4', 'OLS', tol=0.05)
    fr = fitfile[fitfile.receptor==r].iloc[0]
    shipped = [fr.intercept, fr.per_heavy_atom, fr.per_logP_unit, fr.charge_minus1_offset, fr.charge_plus1_offset]
    L.add('T09',f'coefficients of the {r} fit equal gbsa_model_fit.csv (max abs diff over the 5 coefficients)', float(max(abs(b[i]-shipped[i]) for i in range(5))), 0.0, 'V3 mmgbsa/gbsa_model_fit.csv', 'independent numpy lstsq vs shipped (shipped values are rounded to 4 decimals)', tol=2e-4)
    L.add('T09',f'{r}: number of fitted poses equals gbsa_model_fit.csv', len(d), int(fr.poses_fitted), 'V3 mmgbsa/gbsa_model_fit.csv', 'count', tol=0)
    # decomposition of the raw difference of class means (in -dG) into charge offset + size + logP (exact identity for OLS with an intercept and class dummies)
    m = {c: d[d.charge==c] for c in (-1,0,1)}
    for c,idx in ((-1,3),(1,4)):
        raw = -(m[c].dG.mean() - m[0].dG.mean()); off = -b[idx]; ha = -b[1]*(m[c].n_heavy_atoms.mean()-m[0].n_heavy_atoms.mean()); lp = -b[2]*(m[c].logP.mean()-m[0].logP.mean())
        dec.append(dict(receptor=r, charged_class=CL[c], n_complexes_charged=len(m[c]), mean_minus_dG_charged=round(float(-m[c].dG.mean()),2), mean_minus_dG_neutral=round(float(-m[0].dG.mean()),2),
                        raw_difference_vs_neutral_kcal=round(float(raw),2), part_charge_offset=round(float(off),2), part_heavy_atoms=round(float(ha),2), part_logP=round(float(lp),2), sum_of_parts=round(float(off+ha+lp),2),
                        mean_heavy_atoms_charged=round(float(m[c].n_heavy_atoms.mean()),2), mean_heavy_atoms_neutral=round(float(m[0].n_heavy_atoms.mean()),2), mean_logP_charged=round(float(m[c].logP.mean()),2), mean_logP_neutral=round(float(m[0].logP.mean()),2),
                        charge_offset_95CI_lo=round(float(-(b[idx]+tcrit*se[idx])),2), charge_offset_95CI_hi=round(float(-(b[idx]-tcrit*se[idx])),2)))
        L.add('T09',f'{r} {CL[c]}: raw mean difference equals offset + size part + logP part (identity)', round(float(raw),6), round(float(off+ha+lp),6), 'algebra of OLS with intercept and class dummies', 'exact identity (class residual means are zero)', tol=1e-6)
    # Figure 3 numbers: Spearman of heavy atoms with -dG before and residual after
    from scipy.stats import spearmanr
    rho_raw = spearmanr(d.n_heavy_atoms, -d.dG).statistic; rho_res = spearmanr(d.n_heavy_atoms, e).statistic
    spearman_rows.append(dict(receptor=r, n=len(d), spearman_HA_vs_minus_dG_raw=round(float(rho_raw),3), spearman_HA_vs_residual=round(float(rho_res),3), spearman_logP_vs_minus_dG_raw=round(float(spearmanr(d.logP,-d.dG).statistic),3), spearman_logP_vs_residual=round(float(spearmanr(d.logP,e).statistic),3)))
    print(r, 'rho raw', round(float(rho_raw),3), 'resid', round(float(rho_res),3))
Rt = pd.DataFrame(rows); Dt = pd.DataFrame(dec); Sp = pd.DataFrame(spearman_rows)
L.ref('T09','Figure 3a: n of 4ZLO-A complexes', int(Rt.loc[Rt.receptor=='4zloA','n_complexes'].iloc[0]), 870, 'manuscript Figure 3 legend', 'count', tol=0)
L.ref('T09','Figure 3a: Spearman of heavy atoms with -dG, 4ZLO-A', float(Sp.loc[Sp.receptor=='4zloA','spearman_HA_vs_minus_dG_raw'].iloc[0]), 0.50, 'manuscript Figure 3 legend', 'Spearman', tol=0.006)
L.ref('T09','Figure 3b: Spearman of heavy atoms with the residual, 4ZLO-A', float(Sp.loc[Sp.receptor=='4zloA','spearman_HA_vs_residual'].iloc[0]), -0.01, 'manuscript Figure 3 legend', 'Spearman', tol=0.006)
L.add('T09','range of raw Spearman rho(heavy atoms, -dG) over four receptors: minimum (manuscript: 0.50)', float(Sp.spearman_HA_vs_minus_dG_raw.min()), 0.50, 'manuscript', 'Spearman', tol=0.006)
L.add('T09','range of raw Spearman rho(heavy atoms, -dG) over four receptors: maximum (manuscript: 0.66)', float(Sp.spearman_HA_vs_minus_dG_raw.max()), 0.66, 'manuscript', 'Spearman', tol=0.006)
L.add('T09','largest |Spearman rho(heavy atoms, residual)| over four receptors (manuscript: about 0.03 or less)', float(Sp.spearman_HA_vs_residual.abs().max()), 0.03, 'manuscript', 'Spearman', tol=0.012)
Rt.T.to_csv(f'{TB}/T09b_charge_correction_regression_per_receptor.csv', header=False)
Dt.to_csv(f'{TB}/T09c_decomposition_of_raw_charge_class_differences.csv', index=False)
Sp.to_csv(f'{TB}/T09f_size_logP_dependence_before_after_correction.csv', index=False)
print(Dt.to_string(index=False))
# ---------------- composition table
ct = pd.DataFrame({'compounds_in_Tier1': pd.Series(cls_t1), 'compounds_in_scored_set_1000': pd.Series(cls_A), 'compounds_in_final_top200': pd.Series(cls_top), 'complexes_in_correction_fit': fit.charge.value_counts()}).fillna(0).astype(int).sort_index()
CL.update({-3:'other (-3)', 2:'other (+2)'}); ct.index = [CL.get(i, str(i)) for i in ct.index]
ct['share_of_scored_set_reaching_top200_pct'] = (100*ct.compounds_in_final_top200/ct.compounds_in_scored_set_1000.replace(0,np.nan)).round(1)
medmap = {CL[-1]:med[-1], CL[0]:med[0], CL[1]:med[1]}
ct['median_minus_dG_kcal_per_mol_(pooled_4_receptors)'] = [medmap.get(i, np.nan) for i in ct.index]
ct['within_class_percentile_step_(1/n_scored_compounds)'] = (1/ct.compounds_in_scored_set_1000.replace(0,np.nan)).round(3)
# class-level descriptors of the scored set
def q(s): return f'{s.median():.1f} [{s.quantile(.25):.1f}-{s.quantile(.75):.1f}]'
inv = {v:k for k,v in CL.items()}
ct['median_heavy_atoms_[IQR]_scored_set'] = [q(T.loc[A][T.loc[A].net_charge_docked_state==inv[i]].n_heavy_atoms) if (T.loc[A].net_charge_docked_state==inv[i]).any() else '' for i in ct.index]
ct['median_logP_[IQR]_scored_set'] = [q(T.loc[A][T.loc[A].net_charge_docked_state==inv[i]].logP) if (T.loc[A].net_charge_docked_state==inv[i]).any() else '' for i in ct.index]
# undefined (fewer than two in-pocket receptors) by class
und = T.loc[A][T.loc[A].gbsa_score.isna()] if 'gbsa_score' in T else None
S_prim = G.family(P, T, A, B, G.PRIMARY, float(T.loc[A,'p_cons'].min()))[0]
und = S_prim.loc[A][S_prim.loc[A,'S'].isna()]
ct['compounds_without_defined_score_(<2_in-pocket_receptors)'] = [int((und.charge==inv[i]).sum()) for i in ct.index]
L.ref('T09','scored compounds with fewer than two in-pocket receptors (undefined MM-GBSA score)', len(und), 17, 'manuscript', 'count', tol=0)
ct.to_csv(f'{TB}/T09a_charge_class_composition_and_raw_medians.csv'); print(ct.T.to_string())
# ---------------- manuscript sentence: p_gbsa range and median
pg = T.loc[A,'p_gbsa']; print('p_gbsa range', pg.min(), pg.max(), 'median (1000)', pg.median(), 'median defined', T.loc[A][T.loc[A].gbsa_score.notna()].p_gbsa.median())
L.ref('T09','p_gbsa minimum (= C)', round(float(pg.min()),4), 0.5031, 'manuscript', 'min', tol=0.00006)
L.ref('T09','p_gbsa maximum', round(float(pg.max()),4), 1.0, 'manuscript', 'max', tol=1e-9)
L.ref('T09','p_gbsa median over the 1,000 scored compounds', round(float(pg.median()),3), 0.748, 'manuscript', 'median', tol=0.0006)
L.add('T09','scored compounds with at least two in-pocket receptors', 1000-len(und), 983, 'manuscript', 'count', tol=0)
# ---------------- extra robustness: do the charge terms matter for the ranking?
c = float(T.loc[A,'p_cons'].min()); fam0,_,_ = G.family(P,T,A,B,G.PRIMARY,c); rk0,_ = G.rank_scored(T,fam0,A,'min'); top0=set(rk0[rk0<=200].index)
extra=[]
for lab, over in (('primary', {}), ('EXTRA: heavy atoms + logP only (charge terms dropped, class-wise percentiles kept)', dict(terms=('HA','logP'))),
                  ('EXTRA: heavy atoms + logP only AND one percentile for all classes', dict(terms=('HA','logP'), class_rank=False)),
                  ('G04: heavy atoms + charge (logP dropped)', dict(terms=('HA','charge'))), ('G05: heavy atoms only', dict(terms=('HA',))), ('G08: one percentile for all charge classes', dict(class_rank=False))):
    fam,_,_ = G.family(P,T,A,B,dict(G.PRIMARY, **over),c); rk,_ = G.rank_scored(T,fam,A,'min'); top=set(rk[rk<=200].index)
    chg = T.loc[sorted(top),'net_charge_docked_state'].value_counts().to_dict()
    extra.append(dict(variant=lab, shared_with_primary_top200=len(top&top0), anionic_in_top200=chg.get(-1,0), neutral_in_top200=chg.get(0,0), cationic_in_top200=chg.get(1,0), anionic_in_both=len([i for i in top&top0 if T.loc[i,'net_charge_docked_state']==-1]), cationic_in_both=len([i for i in top&top0 if T.loc[i,'net_charge_docked_state']==1])))
Ex = pd.DataFrame(extra); print(Ex.to_string(index=False)); Ex.to_csv(f'{TB}/T09d_charge_term_robustness_of_top200.csv', index=False)
t01 = pd.read_csv(f'{TB}/T01_sensitivity_variants_G01-G19_R1-R4.csv').set_index('id')
for vid, lab in (('G04','G04: heavy atoms + charge (logP dropped)'),('G05','G05: heavy atoms only'),('G08','G08: one percentile for all charge classes')):
    L.add('T09',f'{vid}: shared top-200 recomputed here equals T01 (and the shipped overlap)', int(Ex.loc[Ex.variant==lab,'shared_with_primary_top200'].iloc[0]), int(t01.loc[vid,'shared_with_V3_top200']), 'T01', 'same routine', tol=0)
print('T01 overlaps G04,G05,G08,R1:', {k:int(t01.loc[k,'shared_with_V3_top200']) for k in ('G04','G05','G08','R1')})
L.add('T09','offset-invariance: with class-wise percentiles the charge dummies act only through the slopes (extra variant overlap is reported, not asserted)', int(Ex.iloc[1].shared_with_primary_top200), int(Ex.iloc[1].shared_with_primary_top200), 'recomputation', 'recorded', tol=0)
L.save()
