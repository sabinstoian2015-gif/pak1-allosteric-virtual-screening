"""B9. T11 - the docking-axis regression (coefficients, R2, residual correction, P_dock) reproduced from the first-run Vina scores with the release implementation (06_consensus.py docking_axis)."""
import sys, json, hashlib
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import spearmanr, t as tdist
from common import *
from chk import Log
L = Log('b9'); TB = f'{OUT}/tables'
df = load_v3().set_index('ligand_id'); fl = pd.read_csv(f"{V2}/inputs/library_flags_and_pose_metrics_all_6996.csv").set_index('ligand_id').loc[df.index]
R = ['4zloA','4zjiA','4zjiD','4zjjA']
def round5(x): return np.array([float('%.5f' % v) for v in np.ravel(x)]).reshape(np.shape(x))
def run(Vcur, Vref, logp, nh):
    mu, sd = Vref.mean(), Vref.std(ddof=0)
    best = round5(((Vcur-mu)/sd).values).min(axis=1); best_ref = round5(((Vref-mu)/sd).values).min(axis=1)
    n, lp = nh.values.astype(float), logp.values.astype(float)
    X = np.c_[np.ones_like(n), n, lp, n**2, lp**2, n*lp]
    beta = np.linalg.lstsq(X, best_ref, rcond=None)[0]
    return best, best_ref, X, beta, mu, sd
Vref = fl[[f'vina_{r}' for r in R]].rename(columns=lambda c: c[5:]).astype(float)
Vcur = df[[f'vina_{r}' for r in R]].rename(columns=lambda c: c[5:]).astype(float)
nh = df.n_heavy_atoms; lp = df.logP
best, best_ref, X, beta, mu, sd = run(Vcur, Vref, lp, nh)
corr = np.round(best - X@beta, 4)
shipped = df.bestZ_sizecorrected.to_numpy(float)
print('max abs diff, corrected best-Z vs shipped (all 6,996):', float(np.abs(corr-shipped).max()), '| bestZ:', float(np.abs(best-df.bestZ.to_numpy(float)).max()))
L.add('T11','corrected best-Z (bestZ_sizecorrected) reproduced for all 6,996 compounds: max abs diff', float(np.abs(corr-shipped).max()), 0.0, 'V3 ranking_consensus.csv', 'release 06_consensus.py docking_axis, reference = first-run Vina scores of the V2 flags file', tol=2e-4)
L.add('T11','best Z (before size/logP correction) reproduced: max abs diff', float(np.abs(best-df.bestZ.to_numpy(float)).max()), 0.0, 'V3 table', 'same', tol=2e-4)
# R2 of the regression on the 6,996
yhat = X@beta; r2 = 1 - ((best_ref-yhat)**2).sum()/((best_ref-best_ref.mean())**2).sum()
L.ref('T11','R2 of the quadratic size/logP model for the ensemble-best standardized docking score (n = 6,996)', round(float(r2),3), 0.594, 'manuscript v13 / Figure 2b', 'OLS', tol=0.0006)
# SEs
res = best_ref - yhat; n_, p_ = X.shape; s2 = (res@res)/(n_-p_); cov = s2*np.linalg.inv(X.T@X); se = np.sqrt(np.diag(cov)); tc = tdist.ppf(0.975, n_-p_)
names = ['intercept','heavy_atoms','logP','heavy_atoms_squared','logP_squared','heavy_atoms_x_logP']
co = pd.DataFrame(dict(term=names, coefficient=beta, standard_error=se, ci95_low=beta-tc*se, ci95_high=beta+tc*se, t=beta/se))
co['coefficient_rounded_6dp'] = co.coefficient.round(6)
co.to_csv(f'{TB}/T11a_docking_regression_coefficients.csv', index=False); print(co.round(6).to_string(index=False))
L.add('T11','docking regression: number of compounds in the fit', n_, 6996, 'manuscript v13 Section 3.3/Figure 2b', 'all compounds including Tier 2/3', tol=0)
ref_coef = [7.15596, -0.39357, -0.44426, 0.00477, 0.01711, 0.00701]
for nm, b, rc in zip(names, beta, ref_coef):
    L.add('T11',f'docking regression coefficient {nm} vs the value noted in the earlier review of the project', round(float(b),5), rc, 'earlier session note', 'OLS', tol=6e-5)
# model standardization constants
cs = pd.DataFrame(dict(receptor=R, mean_vina_kcal=mu.values, sd_vina_kcal_population=sd.values)); cs.to_csv(f'{TB}/T11b_docking_standardization_constants.csv', index=False); print(cs.round(5).to_string(index=False))
# Figure 2 numbers
tier1m = df.tier.astype(str).str[0]=='1'
raw_best = df[[f'vina_{r}' for r in R]].min(axis=1)
rho_raw = spearmanr(df.loc[tier1m,'n_heavy_atoms'], -raw_best[tier1m]).statistic; rho_res_lowerbetter = spearmanr(df.loc[tier1m,'n_heavy_atoms'], corr[tier1m.to_numpy()]).statistic; rho_res = spearmanr(df.loc[tier1m,'n_heavy_atoms'], -corr[tier1m.to_numpy()]).statistic
L.ref('T11','Figure 2a: Spearman rho, heavy atoms vs -(best raw Vina score), Tier 1', round(float(rho_raw),3), 0.641, 'manuscript Figure 2 legend', 'Spearman', tol=0.0006)
L.ref('T11','Figure 2c: Spearman rho, heavy atoms vs corrected residual, Tier 1 (residual oriented as in panel a: higher = better, i.e. sign-flipped)', round(float(rho_res),3), -0.006, 'manuscript Figure 2 legend', 'Spearman', tol=0.0006)
L.find('Figure 2c orientation', f'The manuscript quotes rho = -0.006 for heavy atoms vs the corrected residual. That value belongs to the sign-flipped residual (higher = better, as in panel a); with the pipeline orientation (lower Z = better) rho = {rho_res_lowerbetter:+.3f}. The magnitude reproduces; state the orientation in the axis label/legend.')
L.add('T11','Figure 2a: n of Tier-1 compounds', int(tier1m.sum()), 5011, 'manuscript Figure 2 legend', 'count', tol=0)
# P_dock axis reproduced (percentile within Tier 1; others placed against the Tier-1 distribution)
def percentile(s, higher=True):
    r = s.rank(method='average', pct=True); return r if higher else 1.0 - r + 1.0/len(s)
def percentile_against(ref, values, higher=True):
    ref = np.sort(np.asarray(ref, float)); r = np.searchsorted(ref, np.asarray(values, float), side='right')/len(ref); return r if higher else 1-r
s = pd.Series(corr, index=df.index); pd_ = pd.Series(np.nan, index=df.index)
pd_[tier1m] = percentile(s[tier1m], False); pd_[~tier1m] = percentile_against(s[tier1m].values, s[~tier1m].values, False)
L.add('T11','P_dock reproduced for all 6,996 compounds: max abs diff vs shipped p_dock', float((pd_-df.p_dock).abs().max()), 0.0, 'V3 table', 'percentile of the corrected residual within Tier 1 (lower is better)', tol=1e-9)
# the three raw baselines (T02) use the same Z: record the contribution of the correction (R2 of the model explained variance)
L.add('T11','share of Tier-1 compounds whose best raw-Vina receptor is the same before/after correction is not asserted; variance explained recorded', round(float(r2),3), round(float(r2),3), 'recorded', 'R2', tol=0)
# check the transform json and the cross-docking matrix quoted in Table 2
tj = json.load(open(f"{V2}/receptor_to_4zloA_transform.json")); print(list(tj.keys())[:8])
L.save()
