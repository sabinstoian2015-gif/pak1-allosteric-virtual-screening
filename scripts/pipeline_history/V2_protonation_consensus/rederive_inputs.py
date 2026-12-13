#!/usr/bin/env python3
"""Re-derive, from the raw sources, every per-compound input of the consensus score, and compare it with the library table the score was originally built from.

usage
  python3 -I rederive_inputs.py --final-properties FINAL_properties.csv --assay-flags ASSAY_FLAGS_all_compounds.csv \
      --ensemble-csv full_library_ensemble_ranked.csv --protonation-flags protonation_flags.csv --anchor anchor.csv --pose-agreement ligands.csv \
      --library-table library_flags_and_pose_metrics_all_6996.csv --out-table inputs_rederived.csv --out-report rederive_report.txt

Sources (all read only)
  FINAL_properties.csv           your table: per-receptor Vina scores, PLIP residue lists, MW, assay verdict
  full_library_ensemble_ranked.csv  your ensemble_zscore_full_library.py output: per-receptor Z at 5 decimals (checked here against a fresh calculation from FINAL_properties)
  ASSAY_FLAGS_all_compounds.csv  your table: ADP-Glo verdict, logP
  protonation_flags.csv          the protonation audit (copied unchanged; not re-derived here)
  anchor.csv, ligands.csv        outputs of tools/anchor_descriptors.py and tools/pose_agreement.py run again on the raw Uni-Dock poses
  library table                  the table the score was first built from (comparison only; nothing is taken from it)
Writes only --out-table and --out-report.

V2 option (protonation update of 14 Oct 2026; absent = the 11-Oct behaviour, unchanged)
  --reference-final-properties FINAL_properties.csv   the 11-Oct table. The per-receptor mean and SD of the Vina score and the six coefficients of the size/logP fit are taken from IT
                                                      (the "frozen reference") and applied to the Vina scores of --final-properties, so that the 24 re-docked compounds are placed on the
                                                      11-Oct scale and nothing else moves.
  --changed-ids FILE                                  the 24 re-docked compounds: they are left out of the comparison with the library table (their inputs are meant to differ)
                                                      and the three informational rank columns are not compared (they shift by up to 24 places when 24 compounds move).
"""
import argparse, os, sys
import numpy as np
import pandas as pd

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
CONS5 = ['res_Glu315', 'res_Met319', 'res_Val328', 'res_Thr406', 'res_Asp407']     # residues within 4 A of the ligand in all four crystal structures
POCKET_CENTROID_A = 3.5          # ligand centroid to crystal-ligand centroid
POCKET_COVERAGE = 0.5            # fraction of crystal-ligand atoms with a docked atom within 2.0 A
MAX_MW = 500.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('final-properties', 'ensemble-csv', 'assay-flags', 'protonation-flags', 'anchor', 'pose-agreement', 'library-table', 'out-table', 'out-report'):
        ap.add_argument('--' + k, required=True)
    ap.add_argument('--reference-final-properties', default=None)
    ap.add_argument('--changed-ids', default=None)
    a = ap.parse_args()
    rep = []

    def say(s=''):
        rep.append(s); print(s)

    F = pd.read_csv(a.final_properties)
    AF = pd.read_csv(a.assay_flags).set_index('ligand_id')
    PF = pd.read_csv(a.protonation_flags).set_index('ligand_id')
    A = pd.read_csv(a.anchor)
    PA = pd.read_csv(a.pose_agreement).set_index('ligand_id')
    L = pd.read_csv(a.library_table).set_index('ligand_id')
    assert F.ligand_id.is_unique and len(F) == 6996 and set(F.ligand_id) == set(L.index) == set(AF.index) == set(PF.index) == set(PA.index)
    F = F.set_index('ligand_id').loc[L.index]            # same order as the library table
    T = pd.DataFrame(index=L.index)

    # ---------------------------------------------------------------- docking: per-receptor Z (population SD), best Z, size/logP-corrected best Z
    # Chain used for the selection plan (reproduced exactly): Z per receptor at 5 decimals (the original script's output) -> bestZ = lowest of the four 5-decimal Z
    # -> quadratic fit of bestZ on heavy-atom count and logP -> residual rounded to 4 decimals (= bestZ_sizecorrected, the docking input of the score).
    E = pd.read_csv(a.ensemble_csv).set_index('ligand_id').loc[L.index]
    V = F[['vina_' + r for r in RECS]].astype(float)
    for r in RECS:
        T['vina_' + r] = V['vina_' + r]
        assert (E['vina_' + r] == V['vina_' + r]).all(), 'Vina columns of your ensemble CSV differ from FINAL_properties'
    if a.reference_final_properties:                                     # V2: mean and SD of the 11-Oct scores of all 6,996 compounds stay fixed
        Fref = pd.read_csv(a.reference_final_properties).set_index('ligand_id').loc[L.index]
        Vref = Fref[['vina_' + r for r in RECS]].astype(float)
        say('frozen reference (V2): per-receptor mean and population SD of the Vina scores, and the size/logP fit, are those of ' + os.path.basename(a.reference_final_properties))
    else:
        Vref = V
    mu, sd = Vref.mean(), Vref.std(ddof=0)
    Zu = (V - mu) / sd                                                    # unrounded
    f5 = lambda x: np.array([float('%.5f' % v) for v in np.ravel(x)]).reshape(np.shape(x))
    Z5 = pd.DataFrame(f5(Zu.values), index=Zu.index, columns=Zu.columns)
    assert (Z5.values == E[['z_' + r for r in RECS]].values).all(), 'per-receptor Z recomputed from FINAL_properties != z_* of your ensemble CSV'
    assert (f5(Zu.mean(axis=1).values) == E.ensemble_zscore.values).all(), 'mean Z recomputed != ensemble_zscore of your ensemble CSV'
    bestZ5 = Z5.min(axis=1)
    meanZ5 = pd.Series(f5(Zu.mean(axis=1).values), index=Zu.index)
    T['meanZ'] = np.round(meanZ5, 4)
    T['bestZ'] = np.round(bestZ5, 4)
    T['logP'] = AF.loc[T.index, 'logP'].astype(float)
    # heavy-atom count of the docked pose (identical across the four receptors; checked here)
    nh = A.groupby('ligand_id').n_heavy.agg(['min', 'max'])
    assert (nh['min'] == nh['max']).all()
    T['n_heavy'] = nh['min'].reindex(T.index).astype(int)
    n, lp = T.n_heavy.values.astype(float), T.logP.values
    X = np.c_[np.ones_like(n), n, lp, n ** 2, lp ** 2, n * lp]
    if a.reference_final_properties:
        Zref5 = f5(((Vref - mu) / sd).values)
        bestref = Zref5.min(axis=1)
        beta = np.linalg.lstsq(X, bestref, rcond=None)[0]                 # the fit of the 11-Oct table (same X: heavy atoms and logP of the 24 are unchanged, checked below)
        resid_ref = bestref - X @ beta
    else:
        beta = np.linalg.lstsq(X, bestZ5.values, rcond=None)[0]
    resid = bestZ5.values - X @ beta
    T['bestZ_sizecorrected'] = np.round(resid, 4)                          # input of the score (4 decimals, as in the plan)
    T['bestZ_sizecorrected_unrounded'] = resid
    T['rank_bestZ_sizecorrected'] = pd.Series(resid, index=T.index).rank(method='first').astype(int)       # informational ordinal ranks, as in the earlier tables
    T['rank_bestZ'] = bestZ5.rank(method='first').astype(int)
    T['rank_meanZ'] = meanZ5.rank(method='first').astype(int)
    if a.reference_final_properties:
        r2 = 1 - (resid_ref ** 2).sum() / ((bestref - bestref.mean()) ** 2).sum()
    else:
        r2 = 1 - (resid ** 2).sum() / ((bestZ5.values - bestZ5.mean()) ** 2).sum()
    say(f'size/logP quadratic fit of best-Z: R^2 = {r2:.3f}  (coefficients of 1, n, logP, n^2, logP^2, n*logP = {np.round(beta, 5).tolist()})')

    # ---------------------------------------------------------------- contacts: your PLIP breadth over the 8 reference residues
    T['plip_contacts_mean8'] = F.plipVINA_mean_n_novartis_res.astype(float)
    lists = {r: F['plipVINA_novartis_res_' + r].fillna('').astype(str).map(lambda s: {int(x) for x in s.split(',') if x}) for r in RECS}
    T['plip_contacts_max8'] = pd.concat([lists[r].map(len) for r in RECS], axis=1).max(axis=1)
    cons5_nums = {315, 319, 328, 406, 407}
    T['plip_cons5_mean'] = pd.concat([lists[r].map(lambda s: len(s & cons5_nums)) for r in RECS], axis=1).mean(axis=1)
    chk = pd.concat([lists[r].map(len) for r in RECS], axis=1).mean(axis=1)
    assert np.allclose(chk.values, T.plip_contacts_mean8.values), 'plipVINA_mean_n_novartis_res is not the mean of the residue-list sizes'

    # ---------------------------------------------------------------- geometry of the top pose in each receptor (anchor.csv) aggregated over the four receptors
    A = A.copy()
    assert len(A) == 4 * 6996 and not A.ligand_id.isna().any() and 'error' not in A.columns
    A['in_pocket'] = ((A.d_cent <= POCKET_CENTROID_A) & (A['cov'] >= POCKET_COVERAGE)).astype(int)
    A['n_cons5'] = A[CONS5].sum(axis=1)
    A['all5'] = (A.n_cons5 == 5).astype(int)
    g = A.groupby('ligand_id')
    T['geo_anchor_nrec'] = g.glu_anchor.sum().reindex(T.index)
    T['geo_glu_donor_nrec'] = g.glu_don.sum().reindex(T.index)
    T['geo_glu_amine_nrec'] = g.glu_amine.sum().reindex(T.index)
    T['geo_in_pocket_nrec'] = g.in_pocket.sum().reindex(T.index)
    T['geo_all5_nrec'] = g.all5.sum().reindex(T.index)
    T['geo_mean_cons5'] = g.n_cons5.mean().reindex(T.index)
    T['geo_min_centroid_dist'] = g.d_cent.min().reindex(T.index)
    # best-Vina receptor of the table (first receptor on a tie) and anchor gap
    best_idx = V.values.argmin(axis=1)
    T['bestvina_receptor'] = [RECS[i] for i in best_idx]
    ap_ = A.set_index(['ligand_id', 'receptor'])
    T['bestvina_pose_in_pocket'] = [int(ap_.loc[(l, r), 'in_pocket']) for l, r in zip(T.index, T.bestvina_receptor)]
    anc = A[A.glu_anchor == 1].groupby('ligand_id').vina_top.min().reindex(T.index)
    best_top = A.groupby('ligand_id').vina_top.min().reindex(T.index)
    T['anchor_vina_gap'] = anc - best_top
    T['pose_agree_2A'] = PA['cluster2.0'].astype(int)
    T['pose_agree_3A'] = PA['cluster3.0'].astype(int)
    T['pose_min_pair_rmsd'] = PA['pose_min_pair'].astype(float)

    # ---------------------------------------------------------------- eligibility (the tiers of the selection plan)
    T['mw'] = F.mw_parent.astype(float)
    T['assay_verdict'] = AF.loc[T.index, 'adpglo_verdict']
    T['prot_any'] = PF.loc[T.index, 'prot_any'].astype(int)
    T['prot_likely_wrong'] = PF.loc[T.index, 'prot_likely_wrong'].astype(int)
    T['prot_flag'] = PF.loc[T.index, 'prot_flag']
    T['net_charge'] = F.net_charge.astype(int)
    base = (T.assay_verdict != 'HIGH_RISK') & (T.mw <= MAX_MW) & (T.prot_likely_wrong == 0)
    T['base'] = base.astype(int)
    T['base_clean'] = (base & (T.prot_any == 0)).astype(int)

    # ---------------------------------------------------------------- comparison with the library table
    say('')
    say('Comparison with the library table the score was first built from (max |difference| over 6,996 compounds; "n differ" counts differences beyond the tolerance)')
    say(f'{"column":28s} {"tolerance":>10s} {"max|diff|":>12s} {"n differ":>9s}')
    ok = True
    tol_default = 1e-9
    changed = []
    if a.changed_ids:
        changed = [l for l in open(a.changed_ids).read().split() if l]
        assert len(changed) == len(set(changed)) and set(changed) <= set(L.index)
        say(f'V2: the {len(changed)} re-docked compounds are left out of this comparison (their inputs differ on purpose); the three informational rank columns are not compared')
        assert (T.loc[changed, 'n_heavy'] == L.loc[changed, 'n_heavy']).all(), 'heavy-atom count of a re-docked compound changed'
        assert np.allclose(T.loc[changed, 'logP'].values, L.loc[changed, 'logP'].values, atol=1e-6), 'logP of a re-docked compound changed'
        say('   (checked: heavy-atom count and logP of the re-docked compounds are unchanged, so the frozen size/logP fit applies to them as it is)')
    keep = ~T.index.isin(changed)
    rows = [('vina_4zloA', 5e-4), ('vina_4zjiA', 5e-4), ('vina_4zjiD', 5e-4), ('vina_4zjjA', 5e-4), ('meanZ', 0), ('bestZ', 0), ('bestZ_sizecorrected', 0),
            ('rank_bestZ_sizecorrected', 0), ('rank_bestZ', 0), ('rank_meanZ', 0), ('n_heavy', 0), ('logP', 1e-6), ('plip_contacts_mean8', 1e-9), ('plip_contacts_max8', 0),
            ('plip_cons5_mean', 1e-9), ('geo_anchor_nrec', 0), ('geo_glu_donor_nrec', 0), ('geo_glu_amine_nrec', 0), ('geo_in_pocket_nrec', 0), ('geo_all5_nrec', 0),
            ('geo_mean_cons5', 1e-9), ('geo_min_centroid_dist', 5e-3), ('bestvina_pose_in_pocket', 0), ('anchor_vina_gap', 5e-3), ('pose_agree_2A', 0), ('pose_agree_3A', 0),
            ('pose_min_pair_rmsd', 5e-3), ('mw', 5e-3), ('net_charge', 0), ('prot_any', 0), ('prot_likely_wrong', 0)]
    for c, tol in rows:
        if changed and c in ('rank_bestZ_sizecorrected', 'rank_bestZ', 'rank_meanZ'):
            say(f'{c:28s} {"n/a (V2)":>10s}')
            continue
        x, y = T[c].astype(float)[keep], L[c].astype(float)[keep]
        both = x.notna() & y.notna()
        nan_mismatch = int((x.isna() != y.isna()).sum())
        d = (x[both] - y[both]).abs()
        nd = int((d > tol).sum()) + nan_mismatch
        ok &= nd == 0
        say(f'{c:28s} {tol:10.0e} {d.max():12.3e} {nd:9d}' + (f'   (NaN pattern differs in {nan_mismatch})' if nan_mismatch else ''))
    for c in ('bestvina_receptor', 'assay_verdict', 'prot_flag'):
        x, y = T[c].fillna('').astype(str)[keep], L[c].fillna('').astype(str)[keep]
        nd = int((x != y).sum()); ok &= nd == 0
        say(f'{c:28s} {"exact":>10s} {"":>12s} {nd:9d}')
    say('')
    say(f'tiers from the re-derived table: BASE {int(T.base.sum())}, BASE_CLEAN {int(T.base_clean.sum())}  (library table: {int(((L.assay_verdict != "HIGH_RISK") & (L.mw <= MAX_MW) & (L.prot_likely_wrong == 0)).sum())}, '
        f'{int(((L.assay_verdict != "HIGH_RISK") & (L.mw <= MAX_MW) & (L.prot_likely_wrong == 0) & (L.prot_any == 0)).sum())})')
    say('RESULT: ' + ('every input of the score re-derived from the raw sources matches the library table' if ok else 'DIFFERENCES FOUND (see above)'))
    T.reset_index().to_csv(a.out_table, index=False, float_format='%.10g')
    open(a.out_report, 'w').write('\n'.join(rep) + '\n')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
