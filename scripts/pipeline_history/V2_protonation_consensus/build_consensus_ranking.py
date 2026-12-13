#!/usr/bin/env python3
"""PAK1 library ranked by the pre-specified consensus score (docking x contacts x pose trust, weakest link), as CSV + SDF.

Rank key: p_cons = min(p_dock, p_cont, p_geo), see consensus_core.py for the definition.
Row order: tier 1 (5,011 rankable compounds) by rank_consensus_clean, then tier 2 (635, protonation-flagged), then tier 3 (1,350, excluded), each by rank_consensus_all.
The SDF files carry one pose per compound: the top Uni-Dock model of the receptor that gives the compound its lowest Z-score (the receptor that sets the docking axis),
moved into the 4zloA frame. Tier 1 is in ranking_consensus_tier1_clean.sdf, tiers 2 and 3 in ranking_consensus_tier2_tier3.sdf (cat the two for the CSV order).

usage
  python3 -I build_consensus_ranking.py --inputs inputs_rederived.csv --final-properties FINAL_properties.csv --assay-flags ASSAY_FLAGS_all_compounds.csv \
      --ensemble-csv full_library_ensemble_ranked.csv --protonation-flags protonation_flags.csv --anchor anchor.csv --plan cohort_assignment_DRAFT.csv \
      --stability per_compound_stability.csv --plip full_plip_vina_interactions.csv --poses-dir POSES_DIR --raw-crystal-dir RAW_CRYSTAL_DIR --out NEW_FOLDER [--v2-overrides v2_overrides_24.csv]

  inputs_rederived.csv        written by rederive_inputs.py from the raw poses and the input tables
  per_compound_stability.csv  written by robustness.py
  POSES_DIR/<receptor>/<ligand_id>_out.pdbqt   your extracted vina_poses.tar.gz;  RAW_CRYSTAL_DIR = vinaxb_six_raw/raw_crystal
  --v2-overrides (V2 build only): v2_overrides_24.csv from make_v2_overlays.py; fills the column protonation_v2_update for the 24 compounds whose state was changed and that were docked again.
Inputs are only read. Output goes to --out (must not exist yet). Needs numpy, pandas. No RDKit. The output is deterministic (no dates, no random numbers).
"""
import argparse, csv, json, os, sys, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import minismiles as ms
import molgraph as mg
import consensus_core as cc

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
REF = '4zloA'
KEYRES = {299: 'Lys299', 315: 'Glu315', 319: 'Met319', 328: 'Val328', 344: 'Met344', 406: 'Thr406', 407: 'Asp407', 408: 'Phe408'}
POLAR = ('hydrogen_bond', 'salt_bridge')
PLIP_CUT = 3.5          # the 108-compound list: mean number of the 8 reference residues touched over the 4 receptors >= 3.5
CONTACT_A = 4.0         # heavy-atom distance for the geometric check
CONS5 = ['res_Glu315', 'res_Met319', 'res_Val328', 'res_Thr406', 'res_Asp407']
ALERTS = [  # (output name, ASSAY_FLAGS column, kind)  kind 'text' = non-empty string means flagged, 'one' = value 1
    ('pains', 'pains', 'text'), ('brenk', 'brenk', 'text'), ('nih', 'nih', 'text'), ('michael_acceptor', 'michael_acceptor', 'text'),
    ('reactive', 'reactive', 'text'), ('thiol_reactive', 'thiol_reactive', 'text'), ('coumarin_chromone', 'coumarin', 'text'),
    ('luciferase_chemotype', 'luciferase_chemotype', 'text'), ('redox_cycler', 'redox_cycler', 'text'), ('chelator', 'chelator', 'text'),
    ('dye_like', 'dye_like', 'text'), ('aggregator_risk', 'aggregator_risk', 'one'), ('large_fused_aromatic', 'large_fused_aromatic_ge4', 'one'),
]

# ---------------------------------------------------------------------------------------------------------------- column dictionary (order = CSV order)
COLUMNS = [
    # name, group, meaning
    ('rank', 'ranking', 'Position in this file (1 = best). Tier 1 first in the order of rank_consensus_clean, then tier 2, then tier 3 (each in the order of rank_consensus_all).'),
    ('ligand_id', 'ranking', 'Library ID.'),
    ('tier', 'ranking', '"1 clean" = rankable as it is: ADP-Glo verdict not HIGH_RISK, MW <= 500, protonation not flagged. "2 protonation-flagged (re-dock before plating)": passes the first two but carries a protonation flag. "3 excluded": HIGH_RISK, MW > 500 or protonation likely wrong.'),
    ('exclusion_reason', 'ranking', 'Why a tier-3 compound is excluded (assay HIGH_RISK / MW>500 / protonation likely wrong); empty otherwise.'),
    ('rank_consensus_clean', 'ranking', 'HEADLINE RANK. Position among the tier-1 compounds by p_cons; ties broken by p_geo, p_cont, p_dock (all descending), then ligand_id. Empty outside tier 1.'),
    ('top_pct_clean', 'ranking', '100 x rank_consensus_clean / number of tier-1 compounds. Empty outside tier 1.'),
    ('rank_band', 'ranking', 'Band of the headline rank: A 1-50, B 51-200, C 201-500, D 501-1000, E 1001-2500, F 2501+. Exact ranks inside a band carry little information: p_cons is a minimum of three percentiles and many compounds share a value. Read the band and the stability columns.'),
    ('p_cons', 'ranking', 'THE SCORE: min(p_dock, p_cont, p_geo), 0-1, higher = better. Percentiles are taken inside tier 1; compounds outside tier 1 are placed against the same distribution. Written with the 12 decimals the sort uses.'),
    ('weakest_axis', 'ranking', 'Which family sets p_cons: docking, contacts or pose (joined by + when they tie).'),
    ('p_dock', 'ranking', 'Docking family: percentile of bestZ_sizecorrected (lower is better).'),
    ('p_cont', 'ranking', 'Contacts family: percentile of plip_contacts_mean8.'),
    ('p_geo', 'ranking', 'Pose-trust family: mean of the percentiles of geo_mean_cons5, geo_in_pocket_nrec, pose_agree_2A and geo_anchor_nrec.'),
    ('rank_consensus_balanced_clean', 'ranking', 'Pre-declared sensitivity ranking: as the headline, but p_geo (a mean of four percentiles, hence compressed) is re-percentiled inside tier 1 before the min. Empty outside tier 1.'),
    ('rank_consensus_all', 'ranking', 'The headline score ranked over all 6,996 compounds, ineligible ones included (a full-library statement only; most of its top is not eligible as it is).'),
    ('rank_best_raw_score', 'ranking', 'Position in the earlier best-score-only folder (job4alternate ranking): lowest raw Vina score over the four receptors, ties by ligand_id.'),
    ('robust_top200', 'stability', 'Yes if the compound is inside the top 200 in at least {M} of the {K} rankings (headline + {V} one-change specification variants, sensitivity/variants_overview.csv). Tier 1 only. A descriptive stability index, not a confidence level.'),
    ('robust_top500', 'stability', 'The same for the top 500.'),
    ('rank_variants_min', 'stability', 'Best position the compound reaches in any of the {K} rankings.'),
    ('rank_variants_median', 'stability', 'Median position over the {K} rankings.'),
    ('rank_variants_max', 'stability', 'Worst position over the {K} rankings.'),
    ('n_variants_top100', 'stability', 'Number of the {K} rankings that place the compound in the top 100.'),
    ('n_variants_top200', 'stability', 'Number of the {K} rankings that place the compound in the top 200.'),
    ('n_variants_top500', 'stability', 'Number of the {K} rankings that place the compound in the top 500.'),
    ('plan_cohort_DRAFT', 'plan', 'Cohort of the draft 200-compound selection plan (A1, A2, B, C, D, E, F, R); empty if the compound is not in the plan. From cohort_assignment_DRAFT.csv.'),
    ('bestZ_sizecorrected', 'docking family', 'Docking input of the score: lowest per-receptor Z of the Vina score minus a quadratic fit on heavy atoms and logP (R2 of the fit on the library 0.594), rounded to 4 decimals. Lower = better. V2: the fit is the one of the 11-Oct table, kept fixed.'),
    ('bestZ', 'docking family', 'Lowest of the four per-receptor Z-scores.'),
    ('meanZ', 'docking family', 'Mean of the four per-receptor Z-scores (not used by the score).'),
    ('vina_4zloA', 'docking family', 'Uni-Dock (Vina scoring) score of the top pose in that receptor, kcal/mol, exhaustiveness 16, seed 42.'),
    ('vina_4zjiA', 'docking family', 'The same for 4zjiA.'),
    ('vina_4zjiD', 'docking family', 'The same for 4zjiD.'),
    ('vina_4zjjA', 'docking family', 'The same for 4zjjA.'),
    ('z_4zloA', 'docking family', 'Z-score of vina_4zloA over the 6,996 compounds (population SD), 5 decimals. Each receptor has its own mean and SD, which removes the receptor offset of the raw scores. V2: mean and SD are those of the 11-Oct scores of all 6,996 compounds, kept fixed, so that only the 24 re-docked compounds move.'),
    ('z_4zjiA', 'docking family', 'The same for 4zjiA.'),
    ('z_4zjiD', 'docking family', 'The same for 4zjiD.'),
    ('z_4zjjA', 'docking family', 'The same for 4zjjA.'),
    ('best_raw_vina', 'docking family', 'Lowest raw Vina score of the four receptors (the key of the best-score-only folder). Not used by the score.'),
    ('best_raw_vina_receptor', 'docking family', 'Receptor of best_raw_vina (first in the order 4zloA, 4zjiA, 4zjiD, 4zjjA on an exact tie).'),
    ('rank_bestZ_sizecorrected', 'docking family', 'Position over all 6,996 by bestZ_sizecorrected (informational; not the score).'),
    ('rank_bestZ', 'docking family', 'Position over all 6,996 by bestZ (informational).'),
    ('rank_meanZ', 'docking family', 'Position over all 6,996 by meanZ (informational).'),
    ('plip_contacts_mean8', 'contacts family', 'Contacts input of the score: mean over the 4 receptors of the number of the 8 reference residues (299, 315, 319, 328, 344, 406, 407, 408) that PLIP finds in the top pose. Your plipVINA_mean_n_novartis_res.'),
    ('plip_contacts_max8', 'contacts family', 'The maximum of that number over the 4 receptors.'),
    ('plip_cons5_mean', 'contacts family', 'The same mean restricted to the five residues within 4 A of the ligand in all four crystals (315, 319, 328, 406, 407). Not used by the score (variant S16 uses it).'),
    ('geo_mean_cons5', 'pose-trust family', 'Mean over the 4 receptors of how many of the five conserved residues (315, 319, 328, 406, 407) have a heavy atom within 4.0 A of a ligand heavy atom of the top pose.'),
    ('geo_in_pocket_nrec', 'pose-trust family', 'Number of receptors (0-4) in which the top pose is in the crystal pocket: ligand centroid within 3.5 A of the crystal-ligand centroid and at least half of the crystal-ligand atoms have a docked atom within 2.0 A.'),
    ('pose_agree_2A', 'pose-trust family', 'Size (1-4) of the largest group of receptors whose top poses agree within 2.0 A (nearest same-element atom RMSD both ways, after C-alpha superposition on 4zloA).'),
    ('geo_anchor_nrec', 'pose-trust family', 'Number of receptors (0-4) in which the top pose has an N/O carrying a polar H, or a protonatable aliphatic amine N, within 3.6 A of a Glu315 carboxylate O (the Glu315 contact seen in all four crystal ligands).'),
    ('geo_glu_donor_nrec', 'pose-trust family', 'Receptors (0-4) with the donor half of that anchor. Not used by the score.'),
    ('geo_glu_amine_nrec', 'pose-trust family', 'Receptors (0-4) with the protonatable-amine half of that anchor. Not used by the score.'),
    ('geo_all5_nrec', 'pose-trust family', 'Receptors (0-4) in which all five conserved residues are within 4.0 A. Not used by the score.'),
    ('geo_min_centroid_dist', 'pose-trust family', 'Smallest distance (A) between the top-pose centroid and the crystal-ligand centroid over the 4 receptors. Not used by the score.'),
    ('pose_agree_3A', 'pose-trust family', 'As pose_agree_2A with a 3.0 A tolerance. Not used by the score.'),
    ('pose_min_pair_rmsd', 'pose-trust family', 'Smallest pairwise RMSD (A) between the four top poses. Not used by the score.'),
    ('bestvina_pose_in_pocket', 'pose-trust family', 'Yes if the top pose of the best raw Vina receptor is in the crystal pocket (definition as geo_in_pocket_nrec). Not used by the score.'),
    ('anchor_vina_gap', 'pose-trust family', 'Vina score of the best anchor-making top pose minus best_raw_vina (0 = the best-scoring pose is an anchor pose). Empty if no receptor makes the anchor. Not used by the score.'),
    ('pose_receptor', 'displayed pose', 'Receptor whose top pose is written to the SDF and described by the pose columns below: the receptor with the lowest Z (the one that sets bestZ).'),
    ('pose_vina_score', 'displayed pose', 'Vina score of that pose (kcal/mol).'),
    ('pose_in_pocket', 'displayed pose', 'Yes if that pose is in the crystal pocket (definition as geo_in_pocket_nrec).'),
    ('pose_glu_anchor', 'displayed pose', 'Yes if that pose makes the Glu315 anchor contact (definition as geo_anchor_nrec).'),
    ('pose_centroid_dist_A', 'displayed pose', 'Distance (A) from that pose centroid to the crystal-ligand centroid of the same receptor.'),
    ('pose_crystal_ligand_coverage', 'displayed pose', 'Fraction of crystal-ligand heavy atoms with a docked heavy atom within 2.0 A.'),
    ('pose_n_conserved5', 'displayed pose', 'How many of the five conserved residues are within 4.0 A of that pose (0-5).'),
    ('glu315_plip', 'displayed pose', 'PLIP 3.0.1 (your run) reports an interaction of any type between that pose and Glu315.'),
    ('glu315_hbond_or_saltbridge_plip', 'displayed pose', 'The same, restricted to hydrogen bond or salt bridge.'),
    ('lys299_plip', 'displayed pose', 'PLIP interaction of any type with Lys299.'),
    ('thr406_plip', 'displayed pose', 'PLIP interaction with Thr406 (PLIP reports it in only 24 of the 27,984 library poses).'),
    ('glu315_within_4A', 'displayed pose', 'Any ligand heavy atom of that pose within 4.0 A of any heavy atom of Glu315 in the crystal receptor.'),
    ('lys299_within_4A', 'displayed pose', 'The same for Lys299.'),
    ('thr406_within_4A', 'displayed pose', 'The same for Thr406 (the usable Thr406 check).'),
    ('plip_n_key_residues_pose', 'displayed pose', 'How many of the 8 reference residues PLIP finds in that pose.'),
    ('plip_key_residues_pose', 'displayed pose', 'Which of the 8 reference residues PLIP finds in that pose.'),
    ('plip_score_ge_3_5', 'displayed pose', 'Yes if plip_contacts_mean8 >= 3.5, the cut that gave your 108-compound list (the set is identical).'),
    ('protonation_issue', 'flags', 'Protonation audit: borderline pKa (within 1 unit of 7.4), forced protonation, veto, or implausible acid pKa.'),
    ('protonation_detail', 'flags', 'What the 11-Oct protonation audit found (borderline_pKa, override, veto, implausible_acid_pKa). Not re-run for V2: the flags that set the tiers do not change, because V2 changes the state decision and not the pKa predictions. For the 24 compounds of the V2 update see protonation_v2_update.'),
    ('protonation_likely_wrong', 'flags', 'Protonation audit: chemically implausible charged site (tier 3).'),
    ('protonation_v2_update', 'flags', 'Empty, except for the 24 compounds whose docked protonation state was changed by the V2 protonation workflow (14 Oct 2026) and that were docked again: what changed (rule, MolGpKa pKa of the site, net charge before and after). For these 24 rows the docking, contacts, pose and structure columns are the results of the new docking; the 11-Oct values are in V2_changes/.'),
    ('pains', 'flags', 'Alert flag from your ASSAY_FLAGS_all_compounds.csv (pains_match holds the matched pattern).'),
    ('brenk', 'flags', 'Alert flag (brenk_match holds the pattern).'),
    ('nih', 'flags', 'Alert flag (nih_match holds the pattern).'),
    ('michael_acceptor', 'flags', 'Alert flag (michael_acceptor_match holds the pattern).'),
    ('reactive', 'flags', 'Alert flag.'),
    ('thiol_reactive', 'flags', 'Alert flag.'),
    ('coumarin_chromone', 'flags', 'Alert flag (coumarin / chromone).'),
    ('luciferase_chemotype', 'flags', 'Alert flag: chemotype that inhibits firefly luciferase, which reads out ADP-Glo.'),
    ('redox_cycler', 'flags', 'Alert flag.'),
    ('chelator', 'flags', 'Alert flag.'),
    ('dye_like', 'flags', 'Alert flag (nitroaromatic / dye-like).'),
    ('aggregator_risk', 'flags', 'Alert flag.'),
    ('large_fused_aromatic', 'flags', 'Alert flag (four or more fused aromatic rings).'),
    ('pains_match', 'flags', 'Matched PAINS pattern.'),
    ('brenk_match', 'flags', 'Matched Brenk pattern.'),
    ('nih_match', 'flags', 'Matched NIH pattern.'),
    ('michael_acceptor_match', 'flags', 'Matched Michael-acceptor pattern.'),
    ('adpglo_verdict', 'flags', 'CLEAN / CAUTION / HIGH_RISK from your ASSAY_FLAGS file. HIGH_RISK is tier 3; CAUTION is not penalised.'),
    ('adpglo_risk_score', 'flags', 'The risk score behind the verdict.'),
    ('mw', 'compound', 'Molecular weight of the neutral parent.'),
    ('mw_gt_500', 'compound', 'Yes if MW > 500.'),
    ('n_heavy_atoms', 'compound', 'Heavy atoms.'),
    ('logP', 'compound', 'logP used in the size correction (from your table).'),
    ('net_charge_docked_state', 'compound', 'Net charge of the docked protonation state.'),
    ('smiles_docked_state', 'compound', 'Protonation state that was docked (MolGpKa at pH 7.4; V2 rules of 14 Oct 2026: a ring N-H acid is ionised only if its pKa is below 6.4, a pyrrole/indole-type N-H never). 24 compounds differ from the 11-Oct folder.'),
    ('smiles_parent', 'compound', 'Neutral parent SMILES.'),
    ('pose_frame', 'compound', 'Frame of the SDF coordinates (4zloA).'),
]
COLNAMES = [c[0] for c in COLUMNS]


# ---------------------------------------------------------------------------------------------------------------- receptor superposition (same method as pose_agreement.py)
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def iter_fit(P, Q, cutoff=2.0, cycles=6):
    keep = np.ones(len(P), bool)
    for _ in range(cycles):
        R, t = kabsch(P[keep], Q[keep])
        new = np.linalg.norm((P @ R.T + t) - Q, axis=1) < cutoff
        if new.sum() < 20 or (new == keep).all():
            keep = new if new.sum() >= 20 else keep
            break
        keep = new
    R, t = kabsch(P[keep], Q[keep])
    d = np.linalg.norm((P @ R.T + t) - Q, axis=1)
    return R, t, int(keep.sum()), float(np.sqrt((d[keep] ** 2).mean()))


def read_pdb_atoms(path):
    atoms = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')):
            el = (l[76:78].strip() or l[12:16].strip()[0]).capitalize()
            atoms.append((int(l[22:26]), l[12:16].strip(), el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return atoms


def load_receptors(raw):
    ca = {}
    res = {}
    for r in RECS:
        atoms = read_pdb_atoms(f'{raw}/{r}_protein.pdb')
        ca[r] = {a[0]: np.array(a[3:]) for a in atoms if a[1] == 'CA'}
        res[r] = {num: np.array([a[3:] for a in atoms if a[0] == num and a[2] != 'H']) for num in (299, 315, 406)}
    T = {}
    for r in RECS:
        com = sorted(set(ca[r]) & set(ca[REF]))
        R, t, ncore, rms = iter_fit(np.array([ca[r][k] for k in com]), np.array([ca[REF][k] for k in com]))
        T[r] = dict(R=R, t=t, n_common=len(com), n_core=ncore, rms_core=rms)
    return res, T


# ---------------------------------------------------------------------------------------------------------------- formatting
def yn(b):
    return 'Yes' if b else 'No'


def isnan(v):
    return v is None or (isinstance(v, (float, np.floating)) and np.isnan(v))


def fx(v, nd):
    """fixed decimals; '' for missing; no negative zero"""
    return '' if isnan(v) else f'{round(float(v), nd) + 0.0:.{nd}f}'


def fe(v):
    """exact: the shortest text that reads back as the same float ('' for missing)"""
    return '' if isnan(v) else repr(float(v))


def fi(v):
    return '' if isnan(v) else str(int(v))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('inputs', 'final-properties', 'assay-flags', 'ensemble-csv', 'protonation-flags', 'anchor', 'plan', 'stability', 'plip', 'poses-dir', 'raw-crystal-dir', 'out'):
        ap.add_argument('--' + k, required=True)
    ap.add_argument('--v2-overrides', default=None)
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.exists(out):
        sys.exit(f'{out} exists already; give a new folder')
    os.makedirs(out)
    t0 = time.time()

    T = pd.read_csv(a.inputs).set_index('ligand_id')
    ids = T.index
    n = len(ids)
    assert n == 6996 and ids.is_unique
    F = pd.read_csv(a.final_properties, dtype=str, keep_default_na=False).set_index('ligand_id')
    AF = pd.read_csv(a.assay_flags, dtype=str, keep_default_na=False).set_index('ligand_id')
    LF = pd.read_csv(a.protonation_flags, dtype=str, keep_default_na=False).set_index('ligand_id')
    E = pd.read_csv(a.ensemble_csv).set_index('ligand_id')
    assert set(F.index) == set(AF.index) == set(LF.index) == set(E.index) == set(ids)
    F, AF, LF, E = F.loc[ids], AF.loc[ids], LF.loc[ids], E.loc[ids]
    A = pd.read_csv(a.anchor)
    A['in_pocket'] = ((A.d_cent <= 3.5) & (A['cov'] >= 0.5)).astype(int)
    A['n_cons5'] = A[CONS5].sum(axis=1)
    A = A.set_index(['ligand_id', 'receptor'])
    ST = pd.read_csv(a.stability).set_index('ligand_id')
    PLAN = pd.read_csv(a.plan).set_index('ligand_id')

    # ---- V2: text of the column protonation_v2_update (only the compounds in v2_overrides_24.csv)
    V2U = {}
    if a.v2_overrides:
        OV = pd.read_csv(a.v2_overrides, dtype=str, keep_default_na=False).set_index('ligand_id')
        for lid_, o_ in OV.iterrows():
            ev_ = json.loads(o_.v2_site_evidence)
            assert len(ev_) == 1
            pka_ = ev_[0][2]
            if 'pyrrole/indole' in o_.v2_rule:
                what_ = f'pyrrole/indole-type N-H kept neutral (MolGpKa pKa {pka_}; the V2 rule never ionises it)'
            else:
                assert 'arom NH acid' in o_.v2_rule
                what_ = f'ring N-H acid kept neutral (MolGpKa pKa {pka_}; the V2 rule ionises an aromatic N-H only below pKa 6.4)'
            V2U[lid_] = f'V2 (14 Oct 2026): {what_}; net charge {int(o_.charge_11Oct):+d} -> {int(o_.charge_V2):+d}; docked again in the four receptors'
        assert all(l_ in set(ids) for l_ in V2U)

    # ---- the score (single definition, consensus_core.py) and the stability table (robustness.py) must agree
    R, clean, base = cc.official(T)
    assert int(clean.sum()) == 5011 and len(ST) == 5011 and set(ST.index) == set(ids[clean.values])
    assert (ST.rank_headline.reindex(ids[clean.values]).values == R.rank_consensus_clean[clean].astype(int).values).all(), 'stability table belongs to another ranking'
    nclean = int(clean.sum())

    # ---- docking: raw scores, Z, the receptor behind the docking axis, the old best-score rank
    V = F[['vina_' + r for r in RECS]].astype(float).values
    assert np.allclose(V, T[['vina_' + r for r in RECS]].values, atol=5e-4) and np.allclose(V, E[['vina_' + r for r in RECS]].values)
    Z5 = E[['z_' + r for r in RECS]].values
    assert (Z5.min(axis=1) == T.bestZ.values).all() or np.allclose(Z5.min(axis=1), T.bestZ.values, atol=5e-5)
    iz = Z5.argmin(axis=1)                                # no exact ties exist in this library (checked in check_consensus_outputs.py)
    ib = V.argmin(axis=1)                                 # first receptor in RECS order on an exact tie, as in the best-score folder
    bs = pd.DataFrame({'ligand_id': ids.values, 'best_score': V.min(axis=1)}).sort_values(['best_score', 'ligand_id'], kind='mergesort')
    rank_raw = pd.Series(np.arange(1, n + 1), index=bs.ligand_id.values).reindex(ids)

    # ---- file order
    tier_no = R.tier.str[0].astype(int).values
    key = np.where(tier_no == 1, R.rank_consensus_clean.fillna(0).values, R.rank_consensus_all.values)
    file_ids = list(ids[np.lexsort((key, tier_no))])
    pos_of = {l: k for k, l in enumerate(ids)}

    # ---- PLIP of the displayed pose
    I = pd.read_csv(a.plip, usecols=['ligand_id', 'receptor', 'interaction_type', 'resname', 'resnr_real'], dtype=str, keep_default_na=False)
    I['rr'] = I.resnr_real.astype(int)
    I = I[I.rr.isin(KEYRES)]
    pairs = pd.MultiIndex.from_arrays([ids, [RECS[k] for k in iz]])
    I = I[pd.MultiIndex.from_arrays([I.ligand_id, I.receptor]).isin(pairs)]
    for rr, nm in ((299, 'LYS'), (315, 'GLU'), (406, 'THR')):
        assert (I[I.rr == rr].resname == nm).all()
    allres = I.groupby(['ligand_id', 'receptor']).rr.apply(lambda s: sorted(set(s))).to_dict()
    pol315 = set(map(tuple, I[(I.rr == 315) & I.interaction_type.isin(POLAR)][['ligand_id', 'receptor']].drop_duplicates().values))

    # ---- receptors, transforms
    resatoms, TR = load_receptors(a.raw_crystal_dir)

    recs_out, sdf_parts, fail = [], [], []
    for rank_in_file, lid in enumerate(file_ids, start=1):
        i = pos_of[lid]
        rec = RECS[iz[i]]
        sc, el, X = mg.read_pose(f'{a.poses_dir}/{rec}/{lid}_out.pdbqt')
        assert abs(sc - V[i, iz[i]]) < 6e-4, (lid, sc, V[i, iz[i]])
        smi = F.at[lid, 'final_smiles_protonation_state']
        m = ms.parse(smi)
        kek = mg.kekulize(m)
        if kek is None or m.n() != len(el):
            fail.append((lid, 'kekulize/atom count')); continue
        assert len(el) == int(T.at[lid, 'n_heavy'])
        order, nH = kek
        mp = mg.find_isomorphism([list(x.keys()) for x in m.adj], m.el, [list(x) for x in mg.pose_adjacency(el, X)], el)
        if mp is None:
            fail.append((lid, 'atom mapping')); continue

        def near(num):
            return bool((np.linalg.norm(X[:, None] - resatoms[rec][num][None], axis=2) <= CONTACT_A).any())
        g315, g299, g406 = near(315), near(299), near(406)
        Xt = X @ TR[rec]['R'].T + TR[rec]['t']                   # 4zloA frame
        XS = Xt[mp]                                              # atoms in SMILES order
        bonds = [(p, q, o) for (p, q), o in sorted(order.items())]
        resl = allres.get((lid, rec), [])
        ar = A.loc[(lid, rec)]
        a_, l_, r_ = AF.loc[lid], LF.loc[lid], R.loc[lid]
        s_ = ST.loc[lid] if lid in ST.index else None
        mean8 = float(T.at[lid, 'plip_contacts_mean8'])
        rowd = {
            'rank': rank_in_file, 'ligand_id': lid, 'tier': r_.tier, 'exclusion_reason': r_.exclusion_reason,
            'rank_consensus_clean': fi(r_.rank_consensus_clean), 'top_pct_clean': fx(r_.top_pct_clean, 2) if not isnan(r_.rank_consensus_clean) else '',
            'rank_band': cc.band_of(r_.rank_consensus_clean) if not isnan(r_.rank_consensus_clean) else '',
            'p_cons': fe(r_.p_cons), 'weakest_axis': r_.weakest_axis, 'p_dock': fe(r_.p_dock), 'p_cont': fe(r_.p_cont), 'p_geo': fe(r_.p_geo),
            'rank_consensus_balanced_clean': fi(r_.rank_consensus_balanced_clean), 'rank_consensus_all': fi(r_.rank_consensus_all), 'rank_best_raw_score': int(rank_raw[lid]),
            'robust_top200': s_.robust_top200 if s_ is not None else '', 'robust_top500': s_.robust_top500 if s_ is not None else '',
            'rank_variants_min': fi(s_.rank_variants_min) if s_ is not None else '', 'rank_variants_median': fi(s_.rank_variants_median) if s_ is not None else '',
            'rank_variants_max': fi(s_.rank_variants_max) if s_ is not None else '', 'n_variants_top100': fi(s_.n_variants_top100) if s_ is not None else '',
            'n_variants_top200': fi(s_.n_variants_top200) if s_ is not None else '', 'n_variants_top500': fi(s_.n_variants_top500) if s_ is not None else '',
            'plan_cohort_DRAFT': PLAN.cohort.get(lid, '') if lid in PLAN.index else '',
            'bestZ_sizecorrected': fx(T.at[lid, 'bestZ_sizecorrected'], 4), 'bestZ': fx(T.at[lid, 'bestZ'], 4), 'meanZ': fx(T.at[lid, 'meanZ'], 4),
        }
        for k_, r2 in enumerate(RECS):
            rowd['vina_' + r2] = fx(V[i, k_], 3)
        for k_, r2 in enumerate(RECS):
            rowd['z_' + r2] = fx(Z5[i, k_], 5)
        rowd.update({
            'best_raw_vina': fx(V[i, ib[i]], 3), 'best_raw_vina_receptor': RECS[ib[i]],
            'rank_bestZ_sizecorrected': fi(T.at[lid, 'rank_bestZ_sizecorrected']), 'rank_bestZ': fi(T.at[lid, 'rank_bestZ']), 'rank_meanZ': fi(T.at[lid, 'rank_meanZ']),
            'plip_contacts_mean8': fe(mean8), 'plip_contacts_max8': fi(T.at[lid, 'plip_contacts_max8']), 'plip_cons5_mean': fe(T.at[lid, 'plip_cons5_mean']),
            'geo_mean_cons5': fe(T.at[lid, 'geo_mean_cons5']), 'geo_in_pocket_nrec': fi(T.at[lid, 'geo_in_pocket_nrec']), 'pose_agree_2A': fi(T.at[lid, 'pose_agree_2A']),
            'geo_anchor_nrec': fi(T.at[lid, 'geo_anchor_nrec']), 'geo_glu_donor_nrec': fi(T.at[lid, 'geo_glu_donor_nrec']), 'geo_glu_amine_nrec': fi(T.at[lid, 'geo_glu_amine_nrec']),
            'geo_all5_nrec': fi(T.at[lid, 'geo_all5_nrec']), 'geo_min_centroid_dist': fx(T.at[lid, 'geo_min_centroid_dist'], 2), 'pose_agree_3A': fi(T.at[lid, 'pose_agree_3A']),
            'pose_min_pair_rmsd': fx(T.at[lid, 'pose_min_pair_rmsd'], 2), 'bestvina_pose_in_pocket': yn(int(T.at[lid, 'bestvina_pose_in_pocket']) == 1),
            'anchor_vina_gap': fx(T.at[lid, 'anchor_vina_gap'], 3),
            'pose_receptor': rec, 'pose_vina_score': fx(V[i, iz[i]], 3), 'pose_in_pocket': yn(int(ar.in_pocket) == 1), 'pose_glu_anchor': yn(int(ar.glu_anchor) == 1),
            'pose_centroid_dist_A': fx(ar.d_cent, 2), 'pose_crystal_ligand_coverage': fx(ar['cov'], 2), 'pose_n_conserved5': int(ar.n_cons5),
            'glu315_plip': yn(315 in resl), 'glu315_hbond_or_saltbridge_plip': yn((lid, rec) in pol315), 'lys299_plip': yn(299 in resl), 'thr406_plip': yn(406 in resl),
            'glu315_within_4A': yn(g315), 'lys299_within_4A': yn(g299), 'thr406_within_4A': yn(g406),
            'plip_n_key_residues_pose': len(resl), 'plip_key_residues_pose': ','.join(str(x) for x in resl), 'plip_score_ge_3_5': yn(mean8 >= PLIP_CUT),
            'protonation_issue': yn(l_.prot_any == '1'), 'protonation_detail': l_.prot_flag, 'protonation_likely_wrong': yn(l_.prot_likely_wrong == '1'),
            'protonation_v2_update': V2U.get(lid, ''),
        })
        for name, col, kind in ALERTS:
            v = a_[col]
            rowd[name] = yn(v not in ('', '0')) if kind == 'text' else yn(v == '1')
        for name in ('pains', 'brenk', 'nih', 'michael_acceptor'):
            rowd[name + '_match'] = a_[name]
        rowd.update({'adpglo_verdict': a_.adpglo_verdict, 'adpglo_risk_score': int(a_.adpglo_risk_score),
                     'mw': f'{float(F.at[lid, "mw_parent"]):.2f}', 'mw_gt_500': yn(float(F.at[lid, 'mw_parent']) > 500), 'n_heavy_atoms': len(el),
                     'logP': fx(T.at[lid, 'logP'], 2), 'net_charge_docked_state': int(F.at[lid, 'net_charge']),
                     'smiles_docked_state': smi, 'smiles_parent': F.at[lid, 'parent_neutral_smiles'], 'pose_frame': REF})
        assert list(rowd) == COLNAMES, [c for c in rowd if c not in COLNAMES] + [c for c in COLNAMES if c not in rowd]
        comment = f'consensus rank {rowd["rank_consensus_clean"] or "-"} {r_.tier[0]} pose {rec}'
        mb = mg.molblock(lid, comment, m.el, XS, bonds, {k_: q for k_, q in enumerate(m.chg) if q}, tag='PAK1 consensus pose')
        recs_out.append(rowd)
        fields = ''.join(f'> <{k_}>\n{v}\n\n' for k_, v in rowd.items() if str(v) != '')      # empty values are left out of the SDF record
        sdf_parts.append(mb + '\n' + fields + '$$$$\n')
    if fail:
        print('FAILED', len(fail), fail[:10])
        sys.exit(1)
    print(f'{len(recs_out)} structures built in {time.time() - t0:.0f} s')

    with open(f'{out}/ranking_consensus.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=COLNAMES, lineterminator='\n'); w.writeheader(); w.writerows(recs_out)
    # two SDF files, in CSV order: tier 1 (the 5,011 compounds that are eligible as they are), then tiers 2 and 3.  (One file would be 33 MB; the session's file transfer takes 30 MB at most.)
    is1 = [str(r_['tier']).startswith('1') for r_ in recs_out]
    n1 = sum(is1)
    assert all(is1[:n1]) and not any(is1[n1:]), 'tier 1 must come first in the file order'
    for fn, want in (('ranking_consensus_tier1_clean.sdf', True), ('ranking_consensus_tier2_tier3.sdf', False)):
        txt = ''.join(p_ for p_, t_ in zip(sdf_parts, is1) if t_ == want)
        assert len(txt.encode()) < 30e6, fn
        with open(f'{out}/{fn}', 'w', newline='\n') as fh:
            fh.write(txt)
    json.dump({r: dict(rotation=TR[r]['R'].tolist(), translation=TR[r]['t'].tolist(), n_ca_common=TR[r]['n_common'], n_ca_core=TR[r]['n_core'],
                       rmsd_core_A=round(TR[r]['rms_core'], 3)) for r in RECS}, open(f'{out}/receptor_to_4zloA_transform.json', 'w'), indent=1)
    # column dictionary, with the number of Yes for the Yes/No columns and the number of non-empty values
    D = pd.DataFrame(recs_out, columns=COLNAMES).astype(str)
    rows = []
    K = int(ST.n_rankings.iloc[0]); M = int(np.ceil(0.8 * K))
    assert (ST.robust_top200 == np.where(ST.n_variants_top200 >= M, 'Yes', 'No')).all() and (ST.robust_top500 == np.where(ST.n_variants_top500 >= M, 'Yes', 'No')).all()
    for name, group, meaning in COLUMNS:
        meaning = meaning.replace('{K}', str(K)).replace('{M}', str(M)).replace('{V}', str(K - 1))
        col = D[name]
        nonempty = int((col != '').sum())
        vals = set(col[col != ''])
        rows.append(dict(column=name, group=group, n_nonempty=nonempty, n_yes=int((col == 'Yes').sum()) if vals and vals <= {'Yes', 'No'} else '', meaning=meaning))
    with open(f'{out}/column_dictionary.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['column', 'group', 'n_nonempty', 'n_yes', 'meaning'], lineterminator='\n'); w.writeheader(); w.writerows(rows)
    print('wrote CSV, SDF, transform, column dictionary ->', out, f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
