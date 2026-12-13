#!/usr/bin/env bash
# Re-run the revision-analysis scripts that need no library structures, using ONLY files of this repository,
# and compare every regenerated table with the table shipped in tables/ and tables_with_supplier_ids/.
#
#   bash scripts/revision_analysis/run_revision_analysis_from_repo.sh [WORKDIR]
#
# WORKDIR defaults to ${TMPDIR:-/tmp}/pak1_revision_rerun. Nothing is written inside the repository.
# The scripts are the revision-workspace scripts as they were run: they have absolute paths in them (UP and OUT in common.py,
# PATH in chk.py, sys.path.insert lines, two hard-coded input paths). This helper copies them to WORKDIR and changes only
# those path strings with sed; no other line of any script is touched.
# Scripts run: a1 b1 b2 b3 b4 b7 b9 b11 b14 (b3 stops at the step that needs library SMILES; the table it writes before that is compared).
# Scripts that need library structures or poses (b5 b5b b6 b8 b10 b12 b13 b15 b17 b19) and the packaging script (b22) are not run.
# Exit status 0 only if the eight scripts that must complete report FAIL=0 and all 26 expected tables were regenerated and match the
# shipped ones: 25 byte-identical, and T11a (regression coefficients) within a 1e-10 relative/absolute numeric tolerance, because the
# least-squares solution differs in the last digits (~4e-13) between CPUs. A table that was not regenerated is reported as MISSING and counts as a failure.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
WORK="${1:-${TMPDIR:-/tmp}/pak1_revision_rerun}"
PY="${PYTHON:-python3}"
IN="$REPO/inputs_revision_analysis"
case "$WORK" in "$REPO"|"$REPO"/*) echo "WORKDIR must be outside the repository"; exit 2;; esac
"$PY" -c "import numpy, pandas, scipy, rdkit" || { echo "needs numpy, pandas, scipy and rdkit (rdkit is imported by b4 only); see scripts/revision_analysis/requirements-analysis.txt"; exit 2; }
rm -rf "$WORK"; mkdir -p "$WORK/scripts" "$WORK/out/tables" "$WORK/out/checks" "$WORK/chk"
M="$WORK/up/PROJECT_ROOT"; mkdir -p "$M"
V3="$M/job4alternate ranking consensus V3 mmgbsa"; V2="$M/job4alternate ranking consensus V2 protonation"; PV2="$M/PAK1_JOB4_PROTONATION_V2"
I3="$IN/job4alternate ranking consensus V3 mmgbsa"; I2="$IN/job4alternate ranking consensus V2 protonation"; IP="$IN/PAK1_JOB4_PROTONATION_V2"

# 1. scripts, with the path strings changed (see header)
cp "$HERE"/*.py "$WORK/scripts/"; cp -r "$HERE/vendor" "$WORK/scripts/vendor"
sed -i "s#<HOME>/rev/scripts#$WORK/scripts#g" "$WORK"/scripts/*.py
sed -i "s#^UP = .*#UP = \"$M\"#; s#^OUT = .*#OUT = \"$WORK/out\"#" "$WORK/scripts/common.py"
sed -i "s#^PATH = .*#PATH = '$WORK/chk'#" "$WORK/scripts/chk.py"
sed -i "s#<HOME>/rev/laptop/PROJECT_ROOT#$M#g" "$WORK/scripts/b3_24_compounds.py" "$WORK/scripts/b4_six_binders.py"
sed -i "s#/mnt/user-data/uploads/PAK1_manuscript_package/cross_docking_matrix.txt#$REPO/validation/crystal_ligand_redocking_and_crossdocking/cross_docking_matrix.txt#" "$WORK/scripts/b11_docking_config.py"

# 2. the input tree the scripts expect, built from repository files (SMILES-free tables take the names of the originals)
mkdir -p "$V3/mmgbsa" "$V3/sensitivity" "$V3/scripts" "$V2/reference" "$V2/inputs" "$V2/V2_changes" "$PV2/redock24" "$PV2/nvs_redock" "$PV2/gln413_test" \
         "$M/PAK1_PGEO_TEST" "$M/PAK1_TOP15_V3_poses_and_receptors/receptors" "$M/dockprep/pdbqt_H"
cp "$I3/mmgbsa/"*.csv "$V3/mmgbsa/"; cp "$I3/sensitivity/"*.csv "$V3/sensitivity/"
cp "$I3/ranking_consensus__SMILES_columns_removed.csv" "$V3/ranking_consensus.csv"
cp "$REPO/scripts/pipeline_history/V3_mmgbsa_consensus/build_v3.py" "$V3/scripts/build_v3.py"
cp "$I2/receptor_to_4zloA_transform.json" "$V2/"; cp "$I2/reference/conformer_input_ranks.csv" "$V2/reference/"
cp "$REPO/reference_binders/known_binders_would_rank.csv" "$V2/reference/"
cp "$I2/inputs/pairs.csv" "$V2/inputs/"; cp "$I2/inputs/library_flags_and_pose_metrics_all_6996__SMILES_columns_removed.csv" "$V2/inputs/library_flags_and_pose_metrics_all_6996.csv"
cp "$I2/V2_changes/per_receptor_redock_24.csv" "$V2/V2_changes/"; cp "$I2/V2_changes/changes_24_compounds__SMILES_columns_removed.csv" "$V2/V2_changes/changes_24_compounds.csv"
cp "$IP/novartis6_states_baseline.csv" "$PV2/"; cp "$REPO/mmgbsa_job5/07_controls/states_v2_novartis6.csv" "$PV2/novartis6_states_v2.csv"
cp "$IP/nvs_redock/nvs_dock_scores.csv" "$PV2/nvs_redock/"; cp "$IP/gln413_test/"*.csv "$PV2/gln413_test/"
cp "$IP/changed_compounds_24__SMILES_columns_removed.csv" "$PV2/changed_compounds_24.csv"
cp "$REPO/redocked_24_compounds/redock24_scores_long.csv" "$REPO/redocked_24_compounds/ids24.txt" "$PV2/redock24/"
cp -r "$REPO/scripts/pgeo_and_robustness_tests/." "$M/PAK1_PGEO_TEST/"
cp -r "$REPO/pak1-consensus-scoring" "$M/pak1-consensus-scoring"
cp "$IN/PAK1_TOP15_V3_poses_and_receptors/top15_V3_table.csv" "$IN/PAK1_TOP15_V3_poses_and_receptors/MANIFEST.sha256" "$M/PAK1_TOP15_V3_poses_and_receptors/"
cp "$REPO/structures/prepared_receptors/"*.pdb "$REPO/structures/prepared_receptors/"*.pdbqt "$M/PAK1_TOP15_V3_poses_and_receptors/receptors/"
cp "$REPO/structures/not_used_for_screening/4zjiDdockprep.pdb" "$M/dockprep/4zjiDdockprep.pdb"
cp "$REPO/structures/not_used_for_screening/4zjiD_receptor_H.pdbqt" "$M/dockprep/pdbqt_H/4zjiD_receptor_H.pdbqt"

# 3. run
cd "$WORK/scripts"
bad_scripts=0
for s in a1_reproduce_v3 b1_variants_baselines b2_components b3_24_compounds b4_six_binders b7_charge b9_docking_regression b11_docking_config b14_gln413; do
  set +e; "$PY" -I "$s.py" > "$WORK/$s.log" 2>&1; rc=$?; set -e
  line="$(grep -o '\[b\?[a0-9]*\] [0-9]* checks, FAIL=[0-9]*' "$WORK/$s.log" | tail -1 || true)"
  echo "$s: exit $rc   $line"
  if [ "$s" != "b3_24_compounds" ]; then
    case "$line" in
      *"FAIL=0") [ "$rc" -eq 0 ] || bad_scripts=$((bad_scripts + 1));;
      *) bad_scripts=$((bad_scripts + 1)); echo "   ^ did not complete; see $WORK/$s.log";;
    esac
  fi
done
echo "(b3 is expected to stop with exit 1: its identified table needs library SMILES)"

# 4. compare the 26 tables that these scripts regenerate with the shipped ones (a table that is missing counts as a failure)
set +e
"$PY" -I - "$WORK/out/tables" "$REPO/tables" "$REPO/tables_with_supplier_ids" <<'PYEOF'
import csv, hashlib, math, os, sys
new, *ship = sys.argv[1:]
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
EXPECTED = ('T01_ T02_ T02b_ T03a_ T03b_ T03c_ T04a_ T04b_ T04c_ T06b_ T07a_ T07b_ T07c_ T09a_ T09b_ T09c_ T09d_ T09f_ '
            'T11a_ T11b_ T12a_ T12b_ T12c_ T12d_ T16a_ T16b_').split()
TOL = 1e-10; TOL_TABLES = ('T11a_',)   # numeric tolerance (relative and absolute) for these tables only; all others are compared byte for byte
def within_tol(a, b):
    ra, rb = list(csv.reader(open(a, newline='', encoding='utf-8'))), list(csv.reader(open(b, newline='', encoding='utf-8')))
    if len(ra) != len(rb) or any(len(x) != len(y) for x, y in zip(ra, rb)): return False
    for x, y in zip(ra, rb):
        for u, v in zip(x, y):
            if u == v: continue
            try: fu, fv = float(u), float(v)
            except ValueError: return False
            if not math.isclose(fu, fv, rel_tol=TOL, abs_tol=TOL): return False
    return True
def find(folder, prefix):
    return sorted(f for f in os.listdir(folder) if f.startswith(prefix)) if os.path.isdir(folder) else []
ok = problems = 0
for p in EXPECTED:
    made = find(new, p)
    if len(made) != 1:
        print('MISSING   ' + p + '* (not regenerated)'); problems += 1; continue
    hit = [os.path.join(d, made[0]) for d in ship if os.path.exists(os.path.join(d, made[0]))]
    same = bool(hit) and sha(os.path.join(new, made[0])) == sha(hit[0])
    near = (not same) and bool(hit) and p in TOL_TABLES and within_tol(os.path.join(new, made[0]), hit[0])
    print(('IDENTICAL ' if same else 'WITHIN 1e-10 ' if near else 'DIFFERENT ') + made[0])
    ok += (same or near); problems += (not (same or near))
listed = {find(new, p)[0] for p in EXPECTED if find(new, p)}
for f in sorted(set(os.listdir(new)) - listed): print('EXTRA     ' + f + ' (regenerated but not in the expected list)')
print(f'\n{ok} of {len(EXPECTED)} expected tables regenerated and matching the shipped tables (byte-identical; T11a within 1e-10 if it is not)')
sys.exit(1 if problems else 0)
PYEOF
rc_cmp=$?
set -e
if [ "$rc_cmp" -ne 0 ] || [ "$bad_scripts" -ne 0 ]; then
  echo "RESULT: NOT OK (scripts with problems: $bad_scripts; table comparison exit status: $rc_cmp)"; exit 1
fi
echo "RESULT: OK"
