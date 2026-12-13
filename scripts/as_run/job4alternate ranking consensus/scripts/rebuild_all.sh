#!/usr/bin/env bash
# Rebuild the whole ranking from the raw sources, then check it.
#
#   bash rebuild_all.sh NEW_FOLDER
#
# NEW_FOLDER must not exist. Needs Python 3 with numpy, pandas and scipy (no RDKit, no network). Takes a few minutes.
# Set the six paths below (edit them, or export them as environment variables). They are your own files; the SHA-256 of the ones used for the delivered folder are
# in ../inputs/SOURCE_FILES_SHA256.txt. Everything else the build needs is in ../inputs (copied from the earlier deliveries) and ../scripts.
#
# What it writes into NEW_FOLDER
#   work/            pose descriptors and the re-derived inputs of the score (anchor.csv, pairs.csv, ligands.csv, inputs_rederived.csv, rederive_report.txt)
#   sensitivity/     the robustness tables (robustness.py)
#   build/           ranking_consensus.csv, the two SDF files, column_dictionary.csv, receptor_to_4zloA_transform.json, filter_viewer.html
#   verification_report.txt   output of check_consensus_outputs.py (ends with ALL CHECKS PASSED)
# Compare NEW_FOLDER/build/* and NEW_FOLDER/sensitivity/* with the files of the delivered folder (sha256sum): they are byte-identical when the inputs are.
set -euo pipefail

: "${FINAL_PROPERTIES:=/PATH/TO/PAK1_JOB4_RESULTS_FINAL/RESULTS/final/FINAL_properties.csv}"
: "${ASSAY_FLAGS:=/PATH/TO/PAK1_JOB4_RESULTS_FINAL/RESULTS/final/ASSAY_FLAGS_all_compounds.csv}"
: "${ENSEMBLE_CSV:=/PATH/TO/PAK1_JOB4_CONSENSUS/full_library_ensemble_ranked.csv}"
: "${PLIP_CSV:=/PATH/TO/full_plip_vina_interactions.csv}"          # inside tables_and_logs.tar.gz
: "${POSES_DIR:=/PATH/TO/vina_poses}"                               # extracted vina_poses.tar.gz: POSES_DIR/<receptor>/<ligand_id>_out.pdbqt
: "${RAW_CRYSTAL_DIR:=/PATH/TO/PAK1_JOB4_POTENCY_EXTRA/vinaxb_six_raw/raw_crystal}"
NPROC=${NPROC:-4}

OUT=${1:?usage: bash rebuild_all.sh NEW_FOLDER}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
IN="$HERE/../inputs"
[ -e "$OUT" ] && { echo "$OUT exists; give a new folder"; exit 1; }
for f in "$FINAL_PROPERTIES" "$ASSAY_FLAGS" "$ENSEMBLE_CSV" "$PLIP_CSV" "$RAW_CRYSTAL_DIR/4zloA_protein.pdb" "$IN/protonation_flags.csv" "$IN/cohort_assignment_DRAFT.csv" \
         "$IN/library_flags_and_pose_metrics_all_6996.csv"; do
  [ -e "$f" ] || { echo "missing: $f"; exit 1; }
done
[ -d "$POSES_DIR/4zloA" ] || { echo "missing: $POSES_DIR/4zloA"; exit 1; }
mkdir -p "$OUT/work"
PY="python3 -I -B"

echo "== 1. pose descriptors from the raw Uni-Dock poses (crystal-derived thresholds, see ../reference/pose_tools_README.md)"
$PY "$HERE/pose_tools/anchor_descriptors.py" "$POSES_DIR" "$RAW_CRYSTAL_DIR" "$OUT/work/anchor.csv" "$NPROC"
$PY "$HERE/pose_tools/pose_agreement.py" "$POSES_DIR" "$RAW_CRYSTAL_DIR" "$OUT/work/pairs.csv" "$OUT/work/ligands.csv" "$NPROC"

echo "== 2. re-derive every input of the score from the raw sources and compare with the 13-Oct library table"
$PY "$HERE/rederive_inputs.py" --final-properties "$FINAL_PROPERTIES" --assay-flags "$ASSAY_FLAGS" --ensemble-csv "$ENSEMBLE_CSV" \
    --protonation-flags "$IN/protonation_flags.csv" --anchor "$OUT/work/anchor.csv" --pose-agreement "$OUT/work/ligands.csv" \
    --library-table "$IN/library_flags_and_pose_metrics_all_6996.csv" --out-table "$OUT/work/inputs_rederived.csv" --out-report "$OUT/work/rederive_report.txt"

echo "== 3. robustness analysis (27 specification variants, 6 ablations, noise, ties, series, power)"
$PY "$HERE/robustness.py" --inputs "$OUT/work/inputs_rederived.csv" --final-properties "$FINAL_PROPERTIES" --ensemble-csv "$ENSEMBLE_CSV" \
    --anchor "$OUT/work/anchor.csv" --pairs "$OUT/work/pairs.csv" --plan "$IN/cohort_assignment_DRAFT.csv" --out-dir "$OUT/sensitivity"

echo "== 4. CSV and SDF files, then the viewer"
$PY "$HERE/build_consensus_ranking.py" --inputs "$OUT/work/inputs_rederived.csv" --final-properties "$FINAL_PROPERTIES" --assay-flags "$ASSAY_FLAGS" \
    --ensemble-csv "$ENSEMBLE_CSV" --protonation-flags "$IN/protonation_flags.csv" --anchor "$OUT/work/anchor.csv" --plan "$IN/cohort_assignment_DRAFT.csv" \
    --stability "$OUT/sensitivity/per_compound_stability.csv" --plip "$PLIP_CSV" --poses-dir "$POSES_DIR" --raw-crystal-dir "$RAW_CRYSTAL_DIR" --out "$OUT/build"
$PY "$HERE/make_viewer.py" "$OUT/build/ranking_consensus.csv" "$OUT/sensitivity/per_compound_stability.csv" "$OUT/build/filter_viewer.html"

echo "== 5. independent checks of the outputs"
EXTRA=()
[ -e "$IN/library_ranking_master_13Oct.csv" ] && EXTRA+=(--master "$IN/library_ranking_master_13Oct.csv")
[ -e "$IN/ranking_best_score_earlier_folder.csv" ] && EXTRA+=(--old-best-score-csv "$IN/ranking_best_score_earlier_folder.csv")
set +e
$PY "$HERE/check_consensus_outputs.py" --out "$OUT/build" --final-properties "$FINAL_PROPERTIES" --assay-flags "$ASSAY_FLAGS" --ensemble-csv "$ENSEMBLE_CSV" \
    --protonation-flags "$IN/protonation_flags.csv" --plip "$PLIP_CSV" --poses-dir "$POSES_DIR" --raw-crystal-dir "$RAW_CRYSTAL_DIR" \
    --anchor "$OUT/work/anchor.csv" --pairs "$OUT/work/pairs.csv" --ligands-agree "$OUT/work/ligands.csv" --inputs "$OUT/work/inputs_rederived.csv" \
    --stability "$OUT/sensitivity/per_compound_stability.csv" --rank-by-variant "$OUT/sensitivity/rank_by_variant.csv" --plan "$IN/cohort_assignment_DRAFT.csv" \
    "${EXTRA[@]}" > "$OUT/verification_report.txt" 2>&1
rc=$?
set -e
tail -3 "$OUT/verification_report.txt"
echo "== done (checker exit status $rc). Hashes of the main outputs:"
(cd "$OUT" && sha256sum build/ranking_consensus.csv build/ranking_consensus_tier1_clean.sdf build/ranking_consensus_tier2_tier3.sdf build/filter_viewer.html build/column_dictionary.csv \
    build/receptor_to_4zloA_transform.json sensitivity/*.csv sensitivity/robustness_summary.txt work/inputs_rederived.csv)
exit $rc
