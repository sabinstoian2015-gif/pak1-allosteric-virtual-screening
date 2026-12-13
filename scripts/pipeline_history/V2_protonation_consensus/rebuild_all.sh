#!/usr/bin/env bash
# Rebuild the whole V2 ranking from the raw sources, then check it.
#
#   bash rebuild_all.sh NEW_FOLDER
#
# NEW_FOLDER must not exist. Needs Python 3 with numpy, pandas and scipy (no RDKit, no network). Takes a few minutes.
# Set the seven paths below (edit them, or export them as environment variables). They are your own files; the SHA-256 of the ones used for the delivered folder are
# in ../inputs/SOURCE_FILES_SHA256.txt (python scripts/verify_sources.py compares them with your copies). Everything else the build needs is in ../inputs, ../sensitivity and ../scripts.
#
# What it does
#   1. make_v2_overlays.py   the V2 versions of the source tables: the 24 compounds that were re-docked with the V2 protonation state replaced, everything else asserted identical
#   2. pose descriptors      recomputed from the raw Uni-Dock poses (11-Oct poses of 6,972 compounds, V2 poses of the 24)
#   3. rederive_inputs.py    every input of the score from the sources; the Z-score mean/SD and the size/logP fit are those of the 11-Oct table (frozen reference)
#   4. build                 ranking_consensus.csv, the two SDF files, column_dictionary.csv, receptor_to_4zloA_transform.json, filter_viewer.html
#   5. check_consensus_outputs.py    independent checks (ends with ALL CHECKS PASSED)
#   6. frozen_vs_full_recompute.py   what a full recomputation with the 24 new scores would change (documentation of the frozen-reference decision)
#   7. compare_v1_v2.py      only if V1_FOLDER (the folder 'job4alternate ranking consensus' of 11-14 Oct) is set: the 24 changed rows against the 11-Oct table
# The robustness tables (../sensitivity) are not recomputed: V2 changes no tier-1 row. They are an input here, copied byte for byte from the 11-Oct folder.
#
# What it writes into NEW_FOLDER
#   overlay/                 FINAL_properties_V2.csv, full_library_ensemble_ranked_V2.csv, full_plip_vina_interactions_V2.csv, poses/ (links or copies), v2_overrides_24.csv, v2_redock_per_receptor.csv, overlay_report.txt
#   work/                    anchor.csv, pairs.csv, ligands.csv, inputs_rederived.csv, rederive_report.txt
#   build/                   the files listed under 4
#   verification_report.txt  output of check_consensus_outputs.py
#   frozen_vs_full_recompute.txt, [v1_vs_v2/ if V1_FOLDER is set]
# Compare NEW_FOLDER/build/* and NEW_FOLDER/work/* with the files of the delivered folder (sha256sum): they are byte-identical when the inputs are.
set -euo pipefail

: "${FINAL_PROPERTIES:=/PATH/TO/PAK1_JOB4_RESULTS_FINAL/RESULTS/final/FINAL_properties.csv}"
: "${ASSAY_FLAGS:=/PATH/TO/PAK1_JOB4_RESULTS_FINAL/RESULTS/final/ASSAY_FLAGS_all_compounds.csv}"
: "${ENSEMBLE_CSV:=/PATH/TO/PAK1_JOB4_CONSENSUS/full_library_ensemble_ranked.csv}"
: "${PLIP_CSV:=/PATH/TO/full_plip_vina_interactions.csv}"          # inside tables_and_logs.tar.gz (the recorded 11-Oct PLIP table)
: "${POSES_DIR:=/PATH/TO/vina_poses}"                               # extracted vina_poses.tar.gz: POSES_DIR/<receptor>/<ligand_id>_out.pdbqt
: "${RAW_CRYSTAL_DIR:=/PATH/TO/PAK1_JOB4_POTENCY_EXTRA/vinaxb_six_raw/raw_crystal}"
: "${V2_FOLDER:=/PATH/TO/PAK1_JOB4_PROTONATION_V2}"                 # your folder with changed_compounds_24.csv, states_v2.csv and redock24/
: "${V1_FOLDER:=}"                                                  # optional, see step 7
NPROC=${NPROC:-4}

OUT=${1:?usage: bash rebuild_all.sh NEW_FOLDER}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
IN="$HERE/../inputs"
SENS="$HERE/../sensitivity"
[ -e "$OUT" ] && { echo "$OUT exists; give a new folder"; exit 1; }
for f in "$FINAL_PROPERTIES" "$ASSAY_FLAGS" "$ENSEMBLE_CSV" "$PLIP_CSV" "$RAW_CRYSTAL_DIR/4zloA_protein.pdb" "$IN/protonation_flags.csv" "$IN/cohort_assignment_DRAFT.csv" \
         "$IN/library_flags_and_pose_metrics_all_6996.csv" "$SENS/per_compound_stability.csv" "$SENS/rank_by_variant.csv" \
         "$V2_FOLDER/changed_compounds_24.csv" "$V2_FOLDER/states_v2.csv" "$V2_FOLDER/redock24/ids24.txt" "$V2_FOLDER/redock24/redock24_scores_long.csv"; do
  [ -e "$f" ] || { echo "missing: $f"; exit 1; }
done
[ -d "$POSES_DIR/4zloA" ] || { echo "missing: $POSES_DIR/4zloA"; exit 1; }
mkdir -p "$OUT/work"
PY="python3 -I -B"

echo "== 1. V2 source tables (the 24 re-docked compounds replaced; everything else asserted identical to the 11-Oct sources)"
$PY "$HERE/make_v2_overlays.py" --final-properties "$FINAL_PROPERTIES" --ensemble-csv "$ENSEMBLE_CSV" --plip "$PLIP_CSV" --poses-dir "$POSES_DIR" \
    --v2-folder "$V2_FOLDER" --out "$OUT/overlay" | tail -3

echo "== 2. pose descriptors from the raw Uni-Dock poses (crystal-derived thresholds, see pose_tools/)"
$PY "$HERE/pose_tools/anchor_descriptors.py" "$OUT/overlay/poses" "$RAW_CRYSTAL_DIR" "$OUT/work/anchor.csv" "$NPROC"
$PY "$HERE/pose_tools/pose_agreement.py" "$OUT/overlay/poses" "$RAW_CRYSTAL_DIR" "$OUT/work/pairs.csv" "$OUT/work/ligands.csv" "$NPROC"

echo "== 3. re-derive every input of the score from the sources and compare with the 13-Oct library table (24 re-docked compounds excluded from that comparison)"
$PY "$HERE/rederive_inputs.py" --final-properties "$OUT/overlay/FINAL_properties_V2.csv" --assay-flags "$ASSAY_FLAGS" --ensemble-csv "$OUT/overlay/full_library_ensemble_ranked_V2.csv" \
    --protonation-flags "$IN/protonation_flags.csv" --anchor "$OUT/work/anchor.csv" --pose-agreement "$OUT/work/ligands.csv" \
    --library-table "$IN/library_flags_and_pose_metrics_all_6996.csv" --out-table "$OUT/work/inputs_rederived.csv" --out-report "$OUT/work/rederive_report.txt" \
    --reference-final-properties "$FINAL_PROPERTIES" --changed-ids "$V2_FOLDER/redock24/ids24.txt"

echo "== 4. CSV and SDF files, then the viewer"
$PY "$HERE/build_consensus_ranking.py" --inputs "$OUT/work/inputs_rederived.csv" --final-properties "$OUT/overlay/FINAL_properties_V2.csv" --assay-flags "$ASSAY_FLAGS" \
    --ensemble-csv "$OUT/overlay/full_library_ensemble_ranked_V2.csv" --protonation-flags "$IN/protonation_flags.csv" --anchor "$OUT/work/anchor.csv" \
    --plan "$IN/cohort_assignment_DRAFT.csv" --stability "$SENS/per_compound_stability.csv" --plip "$OUT/overlay/full_plip_vina_interactions_V2.csv" \
    --poses-dir "$OUT/overlay/poses" --raw-crystal-dir "$RAW_CRYSTAL_DIR" --out "$OUT/build" --v2-overrides "$OUT/overlay/v2_overrides_24.csv"
$PY "$HERE/make_viewer.py" "$OUT/build/ranking_consensus.csv" "$SENS/per_compound_stability.csv" "$OUT/build/filter_viewer.html"

echo "== 5. independent checks of the outputs"
EXTRA=()
[ -e "$IN/library_ranking_master_13Oct.csv" ] && EXTRA+=(--master "$IN/library_ranking_master_13Oct.csv")
set +e
$PY "$HERE/check_consensus_outputs.py" --out "$OUT/build" --final-properties "$OUT/overlay/FINAL_properties_V2.csv" --assay-flags "$ASSAY_FLAGS" \
    --ensemble-csv "$OUT/overlay/full_library_ensemble_ranked_V2.csv" --protonation-flags "$IN/protonation_flags.csv" --plip "$OUT/overlay/full_plip_vina_interactions_V2.csv" \
    --poses-dir "$OUT/overlay/poses" --raw-crystal-dir "$RAW_CRYSTAL_DIR" \
    --anchor "$OUT/work/anchor.csv" --pairs "$OUT/work/pairs.csv" --ligands-agree "$OUT/work/ligands.csv" --inputs "$OUT/work/inputs_rederived.csv" \
    --stability "$SENS/per_compound_stability.csv" --rank-by-variant "$SENS/rank_by_variant.csv" --plan "$IN/cohort_assignment_DRAFT.csv" \
    --reference-final-properties "$FINAL_PROPERTIES" --changed-ids "$V2_FOLDER/redock24/ids24.txt" \
    "${EXTRA[@]}" > "$OUT/verification_report.txt" 2>&1
rc=$?
set -e
tail -3 "$OUT/verification_report.txt"

echo "== 6. frozen reference against a full recomputation with the 24 new Vina scores"
$PY "$HERE/frozen_vs_full_recompute.py" "$OUT/work/inputs_rederived.csv" "$OUT/frozen_vs_full_recompute.txt" | head -3

if [ -n "$V1_FOLDER" ]; then
  echo "== 7. the 24 changed rows against the 11-Oct folder"
  $PY "$HERE/compare_v1_v2.py" --v1 "$V1_FOLDER" --v2 "$OUT/build" --overrides "$OUT/overlay/v2_overrides_24.csv" --per-receptor "$OUT/overlay/v2_redock_per_receptor.csv" --out "$OUT/v1_vs_v2" | tail -3
fi

echo "== done (checker exit status $rc). Hashes of the main outputs:"
(cd "$OUT" && sha256sum build/ranking_consensus.csv build/ranking_consensus_tier1_clean.sdf build/ranking_consensus_tier2_tier3.sdf build/filter_viewer.html build/column_dictionary.csv \
    build/receptor_to_4zloA_transform.json work/inputs_rederived.csv work/anchor.csv work/pairs.csv work/ligands.csv work/rederive_report.txt \
    overlay/v2_overrides_24.csv overlay/v2_redock_per_receptor.csv overlay/overlay_report.txt frozen_vs_full_recompute.txt)
exit $rc
