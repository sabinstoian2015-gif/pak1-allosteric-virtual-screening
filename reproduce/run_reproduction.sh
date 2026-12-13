#!/usr/bin/env bash
# Re-run stage 1 (06_consensus.py) and stage 2 (08_final_ranking.py) of the ranking from the stored intermediate
# tables in inputs/ and compare the results with the shipped tables.
#
#   bash run_reproduction.sh [PYTHON]        PYTHON defaults to python3; use the interpreter of the environment built
#                                            from ../pak1-consensus-scoring/requirements.txt
#
# Writes output/ (stage1.csv, final.csv, mmgbsa_correction_fit.csv, selftest.txt, run_log.txt).
# Exit status 0 only if every comparison reports OK.
set -euo pipefail
PY="${1:-python3}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$HERE/../pak1-consensus-scoring"
IN="$HERE/inputs"
OUT="$HERE/output"
mkdir -p "$OUT"
export PYTHONDONTWRITEBYTECODE=1

{
  echo "python: $("$PY" -c 'import sys, numpy, pandas, rdkit; print(sys.version.split()[0], "numpy", numpy.__version__, "pandas", pandas.__version__, "rdkit", rdkit.__version__)')"

  echo "== 03_assay_flags.py --selftest (the library structures are not distributed, so the flags table is an input)"
  "$PY" "$REPO/scripts/03_assay_flags.py" --selftest > "$OUT/selftest.txt"
  tail -n 1 "$OUT/selftest.txt"

  echo "== stage 1: 06_consensus.py"
  "$PY" "$REPO/scripts/06_consensus.py" \
    --descriptors "$IN/descriptors_V2_anchor.csv" --descriptors-ref "$IN/descriptors_first_run_anchor.csv" \
    --agreement "$IN/pose_agreement_ligands.csv" --plip "$IN/plip_interactions_stage1.csv.gz" \
    --parents "$IN/parents_mw.csv" --assay-flags "$IN/assay_flags.csv" \
    --protonation "$REPO/data/protonation_flags.csv" --out "$OUT/stage1.csv"

  echo "== stage 2: 08_final_ranking.py"
  "$PY" "$REPO/scripts/08_final_ranking.py" \
    --consensus "$OUT/stage1.csv" --descriptors "$IN/descriptors_V2_anchor.csv" \
    --energies "$IN/all_complexes_main.csv" --manifest "$IN/cohort_manifest_reduced.csv" \
    --out "$OUT/final.csv" --model-fit-out "$OUT/mmgbsa_correction_fit.csv"

  echo "== comparison with the shipped final ranking (tests/check_reference.py)"
  "$PY" "$REPO/tests/check_reference.py" "$OUT/final.csv" "$REPO/results/final_ranking.csv"

  echo "== comparison of stage 1 and of the correction fit (compare_outputs.py)"
  "$PY" "$HERE/compare_outputs.py" "$OUT"
} 2>&1 | tee "$OUT/run_log.txt"
exit "${PIPESTATUS[0]}"
