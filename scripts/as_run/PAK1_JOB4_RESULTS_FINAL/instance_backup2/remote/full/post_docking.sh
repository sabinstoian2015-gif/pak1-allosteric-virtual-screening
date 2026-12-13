#!/usr/bin/env bash
# After docking: check -> select top 50% -> GNINA (rescore + minimize, seed 42) -> check -> PLIP on Vina poses and on GNINA-minimised poses -> check -> summary. Stops at the first FAIL.
# env for testing on the pilot: VROOT, IDS, GROOT, PREFIX, LIMIT, SKIPWAIT
set -uo pipefail
source /root/molgpka/venv39/bin/activate
R=/root/molgpka/remote; W=/root/molgpka; V=${VROOT:-$W/full_out}; IDS=${IDS:-$W/work_dw/all_ids.txt}; G=${GROOT:-$W/full_gnina}; P=${PREFIX:-$W/full_plip}; LOG=${LOGF:-$W/post_docking_log.txt}
exec > >(tee -a $LOG) 2>&1
stop() { echo "##### STOPPED: $1 ($(date -Is))"; touch ${V}_POSTPROCESSING_STOPPED; exit 1; }
echo "##### post-docking start $(date -Is)"
if [ -z "${SKIPWAIT:-}" ]; then until [ -f $V/DOCKING_COMPLETE ] || [ -f $V/DOCKING_INCOMPLETE ]; do sleep 60; done; fi
[ -f $V/DOCKING_INCOMPLETE ] && echo "WARNING: docking incomplete: $(cat $V/still_missing.json | head -c 300)"
python -W ignore $R/dock/check5_docking.py $IDS $V || stop "docking check failed"
python -W ignore $R/full/select_top.py $V $IDS 0.5 ${G}_ids.txt ${G}_ensemble_scores.csv || stop "selection failed"
mkdir -p $G; python -W ignore $R/full/gnina_run.py $V ${G}_ids.txt $G ${LIMIT:-} || stop "gnina failed"
python -W ignore $R/full/check6_gnina.py $G/gnina_results.csv ${G}_ids.txt $V $G || stop "gnina check failed"
python -W ignore $R/full/plip_run.py vina $V $G $IDS ${P}_vina ${LIMIT:-} || stop "plip vina failed"
python -W ignore $R/full/plip_run.py gnina_min $V $G ${G}_ids.txt ${P}_gnina ${LIMIT:-} || stop "plip gnina failed"
python -W ignore $R/full/check7_plip.py ${P}_vina_status.csv ${P}_gnina_status.csv || stop "plip check failed"
echo "##### post-docking end $(date -Is): ALL STAGES CLEARED"; python -W ignore $R/full/final_summary.py $W/RESULTS || echo "(summary step failed - results are still on disk)"; touch ${V}_POSTPROCESSING_DONE
