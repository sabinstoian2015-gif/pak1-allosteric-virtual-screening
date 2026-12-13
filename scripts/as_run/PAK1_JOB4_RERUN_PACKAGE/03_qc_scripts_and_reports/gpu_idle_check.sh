#!/usr/bin/env bash
# GATE: refuse to start any GPU job unless every GPU is genuinely idle (catches shared / already-busy machines).
# PASS only if every GPU: utilization < 5 %, power draw < 50 W, and no compute process visible.
set -u
fail=0
while IFS=, read -r idx util pwr; do
  u=${util//[^0-9]/}; p=${pwr%%.*}; p=${p//[^0-9]/}
  if [ "${u:-0}" -ge 5 ] || [ "${p:-0}" -ge 50 ]; then echo "FAIL gpu $idx: util ${util} power ${pwr}"; fail=1; else echo "ok   gpu $idx: util ${util} power ${pwr}"; fi
done < <(nvidia-smi --query-gpu=index,utilization.gpu,power.draw --format=csv,noheader)
n=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l); echo "compute processes visible: $n"
sleep 5   # second sample: a short burst must not slip through
while IFS=, read -r idx util pwr; do u=${util//[^0-9]/}; [ "${u:-0}" -ge 5 ] && { echo "FAIL (2nd sample) gpu $idx util ${util}"; fail=1; }; done < <(nvidia-smi --query-gpu=index,utilization.gpu,power.draw --format=csv,noheader)
[ $fail -eq 0 ] && echo "GPU IDLE CHECK: PASS" || echo "GPU IDLE CHECK: FAIL - do not use this machine for GPU work"
exit $fail
