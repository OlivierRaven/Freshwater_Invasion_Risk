#!/bin/bash
# Restarts scripts/run_sdm_batch_v2.R, one species per fresh R process (memory fix of
# 2026-10-29), until it exits with status 3 (no species left). Keeps the Mac awake while
# it runs (sleep stalled the first batch on 2026-11-01).
# Usage: nohup scripts/run_sdm_batch_v2_driver.sh > /tmp/sdm_v2_driver.log 2>&1 &
cd "/Users/olivierraven/Documents/Education_work/Freshwater_Invasion_Risk" || exit 1
caffeinate -i -s -d -m -w $$ &
while true; do
  Rscript scripts/run_sdm_batch_v2.R
  status=$?
  if [ "$status" -eq 3 ]; then echo "[driver] all species done ($(date))"; break; fi
  sleep 10
done
