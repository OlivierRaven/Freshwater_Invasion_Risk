#!/bin/bash
# Restarts scripts/run_sdm_batch_v2.R, one species per fresh R process (memory fix of
# 2026-10-29), until it exits with status 3 (no species left). Keeps the Mac awake while
# it runs (sleep stalled the first batch on 2026-11-01).
# Usage: scripts/run_sdm_batch_v2_driver.sh [v2|v3|v4|fut] > <log> 2>&1   (v2 = Section 5b, v3 = 5c, v4 = 5e pre-2015, fut = 5f future projections)
cd "/Users/olivierraven/Documents/Education_work/Freshwater_Invasion_Risk" || exit 1
export SDM_RUN="${1:-v2}"
caffeinate -i -s -m -w $$ &  # no -d: let the display sleep to save power
while true; do
  Rscript scripts/run_sdm_batch_v2.R
  status=$?
  if [ "$status" -eq 3 ]; then echo "[driver] all species done ($(date))"; break; fi
  sleep 10
done
