#!/bin/bash
# Writes the classified LAS for every field-matched scan that tree_lists_run.sh has processed, one at a time, skipping finished scans.
# run_locked.sh always exits 0, so a crashed R process only shows as a missing file, which is reported.
#
# An optional min_density (environment variable DENS) adds the treels_dens_id field to every file.
#
# Usage: [DENS=0.02] stem_las_run.sh <field_dir> <run_dir> <out_dir> <run_locked.sh> <IntELiMon_1_2_1.R> [scan filter]

field=$1; runs=$2; out=$3; locked=$4; production=$5; filter=${6:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
mkdir -p "$out" "$runs/tmp"

for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  [ -f "$out/$scan.las" ] && { echo "$scan already done"; continue; }
  [ -f "$runs/$scan/arbor_stock.csv" ] || { echo "ERROR: $scan has no arbor_stock.csv in $runs"; continue; }
  tmp="$(cygpath -m "$runs/tmp/$scan.las")"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$tmp" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  bash "$locked" "$here/stem_las.R" "$tmp" "$(cygpath -m "$runs/$scan")" "$(cygpath -m "$production")" "$here/production_helpers.R" \
    "$(cygpath -m "$out/$scan.las")" ${DENS:+$DENS} | grep -E "rror|stem points|trees"
  rm -f "$tmp"
  [ -f "$out/$scan.las" ] || echo "ERROR: $scan has no output"
done
echo all done
