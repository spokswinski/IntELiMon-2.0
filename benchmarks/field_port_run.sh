#!/bin/bash
# Runs field_port_stems.R on every field-matched PTX, one at a time, skipping finished scans.
# run_locked.sh always exits 0, so a crashed R process only shows as a missing fits.csv, which is reported.
#
# Usage: field_port_run.sh <field_dir> <out_dir> <run_locked.sh> <IntELiMon_1_2_1.R> [scan filter] [fixed|adaptive] [max_arc values]

field=$1; out=$2; locked=$3; production=$4; filter=${5:-.}; noise=${6:-fixed}; arcs=${7:-}
here=$(cd "$(dirname "$0")" && pwd -W)
for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  dir="$out/$scan"
  [ -f "$dir/fits.csv" ] && { echo "$scan already done"; continue; }
  mkdir -p "$dir"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$dir/$scan.las")" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  bash "$locked" "$here/field_port_stems.R" "$(cygpath -m "$dir/$scan.las")" "$(cygpath -m "$production")" "$here/production_helpers.R" "$(cygpath -m "$dir")" 5 "$noise" $arcs | grep -E "rror|trees fitted"
  rm -f "$dir/$scan.las"
  [ -f "$dir/fits.csv" ] || echo "ERROR: $scan has no fits.csv"
done
echo all done
