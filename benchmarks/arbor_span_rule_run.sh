#!/bin/bash
# Runs arbor_span_rule.R on every field-matched scan that tree_lists_run.sh has processed, one at a time, skipping finished scans.
# run_locked.sh always exits 0, so a crashed R process only shows as a missing arbor_rule.csv, which is reported.
#
# Usage: arbor_span_rule_run.sh <field_dir> <run_dir> <run_locked.sh> <IntELiMon_1_2_1.R> [scan filter]

field=$1; runs=$2; locked=$3; production=$4; filter=${5:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
mkdir -p "$runs/tmp"

for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  [ -f "$runs/$scan/arbor_rule.csv" ] && { echo "$scan already done"; continue; }
  [ -f "$runs/$scan/arbor_stock.csv" ] || { echo "ERROR: $scan has no arbor_stock.csv in $runs"; continue; }
  tmp="$(cygpath -m "$runs/tmp/$scan.las")"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$tmp" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  bash "$locked" "$here/arbor_span_rule.R" "$tmp" "$(cygpath -m "$runs/$scan")" "$(cygpath -m "$production")" "$here/production_helpers.R" \
    | grep -E "rror|arbor trees"
  rm -f "$tmp"
  [ -f "$runs/$scan/arbor_rule.csv" ] || echo "ERROR: $scan has no output"
done
echo all done
