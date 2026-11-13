#!/bin/bash
# Runs treels_port_run.R with TreeLS and with the port for every PTX in a folder, one scan at a time, skipping finished scans.
# run_locked.sh always exits 0, so a crashed R process only shows as a missing metrics file, which is reported.
#
# Usage: treels_port_run.sh <ptx_dir> <out_dir> <run_locked.sh> <IntELiMon_1_2_1.R> [scan regex] [scan regex to skip]

ptx_dir=$1; out=$2; locked=$3; production=$4; filter=${5:-.}; skip=${6:-^$}
here=$(cd "$(dirname "$0")" && pwd -W)
mkdir -p "$out/tmp"
for ptx in "$ptx_dir"/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  echo "$scan" | grep -Eq "$skip" && continue
  [ -f "$out/${scan}_treels_metrics.csv" ] && [ -f "$out/${scan}_port_metrics.csv" ] && { echo "$scan already done"; continue; }
  start=$SECONDS
  las="$out/tmp/$scan.las"
  [ -f "$las" ] || bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$las")" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  for mode in treels port; do
    [ -f "$out/${scan}_${mode}_metrics.csv" ] && continue
    bash "$locked" "$here/treels_port_run.R" "$(cygpath -m "$las")" "$(cygpath -m "$production")" "$here/production_helpers.R" \
      "$(cygpath -m "$out")" "$scan" "$mode" | tr '\r' '\n' | grep -E 'rror|no shrubs|trees, BA'
    [ -f "$out/${scan}_${mode}_metrics.csv" ] || echo "ERROR: $scan $mode wrote no metrics"
  done
  rm -f "$las"
  echo "$scan took $((SECONDS - start)) s"
done
echo all done
