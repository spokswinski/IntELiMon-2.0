#!/bin/bash
# Runs production on every PTX in a folder and saves its three fuel layers, one scan at a time, skipping finished scans.
# run_locked.sh always exits 0, so a crashed R process only shows as a missing info file, which is reported.
#
# Usage: mfbd_run.sh <ptx_dir> <out_dir> <run_locked.sh> <IntELiMon_1_2_1.R>

ptx_dir=$1; out=$2; locked=$3; production=$4
here=$(cd "$(dirname "$0")" && pwd -W)
mkdir -p "$out/layers"
for ptx in "$ptx_dir"/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  [ -f "$out/layers/${scan}_info.csv" ] && { echo "$scan already done"; continue; }
  start=$SECONDS
  bash "$locked" "$here/mfbd_layers.R" "$(cygpath -m "$production")" "$(cygpath -m "$ptx")" "$(cygpath -m "$out/production/$scan")" "$(cygpath -m "$out/layers")" | grep -E 'layers saved|rror'
  [ -f "$out/layers/${scan}_info.csv" ] || echo "ERROR: $scan has no layers"
  echo "$scan took $((SECONDS - start)) s"
done
echo all done
