#!/bin/bash
# Runs arbor_fuels.R on every field PTX, one at a time, skipping finished scans.
#
# Usage: arbor_fuels_run.sh <field_dir> <run_dir> <classes.csv> <out_dir> <run_locked.sh> <IntELiMon_1_2_1.R>

field=$1; run=$2; classes=$3; out=$4; locked=$5; production=$6
here=$(cd "$(dirname "$0")" && pwd -W)
mkdir -p "$out"
for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  [ -f "$out/$scan.csv" ] && continue
  bash "$locked" "$here/arbor_fuels.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$run/$scan/arbor.rds")" "$(cygpath -m "$classes")" \
    "$(cygpath -m "$production")" "$(cygpath -m "$out/$scan.csv")" "$here/production_helpers.R" 2>&1 | grep -E 'rror|halted|done'
  # run_locked.sh always exits 0, so a crashed R process only shows as a missing result
  [ -f "$out/$scan.csv" ] || echo "ERROR: $scan has no fuels result"
done
echo fuels done
