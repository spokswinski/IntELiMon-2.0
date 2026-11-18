#!/bin/bash
# Runs the three stem finders on every field-matched PTX, one scan at a time, skipping finished scans:
#   TreeLS only  field_port_stems.R (IntELiMon's ported TreeLS steps, plain fit and span rule)
#   arbor        arbor_export.R (arbor in its own library, because it needs a newer lidR than production)
#   hybrid       hybrid_stems.R (arbor positions and labels, then the ported TreeLS fit, plain and with the span rule)
# run_locked.sh always exits 0, so a crashed R process only shows as a missing file, which is reported.
#
# Usage: tree_lists_run.sh <field_dir> <out_dir> <run_locked.sh> <arbor_lib> <IntELiMon_1_2_1.R> [scan filter]

field=$1; out=$2; locked=$3; arbor_lib=$4; production=$5; filter=${6:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
rscript="/c/Program Files/R/R-4.4.0/bin/Rscript.exe"

for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  dir="$out/$scan"
  [ -f "$dir/done" ] && { echo "$scan already done"; continue; }
  mkdir -p "$dir"
  start=$SECONDS
  echo "=== $scan"
  las="$(cygpath -m "$dir/$scan.las")"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$las" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  R_LIBS="$(cygpath -m "$arbor_lib")" "$rscript" "$here/arbor_export.R" "$las" "$(cygpath -m "$dir/arbor.rds")" 2>&1 | tail -1
  bash "$locked" "$here/field_port_stems.R" "$las" "$(cygpath -m "$production")" "$here/production_helpers.R" "$(cygpath -m "$dir")" 5 fixed | grep -E "rror|trees fitted"
  bash "$locked" "$here/hybrid_stems.R" "$las" "$(cygpath -m "$dir/arbor.rds")" "$(cygpath -m "$production")" "$here/production_helpers.R" "$(cygpath -m "$dir")" 5 | grep -E "rror|arbor instances|hybrid trees"
  rm -f "$dir/$scan.las"
  if [ -f "$dir/fits.csv" ] && [ -f "$dir/arbor.rds" ] && grep -q hybrid "$dir/fits.csv"; then touch "$dir/done"; else echo "ERROR: $scan is missing an output"; fi
  echo "$scan took $((SECONDS - start)) s"
done
echo all done
