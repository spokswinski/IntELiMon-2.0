#!/bin/bash
# Runs the arbor comparison on every field-matched PTX, one at a time, skipping finished scans.
# Each step needs its own package library, so the paths to them are arguments.
#
# Usage: arbor_field_run.sh <field_dir> <out_dir> <run_locked.sh> <arbor_lib> <patched_arbor_lib> <IntELiMon_1_2_1.R> [scan filter]

field=$1; out=$2; locked=$3; arbor_lib=$4; patched_lib=$5; production=$6; filter=${7:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
rscript="/c/Program Files/R/R-4.4.0/bin/Rscript.exe"

for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  dir="$out/$scan"
  [ -f "$dir/fits.csv" ] && { echo "$scan already done"; continue; }
  mkdir -p "$dir"
  start=$SECONDS
  echo "=== $scan"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$dir/$scan.las")" "$(cygpath -m "$production")" "$here/production_helpers.R" || continue
  R_LIBS="$(cygpath -m "$arbor_lib")" "$rscript" "$here/arbor_export.R" "$(cygpath -m "$dir/$scan.las")" "$(cygpath -m "$dir/arbor.rds")" 2>&1 | tail -3
  R_LIBS="$(cygpath -m "$patched_lib");$(cygpath -m "$arbor_lib")" "$rscript" "$here/arbor_export.R" "$(cygpath -m "$dir/$scan.las")" "$(cygpath -m "$dir/arbor_patched.rds")" 2>&1 | tail -6
  bash "$locked" "$here/arbor_own_dbh.R" "$(cygpath -m "$dir/$scan.las")" "$(cygpath -m "$dir/arbor.rds")" "$(cygpath -m "$dir")" 5
  rm -f "$dir/$scan.las"
  # run_locked.sh always exits 0, so a crashed R process only shows as a missing result
  [ -f "$dir/fits.csv" ] || echo "ERROR: $scan has no fits.csv, the DBH step died"
  echo "$scan took $((SECONDS - start)) s"
done
echo all done
