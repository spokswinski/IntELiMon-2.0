#!/bin/bash
# Runs the arbor parameter sweep on every field PTX, one at a time, skipping finished work. run_locked.sh always exits 0, so
# a crashed R process only shows as a missing result. The fit step retries once, and any setting still missing is reported.
#
# Usage: arbor_sweep_run.sh <field_dir> <out_dir> <run_locked.sh> <arbor_lib> <IntELiMon_1_2_1.R> [scan filter]

field=$1; out=$2; locked=$3; arbor_lib=$4; production=$5; filter=${6:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
rscript="/c/Program Files/R/R-4.4.0/bin/Rscript.exe"
expected=19

for ptx in "$field"/*/ptx/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  dir="$out/$scan"
  mkdir -p "$dir"
  [ "$(ls "$dir"/*_fits.csv 2>/dev/null | wc -l)" -ge "$expected" ] && { echo "$scan already done"; continue; }
  start=$SECONDS
  las="$dir/$scan.las"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$las")" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  R_LIBS="$(cygpath -m "$arbor_lib")" "$rscript" "$here/arbor_sweep_segment.R" "$(cygpath -m "$las")" "$(cygpath -m "$dir")" 2>&1 | grep -E 'instances|rror'
  for attempt in 1 2; do
    bash "$locked" "$here/arbor_sweep_fit.R" "$(cygpath -m "$las")" "$(cygpath -m "$dir")" 5 | grep -E ' fitted |rror'
    [ "$(ls "$dir"/*_fits.csv 2>/dev/null | wc -l)" -ge "$expected" ] && break
    echo "$scan fit attempt $attempt left settings unfinished"
  done
  rm -f "$las"
  found=$(ls "$dir"/*_fits.csv 2>/dev/null | wc -l)
  [ "$found" -ge "$expected" ] || echo "ERROR: $scan has only $found of $expected settings"
  echo "$scan took $((SECONDS - start)) s"
done
echo all done
