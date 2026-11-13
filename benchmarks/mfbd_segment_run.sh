#!/bin/bash
# Runs the labelling for every PTX in a folder, one scan at a time, skipping finished scans. The steps need different package
# libraries. run_locked.sh always exits 0, so a crashed R process only shows as a missing info file, which is reported.
#
# Usage: mfbd_segment_run.sh <ptx_dir> <out_dir> <run_locked.sh> <arbor_lib> <IntELiMon_1_2_1.R> [scan filter]

ptx_dir=$1; out=$2; locked=$3; arbor_lib=$4; production=$5; filter=${6:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
rscript="/c/Program Files/R/R-4.4.0/bin/Rscript.exe"
mkdir -p "$out/tmp"
for ptx in "$ptx_dir"/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  [ -f "$out/${scan}_info.csv" ] && { echo "$scan already done"; continue; }
  start=$SECONDS
  las="$out/tmp/$scan.las"; rds="$out/tmp/$scan.rds"
  bash "$locked" "$here/ptx_to_las.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$las")" "$(cygpath -m "$production")" "$here/production_helpers.R" | tail -1
  R_LIBS="$(cygpath -m "$arbor_lib")" "$rscript" "$here/arbor_export.R" "$(cygpath -m "$las")" "$(cygpath -m "$rds")" 2>&1 | tail -1
  bash "$locked" "$here/mfbd_segment.R" "$(cygpath -m "$las")" "$(cygpath -m "$rds")" "$(cygpath -m "$production")" "$here/production_helpers.R" "$(cygpath -m "$out")" "$scan" | grep -E 'rror|no stems|no shrubs|no coarse|points,'
  rm -f "$las" "$rds"
  [ -f "$out/${scan}_info.csv" ] || echo "ERROR: $scan has no labels"
  echo "$scan took $((SECONDS - start)) s"
done
echo all done
