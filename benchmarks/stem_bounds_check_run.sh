#!/bin/bash
# Runs stem_bounds_check.R on every LAS in a folder, one process per scan, and reports any scan that did not finish, with the last
# lines of its log (an assertion message when the package copy was built with bounds checking on).
#
# Usage: stem_bounds_check_run.sh <las_dir> <library> <results.csv> <log_dir> <run_locked.sh> [scan regex]

las_dir=$1; lib=$2; results=$3; logs=$4; locked=$5; filter=${6:-.}
here=$(cd "$(dirname "$0")" && pwd -W)
mkdir -p "$logs"
for las in "$las_dir"/*.las; do
  scan=$(basename "$las" .las)
  echo "$scan" | grep -Eq "$filter" || continue
  bash "$locked" "$here/stem_bounds_check.R" "$(cygpath -m "$lib")" "$(cygpath -m "$las")" "$(cygpath -m "$results")" > "$logs/$scan.log" 2>&1
  if grep -q "^$scan," "$results" 2>/dev/null; then echo "$scan finished"; else echo "ERROR: $scan did not finish"; tail -2 "$logs/$scan.log"; fi
done
echo all done
