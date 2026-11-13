#!/bin/bash
# Runs the reference and fast scripts from make_fast_production.py on every PTX in a folder, one process per scan and script, one
# at a time so neither shares the machine, skipping finished ones. run_locked.sh always exits 0, so a crash only shows as a
# missing timing file, which is reported.
#
# Usage: fast_compare_run.sh <ptx_dir> <out_dir> <run_locked.sh> <reference.R> <fast.R> [scan regex] [scan regex to skip]
#                            [fast folder name, default fast]

ptx_dir=$1; out=$2; locked=$3; reference=$4; fast=$5; filter=${6:-.}; skip=${7:-^$}; fast_name=${8:-fast}
here=$(cd "$(dirname "$0")" && pwd -W)
for ptx in "$ptx_dir"/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  echo "$scan" | grep -Eq "$filter" || continue
  echo "$scan" | grep -Eq "$skip" && continue
  name=${scan:0:21}
  for pair in "ref:$reference" "$fast_name:$fast"; do
    kind=${pair%%:*}; script=${pair#*:}
    [ -f "$out/$kind/timing/$name.csv" ] && continue
    mkdir -p "$out/$kind"
    start=$SECONDS
    bash "$locked" "$here/run_production.R" "$(cygpath -m "$script")" "$(cygpath -m "$ptx")" "$(cygpath -m "$out/$kind")" > "$out/$kind/$scan.log" 2>&1
    [ -f "$out/$kind/timing/$name.csv" ] || { echo "ERROR: $scan $kind did not finish, see $out/$kind/$scan.log"; tail -3 "$out/$kind/$scan.log"; }
    echo "$scan $kind $((SECONDS - start)) s"
  done
done
echo all done
