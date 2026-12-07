#!/bin/bash
# Times every step of the 2.0 pipeline on each scan in a folder (variant "full"), and the two variants without the steps that
# only make 1.2.1 columns on the scans listed in $variant_scans. One process per scan and variant, one at a time, the variants
# taking turns on each scan. The scripts come from profile_pipeline.py. The point cloud files are deleted after each run.
#
# Writes <out_dir>/steps.csv (scan, variant, step, secs, wset_mb, peak_mb) and <out_dir>/totals.csv (scan, variant, secs,
# peak_mb, status, from the pipeline's own run log).
#
# Usage: profile_pipeline_run.sh <ptx_dir> <out_dir> <R library holding IntELiMon> [scan name prefixes for the variants]

ptx_dir=$1; out=$2; lib=$3; variant_scans=${4:-"GAFSQ_8706 GAFSQ_8714 GAFSQ_8720 SCSRF_2452 SCSRF_2457 SCSRF_2462"}
here=$(cd "$(dirname "$0")" && pwd -W)
r2="/c/Program Files/R/R-4.6.2/bin/Rscript.exe"
mkdir -p "$out/scripts"
for v in full no_legacy_calc no_legacy_all; do
  python -I "$here/profile_pipeline.py" $v "$here/../scripts/IntELiMon_2_0_0.R" "$out/scripts/$v.R" > /dev/null || exit 1
done
[ -f "$out/totals.csv" ] || echo "scan,variant,secs,peak_mb,status" > "$out/totals.csv"

for ptx in "$ptx_dir"/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  variants="full"
  for p in $variant_scans; do case $scan in $p*) variants="full no_legacy_calc no_legacy_all" ;; esac; done
  for v in $variants; do
    grep -q "^$scan,$v,.*,done$" "$out/totals.csv" && continue
    dir="$out/run/$v/$scan"; rm -rf "$dir"; mkdir -p "$dir"
    TICK_FILE="$(cygpath -m "$out/steps.csv")" TICK_VARIANT=$v R_LIBS="$(cygpath -m "$lib")" \
      "$r2" "$(cygpath -m "$out/scripts/$v.R")" "$(cygpath -m "$ptx")" "$(cygpath -m "$dir")" > "$out/run/$v/$scan.log" 2>&1
    log="$dir/run_log.csv"
    if [ -f "$log" ]; then
      echo "$scan,$v,$(tail -1 "$log" | tr -d '\r"' | awk -F, '{print $3 "," $4 "," $2}')" >> "$out/totals.csv"
    else
      echo "$scan,$v,,,failed" >> "$out/totals.csv"
    fi
    echo "$scan $v $(tail -1 "$out/totals.csv")"
    rm -f "$dir"/las/*.las
  done
done
echo all done
