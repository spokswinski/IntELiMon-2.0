#!/bin/bash
# Times production IntELiMon 1.2.1 and the 2.0 pipeline on the same scans, on one machine: one process per scan and version, one
# at a time, the two versions taking turns on each scan. 1.2.1 is the "reference" script of make_fast_production.py (production
# plus set.seed(1) and a timing line) in the locked production library. 2.0 is scripts/IntELiMon_2_0_0.R with its default
# options. Both write their usual outputs; the point cloud files are deleted after each run to save disk space.
#
# Per run: secs and peak_mb are the script's own time for the scan and its process peak working set; wall_secs is the whole
# process, R and package loading included; free_gb is the physical memory free before the run. A failed run keeps its row, and
# running the script again tries it again.
#
# Usage: version_compare_run.sh <ptx_dir> <out_dir> <run_locked.sh> <reference.R> <R library holding IntELiMon 2.0>

ptx_dir=$1; out=$2; locked=$3; reference=$4; lib=$5
here=$(cd "$(dirname "$0")" && pwd -W)
r2="/c/Program Files/R/R-4.6.2/bin/Rscript.exe"
csv="$out/times.csv"
mkdir -p "$out"
[ -f "$csv" ] || echo "scan,version,status,secs,peak_mb,wall_secs,free_gb" > "$csv"

free_gb() { powershell -NoProfile -Command '[math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB, 1)' | tr -d '\r'; }

for ptx in "$ptx_dir"/*.ptx; do
  scan=$(basename "$ptx" .ptx)
  name=${scan:0:21}
  for version in 1.2.1 2.0; do
    grep -q "^$scan,$version,done," "$csv" && continue
    dir="$out/$version/$scan"
    rm -rf "$dir"; mkdir -p "$dir"
    free=$(free_gb)
    start=$(date +%s.%N)
    if [ "$version" = 1.2.1 ]; then
      bash "$locked" "$here/run_production.R" "$(cygpath -m "$reference")" "$(cygpath -m "$ptx")" "$(cygpath -m "$dir")" > "$out/$version/$scan.log" 2>&1
      timing="$dir/timing/$name.csv"
      # columns: scan, secs, peak_mb
      [ -f "$timing" ] && result=$(tail -1 "$timing" | tr -d '\r"' | awk -F, '{print "done," $2 "," $3}') || result="failed,,"
    else
      R_LIBS="$(cygpath -m "$lib")" "$r2" "$here/../scripts/IntELiMon_2_0_0.R" "$(cygpath -m "$ptx")" "$(cygpath -m "$dir")" > "$out/$version/$scan.log" 2>&1
      timing="$dir/run_log.csv"
      # columns: scan, status, secs, peak_mb
      [ -f "$timing" ] && result=$(tail -1 "$timing" | tr -d '\r"' | awk -F, '{print $2 "," $3 "," $4}') || result="failed,,"
    fi
    wall=$(echo "$(date +%s.%N) - $start" | bc 2>/dev/null || awk -v a="$(date +%s.%N)" -v b="$start" 'BEGIN{printf "%.1f", a-b}')
    echo "$scan,$version,$result,$wall,$free" >> "$csv"
    echo "$scan $version $result wall $wall s"
    rm -f "$dir"/las/*.las
    # a failed run is recorded and the rest go on; running the script again retries it
    case $result in done,*) ;; *) echo "ERROR: $scan $version did not finish, see $out/$version/$scan.log" ;; esac
  done
done
echo all done
