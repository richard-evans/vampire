#!/bin/bash
#------------------------------------------------------------------------------
#
#   This file is part of the VAMPIRE open source package under the
#   Free BSD licence (see licence file for details).
#
#   (c) R F L Evans 2026. All rights reserved.
#
#------------------------------------------------------------------------------
#
#   Times the CPU (serial) benchmark cases and reports the cost per atom per
#   time step, for tracking performance work on the integrators:
#
#      thermal-perf   LLG Heun, ~168k atoms, 300 K
#      mc-perf        Monte Carlo, the same system
#
#   Each case runs REPS times in a copy of its case folder; the median of the
#   "Simulation run time" (equilibration + run, excludes setup) is divided by
#   atoms x (equilibration + total time steps).
#
#   Usage (from anywhere):
#      developers/tools/perf_bench.sh [options] [case ...]
#
#   Options:
#      -n REPS    runs per case (default 3)
#      -s STEPS   override: total-time-steps = STEPS, no equilibration
#      -x EXE     time this executable instead of building one
#      -t TARGET  make target to build (default serial-llvm on macOS,
#                 serial on Linux); the build uses the makefile's flags
#      -p         also profile the first run of each case (macOS: sample,
#                 Linux: perf record, if installed)
#      -o DIR     results folder (default developers/test/validation/results/
#                 perf-<commit>-<host>-<date>)
#
#   PERF_REF names the version in an exported copy without git.
#
#   Results: summary.txt (also printed) plus the stdout, log and output of
#   every run. Run alone on an otherwise idle machine.
#
#------------------------------------------------------------------------------
set -u
cd "$(dirname "$0")/../.."
root=$(pwd)

reps=3; steps=""; exe=""; profile=0; out=""
case $(uname -s) in Darwin) target=serial-llvm;; *) target=serial;; esac

while getopts "n:s:x:t:po:h" opt; do
   case $opt in
      n) reps=$OPTARG;;
      s) steps=$OPTARG;;
      x) exe=$OPTARG;;
      t) target=$OPTARG;;
      p) profile=1;;
      o) out=$OPTARG;;
      *) sed -n '/^#   Usage/,/^#   Results/p' "$0" | sed 's/^#//'; exit 1;;
   esac
done
shift $((OPTIND-1))
cases=("$@"); [ ${#cases[@]} -eq 0 ] && cases=(thermal-perf mc-perf)

if git rev-parse --git-dir > /dev/null 2>&1; then
   sha=$(git rev-parse --short HEAD)
   dirty=$(git diff --quiet HEAD -- src hdr makefile 2>/dev/null || echo "+dirty")
   branch=$(git rev-parse --abbrev-ref HEAD)
else
   sha=${PERF_REF:-unknown}; dirty=""; branch="no git"   # e.g. an exported copy: set PERF_REF
fi
host=$(hostname -s)
[ -z "$out" ] && out=developers/test/validation/results/perf-$sha$dirty-$host-$(date +%Y%m%d-%H%M)
mkdir -p "$out" || exit 1
out=$(cd "$out" && pwd)

#------------------------------------------------------------------------------
# build (unless an executable is given)
#------------------------------------------------------------------------------
if [ -z "$exe" ]; then
   jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)
   echo "Building $target ($jobs jobs), log in $out/build.log"
   make $target -j "$jobs" > "$out/build.log" 2>&1 || { echo "Build failed: see $out/build.log"; exit 1; }
   exe=$root/vampire-serial
fi
case $exe in /*) ;; *) exe=$root/$exe;; esac
[ -x "$exe" ] || { echo "No executable $exe"; exit 1; }

#------------------------------------------------------------------------------
# machine description
#------------------------------------------------------------------------------
if [ "$(uname -s)" = Darwin ]; then
   cpu=$(sysctl -n machdep.cpu.brand_string)
else
   cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')
fi

summary=$out/summary.txt
{
   echo "# vampire CPU benchmark"
   echo "# commit   $sha$dirty ($branch)"
   echo "# host     $host, $cpu"
   echo "# exe      $exe (target $target)"
   echo "# date     $(date '+%Y-%m-%d %H:%M')"
   echo "# reps     $reps${steps:+, steps overridden to $steps}"
   printf "# %-14s %10s %8s %12s %12s %12s\n" case atoms steps "median [s]" "min [s]" "ns/atom-step"
} > "$summary"

median(){ sort -g | awk '{a[NR]=$1} END{ if(NR%2) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2 }'; }

#------------------------------------------------------------------------------
# run the cases
#------------------------------------------------------------------------------
for c in "${cases[@]}"; do
   src=$root/developers/test/validation/cases/$c
   [ -f "$src/input" ] || { echo "Unknown case $c"; continue; }
   times=()
   for r in $(seq 1 "$reps"); do
      d=$out/$c/run$r
      mkdir -p "$d" && cp "$src"/* "$d"/ && rm -f "$d/case.json"
      if [ -n "$steps" ]; then
         sed -i.bak -e "s/^sim:total-time-steps *=.*/sim:total-time-steps=$steps/" \
                    -e "s/^sim:equilibration-time-steps *=.*/sim:equilibration-time-steps=0/" "$d/input" && rm -f "$d/input.bak"
      fi
      echo "Running $c ($r/$reps)"
      ( cd "$d" && "$exe" > stdout 2>&1 ) &
      pid=$!
      if [ $profile -eq 1 ] && [ "$r" -eq 1 ]; then
         sleep 5   # skip setup
         if [ "$(uname -s)" = Darwin ]; then
            vpid=$(pgrep -P $pid | head -1); vpid=${vpid:-$pid}
            [ -n "$vpid" ] && sample "$vpid" 20 1 -file "$out/$c/profile.txt" > /dev/null 2>&1
         elif command -v perf > /dev/null; then
            vpid=$(pgrep -P $pid | head -1); vpid=${vpid:-$pid}
            [ -n "$vpid" ] && perf record -g -o "$out/$c/perf.data" -p "$vpid" -- sleep 20 > /dev/null 2>&1
         fi
      fi
      wait $pid || echo "  $c run $r exited with an error: see $d/stdout"
      t=$(awk '/^Simulation run time/{print $NF}' "$d/stdout")
      [ -n "$t" ] && times+=("$t") && echo "  simulation run time $t s"
   done
   [ ${#times[@]} -eq 0 ] && { printf "  %-14s no timings\n" "$c" >> "$summary"; continue; }
   d=$out/$c/run1
   atoms=$(awk -F': ' '/^Number of atoms generated:/{print $2; exit}' "$d/stdout")
   eq=$(awk -F= '/^sim:equilibration-time-steps/{print $2+0}' "$d/input"); eq=${eq:-0}
   tot=$(awk -F= '/^sim:total-time-steps/{print $2+0}' "$d/input")
   nsteps=$((eq+tot))
   med=$(printf "%s\n" "${times[@]}" | median)
   min=$(printf "%s\n" "${times[@]}" | sort -g | head -1)
   ns=$(awk -v t="$med" -v n="$atoms" -v s="$nsteps" 'BEGIN{printf "%.1f", t*1e9/(n*s)}')
   printf "  %-14s %10s %8s %12s %12s %12s\n" "$c" "$atoms" "$nsteps" "$med" "$min" "$ns" >> "$summary"
done

echo
cat "$summary"
echo "Results in $out"
