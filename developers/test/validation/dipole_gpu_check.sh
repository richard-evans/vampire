#!/bin/bash
#------------------------------------------------------------------------------
#
#   This file is part of the VAMPIRE open source package under the
#   Free BSD licence (see licence file for details).
#
#------------------------------------------------------------------------------
# Checks the GPU versions of the atomistic dipole solvers (dipole:solver =
# atomistic and atomistic-fft with gpu:acceleration) against the CPU versions in
# the same binary (gpu:acceleration = off); dipole_fft_check.sh checks the CPU
# atomistic-fft solver against the CPU atomistic solver. For each solver:
#
#   - static fields with random spins for a bcc sphere, a Heusler cube (four
#     sites), a spinel cube with kept non-magnetic oxygen, with and without
#     non-magnetic sensors, and a periodic fcc bilayer
#   - 200 LLG-Heun steps of a disc with the field updated every step
#     (magnetisation and magnetostatic energy)
#   - the time of a field update, CPU and GPU, for a film of about 550 000 atoms
#     (atomistic-fft) and 50 000 atoms (atomistic, one step on the CPU)
#
# Usage: dipole_gpu_check.sh <vampire-cuda binary built with FFTW> [dp|sp]
# The tolerances are those of the precision of the build (default dp); TOL,
# TOL_RUN override them. KEEP=1 keeps the runs.
#------------------------------------------------------------------------------
set -eu

exe=$(realpath "$1")
precision=${2:-dp}
if [ "$precision" = dp ]; then tol=${TOL:-1e-10}; tol_run=${TOL_RUN:-1e-8}
else tol=${TOL:-1e-5}; tol_run=${TOL_RUN:-1e-3}; fi
work=$(mktemp -d)
[ "${KEEP:-0}" = 1 ] && echo "results in $work" || trap 'rm -rf "$work"' EXIT

mat(){ # mat <index> <moment muB> <spin direction> [extra material keywords...]
   local i=$1 m=$2 dir=$3; shift 3
   echo "material[$i]:material-name=M$i"
   echo "material[$i]:damping-constant=1.0"
   echo "material[$i]:exchange-matrix[$i]=5.0e-21"
   echo "material[$i]:atomic-spin-moment=$m !muB"
   echo "material[$i]:initial-spin-direction=$dir"
   for keyword in "$@"; do echo "material[$i]:$keyword"; done
}

simulation(){ # simulation <steps> [output field]
   cat << EOF
material:file = m.mat
cells:macro-cell-size = 1.0 !nm
sim:program = time-series
sim:integrator = llg-heun
sim:temperature = 0.0
sim:equilibration-time-steps = 0
sim:total-time-steps = $1
sim:time-steps-increment = 10
sim:time-step = 1.0e-16
sim:integrator-random-seed = 12345
output:time-steps
output:magnetisation
output:magnetostatic-energy
output:precision = 16
EOF
   [ "${2:-}" = field ] && echo "dipole:output-atomistic-dipole-field"
   return 0
}

new_case(){ # new_case <name> <structure input>; m.mat from stdin
   mkdir -p "$work/$1"
   cat > "$work/$1/m.mat"
   echo "$2" > "$work/$1/input.base"
}

run(){ # run <case> <solver> [CPU steps]: CPU run in <case>/<solver>-cpu, GPU run in <case>/<solver>-gpu
   local case=$1 solver=$2 cpu_steps=${3:-}
   for device in cpu gpu; do
      local d="$work/$case/$solver-$device"
      mkdir -p "$d"
      cp "$work/$case/m.mat" "$d/"
      { cat "$work/$case/input.base"; echo "dipole:solver = $solver"
        [ $device = cpu ] && echo "gpu:acceleration = off" || echo "gpu:acceleration = on"
        [ $device = cpu ] && [ -n "$cpu_steps" ] && echo "sim:total-time-steps = $cpu_steps"; } > "$d/input"
      (cd "$d" && "$exe" > stdout 2>&1) || { echo "FAIL $case: vampire stopped ($solver, $device)"; tail -n 5 "$d/stdout"; return 1; }
   done
}

fail=0

static_cases="bcc-sphere heusler-cube spinel-cube sensor-spinel periodic"
new_case bcc-sphere "create:crystal-structure = bcc
create:sphere
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 4.1 !nm
dimensions:system-size-y = 4.1 !nm
dimensions:system-size-z = 4.1 !nm
dimensions:particle-size = 4.0 !nm" < <(echo "material:num-materials=1"; mat 1 2.2 random)
new_case heusler-cube "create:crystal-structure = heusler
dimensions:unit-cell-size = 5.97 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 3.0 !nm" < <(echo "material:num-materials=4"; mat 1 3.0 random "unit-cell-category=1"; mat 2 0.5 random "unit-cell-category=2"; mat 3 1.1 random "unit-cell-category=3"; mat 4 0.15 random "unit-cell-category=4")
new_case spinel-cube "create:crystal-structure = spinel
dimensions:unit-cell-size = 8.4 !A
dimensions:system-size-x = 2.6 !nm
dimensions:system-size-y = 2.6 !nm
dimensions:system-size-z = 2.6 !nm" < <(echo "material:num-materials=3"; mat 1 4.0 random "unit-cell-category=1"; mat 2 5.0 random "unit-cell-category=2"; mat 3 1.0 random "unit-cell-category=3" "non-magnetic=keep")
new_case sensor-spinel "create:crystal-structure = spinel
dimensions:unit-cell-size = 8.4 !A
dimensions:system-size-x = 2.6 !nm
dimensions:system-size-y = 2.6 !nm
dimensions:system-size-z = 2.6 !nm
dipole:non-magnetic-sensors" < <(echo "material:num-materials=3"; mat 1 4.0 random "unit-cell-category=1"; mat 2 5.0 random "unit-cell-category=2"; mat 3 1.0 random "unit-cell-category=3" "non-magnetic=keep")
new_case periodic "create:crystal-structure = fcc
create:periodic-boundaries-x
create:periodic-boundaries-y
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 3.17 !nm
dimensions:system-size-y = 2.81 !nm
dimensions:system-size-z = 2.0 !nm" < <(echo "material:num-materials=2"; mat 1 2.2 "1,0.3,0.2" "minimum-height=0.0" "maximum-height=0.5"; mat 2 0.6 "-0.2,1,0.5" "minimum-height=0.5" "maximum-height=1.0")
for case in $static_cases; do
   simulation 0 field >> "$work/$case/input.base"
   run $case atomistic || fail=1
   run $case atomistic-fft || fail=1
done

new_case llg-disc "create:crystal-structure = sc
create:cylinder
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 10.0 !nm
dimensions:system-size-y = 10.0 !nm
dimensions:system-size-z = 0.86 !nm
dimensions:particle-size = 10.0 !nm" < <(echo "material:num-materials=1"; mat 1 2.2 "1,0,1" "uniaxial-anisotropy-constant=1.0e-23" "uniaxial-anisotropy-direction=0,0,1")
simulation 200 >> "$work/llg-disc/input.base"
run llg-disc atomistic || fail=1
run llg-disc atomistic-fft || fail=1

new_case timing-fft "create:crystal-structure = sc
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 50.0 !nm
dimensions:system-size-y = 50.0 !nm
dimensions:system-size-z = 5.0 !nm" < <(echo "material:num-materials=1"; mat 1 2.2 "1,0,1")
simulation 50 >> "$work/timing-fft/input.base"
run timing-fft atomistic-fft || fail=1

new_case timing-atomistic "create:crystal-structure = sc
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 15.0 !nm
dimensions:system-size-y = 15.0 !nm
dimensions:system-size-z = 5.0 !nm" < <(echo "material:num-materials=1"; mat 1 2.2 "1,0,1")
simulation 20 >> "$work/timing-atomistic/input.base"
run timing-atomistic atomistic 1 || fail=1

python3 - "$work" "$tol" "$tol_run" "$static_cases" << 'EOF' || fail=1
import sys
import numpy as np
work, tol, tol_run, static_cases = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4].split()
fail = False

def report(ok, text):
    global fail
    print(("PASS " if ok else "FAIL ") + text)
    fail = fail or not ok

def output(d):
    return np.loadtxt(d + "/output", comments="#", ndmin=2)

for solver in ("atomistic", "atomistic-fft"):
    for case in static_cases:
        bc = np.loadtxt(f"{work}/{case}/{solver}-cpu/atomistic_dipole_field.txt")
        bg = np.loadtxt(f"{work}/{case}/{solver}-gpu/atomistic_dipole_field.txt")
        diff = np.sqrt(((bg - bc)**2).sum() / (bc**2).sum()) if bc.shape == bg.shape else np.inf
        ec, eg = output(f"{work}/{case}/{solver}-cpu")[0, 5], output(f"{work}/{case}/{solver}-gpu")[0, 5]
        report(diff < tol and abs(eg / ec - 1.0) < tol, f"{solver} {case}: {len(bc)} atoms, relative rms field difference {diff:.2e}, energy {abs(eg / ec - 1.0):.2e}")

    oc, og = output(f"{work}/llg-disc/{solver}-cpu"), output(f"{work}/llg-disc/{solver}-gpu")
    scale = np.maximum(np.abs(oc).max(axis=0), 1e-300)
    worst = (np.abs(og - oc) / scale).max() if oc.shape == og.shape else np.inf
    report(worst < tol_run, f"{solver} llg-disc: {len(oc)} output lines, largest relative difference {worst:.2e}")

for solver, case in (("atomistic-fft", "timing-fft"), ("atomistic", "timing-atomistic")):
    for device in ("cpu", "gpu"):
        d = f"{work}/{case}/{solver}-{device}"
        log = open(f"{d}/log").readlines()
        atoms = [l.split(":")[-1].strip() for l in log if "Number of atoms generated:" in l]
        first = [l.split("update:")[-1].strip() for l in log if "Time required for dipole update" in l]
        average = [l.split("=")[-1].strip() for l in open(f"{d}/stdout") if "dipole field update time" in l]
        print(f"timing {solver} ({device}, {atoms[-1] if atoms else '?'} atoms): first update {first[-1] if first else '?'}"
              + (f", average {average[-1]}" if average else ""))

sys.exit(1 if fail else 0)
EOF

[ $fail = 0 ] && echo "OVERALL PASS" || echo "OVERALL FAIL"
exit $fail
