#!/bin/bash
#------------------------------------------------------------------------------
#
#   This file is part of the VAMPIRE open source package under the
#   Free BSD licence (see licence file for details).
#
#------------------------------------------------------------------------------
# Checks the atomistic FFT dipole solver (dipole:solver = atomistic-fft), which
# must give the field of the direct atomistic sum to round-off:
#
#   - static fields with random spins for bcc and fcc spheres, an hcp film,
#     a Heusler and a spinel cube (with kept non-magnetic oxygen), a random fcc
#     alloy and an fcc bilayer with different moments: relative rms field
#     difference of the magnetic atoms and relative energy difference from the
#     atomistic solver below TOL (default 1e-10)
#   - dynamics (LLG, T = 0, 200 steps) and Monte Carlo (T = 300 K, 50 steps)
#     with the field updated every step: every output column agrees with the
#     atomistic solver to TOL_RUN (default 1e-9)
#   - periodic boundaries along x and y (fcc bilayer, 9 x 8 cells, so some
#     displacements are exactly half the system size): field against a direct
#     nearest-image sum (images at half the system size weighted 1/2) below TOL
#   - dipole:non-magnetic-sensors: the field at kept non-magnetic atoms (which
#     never contribute) for an sc cylinder in a non-magnetic fill (sensors on
#     the magnetic site, surrounding the sample), the spinel oxygen sites
#     (sites holding only sensors) and an fcc alloy with a non-magnetic dopant:
#     relative rms difference of every atom's field from the atomistic solver
#     below TOL. A uniformly magnetised particle in a sensor fill (sensor-cells)
#     also runs the tensor and hierarchical solvers, whose sensors take mu_0 H
#     of their macro-cell: every sensor must get a
#     field, the sensors in cells at least one cell away from the magnetic
#     cells must be within TOL_CELL (default 0.2; measured 0.136) relative rms of the cell
#     averages of the atomistic field, and hierarchical must equal tensor
#     within 1e-6
#   - a film one unit cell thick along z: serially a static case as above; the
#     parallel solver (FFTW-MPI cannot plan a grid of length 1 along z) must
#     refuse it with an error
#   - a unit cell file with two atoms at the same position must be refused
#
#    developers/test/validation/dipole_fft_check.sh [vampire binary] [MPI ranks]
#
# The binary must be built with FFTW 3 and defaults to ./vampire-serial; with a
# rank count the runs use mpirun -np <ranks>. Results go to a temporary
# directory, which is removed unless KEEP=1.
#------------------------------------------------------------------------------
set -eu

exe=$(realpath "${1:-./vampire-serial}")
ranks=${2:-}
tol=${TOL:-1e-10}
tol_run=${TOL_RUN:-1e-9}
tol_cell=${TOL_CELL:-0.2}
work=$(mktemp -d)
[ "${KEEP:-0}" = 1 ] && echo "results in $work" || trap 'rm -rf "$work"' EXIT

launch(){ # run vampire in the current directory
   if [ -n "$ranks" ]; then mpirun -np "$ranks" "$exe" > stdout 2>&1; else "$exe" > stdout 2>&1; fi
}

mat(){ # mat <index> <moment muB> <spin direction> [extra material keywords...]
   local i=$1 m=$2 dir=$3; shift 3
   echo "material[$i]:material-name=M$i"
   echo "material[$i]:damping-constant=0.1"
   echo "material[$i]:exchange-matrix[$i]=5.0e-21"
   echo "material[$i]:atomic-spin-moment=$m !muB"
   echo "material[$i]:initial-spin-direction=$dir"
   for keyword in "$@"; do echo "material[$i]:$keyword"; done
}

simulation(){ # simulation <integrator> <temperature> <steps>
   cat << EOF
material:file = m.mat
cells:macro-cell-size = 1.0 !nm
dipole:output-atomistic-dipole-field
sim:program = time-series
sim:integrator = $1
sim:temperature = $2
sim:equilibration-time-steps = 0
sim:total-time-steps = $3
sim:time-steps-increment = 10
sim:time-step = 1.0e-16
sim:integrator-random-seed = 12345
output:time-steps
output:magnetisation
output:magnetostatic-energy
output:precision = 16
EOF
}

run(){ # run <case> <solvers...>: input.base and m.mat from <case>, one run per solver in <case>/<solver>
   local case=$1; shift
   for solver in "$@"; do
      mkdir -p "$work/$case/$solver"
      cp "$work/$case/"*.mat "$work/$case/$solver/"
      cp "$work/$case/"*.ucf "$work/$case/$solver/" 2> /dev/null || true
      { cat "$work/$case/input.base"; echo "dipole:solver = $solver"; } > "$work/$case/$solver/input"
      (cd "$work/$case/$solver" && launch) || { echo "FAIL $case: vampire stopped ($solver)"; tail -n 5 "$work/$case/$solver/stdout"; return 1; }
   done
}

new_case(){ # new_case <name> <structure input>; m.mat from stdin
   mkdir -p "$work/$1"
   cat > "$work/$1/m.mat"
   echo "$2" > "$work/$1/input.base"
}

fail=0

#------------------------------------------------------------------------------
# Static fields with random spins
#------------------------------------------------------------------------------
static_cases="bcc-sphere fcc-sphere hcp-film heusler-cube spinel-cube fcc-alloy fcc-bilayer"
new_case bcc-sphere "create:crystal-structure = bcc
create:sphere
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 4.1 !nm
dimensions:system-size-y = 4.1 !nm
dimensions:system-size-z = 4.1 !nm
dimensions:particle-size = 4.0 !nm" < <(echo "material:num-materials=1"; mat 1 2.2 random)
new_case fcc-sphere "create:crystal-structure = fcc
create:sphere
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 4.1 !nm
dimensions:system-size-y = 4.1 !nm
dimensions:system-size-z = 4.1 !nm
dimensions:particle-size = 4.0 !nm" < <(echo "material:num-materials=1"; mat 1 0.6 random)
new_case hcp-film "create:crystal-structure = hcp
dimensions:unit-cell-size = 2.507 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 1.0 !nm" < <(echo "material:num-materials=1"; mat 1 1.72 random)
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
new_case fcc-alloy "create:crystal-structure = fcc
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 2.0 !nm" < <(echo "material:num-materials=2"; mat 1 2.2 random "host-alloy" "alloy-fraction[2]=0.3"; mat 2 0.6 random)
new_case fcc-bilayer "create:crystal-structure = fcc
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 2.0 !nm" < <(echo "material:num-materials=2"; mat 1 2.2 random "minimum-height=0.0" "maximum-height=0.5"; mat 2 0.6 random "minimum-height=0.5" "maximum-height=1.0")

#------------------------------------------------------------------------------
# Field at kept non-magnetic atoms (sensors)
#------------------------------------------------------------------------------
sensor_cases="sensor-fill sensor-spinel sensor-alloy"
new_case sensor-fill "create:crystal-structure = sc
create:cylinder
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 6.0 !nm
dimensions:system-size-y = 6.0 !nm
dimensions:system-size-z = 1.5 !nm
dimensions:particle-size = 4.0 !nm
dipole:non-magnetic-sensors" < <(echo "material:num-materials=2"; mat 1 2.2 random; mat 2 1.0 "0,0,1" "non-magnetic=keep" "fill-space")
new_case sensor-spinel "create:crystal-structure = spinel
dimensions:unit-cell-size = 8.4 !A
dimensions:system-size-x = 2.6 !nm
dimensions:system-size-y = 2.6 !nm
dimensions:system-size-z = 2.6 !nm
dipole:non-magnetic-sensors" < <(echo "material:num-materials=3"; mat 1 4.0 random "unit-cell-category=1"; mat 2 5.0 random "unit-cell-category=2"; mat 3 1.0 random "unit-cell-category=3" "non-magnetic=keep")
new_case sensor-alloy "create:crystal-structure = fcc
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 2.0 !nm
dipole:non-magnetic-sensors" < <(echo "material:num-materials=2"; mat 1 2.2 random "host-alloy" "alloy-fraction[2]=0.3"; mat 2 1.0 random "non-magnetic=keep")

# a film one unit cell thick along z: a static case serially, refused by the parallel solver (below)
thin_film="create:crystal-structure = sc
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 0.2 !nm"
if [ -z "$ranks" ]; then
   static_cases="$static_cases one-cell-film"
   new_case one-cell-film "$thin_film" < <(echo "material:num-materials=1"; mat 1 2.2 random)
fi

for case in $static_cases $sensor_cases; do
   simulation llg-heun 0.0 0 >> "$work/$case/input.base"
   run "$case" atomistic atomistic-fft || fail=1
done

# macro-cell solvers with sensors: a uniformly magnetised (tilted) particle, as the cell solvers treat each
# cell as a point dipole (random spins leave cells with small net moments whose field is mostly higher multipoles)
new_case sensor-cells "create:crystal-structure = sc
create:cylinder
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 6.0 !nm
dimensions:system-size-y = 6.0 !nm
dimensions:system-size-z = 1.5 !nm
dimensions:particle-size = 4.0 !nm
dipole:non-magnetic-sensors" < <(echo "material:num-materials=2"; mat 1 2.2 "1,1,2"; mat 2 1.0 "0,0,1" "non-magnetic=keep" "fill-space")
simulation llg-heun 0.0 0 >> "$work/sensor-cells/input.base"
run sensor-cells atomistic tensor hierarchical || fail=1

#------------------------------------------------------------------------------
# Dynamics and Monte Carlo with the field updated every step
#------------------------------------------------------------------------------
new_case llg-disc "create:crystal-structure = sc
create:cylinder
dimensions:unit-cell-size = 2.87 !A
dimensions:system-size-x = 10.0 !nm
dimensions:system-size-y = 10.0 !nm
dimensions:system-size-z = 0.86 !nm
dimensions:particle-size = 10.0 !nm" < <(echo "material:num-materials=1"; mat 1 2.2 "1,0,1" "uniaxial-anisotropy-constant=1.0e-23" "uniaxial-anisotropy-direction=0,0,1")
simulation llg-heun 0.0 200 >> "$work/llg-disc/input.base"
run llg-disc atomistic atomistic-fft || fail=1

new_case mc-alloy "create:crystal-structure = fcc
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 2.0 !nm" < <(echo "material:num-materials=2"; mat 1 2.2 random "host-alloy" "alloy-fraction[2]=0.3"; mat 2 0.6 random)
simulation monte-carlo 300.0 50 >> "$work/mc-alloy/input.base"
run mc-alloy atomistic atomistic-fft || fail=1

#------------------------------------------------------------------------------
# Periodic boundaries along x and y
#------------------------------------------------------------------------------
new_case periodic "create:crystal-structure = fcc
create:periodic-boundaries-x
create:periodic-boundaries-y
dimensions:unit-cell-size = 3.524 !A
dimensions:system-size-x = 3.17 !nm
dimensions:system-size-y = 2.81 !nm
dimensions:system-size-z = 2.0 !nm" < <(echo "material:num-materials=2"; mat 1 2.2 "1,0.3,0.2" "minimum-height=0.0" "maximum-height=0.5"; mat 2 0.6 "-0.2,1,0.5" "minimum-height=0.5" "maximum-height=1.0")
simulation llg-heun 0.0 0 >> "$work/periodic/input.base"
run periodic atomistic-fft || fail=1

#------------------------------------------------------------------------------
# Compare
#------------------------------------------------------------------------------
python3 - "$work" "$tol" "$tol_run" "$static_cases" "$sensor_cases" "$tol_cell" << 'EOF' || fail=1
import sys
import numpy as np
work, tol, tol_run = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
static_cases, sensor_cases, tol_cell = sys.argv[4].split(), sys.argv[5].split(), float(sys.argv[6])
fail = False

def output(d):
    return np.loadtxt(d + "/output", comments="#", ndmin=2)

def fields(d):
    # positions (centred), moments (zero for non-magnetic atoms) and fields of every atom
    p = np.loadtxt(d + "/atomistic_dipole_positions.txt")
    b = np.loadtxt(d + "/atomistic_dipole_field.txt")
    return p[:, :3], p[:, 3], b

def report(ok, text):
    global fail
    print(("PASS " if ok else "FAIL ") + text)
    fail = fail or not ok

for case in static_cases + sensor_cases:
    ra, ma, ba = fields(f"{work}/{case}/atomistic")
    rf, mf, bf = fields(f"{work}/{case}/atomistic-fft")
    # without sensors only the magnetic atoms have a field; with sensors every atom
    sensors = case in sensor_cases
    use = np.ones(len(ma), bool) if sensors else ma != 0.0
    same_atoms = len(ra) == len(rf) and np.abs(ra - rf).max() < 1e-9
    field = np.sqrt(((bf - ba)[use]**2).sum() / (ba[use]**2).sum()) if same_atoms else np.inf
    ea, ef = output(f"{work}/{case}/atomistic")[0, 5], output(f"{work}/{case}/atomistic-fft")[0, 5]
    energy = abs(ef / ea - 1.0)
    atoms = f"{(ma != 0).sum()} magnetic and {(ma == 0).sum()} sensor atoms" if sensors else f"{use.sum()} magnetic atoms"
    report(field < tol and energy < tol, f"{case}: {atoms}, relative rms field difference {field:.2e}, energy {energy:.2e}")

# macro-cell solvers with sensors: the fill starts at the origin, so the 1 nm cells start at the lowest position
ra, ma, ba = fields(f"{work}/sensor-cells/atomistic")
sensor = ma == 0.0
cell = np.floor((ra - ra.min(axis=0)) / 10.0 + 1e-9).astype(int)
key = (cell[:, 0] * 1000 + cell[:, 1]) * 1000 + cell[:, 2]
magnetic_cells = np.unique(cell[~sensor], axis=0)
away = np.array([np.abs(magnetic_cells - c).max(axis=1).min() for c in cell])  # cells to the nearest magnetic cell
average = np.zeros_like(ba)
for k in np.unique(key[sensor]):
    m = (key == k) & sensor
    average[m] = ba[m].mean(axis=0)
use = sensor & (away >= 1)
cell_fields = {}
for solver in ("tensor", "hierarchical"):
    r, m, b = fields(f"{work}/sensor-cells/{solver}")
    order = np.lexsort(np.round(r, 3).T[::-1]); reference = np.lexsort(np.round(ra, 3).T[::-1])
    b_sorted = np.empty_like(b); b_sorted[reference] = b[order]   # same atom order as the atomistic run
    cell_fields[solver] = b_sorted
    zero = int((np.abs(b_sorted[sensor]).sum(axis=1) == 0.0).sum())
    diff = np.sqrt(((b_sorted - average)[use]**2).sum() / (average[use]**2).sum())
    report(zero == 0 and diff < tol_cell, f"sensor-cells {solver}: {sensor.sum()} sensors, {zero} without a field; "
           f"{use.sum()} at least one cell from the magnet, relative rms difference from the atomistic cell averages {diff:.3f}")
diff = np.sqrt(((cell_fields["hierarchical"] - cell_fields["tensor"])**2).sum() / (cell_fields["tensor"]**2).sum())
report(diff < 1e-6, f"sensor-cells: hierarchical against tensor, relative rms difference {diff:.2e}")

for case in ("llg-disc", "mc-alloy"):
    oa, of = output(f"{work}/{case}/atomistic"), output(f"{work}/{case}/atomistic-fft")
    scale = np.maximum(np.abs(oa).max(axis=0), 1e-300)
    worst = (np.abs(of - oa) / scale).max() if oa.shape == of.shape else np.inf
    report(worst < tol_run and np.abs(oa[:, 4] - 1.0).max() < 1.0, f"{case}: {len(oa)} output lines, largest relative difference {worst:.2e}")

# periodic: nearest-image direct sum; atomic volume a^3/4 for fcc
d = f"{work}/periodic/atomistic-fft"
r, mu, b = fields(d)
a = 3.524
L = np.array([9 * a, 8 * a, 0.0]); periodic = [True, True, False]
directions = {2.2: np.array([1, 0.3, 0.2]), 0.6: np.array([-0.2, 1, 0.5])}
m = np.array([mu_i * directions[mu_i] / np.linalg.norm(directions[mu_i]) for mu_i in mu])
prefactor = 1.0e-7 * 9.2740100783e-24 / 1.0e-30  # mu0 muB / (4 pi A^3), as constants::dipole_prefactor
volume = a**3 / 4.0
reference = np.zeros_like(b)
for i in range(len(r)):
    dr = r[i] - r
    tie = np.zeros(dr.shape, bool)
    for k in range(3):
        if periodic[k]:
            dr[:, k] -= L[k] * np.floor(dr[:, k] / L[k] + 0.5)
            tie[:, k] = np.abs(np.abs(dr[:, k]) - 0.5 * L[k]) < 1e-9 * L[k]
    total = np.zeros(3)
    for signs in np.array(np.meshgrid([1, -1], [1, -1], [1, -1])).T.reshape(-1, 3):
        v = np.where(tie, signs * 0.5 * L, dr)
        # tied directions take both images with weight 1/2, the others one image (sign +1)
        w = np.prod(np.where(tie, 0.5, (signs == 1).astype(float)), axis=1)
        rsq = (v * v).sum(1)
        use = (rsq > 1e-12) & (w > 0)
        rsq = np.where(use, rsq, 1.0)
        f = (3.0 * v * (v * m).sum(1)[:, None] - m * rsq[:, None]) / rsq[:, None]**2.5
        total += ((w * use)[:, None] * f).sum(0)
    reference[i] = prefactor * total + prefactor * 8.0 * np.pi / 3.0 * m[i] / volume
diff = np.sqrt(((b - reference)**2).sum() / (reference**2).sum())
report(diff < tol, f"periodic: {len(r)} atoms, relative rms difference from the direct nearest-image sum {diff:.2e}")

sys.exit(1 if fail else 0)
EOF

#------------------------------------------------------------------------------
# Two atoms at the same position must be refused
#------------------------------------------------------------------------------
mkdir -p "$work/duplicate"
cat > "$work/duplicate/cell.ucf" << 'EOF'
# Unit cell size:
3.0	3.0	3.0
# Unit cell vectors:
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0
# Atoms num, id cx cy cz mat lc hc
2
0	0.0	0.0	0.0	0	0	0
1	0.0	0.0	0.0	0	0	0
# Interactions n exctype, id i j dx dy dz J..
2	isotropic
0	0	0	1	0	0	1e-21
1	0	0	-1	0	0	1e-21
EOF
{ echo "material:num-materials=1"; mat 1 1.0 "0,0,1"; } > "$work/duplicate/m.mat"
cat > "$work/duplicate/input" << 'EOF'
material:unit-cell-file = cell.ucf
dimensions:system-size-x = 3.0 !nm
dimensions:system-size-y = 3.0 !nm
dimensions:system-size-z = 3.0 !nm
material:file = m.mat
cells:macro-cell-size = 1.0 !nm
dipole:solver = atomistic-fft
sim:program = time-series
sim:integrator = llg-heun
sim:total-time-steps = 0
EOF
if (cd "$work/duplicate" && launch); then
   echo "FAIL duplicate: two atoms on one lattice site were not refused"; fail=1
elif grep -q "two atoms on the same lattice site" "$work/duplicate/log"; then
   echo "PASS duplicate: two atoms on one lattice site refused"
else
   echo "FAIL duplicate: vampire stopped without the expected message"; tail -n 5 "$work/duplicate/stdout"; fail=1
fi

#------------------------------------------------------------------------------
# The parallel solver must refuse a film one unit cell thick along z
#------------------------------------------------------------------------------
if [ -n "$ranks" ]; then
   new_case one-cell-film "$thin_film" < <(echo "material:num-materials=1"; mat 1 2.2 random)
   { cat "$work/one-cell-film/input.base"; simulation llg-heun 0.0 0; echo "dipole:solver = atomistic-fft"; } > "$work/one-cell-film/input"
   if (cd "$work/one-cell-film" && launch); then
      echo "FAIL one-cell-film: the parallel solver did not refuse a film one unit cell thick"; fail=1
   elif grep -q "one unit cell thick along z" "$work/one-cell-film/log"; then
      echo "PASS one-cell-film: refused by the parallel solver"
   else
      echo "FAIL one-cell-film: vampire stopped without the expected message"; tail -n 5 "$work/one-cell-film/stdout"; fail=1
   fi
fi

[ $fail = 0 ] && echo "OVERALL PASS" || echo "OVERALL FAIL"
exit $fail
