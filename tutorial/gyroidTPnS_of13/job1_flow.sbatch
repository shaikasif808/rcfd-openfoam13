#!/bin/bash -l
#SBATCH --job-name=gyroid_flow
#SBATCH --constraint=OS9
#SBATCH --nodes=4
#SBATCH --ntasks=128
#SBATCH --ntasks-per-node=32
#SBATCH --mem-per-cpu=10000
#SBATCH --time=2-00:00:00
#SBATCH --signal=B:USR1@1200
#SBATCH --output=log.slurm.flow.%j
#
# Job 1 of the gyroid pipe case (96.6 million cells) in OpenFOAM-13: steady flow on the existing
# mesh. Submit it IN THE CASE FOLDER (there is no --chdir line):
#
#     cd <case folder>;  sbatch job1_flow.sbatch
#
#   1. folders   0 and system of the v2406 case are RENAMED to 0.v2406 and system.v2406 (nothing
#                is deleted); 0 and system become copies of 0.of13 and system.flow.
#                constant/polyMesh is read only.
#   2. decomposePar into 128 (serial, the longest step before the flow: one to two hours)
#   3. checkMesh and potentialFoam (start field) in parallel
#   4. foamRun   steady flow (incompressibleFluid, kOmegaSST), up to iteration 20000 or until
#                the residuals of system.flow/fvSolution are reached
#
# Steps that are done are skipped: submit the job again and the flow continues from the last
# written iteration. 20 minutes before the time limit the flow is written and stopped cleanly.
#
# Settings are changed in system.flow/ (./system is a copy that every job start renews).
#
# No renumberMesh (Allrun.bash of the v2406 case had it): in OpenFOAM-13 it removes the files
# cellProcAddressing of the processor meshes, which the rCFD recording needs, and it did not
# shorten the iterations on the test mesh.
#
# Disk space: about 30 GB on top of the mesh (128 processor meshes about 14 GB, two flow states
# of about 8 GB each, logs).

if [ -z "$RCFD_NO_MODULES" ]; then          # the lines of the of13 function
    conda deactivate 2>/dev/null
    module purge
    module load openmpi/5.0.7
    source "$HOME/OpenFOAM/OpenFOAM-13/etc/bashrc"
fi

stop() { echo "STOP: $*"; exit 1; }

echo "job ${SLURM_JOB_ID:-none} on $(hostname), $(date)"
echo "case $(pwd)"

command -v foamRun > /dev/null       || stop "OpenFOAM-13 is not loaded"
command -v potentialFoam > /dev/null || stop "potentialFoam not found in this OpenFOAM build"

pm=constant/polyMesh
for f in points faces owner neighbour boundary; do
    [ -f $pm/$f ] || stop "$pm/$f is missing: this is not the case folder (submit with: cd <case folder>; sbatch job1_flow.sbatch)"
done
[ -f 0.of13/U ] && [ -f system.flow/controlDict ] && [ -f constant/momentumTransport ] && [ -f constant/physicalProperties ] \
    || stop "0.of13/, system.flow/, constant/momentumTransport or constant/physicalProperties is missing"

for patch in inletPipe outletPipe latticeStructure; do
    grep -q "^ *$patch\$" $pm/boundary || stop "patch $patch is not in $pm/boundary"
done

n_cells=$(grep -m1 -o "nCells: *[0-9]*" $pm/owner | grep -o "[0-9]*$")
echo "mesh: ${n_cells:-?} cells"

# --- 1. folders -------------------------------------------------------------------------
if [ -d system ] && [ ! -f system/rcfd_stage ]; then
    [ -e system.v2406 ] && stop "./system is not a copy made by these job scripts and system.v2406 exists already: rename ./system yourself"
    mv system system.v2406 || stop "could not rename system to system.v2406"
    echo "system of the v2406 case renamed to system.v2406"
fi
rm -rf system                                   # only ever a copy made by these job scripts
cp -r system.flow system && echo flow > system/rcfd_stage || stop "could not copy system.flow to system"

if [ -d 0 ] && ! cmp -s 0/U 0.of13/U; then
    [ -e 0.v2406 ] && stop "0/U differs from 0.of13/U and 0.v2406 exists already: rename ./0 yourself"
    mv 0 0.v2406 || stop "could not rename 0 to 0.v2406"
    echo "0 of the v2406 case renamed to 0.v2406"
fi
[ -d 0 ] || cp -r 0.of13 0 || stop "could not copy 0.of13 to 0"

# --- 2. decomposition ---------------------------------------------------------------------
if [ ! -f "$FOAM_LIBBIN/libscotchDecomp.so" ] && grep -q "method *scotch" system/decomposeParDict; then
    echo "no scotch library in this build: hierarchical decomposition"
    cp system.flow/decomposeParDict.hierarchical system/decomposeParDict
fi

np=$(foamDictionary -entry numberOfSubdomains -value system/decomposeParDict)
[ "$np" = "${SLURM_NTASKS:-$np}" ] || stop "numberOfSubdomains is $np but the job has $SLURM_NTASKS tasks"

if [ ! -d processor0 ]; then
    echo "decomposePar into $np, $(date)"
    start=$(date +%s)
    decomposePar > log.decomposePar 2>&1 || stop "decomposePar failed, see log.decomposePar"
    echo "decomposePar: $(( $(date +%s) - start )) s"
    grep -E "Max number of cells|Number of processor faces" log.decomposePar | sed 's/^ */    /'
fi
n_proc=$(ls -d processor[0-9]* 2> /dev/null | wc -l)
[ "$n_proc" = "$np" ] || stop "$n_proc processor folders, but $np processes: an earlier decomposition? Rename or remove processor* yourself"
[ -f processor0/constant/polyMesh/cellProcAddressing ] \
    || stop "no processor0/constant/polyMesh/cellProcAddressing (renumberMesh run on the processor meshes?): the rCFD recording needs it. Rename or remove processor* and submit again"

# last written iteration (empty before the first start)
last=$(ls -d processor0/[1-9]* 2> /dev/null | sed 's|processor0/||' | grep -E '^[0-9]+$' | sort -n | tail -1)
first=1; [ -n "$last" ] && first=0

if [ $first = 0 ]; then
    for p in processor[0-9]*; do
        [ -f "$p/$last/phi" ] && [ -f "$p/$last/U" ] || stop "$p/$last is not complete (a job cut while writing?): remove the folders processor*/$last, then the run continues from the iteration before"
    done
    echo "the flow continues from iteration $last"

    # A run that starts after the switch to second order must start with fvSchemes_2: the function
    # fileUpdate1 copies the file only after the solver has read system/fvSchemes, and a copy
    # within the same second is not read again.
    sw=$(sed -n 's/^ *(\([0-9][0-9]*\) *"$FOAM_CASE\/system\/fvSchemes_2").*/\1/p' system/controlDict)
    [ -n "$sw" ] || stop "no line   (<iteration> \"\$FOAM_CASE/system/fvSchemes_2\")   in system.flow/controlDict"
    if [ "$last" -ge "$sw" ]; then cp system/fvSchemes_2 system/fvSchemes; echo "    second-order schemes (fvSchemes_2)"; fi

    old=$(ls -d processor0/[1-9]* | sed 's|processor0/||' | grep -E '^[0-9]+$' | sort -n | head -n -1 | tr '\n' ' ')
    [ -n "$old" ] && echo "    older flow states, not needed for the restart (about 8 GB each): processor*/{$(echo $old | tr ' ' ',')}"
fi

if [ ! -f log.checkMesh ]; then
    mpirun -np "$np" checkMesh -parallel > log.checkMesh 2>&1
fi
grep -q "Mesh stats" log.checkMesh || echo "checkMesh did not run, see log.checkMesh (the flow starts anyway)"
grep -E "^ *cells:|Max aspect ratio|Min volume|Mesh non-orthogonality|Max skewness|Mesh OK|Failed [0-9]* mesh" log.checkMesh | sed 's/^ */    /'

# start field: potential flow, as in Allrun.bash of the v2406 case. Without it the uniform start
# velocity and the turbulence start values (k/omega = 3200 times the viscosity of water) make
# the first iterations diverge.
if [ $first = 1 ] && [ ! -f log.potentialFoam ]; then
    mpirun -np "$np" potentialFoam -parallel > log.potentialFoam 2>&1 || stop "potentialFoam failed, see log.potentialFoam"
    grep -E "Continuity error|Interpolated velocity error" log.potentialFoam | tail -2 | sed 's/^ */    /'
fi

# --- 3. steady flow --------------------------------------------------------------------------
log=log.foamRun.flow
[ -f $log ] && log=log.foamRun.flow.$(date +%Y%m%d_%H%M%S)

# shortly before the time limit SLURM sends USR1 to this script: the flow is written and stopped
trap 'echo "time limit near ($(date)): the flow is written and stopped"; sed -i "s/^stopAt .*/stopAt          writeNow;/" system/controlDict' USR1

echo "foamRun on $np processes, log $log, $(date)"
mpirun -np "$np" foamRun -parallel > "$log" 2>&1 &
pid=$!
while :; do wait $pid; rc=$?; kill -0 $pid 2> /dev/null || break; done

echo "foamRun exit code $rc, $(date)"
grep "^Time = " "$log" | tail -1
grep "Solving for Uz" "$log" | tail -1
grep "Solving for p"  "$log" | tail -1
grep "ExecutionTime" "$log" | tail -1
grep -E "solution converged" "$log" || echo "not converged yet: submit the job again, it continues from the last written iteration"
f=$(ls -t postProcessing/patchAverage*/*/surfaceFieldValue.dat 2> /dev/null | head -1)
[ -n "$f" ] && { echo "mean p/rho at the inlet patch [m2/s2], last five iterations:"; tail -5 "$f"; }
for s in pressureInletStructure pressureOutletStructure; do
    f=$(ls -t postProcessing/$s/*/surfaceFieldValue.dat 2> /dev/null | head -1)
    [ -n "$f" ] && { echo "mean p/rho on the plane of $s [m2/s2]:"; tail -1 "$f"; }
done
f=$(ls -t postProcessing/cellMaxMag*/*/volFieldValue.dat 2> /dev/null | head -1)
[ -n "$f" ] && { echo "largest velocity [m/s], last iteration:"; tail -1 "$f"; }
du -sh . | sed 's/^/disk space of the case: /'

exit $rc
