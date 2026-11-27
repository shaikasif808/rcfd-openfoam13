#!/bin/bash -l
#SBATCH --job-name=gyroid_rCFD_prep
#SBATCH --constraint=OS9
#SBATCH --nodes=4
#SBATCH --ntasks=128
#SBATCH --ntasks-per-node=32
#SBATCH --mem-per-cpu=10000
#SBATCH --time=06:00:00
#SBATCH --output=log.slurm.rcfd.%j
#
# Job 2 of the gyroid pipe case: rCFD preparation stage. The steady flow of job 1 is frozen and
# the function object rCFDPrep records the database (two frames of 0.01 s) to ./data.
# Needs package r8 of rcfd_foam2 (./Allwmake). Submit it IN THE CASE FOLDER (no --chdir line):
#
#     cd <case folder>;  sbatch job2_rcfd.sbatch
#
#   1. the flow of the last iteration of job 1 is copied to processor*/0 (about 8 GB)
#   2. ./system becomes a copy of system.record
#   3. rcfd_compile prep, then foamRun with rCFDPrep: database in ./data
#
# The job stops if the flow of job 1 did not reach its residual limits. To record the flow as
# it is:   sbatch --export=ALL,UNCONVERGED=1 job2_rcfd.sbatch
#
# The database ./data is never removed by this script. Settings are changed in system.record/
# and rCFD/rCFD_user_prep.h (./system is a copy that every job start renews).
#
# Disk space: flow at time 0 about 8 GB, database about 45 GB (data/topo about 36 GB of text).
UNCONVERGED=${UNCONVERGED:-0}

if [ -z "$RCFD_NO_MODULES" ]; then          # the lines of the of13 function
    conda deactivate 2>/dev/null
    module purge
    module load openmpi/5.0.7
    source "$HOME/OpenFOAM/OpenFOAM-13/etc/bashrc"
fi

stop() { echo "STOP: $*"; exit 1; }

echo "job ${SLURM_JOB_ID:-none} on $(hostname), $(date)"
echo "case $(pwd)"

command -v foamRun > /dev/null      || stop "OpenFOAM-13 is not loaded"
command -v rcfd_compile > /dev/null || stop "rcfd_compile not found: run ./Allwmake in the rcfd_foam2 folder"

pkg=$(grep -m1 '^RCFD_FOAM_HOME=' "$(command -v rcfd_compile)" | cut -d'"' -f2)
grep -q prep_grid_nearest "$pkg/lib/rCFD_prepare.h" 2> /dev/null \
    || stop "the rCFD package in $pkg is older than r8 (a mesh of this size needs r8): unpack rcfd_foam2_r8.tar.gz and run ./Allwmake"

[ -f rCFD/rCFD_user_prep.h ] && [ -f system.record/functions ] && [ -f system.flow/decomposeParDict ] \
    || stop "rCFD/rCFD_user_prep.h, system.record/ or system.flow/ is missing: this is not the case folder (submit with: cd <case folder>; sbatch job2_rcfd.sbatch)"

if [ -f data/rcfd_db.meta.toml ] && grep -q "database complete" log.foamRun.record 2> /dev/null; then
    echo "the database in ./data is complete: nothing to do (for a new recording rename ./data and log.foamRun.record first)"
    du -sh data | sed 's/^/database: /'
    exit 0
fi
[ -e data ] && stop "./data exists but is not complete: look at log.foamRun.record, then rename or remove ./data yourself"

[ -d processor0 ] || stop "no processor0: run job 1 first"
np=$(ls -d processor[0-9]* | wc -l)
[ "$np" = "${SLURM_NTASKS:-$np}" ] || stop "the case has $np processor folders but the job has $SLURM_NTASKS tasks"

# --- 1. the flow of job 1 becomes time 0 ---------------------------------------------------
last=$(ls -d processor0/[1-9]* 2> /dev/null | sed 's|processor0/||' | grep -E '^[0-9]+$' | sort -n | tail -1)

if [ -n "$last" ]; then

    for p in processor[0-9]*; do
        [ -f "$p/$last/phi" ] && [ -f "$p/$last/U" ] || stop "$p/$last is not complete (job 1 was cut while writing?): remove the folders processor*/$last, then the iteration before is used"
    done

    if grep -q "solution converged" log.foamRun.flow* 2> /dev/null; then
        echo "flow: $(grep -h "solution converged" log.foamRun.flow* | tail -1)"
    elif [ "$UNCONVERGED" = 1 ]; then
        echo "WARNING: no 'solution converged' in log.foamRun.flow*: the flow of iteration $last is used as it is (UNCONVERGED=1)"
    else
        stop "no 'solution converged' in log.foamRun.flow*: submit job 1 again, or record the flow of iteration $last as it is with   sbatch --export=ALL,UNCONVERGED=1 job2_rcfd.sbatch"
    fi

    if [ "$(cat rCFD/flow_iteration 2> /dev/null)" != "$last" ]; then
        echo "flow of iteration $last is copied to time 0, $(date)"
        for p in processor[0-9]*; do
            rm -rf "$p/0"; cp -r "$p/$last" "$p/0" || stop "copy in $p failed"; rm -rf "$p/0/uniform"
        done
        echo "$last" > rCFD/flow_iteration
    fi

else
    [ -f rCFD/flow_iteration ] && [ -f processor0/0/phi ] \
        || stop "no flow result in processor0 (job 1 not finished?)"
    echo "time 0 holds the flow of iteration $(cat rCFD/flow_iteration)"
fi

# --- 2. settings of the recording ------------------------------------------------------------
if [ -d system ] && [ ! -f system/rcfd_stage ]; then
    [ -e system.v2406 ] && stop "./system is not a copy made by these job scripts and system.v2406 exists already: rename ./system yourself"
    mv system system.v2406 || stop "could not rename system to system.v2406"
fi
rm -rf system                                   # only ever a copy made by these job scripts
cp -r system.record system && echo record > system/rcfd_stage || stop "could not copy system.record to system"
cp system.flow/decomposeParDict system/
sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $np;/" system/decomposeParDict

# --- 3. recording -----------------------------------------------------------------------------
rcfd_compile prep > log.rcfd_compile 2>&1 || stop "rcfd_compile failed, see log.rcfd_compile"

[ -f log.foamRun.record ] && mv log.foamRun.record log.foamRun.record.$(date +%Y%m%d_%H%M%S)

echo "recording on $np processes, $(date)"
start=$(date +%s)
mpirun -np "$np" foamRun -parallel > log.foamRun.record 2>&1
rc=$?
echo "recording: foamRun exit code $rc after $(( $(date +%s) - start )) s, $(date)"

grep -E "labels in|rCFD prep: origin" log.foamRun.record | head -6 | cut -c1-230
grep -E "frame +[0-9]+/[0-9]+:" log.foamRun.record | cut -c1-230
grep -E "database written|peak resident memory|database complete" log.foamRun.record | cut -c1-230

grep -q "database complete" log.foamRun.record || stop "the database is not complete, see log.foamRun.record"

du -sh data | sed 's/^/database: /'
du -sh . | sed 's/^/disk space of the case: /'
exit 0
