#!/bin/bash
# Submit from the parent of the job directory, as with slurm_sbatch_vasp.sh:
# sbatch -J jobdir -p X3 -N 1 -n 20 --export=ALL "$SB/pypbs/slurm_siesta.sh" [RUN.fdf]
# RUN.fdf and its included files/pseudopotentials normally live in jobdir/.
# The older jobdir/input/ -> jobdir/OUT/ layout is also accepted.
# Keep the combined SIESTA output in jobdir/jobdir.out after the run ends.
# The parent-directory output can then be removed independently.

set -eo pipefail

: "${SLURM_SUBMIT_DIR:?Submit this script with sbatch}"
: "${SLURM_JOB_NAME:?Missing Slurm job name (-J jobdir)}"
: "${SLURM_NTASKS:?Missing Slurm task count (-n)}"
: "${SLURM_JOB_ID:?Missing Slurm job ID}"

pdir=$SLURM_SUBMIT_DIR
jobname=$SLURM_JOB_NAME
wdir=$pdir/$jobname
partname=${SLURM_JOB_PARTITION:-unknown}
nodelist=${SLURM_JOB_NODELIST:-unknown}
infile=${1:-RUN.fdf}
logfile=$pdir/${SLURM_JOB_ID}.${jobname}.${partname}
outfile=$pdir/$jobname.log

# Keep Slurm's exit status meaningful if setup or MPI execution fails.
finish() {
    status=$?
    printf 'Finished: %s; exit status: %s\n' "$(date)" "$status" >> "$logfile"
}
trap finish EXIT
start_time=$(date '+%Y-%m-%d %H:%M:%S %Z')
printf 'Job started: %s\n' "$start_time" > "$outfile"
printf 'Job started: %s\n' "$start_time" >> "$logfile"

# Batch shells need not read .bashrc. Initialize Modules if necessary.
if ! type module >/dev/null 2>&1; then
    if [[ -r /etc/profile.d/modules.sh ]]; then
        source /etc/profile.d/modules.sh
    elif [[ -r /usr/share/Modules/init/bash ]]; then
        source /usr/share/Modules/init/bash
    else
        echo 'Cannot initialize environment modules.' >&2
        exit 1
    fi
fi
module use "$HOME/privatemodules"
module load siesta-bin/5.4.2
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
siesta_exe=${SIESTABIN:?The siesta-bin/5.4.2 module must set SIESTABIN}/bin/siesta
if [[ ! -x "$siesta_exe" ]]; then
    printf 'SIESTA executable not found: %s\n' "$siesta_exe" >&2
    exit 1
fi
command -v mpirun >/dev/null

cd "$wdir"
if [[ ! -r "$infile" ]]; then
    if [[ ! -r "input/$infile" ]]; then
        printf 'Missing input: %s/%s (or input/%s)\n' "$wdir" "$infile" "$infile" >&2
        exit 1
    fi
    mkdir -p OUT
    cp -R input/. OUT/
    cd OUT
fi

{
    echo 'XPARTITION JOB_NAME NNODE Nproc'
    printf '%s %s %s %s\n' "$partname" "$jobname" "${SLURM_JOB_NUM_NODES:-unknown}" "$SLURM_NTASKS"
    printf 'NODELIST: %s\nWORKDIR: %s\nINPUT: %s\n' "$nodelist" "$PWD" "$infile"
    printf 'EXECUTABLE: %s\n' "$siesta_exe"
    printf 'OMP_NUM_THREADS=%s MKL_NUM_THREADS=%s\n' "$OMP_NUM_THREADS" "$MKL_NUM_THREADS"
    printf 'mpirun -np %s %s\n' "$SLURM_NTASKS" "$siesta_exe"
} >> "$logfile"

run_status=0
mpirun -np "$SLURM_NTASKS" "$siesta_exe" < "$infile" >> "$outfile" 2>&1 || run_status=$?

# Preserve stdout and stderr in the job directory, also when MPI/SIESTA fails.
# Copy before renaming the parent log so a failed copy leaves its source intact.
copy_status=0
cp -T -- "$outfile" "$wdir/$jobname.out" || copy_status=$?
if (( run_status != 0 )); then
    exit "$run_status"
fi
if (( copy_status != 0 )); then
    exit "$copy_status"
fi
mv -- "$outfile" "$pdir/$jobname.out"
