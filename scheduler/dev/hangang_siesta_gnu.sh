#!/bin/bash
#SBATCH --partition=normal_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=256
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --comment="field=mse;appl=siesta"
#SBATCH --exclusive

# Submit from the calculation directory's parent with -J dirname.
# Load the SIESTA environment before submission. EXEC may override siesta.
set -euo pipefail

parent=${SLURM_SUBMIT_DIR:?Submit with sbatch}
job=${SLURM_JOB_NAME:?Specify -J dirname}
cd -- "$parent/$job"
input=${1:-RUN.fdf}
[[ -r $input ]] || { echo "Missing $input in $PWD" >&2; exit 1; }

binary=${EXEC:-${SIESTABIN:+$SIESTABIN/bin/}siesta}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}
status=0
#srun "$binary" < "$input" > "$parent/$job.log" 2>&1 || status=$?
srun -m block:block,Pack --cpu-bind=cores "$binary" < "$input" > "$parent/$job.log" 2>&1 || status=$?
mv -- "$parent/$job.log" "$parent/$job.out"
exit "$status"
