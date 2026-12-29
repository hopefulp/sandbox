#!/bin/bash
#SBATCH --partition=normal_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=256
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --comment="field=mse;appl=siesta"
#SBATCH --exclusive

# Load the SIESTA GNU module before submission.
# Usage: sbatch -J dirname script.sh [input] [EXEC]

set -euo pipefail

parent=${SLURM_SUBMIT_DIR:?Submit with sbatch}
job=${SLURM_JOB_NAME:?Specify -J dirname}
cd -- "$parent/$job"

input=${1:-RUN.fdf}

case "${siesta:-msdft}" in
    msdft)
        default_exec="$HOME/opt/msdft-5.4.2/bin/siesta"
        ;;
    original)
        default_exec="$HOME/opt/siesta-5.4.2/bin/siesta"
        ;;
    *)
        echo "Unknown siesta version: $siesta" >&2
        exit 1
        ;;
esac

EXEC=${2:-${EXEC:-$default_exec}}

[[ -r $input ]] || { echo "Missing $input in $PWD" >&2; exit 1; }

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

status=0
srun -m block:block,Pack --cpu-bind=cores "$EXEC" < "$input" > "$parent/$job.log" 2>&1 || status=$?
mv -- "$parent/$job.log" "$parent/$job.out"
exit "$status"
