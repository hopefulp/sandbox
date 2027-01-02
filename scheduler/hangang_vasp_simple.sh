#!/bin/bash
#SBATCH --partition=normal_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=256
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --comment="field=mse;appl=vasp"
#SBATCH --exclusive

# Submit from the calculation directory's parent with -J dirname.
# Load the VASP environment before submission. EXEC may override vasp_std.

set -euo pipefail

parent=${SLURM_SUBMIT_DIR:?Submit with sbatch}
job=${SLURM_JOB_NAME:?Specify -J dirname}
cd -- "$parent/$job"
[[ -r INCAR ]] || { echo "Missing INCAR in $PWD" >&2; exit 1; }

export OMP_NUM_THREADS=${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}
status=0
variant=${variant:-std}

case "$variant" in
    std|gam|ncl) ;;
    *) echo "Unknown VASP variant: $variant" >&2; exit 1 ;;
esac

binary="${VASP_BIN_DIR:?Load VASP module first}/vasp_${variant}"

[[ -x "$binary" ]] || { echo "Missing $binary" >&2; exit 1; }

echo "VASP executable: $binary"

srun "$binary" > "$parent/$job.log" 2>&1 || status=$?
mv -- "$parent/$job.log" "$parent/$job.out"
exit "$status"
