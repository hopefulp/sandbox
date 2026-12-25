#!/bin/bash
#SBATCH --partition=normal_cpu
#SBATCH --exclusive

# Use the configured VASP 6 directory, or the VASP 5 directory when v is set.
set -euo pipefail
# Slurm runs a spooled copy, so use the original directory only if the runner is there.
runner=${BASH_SOURCE[0]%/*}/hangang_vasp_cpu.sh
if [[ ! -f $runner ]]; then
    runner=${HANGANG_VASP_SCRIPT_DIR:-${SB:-$HOME/sandbox}/pypbs}/hangang_vasp_cpu.sh
fi
if [[ ! -f $runner ]]; then
    printf 'Set HANGANG_VASP_SCRIPT_DIR to the pypbs directory (missing %s).\n' "$runner" >&2
    exit 1
fi
export HANGANG_VASP_PROFILE=v6
exec bash "$runner"
