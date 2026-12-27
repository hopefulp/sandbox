#!/bin/bash
#SBATCH --partition=normal_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=256
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --comment="field=mse;appl=vasp"
#SBATCH --exclusive

# Submit from the parent of the calculation directory with --job-name=dirname.
# See README.hangang.md for resource flags, executable selection and job management.
set -euo pipefail

die() { printf 'Hangang VASP: %s\n' "$*" >&2; exit 1; }

: "${SLURM_SUBMIT_DIR:?Submit with sbatch}"
: "${SLURM_JOB_NAME:?Specify --job-name=dirname}"
: "${SLURM_JOB_ID:?Submit with sbatch}"

parent=$SLURM_SUBMIT_DIR
jobname=$SLURM_JOB_NAME
jobid=$SLURM_JOB_ID
profile=${HANGANG_VASP_PROFILE:-cpu}
case "$jobname" in */*|.|..) die 'The job name must be a directory name under the submission directory.' ;; esac
cd -- "$parent/$jobname" || die "Calculation directory missing: $parent/$jobname"
[[ -r INCAR ]] || die "Missing or unreadable INCAR in $PWD"

# Keep the Nurion log names and the parent-directory convention shared by Pt.
logfile=$parent/${jobid}_${jobname}
running_output=$parent/$jobname.log
finished_output=$parent/$jobname.out
{
    printf '%s\nNPROC = %s\nNNODE = %s\nPARTITION = %s\nNODELIST = %s\n' \
        "$jobname" "${SLURM_NTASKS:-}" "${SLURM_JOB_NUM_NODES:-}" \
        "${SLURM_JOB_PARTITION:-}" "${SLURM_JOB_NODELIST:-}"
} > "$logfile"

binary=${EXEC:-}
bin_dir=${VASP_BIN_DIR:-}
if [[ -z $binary && $profile == v6 ]]; then
    if [[ -n ${v:-} ]]; then
        bin_dir=${VASP_V5_BIN_DIR:-$bin_dir}
    else
        bin_dir=${VASP_V6_BIN_DIR:-$bin_dir}
    fi
    [[ -n $bin_dir ]] || die 'Set EXEC or the VASP binary directory for the selected version.'
fi
if [[ -z $binary ]]; then
    if [[ $profile == exec ]]; then
        die 'This variant requires EXEC to name the VASP executable.'
    fi
    if [[ $profile == gpu && -z $bin_dir ]]; then
        die 'Set EXEC or VASP_BIN_DIR to a GPU build.'
    fi
    flavor=${exe:-std}
    if [[ -z ${exe:-} && -n ${crelax:-} ]]; then
        flavor=xyrelax
    fi
    case "$flavor" in
        std) binary=vasp_std ;;
        g|gam|gamma) binary=vasp_gam ;;
        ncl) binary=vasp_ncl ;;
        xy|xyrelax) binary=vasp_std-xy ;;
        *) die "Unknown exe=$flavor. Set exe=std, gam, ncl or xyrelax, or set EXEC." ;;
    esac
    if [[ -n $bin_dir ]]; then
        binary=$bin_dir/$binary
    elif ! type -P "$binary" >/dev/null; then
        binary=$HOME/bin/$binary
    fi
fi
if [[ $binary == */* ]]; then
    [[ -f $binary && -x $binary ]] || die "Executable not found: $binary"
else
    binary=$(type -P "$binary") || die "Executable not found: ${EXEC:-$flavor}"
fi

# NCORE=20 was specific to Nurion. Convert an active NPAR only on request.
if [[ -n ${VASP_NCORE:-} ]]; then
    [[ $VASP_NCORE =~ ^[1-9][0-9]*$ ]] || die 'VASP_NCORE must be a positive integer.'
    if ! grep -iqE '^[[:space:]]*NCORE[[:space:]]*=' INCAR &&
        grep -iqE '^[[:space:]]*NPAR[[:space:]]*=' INCAR; then
        sed -i -E '/^[[:space:]]*NPAR[[:space:]]*=/I s/^/# /' INCAR
        printf '\nNCORE = %s\n' "$VASP_NCORE" >> INCAR
        printf 'Converted NPAR to NCORE = %s\n' "$VASP_NCORE" >> "$logfile"
    fi
fi

retries=0
if [[ $profile == opt ]]; then
    retries=${VASP_OPT_RETRIES:-1}
    [[ $retries =~ ^(0|[1-9][0-9]*)$ && ${#retries} -le 9 ]] ||
        die 'VASP_OPT_RETRIES must be a non-negative integer of at most nine digits.'
fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}

for ((attempt=0; ; attempt++)); do
    {
        printf 'start\n'
        date
        printf 'srun %q\n' "$binary"
    } >> "$logfile"
    status=0
    srun "$binary" > "$running_output" || status=$?
    mv -- "$running_output" "$finished_output"
    {
        printf 'end (exit %s)\n' "$status"
        date
    } >> "$logfile"

    if [[ $profile != opt ]] || ! grep -q 'error' "$finished_output"; then
        exit "$status"
    fi
    if ((attempt >= retries)) || [[ ! -s CONTCAR ]]; then
        printf 'Optimization restart limit reached or CONTCAR missing.\n' >> "$logfile"
        ((status != 0)) || status=1
        exit "$status"
    fi

    next=$((attempt + 1))
    # Preserve the numbered snapshots used by the previous opt scripts.
    for name in POSCAR XDATCAR OUTCAR INCAR "$jobname.out"; do
        [[ ! -e $next$name && ! -L $next$name ]] || die "Restart snapshot exists: $next$name"
    done
    for name in POSCAR XDATCAR OUTCAR INCAR; do
        if [[ -f $name ]]; then
            cp -- "$name" "$next$name"
        fi
    done
    cp -- "$finished_output" "$next$jobname.out"
    cp -- CONTCAR POSCAR
    sed -i -E 's/^([[:space:]]*ISTART[[:space:]]*=[[:space:]]*)0([[:space:];#!]|$)/\11\2/I;
               s/^([[:space:]]*ICHARG[[:space:]]*=[[:space:]]*)2([[:space:];#!]|$)/\10\2/I' INCAR
done
