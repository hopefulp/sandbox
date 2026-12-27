# Hangang VASP and SIESTA jobs

Submit from the parent of a prepared VASP directory. The Slurm job name
matches the directory name. VASP runs in that directory. The parent gets a
`JOBID_jobname` run record and `jobname.log` while VASP runs. When `srun`
returns, the script moves the log to `jobname.out` and propagates its exit code.
Slurm manages batch diagnostics in `slurm-JOBID.out`, unless you set
`--output` or `--error`.

Set `SB` to the sandbox checkout and prepare the runtime environment for your
VASP executable before submission. If your batch copy cannot find the runner,
export `HANGANG_VASP_SCRIPT_DIR="$SB/pypbs"` before calling `sbatch`.
The VASP CPU, simple and optimization scripts use `field=mse;appl=vasp`.
The SIESTA simple script uses `field=mse;appl=siesta`. These four scripts
default to one exclusive `normal_cpu` node, 256 MPI ranks per node, one CPU
per rank and a 24-hour walltime.

```bash
sbatch --export=ALL --job-name=calc "$SB/pypbs/hangang_vasp_cpu.sh"
sbatch --export=ALL --job-name=calc_sie "$SB/pypbs/hangang_siesta_simple.sh" RUN.fdf
```

The CPU wrapper uses `normal_cpu`, `--exclusive` and `srun` from
`job_cpu.sh`. Slurm options on the submission command override the
script defaults. Use `showappl` to look up other codes for `--comment`.
Use flags such as `--account` if your allocation requires them.
The wrapper inherits the submitted environment, including its module setup.
It uses `SLURM_CPUS_PER_TASK` for `OMP_NUM_THREADS` when OpenMP threads have
not been set explicitly.

Use `exe=std`, `exe=gam`, `exe=ncl` or `exe=xyrelax` in the environment
before `sbatch`. The corresponding names are `vasp_std`, `vasp_gam`,
`vasp_ncl`, and `vasp_std-xy`. The default is `std`. Set `VASP_BIN_DIR` to
the directory containing those names, or use an executable on `PATH` or in
`$HOME/bin`. Set `EXEC` to a specific executable, such as a versioned build
with a different name. `crelax` selects the xy variant when `exe` is unset.
The job runs with the chosen input settings. If you set `VASP_NCORE` to a
positive integer, an active `NPAR` is replaced by that `NCORE` only when
`NCORE` is absent.

| Original PBS script suffix | Hangang script | How to use it |
|---|---|---|
| `skl` | `hangang_vasp_cpu.sh` | Standard CPU run |
| `skl2`, `skl_2` | `hangang_vasp_2.sh` | Request the reduced rank count at submission. Set `EXEC` if bringing a custom executable. |
| `knl`, `knl_2` | `hangang_vasp_exec.sh` | Supply `EXEC` and the resource counts for your current build. |
| `skllong` | `hangang_vasp_long.sh` | Specify the allowed partition and walltime for your allocation. |
| `sklopt` | `hangang_vasp_opt.sh` | Restart from `CONTCAR` when the VASP output contains `error`. Default is one retry. Set `VASP_OPT_RETRIES` to adjust it. Previous input and output files are saved with numeric prefixes. |
| `sklv6` | `hangang_vasp_v6.sh` | Set `VASP_V6_BIN_DIR`, or set `v=5` with `VASP_V5_BIN_DIR`. Use `EXEC` for another filename. |
| `dev/skl`, `dev/skl_v2` | `hangang_vasp_cpu.sh`, `hangang_vasp_v2.sh` | Use `exe` or `crelax` to select the variant. |

The archived PBS scripts are in `obsolete/` and `obsolete/dev/`.
`pbs_vasp.sh` remains the Nurion link and `pbs_vasp_nurion` continues to
run directly in its submission directory. Use the existing
`slurm_sbatch_vasp*.sh` scripts on Pt.

## Python submission

The existing `vas_make_ini.py`, `vas_make_cont.py` and
`vas_make_d2d.py` workflows can use Hangang with `VASP_CLUSTER=hangang`.
This explicit setting avoids interpreting a generic login hostname as Nurion.
Use `-N` and `-np` for nodes and MPI ranks per node, and supply `--time`
and `--comment` or the `HANGANG_COMMENT` environment variable. Optional
flags are `--cpus-per-task` and `--hangang-partition`. With
`vas_make_ini.py -j neb`, `-N` is nodes per intermediate image, as on
Nurion. With `vas_make_d2d.py`, specify the total nodes for a continuation.
`-o mem` uses the reduced rank count you provide. `-o opt` selects the
optimization restart script where supported by the CLI.

```bash
export VASP_CLUSTER=hangang HANGANG_COMMENT
vas_make_ini.py -j sp -s POSCAR.calc -N "$NODES" -np "$RANKS_PER_NODE" \
    --time "$WALLTIME" --cpus-per-task "$CPUS_PER_TASK"
```

## GPU submission

The separate GPU script follows the `normal` partition and `--gres` style
in `job_gpu.sh`. Use a GPU build specified by `EXEC` or `VASP_BIN_DIR`
and the compatible runtime environment. Set `GPUS_PER_NODE` and the other
resource values for the GPU job before using this template.

```bash
sbatch --export=ALL --job-name=calc_gpu --nodes="$NODES" \
    --ntasks-per-node="$RANKS_PER_NODE" --cpus-per-task="$CPUS_PER_TASK" \
    --gres="gpu:$GPUS_PER_NODE" --time="$WALLTIME" --comment="$HANGANG_COMMENT" \
    "$SB/pypbs/hangang_vasp_gpu.sh"
```

## Job management

| Task | Hangang command | Underlying Slurm command |
|---|---|---|
| Queue by owner or job name | `hangang_job.py status --name calc` | `squeue` |
| Estimated start | `hangang_job.py status --start 12345` | `squeue --start` |
| Details including working directory | `hangang_job.py show 12345` | `scontrol show job` |
| Accounting history and exit code | `hangang_job.py history 12345` | `sacct` |
| Cancel by job ID | `hangang_job.py cancel 12345` | `scancel` |
| Hold or release a pending job | `hangang_job.py hold 12345` / `hangang_job.py release 12345` | `scontrol hold` / `scontrol release` |
| Partition and node status | `hangang_job.py nodes --partition normal_cpu` | `sinfo` |

The older `qst.py`, `qdel.sh`, `qn*.sh`, and `pbs_server.py` are for
the existing PBS/SGE workflows. On Hangang use the Slurm commands above.
