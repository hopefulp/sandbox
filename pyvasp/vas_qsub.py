#!/home/joonho/anaconda3/bin/python

from dataclasses import dataclass
import os
from pathlib import Path
import shlex
import subprocess
from typing import Optional, Union

from libcluster import detect_cluster
from server_env import nXn
from common import yes_or_no
from parsing import startnum


# ==========================================================
# Data model
# ==========================================================

@dataclass
class QueueConfig:
    partition: int        # e.g. 1~6
    nnode: int
    nproc: Optional[int] = None


@dataclass
class HangangQueue:
    nnode: Optional[int]
    tasks_per_node: Optional[int]
    walltime: Optional[str]
    comment: Optional[str]
    partition: str = "normal_cpu"
    cpus_per_task: Optional[int] = None


def add_hangang_options(group):
    group.add_argument("--time", help="Hangang walltime (Slurm format)")
    group.add_argument("--comment", help="Hangang field=...;appl=... from showappl")
    group.add_argument("--hangang-partition", default="normal_cpu", help="Hangang CPU partition")
    group.add_argument("--cpus-per-task", type=int, help="Hangang CPUs allocated to each rank")


def hangang_queue_from_args(args, images=1):
    nodes = args.nnode * images if args.nnode is not None else None
    return HangangQueue(nodes, args.nproc, args.time, args.comment or os.environ.get("HANGANG_COMMENT"),
                        args.hangang_partition, args.cpus_per_task)


# ==========================================================
# Public API
# ==========================================================

def qsub_command(
    ndir,
    queue: Optional[Union[QueueConfig, HangangQueue]] = None,
    option: Optional[str] = None,
    vasp_exe: Optional[str] = None,
    lkisti: Optional[str] = None,
    Lrun: Optional[bool] = None,
    cluster: Optional[str] = None,
):
    """
    Build and optionally execute job submission command.
    """

    cluster = cluster or detect_cluster()

    if cluster == "hangang":
        command = build_hangang_command(ndir, queue, option, vasp_exe)
        cmd = shlex.join(command)
        print(cmd, flush=True)
        if Lrun or yes_or_no("Submit to Hangang with sbatch?"):
            subprocess.run(command, check=True)
        return cmd

    if cluster in {"kisti", "nurion"}:
        cmd = _build_kisti_command(ndir, queue, option, vasp_exe, lkisti)

    elif cluster == "pt":
        if not queue:
            raise ValueError("QueueConfig required for pt cluster")

        cmd = _build_slurm_command(ndir, queue, option, vasp_exe)

    else:
        raise RuntimeError("No submission rule for cluster: {}".format(cluster))

    print(cmd)

    if Lrun or yes_or_no("Will you run in qsub?"):
        os.system(cmd)

    return cmd


def build_hangang_command(jobname, queue, option=None, vasp_exe=None):
    """Build the CPU submission using MPI ranks per node and explicit site metadata."""
    if not jobname or Path(jobname).name != jobname or jobname in {".", ".."}:
        raise ValueError("Hangang job name must be a directory name under the submission directory")
    if not isinstance(queue, HangangQueue) or not queue.nnode or not queue.tasks_per_node or not queue.walltime:
        raise ValueError("Hangang requires -N nodes, -np ranks per node and --time walltime")
    if min(queue.nnode, queue.tasks_per_node) < 1 or (
            queue.cpus_per_task is not None and queue.cpus_per_task < 1):
        raise ValueError("Hangang resource counts must be positive")
    comment = queue.comment or ""
    metadata = comment.split(";")
    if (len(metadata) != 2 or not metadata[0].startswith("field=")
            or not metadata[1].startswith("appl=")
            or any(not part.split("=", 1)[1].strip() for part in metadata)
            or any(char in comment for char in "[]\r\n")):
        raise ValueError("Use --comment 'field=...;appl=...' with values from showappl")
    if option not in {None, "opt", "long", "mem", "sim", "ml"}:
        raise ValueError("Unknown Hangang job option: {}".format(option))

    profile = {"opt": "opt", "long": "long", "mem": "2"}.get(option, "cpu")
    script_dir = Path(__file__).resolve().parents[1] / "pypbs"
    command = ["env", "HANGANG_VASP_SCRIPT_DIR={}".format(script_dir)]
    if vasp_exe:
        command.append("exe={}".format(vasp_exe))
    if option == "sim":
        command.append("VASP_NCORE=")
    command += ["sbatch", "--export=ALL", "--job-name=" + jobname, "--partition=" + queue.partition,
                "--nodes={}".format(queue.nnode), "--ntasks={}".format(queue.nnode * queue.tasks_per_node),
                "--ntasks-per-node={}".format(queue.tasks_per_node),
                "--time=" + queue.walltime, "--comment=" + comment]
    if queue.cpus_per_task is not None:
        command.append("--cpus-per-task={}".format(queue.cpus_per_task))
    command.append(str(script_dir / ("hangang_vasp_" + profile + ".sh")))
    return command


# ==========================================================
# KISTI (PBS)
# ==========================================================

def _build_kisti_command(ndir, queue, option, vasp_exe, lkisti):

    str_vasp = _kisti_vasp_flag(vasp_exe)

    nnode = 20
    np = 40

    # A supplied queue overrides the resource line embedded in the PBS script.
    # NEB supplies intermediate_images * nodes_per_image.
    if queue:
        nnode = queue.nnode
        np = queue.nproc or np
        vasp_flag = "{} ".format(str_vasp) if str_vasp else ""
        return (
            "qsub -N {} {}"
            "-l select={}:ncpus=40:mpiprocs={}:ompthreads=1 "
            "$SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        ).format(ndir, vasp_flag, nnode, np)

    if option == "mem":
        hproc = np // 2
        return (
            "qsub -N {} "
            "-l select={}:ncpus={}:mpiprocs={}:ompthreads=1 "
            "$SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        ).format(ndir, nnode, np, hproc)

    if option and "long" in option:
        hour = _extract_hour(option, default=96)
        return (
            "qsub -N {} -q long "
            "-l walltime={}:00:00 "
            "$SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        ).format(ndir, hour)

    if option == "opt":
        return "qsub -N {} $SB/pypbs/obsolete/pbs_vasp_kisti_sklopt.sh".format(ndir)

    if lkisti == "kp":
        return (
            "qsub -N {} {} "
            "-l walltime=1:00:00 "
            "$SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        ).format(ndir, str_vasp)

    return "qsub -N {} {} $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh".format(ndir, str_vasp)


def _kisti_vasp_flag(vasp_exe):
    if not vasp_exe:
        return ""

    if "g" in vasp_exe:
        return "-v exe=gam"
    if "xy" in vasp_exe:
        return "-v exe=xyrelax"
    if "ncl" in vasp_exe:
        return "-v exe=ncl"

    return ""


# ==========================================================
# PT (SLURM)
# ==========================================================

def _build_slurm_command(ndir, queue, option, vasp_exe):

    X = queue.partition
    nnode = queue.nnode

    # total MPI processes
    if queue.nproc:
        nproc = queue.nproc
    else:
        nproc = nnode * nXn[X]

    str_vasp = _slurm_vasp_flag(vasp_exe)

    if option == "mem":
        hproc = nXn[X] // 2
        return (
            "sbatch -J {} -p X{} "
            "-N {} -c {} "
            "--export=hmem=1 "
            "/home/joonho/sandbox/pypbs/slurm_sbatch.sh"
        ).format(ndir, X, nnode, hproc)

    if option == "opt":
        return (
            "sbatch -J {} -p X{} "
            "-N {} -n {} "
            "{} "
            "/home/joonho/sandbox/pypbs/slurm_sbatch_vaspopt.sh"
        ).format(ndir, X, nnode, nproc, str_vasp)

    if option == "sim":
        return (
            "sbatch -J {} -p X{} "
            "-N {} -n {} "
            "{} "
            "/home/joonho/sandbox/pypbs/slurm_sbatch_sim.sh"
        ).format(ndir, X, nnode, nproc, str_vasp)

    return (
        "sbatch -J {} -p X{} "
        "-N {} -n {} "
        "{} "
        "/home/joonho/sandbox/pypbs/slurm_sbatch.sh"
    ).format(ndir, X, nnode, nproc, str_vasp)


def _slurm_vasp_flag(vasp_exe):
    if not vasp_exe:
        return ""

    if "g" in vasp_exe:
        return "--export=exe=gam"
    if "xy" in vasp_exe:
        return "--export=exe=xyrelax"
    if "ncl" in vasp_exe:
        return "--export=exe=ncl"

    return ""


# ==========================================================
# Utilities
# ==========================================================

def _extract_hour(option, default=96):
    if option.isalpha():
        return default

    idx = startnum(option)
    return option[idx:] if idx is not None else default
