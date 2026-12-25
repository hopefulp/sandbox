#!/usr/bin/env python3
"""Inspect and manage Hangang jobs with the local Slurm commands."""

import argparse
from getpass import getuser
import re
import subprocess


def job_id(value):
    if not re.fullmatch(r"[0-9]+(?:[_+][0-9]+)?", value):
        raise argparse.ArgumentTypeError("use a Slurm job ID such as 12345 or 12345_0")
    return value


def build_command(args):
    if args.action == "status":
        cmd = ["squeue", "--user=" + args.user]
        if args.jobs:
            cmd.extend(["-j", ",".join(args.jobs)])
        if args.name:
            cmd.append("--name=" + args.name)
        if args.start:
            cmd.append("--start")
        else:
            cmd.append("--format=%.18i %.14P %.12T %.12M %.6D %j %R")
        return cmd

    if args.action == "history":
        cmd = ["sacct", "--allocations", "--format=JobID,JobName%40,Partition,State,Elapsed,ExitCode"]
        if args.jobs:
            cmd.append("--jobs=" + ",".join(args.jobs))
        return cmd

    if args.action == "show":
        return ["scontrol", "show", "job", args.job]
    if args.action == "nodes":
        return ["sinfo"] + (["--partition=" + args.partition] if args.partition else [])
    if args.action == "cancel":
        return ["scancel", *args.jobs]
    return ["scontrol", args.action, ",".join(args.jobs)]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    status = actions.add_parser("status", help="list jobs in the queue")
    status.add_argument("jobs", nargs="*", type=job_id)
    status.add_argument("--user", default=getuser(), help="Slurm user (default is the current user)")
    status.add_argument("--name", help="filter by job name")
    status.add_argument("--start", action="store_true", help="show estimated start time for pending jobs")
    history = actions.add_parser("history", help="show job accounting records")
    history.add_argument("jobs", nargs="*", type=job_id)
    show = actions.add_parser("show", help="show resources, work directory and Slurm output paths")
    show.add_argument("job", type=job_id)
    nodes = actions.add_parser("nodes", help="show state of partitions and nodes")
    nodes.add_argument("--partition")
    for action, description in (
        ("cancel", "cancel jobs"), ("hold", "hold pending jobs"), ("release", "release held jobs"),
    ):
        subparser = actions.add_parser(action, help=description)
        subparser.add_argument("jobs", nargs="+", type=job_id)

    try:
        return subprocess.run(build_command(parser.parse_args(argv))).returncode
    except OSError as error:
        parser.exit(1, "hangang_job.py: {}\n".format(error))


if __name__ == "__main__":
    raise SystemExit(main())
