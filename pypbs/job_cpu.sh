#!/bin/bash
#SBATCH --job-name=4node_cpu_job              # Set the slurm job name to "4node_cpu_job"
#SBATCH --time=00:10:00                       # Set the maximum wall-clock time to 10 minutes (HH:MM:SS).
#SBATCH --partition=normal_cpu                # Submit the job to the CPU partition/queue.
#SBATCH --nodes=4                             # Request 4 compute node.
#SBATCH --ntasks-per-node=16                  # Launch 16 MPI tasks (ranks) on each node.
#SBATCH --cpus-per-task=8                     # Allocate 8 CPU cores to each task (e.g., for OpenMP threads).
#SBATCH --comment "field=[field];appl=[appl]" # Set field & application, please run 'showappl' command on the login node`
#SBATCH --exclusive                           # Allocate the node(s) exclusively; do not share with other jobs.

module purge
module load craype-x86-turin
module load PrgEnv-gnu

srun ./my_cpu_code    # You should use srun instead of mpirun!
