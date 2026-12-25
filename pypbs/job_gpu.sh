#!/bin/bash
#SBATCH --job-name=8GPU_job                   # Set the slurm job name to "8GPU_job"
#SBATCH --time=00:10:00                       # Set the maximum wall-clock time to 10 minutes (HH:MM:SS).
#SBATCH --partition=normal                    # Submit the job to the GPU partition/queue.
#SBATCH --nodes=2                             # Request 2 compute node.
#SBATCH --ntasks-per-node=4                   # Launch 4 MPI tasks (ranks) on each node.
#SBATCH --cpus-per-task=8                     # Allocate 8 CPU cores to each task (e.g., for OpenMP threads).
#SBATCH --gres=gpu:4                          # Request 4 GPUs per node as a generic resource.
#SBATCH --comment "field=[field];appl=[appl]" # Set field & application, please run 'showappl' command on the login node
#SBATCH --exclusive                           # Allocate the node(s) exclusively; do not share with other jobs.

module purge
module load craype-arm-grace
module load PrgEnv-nvidia
module swap nvidia/25.5 nvidia/26.5
module load cuda/13.2_26.5             # for cuda v13.2
module load craype-accel-nvidia90

srun ./my_gpu_code      # You should use srun instead of mpirun!

