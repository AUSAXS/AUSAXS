#!/bin/bash
# Job template for `catalogue prepare --template` on Smaug. catalogue fills in the job name and output folder on the
# #SBATCH lines, and puts the job body on the line at the end. All #SBATCH lines must come before that line.
# The body needs GMX, GMXLIB, NT (OpenMP threads for the one GPU) and MAXH (hours before mdrun checkpoints and the
# job resubmits itself); keep MAXH below the --time limit.
#
# --exclude: the 3-GPU rtx2080ti nodes ran gromacs ~120x slow with idle GPUs in September 2026 (cause unknown).
# --open-mode=append: a resubmitted job must not truncate the evidence of the previous one.
#SBATCH --job-name=$(jobname)
#SBATCH --partition=deflt
#SBATCH -o $(output)/job.out
#SBATCH -e $(output)/job.err
#SBATCH --open-mode=append
#SBATCH --time 24:00:00
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 12
#SBATCH --gres gpu:1
#SBATCH --exclude=fang41,fang44,fang48,fang50

module use /data/shared/spack/1.1.0+260122/modules
module add cuda@12.9.0

export GMX=/data/users/kristian/tools/gromacs/build-devuan/bin/gmx
export GMXLIB=/data/users/kristian/tools/gromacs/share/top
export NT=12
export MAXH=23.5

$(body)
