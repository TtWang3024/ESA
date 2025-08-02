#!/bin/bash
#PBS -N 005_3PF_N4_2type
#PBS -l select=1:ncpus=8:mpiprocs=8:mem=32gb
#PBS -l walltime=6:00:00
#PBS -o job_output_2types_init.log
#PBS -e job_error_2types_init.log


# Load modules for any applications

# Change to the directory the job was submitted from
cd $PBS_O_WORKDIR


# Load required modules
module purge
module load tools/dev
module load HOOMD-blue/4.9.1-foss-2023a-llvm GSD/3.4.2-foss-2023a Python-bundle-ICL/2025.02-gfbf-2023a

# cd $PBS_O_WORKDIR

# Run the Python script with parameters
mpirun -n 8 python HOOMD_5v5_patch_2types_init_3potential_input.py 0.3 0 0.3 50 0.3 0 \
0.3 0 0.3 40 0.3 0 \
0.3 0 0.3 40 0.3 0 \
0.95 2500