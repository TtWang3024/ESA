#!/bin/bash --login
#PBS -N gsd-to-phase-v1
#PBS -l select=1:ncpus=1:mem=4gb
#PBS -l walltime=2:00:00
#PBS -o log.o
#PBS -e log.e


# Load modules for any applications

# Change to the directory the job was submitted from
cd $PBS_O_WORKDIR

# Load Conda
source /rds/general/user/tw3024/home/miniforge3/etc/profile.d/conda.sh
conda activate /rds/general/user/tw3024/home/miniforge3/envs/gsd-phase || { echo "Conda activation failed!"; exit 1; }


# Run the Python script with parameters
python gsd-to-phase-v1.py
