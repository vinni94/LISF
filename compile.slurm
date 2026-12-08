#!/bin/bash -l
#SBATCH --job-name=LIS_install
#SBATCH -t 2:00:00
#SBATCH --ntasks-per-node=16
#SBATCH --cluster=wice
#SBATCH -p batch_icelake
#SBATCH --account lp_ees_swm_ls_001
#SBATCH --mail-type END,FAIL
#SBATCH --mail-user vinayak.huggannavar@kuleuven.be
#SBATCH -o logs/lis_log.txt
#SBATCH -e logs/lis_err.txt

cd $SLURM_SUBMIT_DIR
source ./load_modules

./compile -j $SLURM_CPUS_PER_TASK

