#!/bin/bash


#SBATCH --array=[1-25]
#SBATCH --nodes=1
#SBATCH --output=Rout/par-%J.out
#SBATCH --error=Rout/par-%J.err
#SBATCH --cpus-per-task=1

## turn on e-mail notification
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pmorzywo@fredhutch.org

ml fhR 

R CMD BATCH --no-save  VIM_simulations_main_HPC.R Rout/test${SLURM_ARRAY_TASK_ID}.Rout

