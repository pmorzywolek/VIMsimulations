#!/bin/bash


#SBATCH --array=[1-20]
#SBATCH --nodes=1
#SBATCH --output=Rout/par-%J.out
#SBATCH --error=Rout/par-%J.err
#SBATCH --cpus-per-task=1

## turn on e-mail notification
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pmorzywo@uw.edu

ml fhR 

R CMD BATCH --no-save  Shapley_VIM_simulations_HPC.R Rout/test_Shapley${SLURM_ARRAY_TASK_ID}.Rout

