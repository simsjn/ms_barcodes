#!/bin/bash
#SBATCH -p cpu
#SBATCH -J overlap_cages_T_0
#SBATCH --mem 10g
#SBATCH -c 10
#SBATCH -o logs/overlap_cages_T_0_%A.out
#SBATCH -e logs/overlap_cages_T_0_%A.err
#SBATCH --array 1-1

GROUP_SIZE=1

LINES=$(seq -s 'p;' $((($SLURM_ARRAY_TASK_ID-1)*$GROUP_SIZE+1)) $(($SLURM_ARRAY_TASK_ID*$GROUP_SIZE)))
sed -n "${LINES}p" logs/.clean/.raw/overlap_cages_T_0_d226db34.sh | bash -x