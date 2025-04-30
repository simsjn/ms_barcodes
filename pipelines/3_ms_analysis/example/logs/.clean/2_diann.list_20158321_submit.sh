#!/bin/bash
#SBATCH -p cpu
#SBATCH -J 2_diann.list
#SBATCH --mem 16g
#SBATCH -c 4
#SBATCH -o logs/2_diann.list_%A.out
#SBATCH -e logs/2_diann.list_%A.err
#SBATCH --array 1-1

GROUP_SIZE=1

LINES=$(seq -s 'p;' $((($SLURM_ARRAY_TASK_ID-1)*$GROUP_SIZE+1)) $(($SLURM_ARRAY_TASK_ID*$GROUP_SIZE)))
sed -n "${LINES}p" logs/.clean/.raw/2_diann.list_33fdb102.sh | bash -x