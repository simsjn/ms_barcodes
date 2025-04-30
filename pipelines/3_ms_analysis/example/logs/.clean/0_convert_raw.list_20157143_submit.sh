#!/bin/bash
#SBATCH -p cpu
#SBATCH -J 0_convert_raw.list
#SBATCH --mem 4g
#SBATCH -c 1
#SBATCH -o logs/0_convert_raw.list_%A_%a.out
#SBATCH -e logs/0_convert_raw.list_%A_%a.err
#SBATCH --array 1-26

GROUP_SIZE=1

LINES=$(seq -s 'p;' $((($SLURM_ARRAY_TASK_ID-1)*$GROUP_SIZE+1)) $(($SLURM_ARRAY_TASK_ID*$GROUP_SIZE)))
sed -n "${LINES}p" logs/.clean/.raw/0_convert_raw.list_d60c68b2.sh | bash -x