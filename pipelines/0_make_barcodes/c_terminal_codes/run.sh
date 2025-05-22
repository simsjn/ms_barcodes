#!/bin/bash
#SBATCH -p cpu
#SBATCH -c 8
#SBATCH --mem=128g
#SBATCH -o logs/sbatch_%A.out
#SBATCH -e logs/sbatch_%A.out
#SBATCH -J make_n-term_codes

# Usage: sbatch run.sh run_101 --cores 8

# Input args
RUN=$1
shift
USER_FLAGS=$@

# Snakemake and Koina options
SNAKEFILE="-s barcode_gen.smk"
FLAGS="--resources gpu_mem_tenths=6"
TIMESTAMP=$(date +%y%m%d_%H%M%S)

# Apptainer container path
SIF_PATH="/software/lab/ms_barcoding/apptainers/ms_barcoding.sif"
CONDA_ENV="ms_barcoding"

# Wrap everything inside apptainer exec
apptainer exec "$SIF_PATH" bash -c "
  eval \"\$(micromamba shell hook -s posix)\"
  micromamba activate $CONDA_ENV

  snakemake $SNAKEFILE $FLAGS $USER_FLAGS --config run=$RUN timestamp='\"$TIMESTAMP\"'
"

