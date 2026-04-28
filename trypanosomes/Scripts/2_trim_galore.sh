#!/bin/bash

#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100g
#SBATCH --time=03:00:00
#SBATCH --job-name=trim_galore
#SBATCH --output=Logs/slurm-%x-%j.out
#SBATCH --error=Logs/slurm-%x-%j.err

# source your bash profile so you can use conda
source $HOME/.bash_profile

# activate conda environment
conda activate RNAseq

# Running Trim Galore
trim_galore \
  --quality 30 \
  --illumina \
  --fastqc \
  --cores 8 \
  -o trim_galore/outputs_trim_galore_edited \
  raw_data/*.fastq.gz
# deactivate conda environment
conda deactivate 
