#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=25G
#SBATCH --time=03:00:00
#SBATCH --job-name=htseq_count
#SBATCH --output=Logs/slurm-%x-%j.out
#SBATCH --error=Logs/slurm-%x-%j.err

# Activate conda environment
source ~/.bashrc
conda activate RNAseq

# Create output directories
mkdir -p htseq
mkdir -p Logs

# Run HTSeq-count on sorted BAM files
htseq-count \
  -f bam \
  -n 8 \
  bowtie2/aligned_bam/*_sorted.bam \
  RefGen/TriTrypDB-68_TbruceiTREU927.gff \
  > htseq/Combined_outputs.txt

conda deactivate
