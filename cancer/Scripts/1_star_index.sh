#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=12:00:00
#SBATCH --job-name=STAR_index
#SBATCH --output=Logs/slurm-%x-%j.out
#SBATCH --error=Logs/slurm-%x-%j.err

# Activate conda environment
source ~/.bashrc
conda activate RNAseq

# Define relative paths

GENOME_DIR="STAR/index"
GENOME_FASTA="GRCh38/GRCh38.primary_assembly.genome.fasta"
GTF_FILE="GRCh38/gencode.v49.annotation.gtf"

mkdir -p "${GENOME_DIR}"
mkdir -p Logs

# Build STAR genome index
# The index will be used for mapping paired-end RNA-seq reads

STAR \
  --runMode genomeGenerate \
  --genomeDir "${GENOME_DIR}" \
  --genomeFastaFiles "${GENOME_FASTA}" \
  --sjdbGTFfile "${GTF_FILE}" \
  --runThreadN 8

# Deactivate conda environment
conda deactivate
