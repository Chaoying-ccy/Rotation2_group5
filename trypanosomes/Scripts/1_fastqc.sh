#!/bin/bash
#SBATCH --partition=defq
#SBATCH --job-name=fastqc
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=1
#SBATCH --mem=20g
#SBATCH --time=48:00:00
#SBATCH --output=./slurm-%x-%j.out
#SBATCH --error=./slurm-%x-%j.out

#activate conda environment
source $HOME/.bash_profiles
conda activate RNAseq

#create results directory
mkdir -p results
mkdir -p Logs


#Change to directory containing sequences
cd ../raw_data

#run analysis
fastqc *fastq.gz -o ../fastqc/results -t 8

