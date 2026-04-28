#!/bin/bash
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=03:00:00
#SBATCH --job-name=bowtie2_mapping
#SBATCH --output=Logs/slurm-%x-%j.out
#SBATCH --error=Logs/slurm-%x-%j.err

# Activate conda environment
source ~/.bashrc
conda activate RNAseq

# Define relative paths
FASTA="RefGen/TriTrypDB-68_TbruceiTREU927_Genome.fasta"
INDEX="RefGen/index"
TRIMMED="trim_galore/outputs_trim_galore_edited"
OUTDIR="bowtie2/aligned_bam"

# Create output directories
mkdir -p ${OUTDIR}
mkdir -p Logs

# Build Bowtie2 index if it does not already exist
if [ ! -f "${INDEX}.1.bt2" ]; then
    echo "Index not found. Building Bowtie2 index..."
    bowtie2-build ${FASTA} ${INDEX}
else
    echo "Bowtie2 index already exists. Skipping build."
fi

# Map each trimmed FASTQ file
for sample in ${TRIMMED}/*_trimmed.fq.gz
do
    base=$(basename ${sample} _trimmed.fq.gz)

    bowtie2 -x ${INDEX} \
        -U ${sample} \
        -p 8 \
        -S ${OUTDIR}/${base}.sam

    # Convert SAM to BAM
    samtools view -@ 8 -bS ${OUTDIR}/${base}.sam > ${OUTDIR}/${base}.bam

    # Sort BAM
    samtools sort -@ 8 ${OUTDIR}/${base}.bam -o ${OUTDIR}/${base}_sorted.bam

    # Index BAM
    samtools index ${OUTDIR}/${base}_sorted.bam

    # Remove intermediate files
    rm ${OUTDIR}/${base}.sam
    rm ${OUTDIR}/${base}.bam
done

conda deactivate
