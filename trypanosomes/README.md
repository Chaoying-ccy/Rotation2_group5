# Trypanosoma brucei RNA-seq Analysis

## Project overview

This folder contains the RNA-seq analysis workflow for *Trypanosoma brucei* samples from the LIFE4136 Rotation 2 group project. The aim of this analysis was to compare gene expression between parasites from adipose tissue (`Fat`) and in vitro culture (`InVitro`).

## Workflow

The analysis followed this RNA-seq pipeline:

1. FastQC quality control
2. Trim Galore read trimming
3. Bowtie2 read mapping
4. HTSeq gene counting
5. Count matrix generation
6. DESeq2 differential expression analysis
7. PCA, sample distance heatmap and volcano plot visualisation

## Repository structure

trypanosomes/

- Scripts/
  - 1_fastqc.sh
  - 2_trim_galore.sh
  - 3_bowtie2_mapping.sh
  - 4_htseq_count.sh
  - 5_generate_count_matrix.R
  - 6_DESeq2_analysis.R
- Data/
  - count_matrix/
- Results/
  - htseq/
  - DESeq2/
- QC/
  - fastqc/
  - trim_galore_reports/
- Environment/
  - RNAseq.yaml

## Input data

Raw FASTQ files are not included in this repository because they are too large for GitHub. To rerun the pipeline, place the raw FASTQ files in a folder named `raw_data/`.
The *T. brucei* raw sequencing data were provided on Ada in the LIFE4136 shared resource directory:

`/share/BioinfMSc/Bill_resources/Tbrucei`

Only selected small output files, scripts, QC reports and final figures are included in this GitHub repository.
Expected sample files:

- Fat1.fastq.gz
- Fat2.fastq.gz
- Fat3.fastq.gz
- In_vitro1.fastq.gz
- In_vitro2.fastq.gz
- In_vitro3.fastq.gz
- In_vitro4.fastq.gz
- In_vitro5.fastq.gz

The reference genome and annotation files are also not included. Before running the mapping step, place these files in `RefGen/`:

- TriTrypDB-68_TbruceiTREU927_Genome.fasta
- TriTrypDB-68_TbruceiTREU927.gff

## Software environment

The conda environment used for the command-line RNA-seq workflow is provided in:

- Environment/RNAseq.yaml

Key software versions included in this environment:

- FastQC 0.12.1
- Trim Galore 0.6.10
- Bowtie2 2.5.4
- SAMtools 1.21
- HTSeq 2.1.2
- STAR 2.7.11b
- Python 3.10.19

R-based downstream analysis was performed using:

- R
- DESeq2
- ggplot2
- ggrepel
- pheatmap

## How to run

All scripts use relative paths and should be run from the `trypanosomes/` project root directory.

```bash
sbatch Scripts/1_fastqc.sh
sbatch Scripts/2_trim_galore.sh
sbatch Scripts/3_bowtie2_mapping.sh
sbatch Scripts/4_htseq_count.sh
Rscript Scripts/5_generate_count_matrix.R
Rscript Scripts/6_DESeq2_analysis.R



```markdown
## Output files

FastQC and Trim Galore quality control reports are stored in:

- QC/fastqc/
- QC/trim_galore_reports/

HTSeq gene count outputs are stored in:

- Results/htseq/

The final count matrix is stored in:

- Data/count_matrix/

DESeq2 result figures are stored in:

- Results/DESeq2/

Current main result figures include:

- PCA_Fat_vs_InVitro_filtered_labelled.png
- sample_distance_heatmap_filtered.png
- Volcano_Fat_vs_InVitro.png

## Notes on sample filtering

Initial exploratory analysis suggested that Fat3 and InVitro4 behaved as potential outlier samples. These two samples were removed from the filtered downstream visualisation to improve sample clustering and consistency between biological groups.

## Files not included

The following files were excluded from this GitHub repository because they are large or can be regenerated:

- raw FASTQ files
- trimmed FASTQ files
- SAM files
- BAM files
- BAM index files
- reference genome files
- Bowtie2 index files
- SLURM log files

This repository only contains scripts, selected count files, count matrices, quality-control reports, DESeq2 result figures and final summary outputs.
