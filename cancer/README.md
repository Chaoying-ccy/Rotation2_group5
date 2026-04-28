# Human Cancer RNA-seq Analysis

## Project overview

This folder contains the RNA-seq analysis workflow for the human cancer dataset in the LIFE4136 Rotation 2 group project. The aim was to compare gene expression between embryonal carcinoma (`Embryo`) and hepatocellular carcinoma (`Hepato`) samples.

## Workflow

The analysis followed this RNA-seq pipeline:

1. STAR genome index generation
2. STAR paired-end read mapping
3. Gene count extraction from STAR ReadsPerGene output
4. Count matrix generation
5. DESeq2 differential expression analysis
6. PCA, Top 20 DEG heatmap and volcano plot visualisation

## Repository structure

cancer/

- Scripts/
  - 1_star_index.sh
  - 2_star_mapping.sh
  - 3_DESeq2_analysis_and_plots.R
- Data/
  - count_matrix/
- Results/
  - STAR_summary/
  - DESeq2/
- Environment/

## Input data

Raw paired-end FASTQ files are not included because they are too large for GitHub. The raw FASTQ files were provided on Ada in the LIFE4136 shared resource directory:

`/share/BioinfMSc/Bill_resources/Hsapiens/fastq`

The samples used for this analysis were:

- Hepato: ERR1404781, ERR1404782, ERR1404783, ERR1404784
- Embryo: ERR1404785, ERR1404786, ERR1404787

To rerun the STAR mapping step, paired-end FASTQ files should be placed in:

- filtered_fastq/embryo/
- filtered_fastq/hepato/

The GRCh38 reference genome and GENCODE annotation files are also not included. To rerun STAR index generation, place these files in:

- GRCh38/GRCh38.primary_assembly.genome.fasta
- GRCh38/gencode.v49.annotation.gtf

## Software environment

The command-line workflow used STAR for splice-aware read mapping. The main command-line software versions are recorded in the conda environment file used for the RNA-seq workflow:

- ../trypanosomes/Environment/RNAseq.yaml

Key command-line software versions:

- STAR 2.7.11b
- Python 3.10.19

R-based downstream analysis was performed using:

- R
- DESeq2
- ggplot2
- ggrepel
- pheatmap

## How to run

All scripts use relative paths and should be run from the `cancer/` project root directory.

```bash
sbatch Scripts/1_star_index.sh
sbatch Scripts/2_star_mapping.sh
Rscript Scripts/3_DESeq2_analysis_and_plots.R

## Output files

STAR gene count outputs are stored in:

- Results/STAR_summary/

The final count matrix is stored in:

- Data/count_matrix/count_matrix_cancer.csv

DESeq2 results and figures are stored in:

- Results/DESeq2/

Main output files include:

- DESeq2_results_Embryo_vs_Hepato.csv
- DESeq2_significant_padj0.05.csv
- DESeq2_UP_in_Embryo.csv
- DESeq2_UP_in_Hepato.csv
- PCA_Embryo_vs_Hepato.png
- Heatmap_Top20_DEGs.png
- Volcano_Embryo_vs_Hepato.png

## Files not included

The following files were excluded because they are large or can be regenerated:

- raw FASTQ files
- BAM files
- STAR genome index files
- GRCh38 reference genome files
- SLURM log files

The GitHub repository only contains scripts, STAR gene count summaries, count matrices, DESeq2 result tables and final figures.
