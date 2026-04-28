# LIFE4136 Rotation 2 Group 5 RNA-seq Analysis

This repository contains RNA-seq analysis workflows for the LIFE4136 Rotation 2 Group 5 project.

## Subprojects

- `trypanosomes/`: RNA-seq analysis comparing *Trypanosoma brucei* adipose tissue (`Fat`) and in vitro culture (`InVitro`) samples.
- `cancer/`: Human cancer RNA-seq analysis comparing embryonal carcinoma (`Embryo`) and hepatocellular carcinoma (`Hepato`) samples.

Each subfolder contains its own README, analysis scripts, selected count outputs, DESeq2 result tables and final figures.

## Repository contents

- RNA-seq analysis scripts
- Count matrices
- FastQC and Trim Galore reports for the trypanosome dataset
- HTSeq and STAR gene count outputs
- DESeq2 result tables
- PCA, heatmap and volcano plot figures

## Files not included

Large files are not included because they are too large for GitHub or can be regenerated from the scripts:

- raw FASTQ files
- trimmed FASTQ files
- SAM/BAM files
- reference genome files
- genome index files
- SLURM log files

Please see the README file inside each subproject folder for dataset-specific input paths and workflow details.
