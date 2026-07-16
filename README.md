# metagenomics-18S-extraction-pipeline

1. What is this?
2. How do I install it?
3. What does it require?
4. How do I run it?
5. How is it organized?
6. Citation

## Description

EukSSU_Xtract is a modular Bash-based pipeline for extracting and taxonomically classifying eukaryotic small-subunit ribosomal RNA (SSU rRNA) sequences from NEON soil metagenomic datasets (NEON = National Ecological Observatory Network). The pipeline automates data acquisition, preprocessing, SSU extraction, taxonomic assignment against the PR2 database, and generation of OTU tables for downstream ecological analyses.

Extraction is done using nhmmer (Wheeler and Eddy 2013) and the Barrnap profile and identification is done against the protist ribosomal (PR2) database.

The software is managed entirely via main.sh, but individual processes can be run manually by passing options to associated scripts directly. The full pipeline (from data download through to OTU table generation) is run in discrete steps (e.g., donwloading, unpacking, pre-processing, processing, post-processing, table building, etc.).

## Installation

(e.g.,) Use the package manager [insert] to install EukSSU_Xtract

```bash
pip install EukSSU_Xtract
```
## Dependencies (?)

Bash ≥ 4.0

Python 3.x

SLURM (for HPC execution)

HMMER

Barrnap

Trimmomatic

FLASH

FastQC

MultiQC

PR2 database formatted for BLAST searches

## Storage considerations

The software downloads NEON metagenome library files into a local directory prior to processing them so you will need sufficient storage space for whatever libraries you are planning on processing. Once the pipeline is complete, the raw metagenome files can be removed from local storage.

## Usage (main.sh)

| Option | Purpose                                  |
| ------ | ---------------------------------------- |
| `-d`   | Download and organize NEON datasets      |
| `-u`   | Unpack compressed sequencing files       |
| `-p`   | Prepare metadata and sample lists        |
| `-f`   | Convert FASTQ to FASTA                   |
| `-m`   | Execute the main SSU extraction pipeline |
| `-t`   | Build summary tables                     |
| `-o`   | Construct OTU tables                     |
| `-q`   | Run MultiQC                              |
| `-h`   | Display help                             |

## Example



## HPC execution

EukSSU_Xtract is designed to run on SLURM-managed HPC clusters. Pipeline stages submit jobs via `sbatch`, and each script contains a configurable SLURM header that should be adapted to local cluster resources.

## Sequencing

Raw FASTQ (NEON)
      │
      ▼
Download
      │
      ▼
Unpack
      │
      ▼
Metadata processing
      │
      ▼
FASTQC
      │
      ▼
Trim
      │
      ▼
Merge
      │
      ▼
SSU Extraction
      │
      ▼
BLAST / PR2 Database
      │
      ▼
OTU table


## Design philosophy

The pipeline was designed as a modular workflow in which each major processing stage can be executed independently. This allows interrupted analyses to resume from completed stages, simplifies debugging, and enables individual components to be reused in other workflows.

## Citation 
As seen in:
Thompson, A., Vilonen L., Adams, B., Ayres, E., Franco, A.L.C., and Wall, D.H. 2026. Characterising Soil Eukaryotic Diversity From NEON Metagenomics Datasets. Molecular Ecology Resources 26, no. 1: e70062. https://doi.org/10.1111/1755-0998.70062.


## Usage Details (DISCARD?)


1) Data Gathering and Formatting
    i) Get Data

    ii) Unpack

    iii) Create master sample and site lists

    iv) process (reformat) metadata files

2) Data Preparation (Pipeline/pipeline.sh)

    i)   PRE-FASTQC

    ii)  TRIM

    iii) MERGE
 
    iv)  POST-FASTQC

    iv)  Cleanup

3) rDNA Extraction 

    i)  ??? 

    ii)  ???

    iii) ???


4) Taxonomic Assignment

    i)  ??? 

    ii)  ???

    iii) ???
