# ATAC-seq Analysis Pipeline

A comprehensive pipeline for processing and analyzing ATAC-seq (Assay for Transposase-Accessible Chromatin using sequencing) data. This pipeline automates the entire workflow from raw FastQ files to peak calling, including quality control and visualization steps.

## Features
- Automated processing of paired-end ATAC-seq data
- Adapter trimming and read preprocessing
- Alignment to reference genome (Bowtie2)
- Post-alignment processing (duplicate removal, mitochondrial read filtering)
- Peak calling (MACS2)
- Quality Control (FastQC, TSS enrichment, Insert size distribution, Library complexity)
- Visualization track generation (bedGraph, TDF)

## Prerequisites

### Tools
Ensure the following tools are installed and available in your environment (or loaded via modules):
- Python 2.7+
- FastQC (v0.11.2+)
- Bowtie2 (v2.2.4+)
- MACS2 (v2.1.1+)
- Samtools (v1.3+)
- Picard Tools (v1.92+)
- BedTools (v2.25.0+)
- R (v3.2.2+)
- IGVtools (v2.3.3+)
- Preseq (v1.0.2+)
- NGSplot (v2.47+)

### Python Dependencies
The python scripts in `ATAC_scripts/` require the following Python packages:
- `biopython`
- `python-Levenshtein`
- `numpy`
- `pysam`
- `matplotlib`

You can install them via pip:
```bash
pip install biopython python-Levenshtein numpy pysam matplotlib
```

## Configuration

This pipeline consists of a main bash script `ATAC_seq_preprocess.sh` and a configuration file `conf.txt`.

**Important:** The scripts currently contain hardcoded paths specific to a cluster environment (SGE). You **must** update these paths to match your environment before running the pipeline.

### 1. Edit `conf.txt`
Update the `conf.txt` file to point to your data and project directories.

```bash
## Set Up the path Variables
# Data Directory path (where your raw fastq files are)
myDATADIR="/path/to/raw/data"

# Project Directory path (where output Analysis folder will be created)
myPROJDIR="/path/to/project/output"

# ATAC Scripts Directory path (path to the ATAC_scripts folder in this repo)
mySCRIPTSDIR="/path/to/ATACseq_Pipeline/ATAC_scripts"

# Sample Name file
# Note: Ensure myRawDATADIR is defined or use absolute path
mySampleFile="${myDATADIR}/samples.txt"
```

### 2. Update `ATAC_seq_preprocess.sh`

Open `ATAC_seq_preprocess.sh` and modify the following:

- **Scheduler Directives:** The top of the script contains SGE directives (`#$ ...`). Update these for your job scheduler or remove them if running locally.
- **Hardcoded Paths:** Search for and replace the following paths with locations valid on your system:
    - Reference Genome Index (Bowtie2): `/srv/gsfs0/shared_data/RefGenomes/H_sapiens/hg19/indexes/bowtie/2.2.4/hg19`
    - Reference Genome Fasta: `/srv/gsfs0/shared_data/RefGenomes/H_sapiens/hg19/hg19.fa`
    - Reference Genome Fasta Index: `/srv/gsfs0/shared_data/RefGenomes/H_sapiens/hg19/hg19.fa.fai`
    - Picard Tools Jar: `/srv/gsfs0/software/picard-tools/1.92/CollectInsertSizeMetrics.jar`
- **Email:** Update the email address in `#$ -M jadhav@stanford.edu` if using the scheduler notification.

## Usage

1.  **Prepare Sample File:**
    Create a text file (referenced in `conf.txt` as `mySampleFile`) containing the sample names, one per line.

    Example `samples.txt`:
    ```
    Sample1
    Sample2
    ```

2.  **Organize Input Data:**
    Ensure your raw FastQ files are in `myDATADIR` and follow the naming convention:
    - `${SampleName}_R1.fastq` (or `.fastq.gz`)
    - `${SampleName}_R2.fastq` (or `.fastq.gz`)

3.  **Run the Pipeline:**
    Execute the main script:
    ```bash
    ./ATAC_seq_preprocess.sh
    ```

    *Note: If running on a cluster, submit the job using your scheduler's submit command (e.g., `qsub ATAC_seq_preprocess.sh`).*

## Output Structure

The pipeline creates an `Analysis` directory in your `myPROJDIR` with the following structure:

```
Analysis/
├── trim/                  # Trimmed FastQ files
├── fastqc/                # FastQC reports
├── bowtie/                # Aligned SAM/BAM files
├── QC/                    # QC metrics, plots, filtered BAMs, bedGraphs, TDFs
└── Peaks/                 # MACS2 peak calls
```

## Quality Control Outputs
- **FastQC:** Basic read quality.
- **Insert Size Metrics:** Histogram of fragment sizes (Picard).
- **TSS Enrichment (V-plot):** Enrichment of reads around Transcription Start Sites (requires `parsed_hg19_RefSeq.merged.bed` in `ATAC_scripts`).
- **Library Complexity:** Yield estimates (Preseq).

## Applications
This pipeline has been used in the following publications:

1. "Epigenetic signature of PD-1+ TCF1+ CD8 T cells that act as resource cells during chronic viral infection and respond to PD-1 blockade"
   - *Proc Natl Acad Sci U S A*. 2022 Feb 22;119(8):e2117314119
   - DOI: [10.1073/pnas.1903520116](https://doi.org/10.1073/pnas.1903520116)
   - PMID: [31227606](https://pubmed.ncbi.nlm.nih.gov/31227606)
   - Used for analyzing T cell chromatin accessibility patterns

2. "PD-1 combination therapy with IL-2 modifies CD8+ T cell exhaustion program"
   - *Nature*. 2022 Oct;610(7933):737-743
   - DOI: [10.1038/s41586-022-05257-0](https://doi.org/10.1038/s41586-022-05257-0)
   - PMID: [36171288](https://pubmed.ncbi.nlm.nih.gov/36171288)
   - Applied for chromatin accessibility analysis in T cell exhaustion studies

## License
MIT License
