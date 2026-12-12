#!/bin/bash

# Script for shotgun metagenomic analysis
# This script is under development
# Author: Marcus V. C. Viana
# Date: 12/12/2026
#
# AI assistance: The code was iteratively improved and substantially rewritten
#   with Claude (Anthropic, Claude Opus 5.5, https://claude.ai).
#   The author defined the requirements, tools and parameters, and reviewed,
#   tested and validated all code.

############################################################
## SUMMARY OF SHOTGUN METAGENOME ANAYLSIS WORKFLOW (FROM SHORT-READS)
############################################################

# 1) Reads files and renaming
#     * Reads from NCBI SRA (sra-tools)
#     * Reads stored as local files
# 2) Raw reads quality assessment
#     * FastQC
#     * FastQC -> MultiQC
#     * SeqKit stats
# 3) Raw reads trimming
#     * Fastp
# 4) Trimmed reads quality assessment
#     * FastQC
#     * FastQC -> MultiQC
#     * SeqKit stats
# 5) Host decontamination (optional)
#     * NCBI Datasets
#     * Bwa-mem2 index
#     * Bwa-mem2 mem
#     * Bwa-mem2 reads
#     * Bwa-mem2 -> FastQC
#     * Bwa-mem2 -> FastQC -> MultiQC
#     * Bwa-mem2 -> SeqKit stats
# 6) Taxonomic abundance profile
#     * Kraken
#     * Kraken -> Bracken
#     * Kraken -> Bracken -> Comparison
#     * Kraken -> Bracken -> Krona
#     * MetaPhlAn
#     * MetaPhlAn -> Comparison
# 7) Metagenome assembly
#     * MEGAHIT
#     * MEGAHIT -> QUAST
# 8) Functional abundance profile and prophages
#     * Pybarrnap
#     * Aragorn
#     * Pyrodigal
#     * Pyrodigal -> AMRFinderPlus
#     * Pyrodigal -> dbCAN
#     * Pyrodigal -> eggNOG-mapper
#     * Pyrodigal -> VFDB (diamond)
# 9) Functional abundance profile of gene catalog
#     * MMseqs2 input (SeqKit)
#     * MMseqs2 easy-linclust
#     * MMseqs2 -> AMRFinderPlus
#     * MMseqs2 -> VFDB (diamond)
#     * MMseqs2 -> eggNOG-mapper
#     * MMseqs2 -> dbCAN
#     * MMseqs2 -> Salmon index
#     * MMseqs2 -> Salmon quant
# 10) Binning - Contig length filter and assembly distances
#     * SeqKit
#     * SeqKit -> Mash
# 11) Binning - Mapping and binning
#     * Minimap2 index
#     * Minimap2 -> COMEBin + SemiBin 2
# 12) Bin refinement
#     * Binette -> contig2bin tables
#     * Binette
#     * Binette -> merge reports
# 13) Bin quality filters, taxonomy and clustering
#     * CheckM2 from Binette
#     * GUNC
#     * QUAST
#     * GTDB-Tk
#     * dRep
# 14) Bin functional abundance profile
#     * Aragorn
#     * Pybarrnap
#     * Pyrodigal
#     * Pyrodigal -> AMRFinderPlus
#     * Pyrodigal -> VFDB (diamond)
#     * Pyrodigal -> eggNOG-mapper
#     * Pyrodigal -> dbCAN


############################################################
## Preparing input files
############################################################

# ## Metadata for sequencing reads from NCBI SRA

# 1. Create a **tab-separated file** named **"reads_accessions.tsv"**.
# 2. This file **must contain** the NCBI SRA **accession number** in the first column and the **sample name** in the second column. Other columns will be ignored.
# 3. **Do not use** special characters in the sample names.
# 4. Place the **"reads_accessions.tsv"** file in the working directory.

# ---

# ## Sequencing reads as local files

# 1. The sequencing reads must be in FASTQ format and compressed, with the suffixes `_1.fq.gz` and `_2.fq.gz`, or `_1.fastq.gz` and `_2.fastq.gz` or `_R1_001.fastq.gz` and `_R2_001.fastq.gz`
# 2. In the working directory, create the directory `1_reads/` and place the read files inside it.

# ---

# ## Metadata for samples

# 1. Create a tab-separated text file named `metagenomes.tsv` in the **working directory**, containing four columns in the following order. Any subsequent columns will be ignored:

# | Column | Description |
# | :--- | :--- |
# | **`sample`** | The sample name. |
# | **`ref_accession`** | The GenBank genome assembly ID of the reference genome. Used to register the specific version of the reference genome assembly. If the sample is not host-associated, use `NA`, `none`, or leave empty. |
# | **`ref_name`** | The species name of the reference genome. Use the same name as in the `ref_name` column of `ref_genomes_ids.tsv`. If the sample is not host-associated, use `NA`, `none`, or leave empty. |
# | **`isolation_source`** | The species name of the sample host (or isolation source). This will be used in the binning step. |

# ---

# ## Metadata for reference genomes from GenBank

# 1. Create a tab-separated text file named `ref_genomes_ids.tsv` containing the following columns in this order. Any subsequent columns will be ignored:

# | Column | Description |
# | :--- | :--- |
# | **`ref_accession`** | The GenBank genome assembly ID of the reference genome. Used to download the specific version of the reference genome assembly. |
# | **`ref_name`** | The species name of the reference genome. Must match the name used to create the BWA-MEM2 index. |


############################################################
# 0) Beginning of the script - Error handling and others
############################################################

############################################################
## Error handling

# Exit immediately if a command fails (returns a non-zero exit code)
set -e

# Ensure that a pipeline (command1 | command2) fails if any command in the pipe fails
set -o pipefail

############################################################
## Check if the 'conda' command is available on the system PATH

if command -v conda &> /dev/null; then
    # Locate the base Conda installation path
    CONDA_BASE=$(conda info --base)
    # Makes 'conda activate' available in the current subshell
    source "$CONDA_BASE/etc/profile.d/conda.sh"
else
    echo "✗  ERROR: The 'conda' command was not found." >&2
    echo "Ensure Conda or Miniconda is installed and configured in your PATH." >&2
    # Exit the script
    exit 1
fi

############################################################
##  Mark the start of a full pipeline run (fresh start or restart)

# Add a blank line before the header only when the log already exists and does not end with one
if [ -s 0_workflow_progress.log ] && [ -n "$(tail -n 1 0_workflow_progress.log)" ]; then
    echo "" >> 0_workflow_progress.log
fi

echo -e "════════════════════════════════════════════════════════
WORKFLOW STARTED @ $(date +'%Y-%m-%d %H:%M:%S')
════════════════════════════════════════════════════════\n" | tee -a 0_workflow_progress.log

############################################################
## Check for metadata files and validate consistency

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="0) Metadata check"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log

# Check if reads metadata file 'reads_accessions.tsv' exists and is not empty
if [ -f "reads_accessions.tsv" ]; then
    if [ ! -s "reads_accessions.tsv" ]; then
        echo "✗  ERROR: Metadata file for reads from NCBI SRA 'reads_accessions.tsv' exists but is empty!" | tee -a 0_workflow_progress.log
        exit 1
    fi
    echo "✔  Metadata file for reads from NCBI SRA 'reads_accessions.tsv' found and non-empty." | tee -a 0_workflow_progress.log
    # Remove Windows CRLF line endings
    sed -i 's/\r$//' reads_accessions.tsv
else
    echo "⚠️  Metadata file for reads from NCBI SRA 'reads_accessions.tsv' not found. Local files will be verified later." | tee -a 0_workflow_progress.log
fi

# Check if reference genome metadata file 'ref_genomes_ids.tsv' exists and is not empty
if [ -f "ref_genomes_ids.tsv" ]; then
    if [ ! -s "ref_genomes_ids.tsv" ]; then
        echo "✗  ERROR: Metadata file for reference genomes from GenBank 'ref_genomes_ids.tsv' exists but is empty!" | tee -a 0_workflow_progress.log
        exit 1
    fi
    echo "✔  Metadata file for reference genomes from GenBank 'ref_genomes_ids.tsv' found and non-empty." | tee -a 0_workflow_progress.log
    # Remove Windows CRLF line endings
    sed -i 's/\r$//' ref_genomes_ids.tsv
else
    echo "⚠️  Metadata file for reference genomes from GenBank 'ref_genomes_ids.tsv' not found. Reference genomes will not be downloaded." | tee -a 0_workflow_progress.log
fi

# Check if sample metadata file 'metagenomes.tsv' exists and is not empty
if [ ! -s "metagenomes.tsv" ]; then
    echo "✗  ERROR: Metadata file for samples 'metagenomes.tsv' not found or is empty!" | tee -a 0_workflow_progress.log
    exit 1
else
    echo "✔  Metadata file for samples 'metagenomes.tsv' found and non-empty." | tee -a 0_workflow_progress.log
    sed -i 's/\r$//' metagenomes.tsv
fi

# Validate consistency between metagenomes.tsv and ref_genomes_ids.tsv
has_host_samples=0
missing_hosts=0

while IFS=$'\t' read -r sample ref_accession ref_name isolation_source others; do
    [ -z "$sample" ] && continue

    ref_clean="${ref_name,,}"
    # If the sample has an associated host
    if [[ -n "$ref_clean" && ! "$ref_clean" =~ ^(na|none|-)$ ]]; then
        has_host_samples=1

        # If the reference genomes file does not exist or is empty OR if the host is not listed in it
        if [ ! -s "ref_genomes_ids.tsv" ]; then
            echo "✗  ERROR: Sample '${sample}' requires host '${ref_name}' according to 'metagenomes.tsv', but 'ref_genomes_ids.tsv' does not exist or is empty!" | tee -a 0_workflow_progress.log
            missing_hosts=$((missing_hosts + 1))
        elif ! awk -F'\t' -v ref="$ref_name" '$2 == ref {found=1} END {exit !found}' ref_genomes_ids.tsv; then
            echo "✗  ERROR: Sample '${sample}' requires host '${ref_name}' according to 'metagenomes.tsv', but this host was not found in 'ref_genomes_ids.tsv'!" | tee -a 0_workflow_progress.log
            missing_hosts=$((missing_hosts + 1))
        fi
    fi
done < <(tr -d '\r' < metagenomes.tsv | awk '1')

if [ "$missing_hosts" -gt 0 ]; then
    echo "✗  ERROR: Found $missing_hosts host inconsistency(ies). Please fix the metadata table before proceeding." | tee -a 0_workflow_progress.log
    exit 1
fi

if [ "$has_host_samples" -eq 0 ]; then
    echo "⚠️  No host-associated samples were found in 'metagenomes.tsv'. Decontamination step will be skipped." | tee -a 0_workflow_progress.log
fi

# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 1) Reads files and renaming
############################################################

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="1) Reads files and renaming"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

############################################################
## 1.1) Reads from NCBI SRA (SRA Tools)

# Avoid literal glob pattern
shopt -s nullglob

# Delete previous file of not used reads
rm -f 1_reads_not_pe.tsv

# Verify the presence of the file reads_accessions.tsv with a list of accessions
if [ -f reads_accessions.tsv ]; then
    echo "✔  The file reads_accessions.tsv was found. The sequencing reads will be downloaded."

    # Create output directory
    mkdir -p 1_reads

    # SRA Tools
    # Activate Conda environment
    conda activate sra-tools

    # Loop through file lines
    tr -d '\r' < reads_accessions.tsv |  awk '1'| \
    while IFS=$'\t' read -r accession sample others; do

        # Check for valid, complete paired-end or single-end output
        paired_ok=0
        single_ok=0
        if [ -f "1_reads/${sample}_1.fq.gz" ] && [ -f "1_reads/${sample}_2.fq.gz" ] \
            && gzip -t "1_reads/${sample}_1.fq.gz" 2>/dev/null && gzip -t "1_reads/${sample}_2.fq.gz" 2>/dev/null; then
            paired_ok=1
        elif [ -f "1_reads/${sample}.fq.gz" ] && gzip -t "1_reads/${sample}.fq.gz" 2>/dev/null; then
            single_ok=1
        fi

        if [ "$paired_ok" -eq 1 ]; then
            echo "✔  Sample $sample paired files found and valid. Skipping download."
        elif [ "$single_ok" -eq 1 ]; then
            echo "✔  Sample $sample single-end file found and valid. Skipping download."
        else
            echo "▶  Downloading sample: $sample (accession: $accession)"

            # Remove any incomplete/corrupted files and leftover intermediates from a previous interrupted run
            rm -f "1_reads/${sample}_1.fq.gz" "1_reads/${sample}_2.fq.gz" "1_reads/${sample}.fq.gz"
            rm -rf "1_reads/${accession}"
            rm -f "1_reads/${accession}"*.fastq "1_reads/${accession}"*.fastq.gz

            # Run prefetch
            prefetch -p -O 1_reads "${accession}"

# Run fasterq-dump and file processing inside a subshell
            (
                cd 1_reads || exit 1

                # Run fasterq-dump
                fasterq-dump \
                    --threads $(nproc --ignore=1) \
                    -p \
                    --split-files "${accession}" \
                    -O .

                # Delete temporary directories
                rm -rf "${accession}"

                # Compress files
                echo "Compressing fastq files."
                pigz -p $(nproc --ignore=1) ${accession}*.fastq

                # Check if the reads are paired-end
                if [ -f "${accession}_1.fastq.gz" ] && [ -f "${accession}_2.fastq.gz" ] \
                    && gzip -t "${accession}_1.fastq.gz" 2>/dev/null && gzip -t "${accession}_2.fastq.gz" 2>/dev/null; then
                    echo "Sample ${sample} has paired-end reads."
                    echo "Renaming files."
                    mv "${accession}_1.fastq.gz" "${sample}_1.fq.gz"
                    mv "${accession}_2.fastq.gz" "${sample}_2.fq.gz"

                # Check if the reads are single-end
                elif [ -f "${accession}.fastq.gz" ] && gzip -t "${accession}.fastq.gz" 2>/dev/null; then
                    echo "Sample ${sample} has single-end reads."
                    echo "Renaming file."
                    mv "${accession}.fastq.gz" "${sample}.fq.gz"
                    echo "Warning: this script only uses paired-end reads. This file will not be used."
                    echo -e "${accession}\t${sample}.fq.gz" >> ../1_reads_not_pe.tsv

                else
                    echo "Warning: no valid output produced for sample ${sample} (accession: ${accession}). It will be retried on the next run."
                    rm -f "${accession}"*.fastq.gz
                fi
            )
        fi
    done
    echo "✔  Download process complete."
    # Deactivate Conda environment
    conda deactivate
else
    echo "⚠️  The file reads_accessions.tsv was not found. Proceeding using local files."
fi

############################################################
## 1.2) Reads stored as local files

# Checking wether the directory 1_reads exists
if [ ! -d 1_reads ]; then
    echo "✗  ERROR: The reads directory '1_reads' was not found" | tee -a 0_workflow_progress.log
    echo "Please create it and put the files in it"
    exit 1
fi

shopt -s nullglob

# Check and rename Illumina standard format (*_R1_001.fastq.gz to *_1.fq.gz)
r1_files=(1_reads/*_R1_001.fastq.gz)
if [ ${#r1_files[@]} -gt 0 ]; then
    echo "Found files in the format *_R1_001.fastq.gz and *_R2_001.fastq.gz" | tee -a 0_workflow_progress.log
    echo "Renaming them to the format *_1.fq.gz and *_2.fq.gz..." | tee -a 0_workflow_progress.log

    rename 's/_R1_001\.fastq\.gz/_1.fq.gz/; s/_R2_001\.fastq\.gz/_2.fq.gz/' 1_reads/*.fastq.gz 2>/dev/null

    r1_md5_files=(1_reads/*_R1_001.fastq.gz.md5)
    if [ ${#r1_md5_files[@]} -gt 0 ]; then
        # .md5 content references the data filename, not the .md5 filename itself
        sed -i 's/_R1_001\.fastq\.gz/_1.fq.gz/; s/_R2_001\.fastq\.gz/_2.fq.gz/' 1_reads/*.md5 2>/dev/null
        rename 's/_R1_001\.fastq\.gz\.md5/_1.fq.gz\.md5/; s/_R2_001\.fastq\.gz\.md5/_2.fq.gz\.md5/' 1_reads/*.fastq.gz.md5 2>/dev/null
    fi
fi

# Check and rename *.fastq.gz to *.fq.gz
fastq_files=(1_reads/*_1.fastq.gz)
if [ ${#fastq_files[@]} -gt 0 ]; then
    echo "Found files in the format *_1.fastq.gz and *_2.fastq.gz" | tee -a 0_workflow_progress.log
    echo "Renaming them and their pairs to the format *_1.fq.gz and *_2.fq.gz..." | tee -a 0_workflow_progress.log

    rename 's/\.fastq\.gz$/.fq.gz/' 1_reads/*.fastq.gz 2>/dev/null

    md5_files=(1_reads/*_1.fastq.gz.md5)
    if [ ${#md5_files[@]} -gt 0 ]; then
        sed -i 's/\_1.fastq\.gz$/\_1.fq.gz/; s/\_2.fastq\.gz$/\_2.fq.gz/' 1_reads/*.md5 2>/dev/null
        rename 's/\_1.fastq\.gz\.md5$/\_1.fq.gz\.md5/; s/\_2.fastq\.gz\.md5$/\_2.fq.gz\.md5/' 1_reads/*.fastq.gz.md5 2>/dev/null
    fi
fi

# Verify the presence, names, and pairing of input files
echo "Checking the presence, names, and pairing of input files..." | tee -a 0_workflow_progress.log

files_found=0
missing_pairs=0
fq_files=(1_reads/*_1.fq.gz)

if [ ${#fq_files[@]} -gt 0 ]; then
    files_found=1
    for r1 in "${fq_files[@]}"; do
        r2="${r1/_1.fq.gz/_2.fq.gz}"
        if [ ! -f "$r2" ]; then
            echo "✗  Expected pair file '${r2}' not found!"
            missing_pairs=1
        fi
    done
fi

if [ "$files_found" -eq 0 ]; then
    echo "✗  ERROR: No read files matching 'samplename_1.fq.gz' were found in '1_reads'." | tee -a 0_workflow_progress.log
    exit 1
fi
if [ "$missing_pairs" -eq 1 ]; then
    echo "✗  ERROR: The script requires matching read pairs (*_1.fq.gz and *_2.fq.gz) for all samples." | tee -a 0_workflow_progress.log
    echo "Please rename or add the missing pair files into '1_reads'."
    exit 1
fi
echo "✔  All read files verified successfully and paired properly." | tee -a 0_workflow_progress.log

############################################################
## Verify that every sample in metagenomes.tsv has matching read files in 1_reads

echo "Verify that every sample in metagenomes.tsv has matching read files in 1_reads" | tee -a 0_workflow_progress.log
missing_reads=0
while IFS=$'\t' read -r sample ref_accession ref_name isolation_source others; do
    [ -z "$sample" ] && continue
    if [ ! -f "1_reads/${sample}_1.fq.gz" ] || [ ! -f "1_reads/${sample}_2.fq.gz" ]; then
        echo "✗  ERROR: Sample '${sample}' listed in metagenomes.tsv has no matching read files (expected 1_reads/${sample}_1.fq.gz and 1_reads/${sample}_2.fq.gz)." | tee -a 0_workflow_progress.log
        missing_reads=$((missing_reads + 1))
    fi
done < <(tr -d '\r' < metagenomes.tsv | awk '1')

if [ "$missing_reads" -gt 0 ]; then
    echo "✗  ERROR: Found $missing_reads sample(s) in metagenomes.tsv without matching read files in 1_reads/. Please fix the sample names in metagenomes.tsv or the read file names before proceeding." | tee -a 0_workflow_progress.log
    exit 1
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
# 2) Raw reads quality assessment
############################################################

############################################################
## 2.1) FastQC

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="2) FastQC"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "2_fastqc.tar.gz" ] && [ -f "2_fastqc.tar.gz.md5" ] && md5sum -c "2_fastqc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (2_fastqc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo,
    # since FastQC runs as a single call over all files and has no reliable per-file resume here.
    if [ -d "2_fastqc" ]; then
        echo "${workflow_step}: Found incomplete 2_fastqc directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "2_fastqc"
    fi
    rm -f "2_fastqc.tar.gz" "2_fastqc.tar.gz.md5"

    # Guard against empty input
    reads_files=(1_reads/*.gz)
    if [ ${#reads_files[@]} -eq 0 ]; then
        echo "✗  ERROR: No .gz files found in 1_reads/ for FastQC." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Create an output directory
    mkdir -p 2_fastqc

    # Activate Conda environment
    conda activate fastqc
    # Run main software
    fastqc -t $(nproc --ignore=1) "${reads_files[@]}" --outdir 2_fastqc
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="2_fastqc.tar.gz"
    itens_to_compress=(2_fastqc)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 2.2) FastQC -> MultiQC

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="2) MultiQC"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "2_fastqc_multiqc.tar.gz" ] && [ -f "2_fastqc_multiqc.tar.gz.md5" ] && md5sum -c "2_fastqc_multiqc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (2_fastqc_multiqc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
    # Clean up 2_fastqc too, since a completed MultiQC step means it's no longer needed
    rm -rf "2_fastqc" "2_fastqc.tar.gz.md5.bak" 2>/dev/null
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo.
    if [ -d "2_fastqc_multiqc" ]; then
        echo "${workflow_step}: Found incomplete 2_fastqc_multiqc directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "2_fastqc_multiqc"
    fi
    rm -f "2_fastqc_multiqc.tar.gz" "2_fastqc_multiqc.tar.gz.md5"

    # Check for the presence of the input files
    fastqc_zips=(2_fastqc/*_fastqc.zip)
    if [ ${#fastqc_zips[@]} -eq 0 ]; then
        echo "✗  ERROR: No *_fastqc.zip files found in 2_fastqc/ for MultiQC." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate multiqc
    # Run main software
    multiqc "${fastqc_zips[@]}" --outdir 2_fastqc_multiqc
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="2_fastqc_multiqc.tar.gz"
    itens_to_compress=(2_fastqc_multiqc)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 2_fastqc 2_fastqc_multiqc
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 2.3) SeqKit stats

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="2) SeqKit stats"
# Input directory and output file of this step
input_dir="1_reads"
output_file="2_seqkit_stats.tsv"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "${output_file}" ] && [ -f "${output_file}.md5" ] && md5sum -c "${output_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${output_file} verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Guard against empty input (same glob that is passed to seqkit below)
    reads_files=("${input_dir}"/*.fq.gz)
    if [ ${#reads_files[@]} -eq 0 ]; then
        echo "✗  ERROR: No .fq.gz files found in ${input_dir}/ for Seqkit." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate seqkit
    # Run main software
    seqkit stats -a -b -T "${input_dir}"/*.fq.gz > "${output_file}"
    # Deactivate Conda environment
    conda deactivate

    # Check that there is exactly one row per input file
    expected_rows=${#reads_files[@]}
    actual_rows=$(( $(wc -l < "${output_file}") - 1 ))
    if [ "${actual_rows}" -ne "${expected_rows}" ]; then
        echo "✗  ERROR: ${output_file}: expected ${expected_rows} rows but got ${actual_rows} (check the [ERRO] message above; test the files with 'gzip -t')" | tee -a 0_workflow_progress.log
        rm -f "${output_file}"
        exit 1
    fi

    # Generate checksum file of the output file
    md5sum "${output_file}" > "${output_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${output_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${output_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 3) Raw reads trimming
############################################################

############################################################
## 3.1) Fastp

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="3) Fastp"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the loop running time
start_time=$SECONDS

# Create an output directory
mkdir -p 3_fastp

# Calculate sample size
i=1
r1_files=(1_reads/*_1.fq.gz)
sample_count=${#r1_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 1_reads/*_1.fq.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample, so the compression/checksum
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate fastp
# Loop through a list of sample files
for r1 in "${r1_files[@]}"; do

    # Obtain r2 path
    r2="${r1/_1.fq.gz/_2.fq.gz}"
    # Extract r1 file name
    r1filename=${r1##*/}
    # Extract sample name (using known suffix instead of first-underscore split)
    sample=${r1filename%_1.fq.gz}

    # Skip sample if trimmed output already exists and is valid
    out1="3_fastp/${sample}_trimmed_1.fq.gz"
    out2="3_fastp/${sample}_trimmed_2.fq.gz"
    if [ -f "$out1" ] && [ -f "$out2" ] && gzip -t "$out1" 2>/dev/null && gzip -t "$out2" 2>/dev/null; then
        echo "${workflow_step} output files already exist and are valid for sample: $sample. Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$out1" ] || [ -f "$out2" ] || [ -f "3_fastp/${sample}_trimmed_fastp.html" ] || [ -f "3_fastp/${sample}_trimmed_fastp.json" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$out1" "$out2" "3_fastp/${sample}_trimmed_fastp.html" "3_fastp/${sample}_trimmed_fastp.json"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    echo "${workflow_step} - Read 1 file: ${r1}"
    echo "${workflow_step} - Read 2 file: ${r2}"
    # Start counting the loop running time
    loop_start_time=$SECONDS

    # Run main software
    fastp \
        --thread $(nproc --ignore=1) \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --trim_poly_x \
        --cut_front \
        --cut_tail \
        --cut_window_size 4 \
        --cut_mean_quality 20 \
        --length_required 50 \
        --overrepresentation_analysis \
        --in1 "$r1" \
        --in2 "$r2" \
        --out1 "$out1" \
        --out2 "$out2" \
        --html "3_fastp/${sample}_trimmed_fastp.html" \
        --json "3_fastp/${sample}_trimmed_fastp.json"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="3_fastp.tar.gz"
itens_to_compress=(3_fastp/*.json 3_fastp/*.html)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Generate checksum files for the reads
(cd 3_fastp && for file in *.gz; do
    [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
    echo "Processing checksum of file: ${file}"
    md5sum ${file} > ${file}.md5
done) | tee -a 0_workflow_progress.log
# Check file integrity
echo "${workflow_step}: Checking file integrity of reads" | tee -a 0_workflow_progress.log
(cd 3_fastp && md5sum -c *.md5) | tee -a 0_workflow_progress.log

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 4) Trimmed reads quality assessment
############################################################

############################################################
## 4.1) FastQC

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="4) FastQC"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "4_fastqc.tar.gz" ] && [ -f "4_fastqc.tar.gz.md5" ] && md5sum -c "4_fastqc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (4_fastqc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Remove a previous interrupted run
    if [ -d "4_fastqc" ]; then
        echo "${workflow_step}: Found incomplete 4_fastqc directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "4_fastqc"
    fi
    rm -f "4_fastqc.tar.gz" "4_fastqc.tar.gz.md5"

    # Guard against empty input
    reads_files=(3_fastp/*.gz)
    if [ ${#reads_files[@]} -eq 0 ]; then
        echo "✗  ERROR: No .gz files found in 3_fastp/ for FastQC." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Create an output directory
    mkdir -p 4_fastqc

    # Activate Conda environment
    conda activate fastqc
    # Run main software
    fastqc -t $(nproc --ignore=1) "${reads_files[@]}" --outdir 4_fastqc
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="4_fastqc.tar.gz"
    itens_to_compress=(4_fastqc)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 4.2) FastQC -> MultiQC

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="4) MultiQC"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "4_fastqc_multiqc.tar.gz" ] && [ -f "4_fastqc_multiqc.tar.gz.md5" ] && md5sum -c "4_fastqc_multiqc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (4_fastqc_multiqc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Remove a previous interrupted run
    if [ -d "4_fastqc_multiqc" ]; then
        echo "${workflow_step}: Found incomplete 4_fastqc_multiqc directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "4_fastqc_multiqc"
    fi
    rm -f "4_fastqc_multiqc.tar.gz" "4_fastqc_multiqc.tar.gz.md5"

    # Guard against an empty glob before calling multiqc with no input
    fastqc_zips=(4_fastqc/*_fastqc.zip)
    if [ ${#fastqc_zips[@]} -eq 0 ]; then
        echo "✗  ERROR: No *_fastqc.zip files found in 4_fastqc/ for MultiQC." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate multiqc
    # Run main software
    multiqc "${fastqc_zips[@]}" --outdir 4_fastqc_multiqc
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="4_fastqc_multiqc.tar.gz"
    itens_to_compress=(4_fastqc_multiqc)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 4_fastqc 4_fastqc_multiqc
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 4.3) SeqKit stats

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="4) SeqKit stats"
# Input directory and output file of this step
input_dir="3_fastp"
output_file="4_seqkit_stats.tsv"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "${output_file}" ] && [ -f "${output_file}.md5" ] && md5sum -c "${output_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${output_file} verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Guard against empty input (same glob that is passed to seqkit below)
    reads_files=("${input_dir}"/*.fq.gz)
    if [ ${#reads_files[@]} -eq 0 ]; then
        echo "✗  ERROR: No .fq.gz files found in ${input_dir}/ for Seqkit." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate seqkit
    # Run main software
    seqkit stats -a -b -T "${input_dir}"/*.fq.gz > "${output_file}"
    # Deactivate Conda environment
    conda deactivate

    # Check that there is exactly one row per input file
    expected_rows=${#reads_files[@]}
    actual_rows=$(( $(wc -l < "${output_file}") - 1 ))
    if [ "${actual_rows}" -ne "${expected_rows}" ]; then
        echo "✗  ERROR: ${output_file}: expected ${expected_rows} rows but got ${actual_rows} (check the [ERRO] message above; test the files with 'gzip -t')" | tee -a 0_workflow_progress.log
        rm -f "${output_file}"
        exit 1
    fi

    # Generate checksum file of the output file
    md5sum "${output_file}" > "${output_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${output_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${output_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 5) Host decontamination
############################################################

############################################################
## 5.1) NCBI Datasets (Download reference genomes)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="5) NCBI Datasets"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create output directory
mkdir -p 5_ref_genomes

# Check if ref_genomes_ids.tsv exists before running the step
if [ ! -f "ref_genomes_ids.tsv" ]; then
    echo "⚠️  ${workflow_step}: Reference genome(s) metadata file 'ref_genomes_ids.tsv' not found. Skipping reference genome(s) download." | tee -a 0_workflow_progress.log
    echo "⚠️  The workflow will assume that all samples are not host-associated." | tee -a 0_workflow_progress.log
else
    # Remove Windows CRLF line endings in-place
    sed -i 's/\r$//' ref_genomes_ids.tsv

    # Check whether every reference listed in ref_genomes_ids.tsv already has a valid final file
    all_present=1
    while IFS=$'\t' read -r ref_accession ref_name others; do
        [ -z "$ref_accession" ] && continue
        if [ -f "5_ref_genomes/${ref_accession}.fasta" ] && [ -s "5_ref_genomes/${ref_accession}.fasta" ]; then
            continue
        elif [ -f "5_ref_genomes/${ref_accession}.fasta.gz" ] && gzip -t "5_ref_genomes/${ref_accession}.fasta.gz" 2>/dev/null; then
            continue
        else
            all_present=0
            break
        fi
    done < <(tr -d '\r' < ref_genomes_ids.tsv | awk '1')

    if [ "$all_present" -eq 1 ]; then
        echo "${workflow_step} all reference genomes already present and valid. Skipping step." | tee -a 0_workflow_progress.log
    else
        # Remove a previous interrupted run
        echo "${workflow_step}: Reference genome(s) not found or incomplete. Downloading all reference genomes." | tee -a 0_workflow_progress.log
        rm -rf 5_ref_genomes genome_data.zip ncbi_dataset README.md md5sum.txt
        mkdir -p 5_ref_genomes

        # Activate Conda environment
        conda activate datasets
        # Download compressed dehydrated directory. Pass accessions (first column) directly as arguments
        datasets download genome accession \
            $(cut -f1 ref_genomes_ids.tsv) \
            --include genome \
            --dehydrated \
            --filename genome_data.zip
        # Unzip genome_data.tar.gz
        unzip genome_data.zip
        # Rehydrate directory
        datasets rehydrate --directory .
        # Deactivate Conda environment
        conda deactivate
        # Move assembly files to 5_ref_genomes
        mv ncbi_dataset/data/*/*.fna 5_ref_genomes
        # Remove sufix from file names and change file extension
        cd 5_ref_genomes
        rename 's/(.*?_.*?)_.*/$1.fasta/' *.fna
        cd ..
        # Delete temporary files and directory
        rm -rf genome_data.zip ncbi_dataset README.md md5sum.txt

        # Compress reference genome files
        echo "Compressing reference genomes files" | tee -a 0_workflow_progress.log
        for file in 5_ref_genomes/*.fasta; do
            [ -f "$file" ] || continue
            pigz -p $(nproc --ignore=1) "${file}"
        done
        # Generate checksum files for the reference genomes
        (cd 5_ref_genomes && for file in *.fasta.gz; do
            [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
            echo "Processing checksum of file: ${file}"
            md5sum ${file} > ${file}.md5
        done) | tee -a 0_workflow_progress.log
        # Check file integrity
        echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
        (cd 5_ref_genomes && md5sum -c *.md5) | tee -a 0_workflow_progress.log
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 5.2) Bwa-mem2 index

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="5) Bwa-mem2 index"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip the whole step if it already completed successfully (aggregate checksum present and valid)
if [ -f "5_bwa_index.md5" ] && md5sum -c "5_bwa_index.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (5_bwa_index.md5 verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Check if ref_genomes_ids.tsv exists before proceeding
    if [ ! -f "ref_genomes_ids.tsv" ]; then
        echo "⚠️  ${workflow_step}: Reference genome(s) metadata file 'ref_genomes_ids.tsv' not found. Skipping index(es) creation." | tee -a 0_workflow_progress.log
        echo "⚠️  The workflow will assume that all samples are not host-associated" | tee -a 0_workflow_progress.log
    else
        # Remove Windows CRLF line endings in-place
        sed -i 's/\r$//' ref_genomes_ids.tsv

        # Create output directory
        mkdir -p 5_bwa_index

        # Activate Conda environment
        conda activate bwa-mem2

        # Loop through a list of file lines (Species as index name)
        while IFS=$'\t' read -r ref_accession ref_name others; do

            # Skip blank/malformed lines
            [ -z "$ref_accession" ] && continue

            # Skip reference if its index files already exist and look complete
            idx_prefix="5_bwa_index/${ref_name}/${ref_name}"
            if [ -f "${idx_prefix}.0123" ] && [ -f "${idx_prefix}.bwt.2bit.64" ] && [ -f "${idx_prefix}.ann" ] \
                && [ -f "${idx_prefix}.amb" ] && [ -f "${idx_prefix}.pac" ]; then
                echo "${workflow_step} index already exists and looks complete for reference: ${ref_name}. Skipping."
                continue
            elif [ -d "5_bwa_index/${ref_name}" ]; then
                echo "${workflow_step} found incomplete index for reference: ${ref_name}. Removing partial files and reprocessing."
                rm -rf "5_bwa_index/${ref_name}"
            fi

            # Inform current sample
            echo "▶  ${workflow_step} - ${ref_name} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
            # Start counting the running time
            loop_start_time=$SECONDS

            # Create output directory
            mkdir -p "5_bwa_index/${ref_name}"

            # Run main software (bwa-mem2 reads gzip-compressed references natively)
            bwa-mem2 index \
                -p "5_bwa_index/${ref_name}/${ref_name}" \
                "5_ref_genomes/${ref_accession}.fasta.gz"

            # Stop counting the running time
            loop_elapsed_time=$((SECONDS - $loop_start_time))
            # Calculate the running time
            loop_hours=$((loop_elapsed_time / 3600))
            loop_minutes=$(((loop_elapsed_time % 3600) / 60))
            loop_seconds=$((loop_elapsed_time % 60))
            loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
            # Show the running time
            echo "✔  $workflow_step - $ref_name @ $(date +'%Y-%m-%d %H:%M:%S') - Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

        done < <(tr -d '\r' < ref_genomes_ids.tsv | awk '1')

        # Deactivate Conda environment
        conda deactivate

        # Abort if no index file was produced (e.g. metadata loop did not run)
        if [ -z "$(find 5_bwa_index -type f 2>/dev/null)" ]; then
            echo "✗  ERROR: ${workflow_step}: no index files were created in 5_bwa_index/. Check ref_genomes_ids.tsv." | tee -a 0_workflow_progress.log
            rm -f 5_bwa_index.md5
            exit 1
        fi
        # Generate a checksum file for the indexes
        find 5_bwa_index -type f -exec md5sum {} + > 5_bwa_index.md5
        # Check file integrity
        echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
        md5sum -c 5_bwa_index.md5 | tee -a 0_workflow_progress.log
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 5.3) Bwa-mem2 mem

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="5) Bwa-mem2 mem"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Check if metagenomes.tsv exists
if [ ! -f "metagenomes.tsv" ]; then
    echo "✗  ${workflow_step}: File 'metagenomes.tsv' not found!" | tee -a 0_workflow_progress.log
    exit 1
fi

# Remove Windows CRLF line endings in-place
sed -i 's/\r$//' metagenomes.tsv

# Create output directory
mkdir -p 5_bwa_reads

# Calculate sample size
i=1
sample_count=$(awk 'END {print NR}' metagenomes.tsv)

# Activate conda environment
conda activate bwa-mem2
# Loop through a list of file lines
tr -d '\r' < metagenomes.tsv |  awk '1' | \
while IFS=$'\t' read -r sample ref_accession ref_name isolation_source others; do

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} from ${ref_name} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Check fastp timmed reads
    r1_input_file="3_fastp/${sample}_trimmed_1.fq.gz"
    r2_input_file="3_fastp/${sample}_trimmed_2.fq.gz"
    if [ ! -f "$r1_input_file" ] || [ ! -f "$r2_input_file" ]; then
        echo "✗  ${workflow_step}: Trimmed reads not found for sample '${sample}' (expected ${r1_input_file} and ${r2_input_file}). Check that the 'sample' name in metagenomes.tsv matches the fastp output file name for this sample. Aborting workflow." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Output files are the same regardless of whether the sample is host-associated
    r1_output_file="5_bwa_reads/${sample}_trimmed_nohost_1.fq.gz"
    r2_output_file="5_bwa_reads/${sample}_trimmed_nohost_2.fq.gz"

    # Check if the sample is host-associated
    ref_clean="${ref_name,,}"
    # Check if empty OR equal to na, none, or -
    if [[ -z "$ref_clean" || "$ref_clean" =~ ^(na|none|-)$ ]]; then
        # Skip if the symlinks already exist and resolve to a valid target
        if [ -e "$r1_output_file" ] && [ -e "$r2_output_file" ]; then
            echo "${workflow_step}: ${sample} is not host-associated and symlinks already exist. Skipping sample." | tee -a 0_workflow_progress.log
            i=$((i + 1))
            continue
        fi
        # Remove any leftover broken/partial links before relinking
        rm -f "$r1_output_file" "$r2_output_file"
        # Paths are relative to 5_bwa_reads/, so go up one level to reach 3_fastp/
        ln -s "../${r1_input_file}" "$r1_output_file"
        ln -s "../${r2_input_file}" "$r2_output_file"
        i=$((i + 1))
        continue
    fi

    # Check if the reference index exists
    index_prefix="5_bwa_index/${ref_name}/${ref_name}"
    if [ ! -f "${index_prefix}.bwt.2bit.64" ]; then
        echo "✗  ${workflow_step}: Index not found for reference: ${ref_name} (${index_prefix}.bwt.2bit.64). Aborting workflow." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Skip sample if output files already exist and are valid
    if [ -f "$r1_output_file" ] && [ -f "$r2_output_file" ] \
        && gzip -t "$r1_output_file" 2>/dev/null && gzip -t "$r2_output_file" 2>/dev/null; then
        r1_lines=$(zcat "$r1_output_file" | wc -l)
        r2_lines=$(zcat "$r2_output_file" | wc -l)
        if [ "$r1_lines" -gt 0 ] && [ $((r1_lines % 4)) -eq 0 ] && [ "$r1_lines" -eq "$r2_lines" ] \
            && ! zcat "$r1_output_file" | awk 'NR%4==0' | LC_ALL=C grep -qP '[^\x21-\x7e]' \
            && ! zcat "$r2_output_file" | awk 'NR%4==0' | LC_ALL=C grep -qP '[^\x21-\x7e]'; then
            echo "${workflow_step} output file already exists and is valid for sample: $sample. Skipping sample."
            i=$((i + 1))
            continue
        else
            echo "${workflow_step} found corrupted output for sample: $sample (passed gzip integrity but failed FASTQ content validation). Removing and reprocessing." | tee -a 0_workflow_progress.log
            rm -f "$r1_output_file" "$r2_output_file" \
                "5_bwa_reads/${sample}_alignment.log" \
                "5_bwa_reads/${sample}_nofilter_flagstat.txt" \
                "5_bwa_reads/${sample}_hostfilter_flagstat.txt" \
                "5_bwa_reads/${r1_output_file##*/}.md5" \
                "5_bwa_reads/${r2_output_file##*/}.md5"
        fi
    elif [ -f "$r1_output_file" ] || [ -f "$r2_output_file" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing." | tee -a 0_workflow_progress.log
        rm -f "$r1_output_file" "$r2_output_file" \
            "5_bwa_reads/${sample}_alignment.log" \
            "5_bwa_reads/${sample}_nofilter_flagstat.txt" \
            "5_bwa_reads/${sample}_hostfilter_flagstat.txt" \
            "5_bwa_reads/${r1_output_file##*/}.md5" \
            "5_bwa_reads/${r2_output_file##*/}.md5"
    fi

    # Unique temp-file prefix for samtools sort, scoped to this sample.
    sort_tmp_prefix="5_bwa_reads/${sample}_sort_tmp"
    # Remove leftover samtools sort temp files from a previous interrupted run
    rm -f "${sort_tmp_prefix}".*.bam

    # Run main software (without intermediate files)
    bwa-mem2 mem \
        -t $(nproc --ignore=1) \
        "5_bwa_index/${ref_name}/${ref_name}" \
        "$r1_input_file" \
        "$r2_input_file" \
        2> "5_bwa_reads/${sample}_alignment.log" \
        | tee >(samtools flagstat - > "5_bwa_reads/${sample}_nofilter_flagstat.txt") \
        | samtools view -h -b -f 12 -@ $(nproc --ignore=1) - \
        | tee >(samtools flagstat - > "5_bwa_reads/${sample}_hostfilter_flagstat.txt") \
        | samtools sort -n -T "$sort_tmp_prefix" -@ $(nproc --ignore=1) - \
        | samtools fastq -c 6 \
        -1 "$r1_output_file" \
        -2 "$r2_output_file" \
        -0 /dev/null \
        -s /dev/null \
        -@ $(nproc --ignore=1) \
        -

    # Clean up any leftover samtools sort temp files
    rm -f "${sort_tmp_prefix}".*.bam

    # Validate reads files; any failure stops the workflow, so a sample is never silently dropped
    validation_error=""
    if ! gzip -t "$r1_output_file" 2>> 5_bwa_reads_corrupted.txt; then
        validation_error="R1 failed gzip integrity check"
    elif ! gzip -t "$r2_output_file" 2>> 5_bwa_reads_corrupted.txt; then
        validation_error="R2 failed gzip integrity check"
    else
        r1_lines=$(zcat "$r1_output_file" | wc -l)
        r2_lines=$(zcat "$r2_output_file" | wc -l)
        if [ "$r1_lines" -eq 0 ] || [ $((r1_lines % 4)) -ne 0 ] || [ "$r1_lines" -ne "$r2_lines" ]; then
            validation_error="inconsistent read counts (R1 lines: ${r1_lines}, R2 lines: ${r2_lines})"
        elif zcat "$r1_output_file" | awk 'NR%4==0' | LC_ALL=C grep -qP '[^\x21-\x7e]' \
            || zcat "$r2_output_file" | awk 'NR%4==0' | LC_ALL=C grep -qP '[^\x21-\x7e]'; then
            validation_error="invalid quality byte(s) outside the printable ASCII range"
        fi
    fi
    if [ -n "$validation_error" ]; then
        echo "✗ ERROR — ${workflow_step}: ${sample}: ${validation_error}. Output removed; rerun the script." | tee -a 0_workflow_progress.log
        rm -f "$r1_output_file" "$r2_output_file"
        exit 1
    fi

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

# Generate checksum files for the reads (skip files already verified against an existing .md5)
(cd 5_bwa_reads && for file in *.gz; do
    [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
    echo "Processing checksum of file: ${file}"
    md5sum ${file} > ${file}.md5
done) | tee -a 0_workflow_progress.log
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
(cd 5_bwa_reads && md5sum -c *.md5) | tee -a 0_workflow_progress.log

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 5.4) Bwa-mem2 -> FastQC

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="5) FastQC"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "5_bwa_reads_fastqc.tar.gz" ] && [ -f "5_bwa_reads_fastqc.tar.gz.md5" ] && md5sum -c "5_bwa_reads_fastqc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (5_bwa_reads_fastqc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Wipe and redo if a previous interrupted run may have left a partial directory or archive
    if [ -d "5_bwa_reads_fastqc" ]; then
        echo "${workflow_step}: Found incomplete 5_bwa_reads_fastqc directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "5_bwa_reads_fastqc"
    fi
    rm -f "5_bwa_reads_fastqc.tar.gz" "5_bwa_reads_fastqc.tar.gz.md5"

    # Guard against empty input
    reads_files=(5_bwa_reads/*.gz)
    if [ ${#reads_files[@]} -eq 0 ]; then
        echo "✗  ERROR: No .gz files found in 5_bwa_reads/ for FastQC." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Create an output directory
    mkdir -p 5_bwa_reads_fastqc

    # Activate Conda environment
    conda activate fastqc
    # Run main software
    fastqc -t $(nproc --ignore=1) "${reads_files[@]}" --outdir 5_bwa_reads_fastqc
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="5_bwa_reads_fastqc.tar.gz"
    itens_to_compress=(5_bwa_reads_fastqc)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 5.5) Bwa-mem2 -> FastQC -> MultiQC

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="5) MultiQC"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "5_bwa_reads_fastqc_multiqc.tar.gz" ] && [ -f "5_bwa_reads_fastqc_multiqc.tar.gz.md5" ] && md5sum -c "5_bwa_reads_fastqc_multiqc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (5_bwa_reads_fastqc_multiqc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo.
    if [ -d "5_bwa_reads_fastqc_multiqc" ]; then
        echo "${workflow_step}: Found incomplete 5_bwa_reads_fastqc_multiqc directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "5_bwa_reads_fastqc_multiqc"
    fi
    rm -f "5_bwa_reads_fastqc_multiqc.tar.gz" "5_bwa_reads_fastqc_multiqc.tar.gz.md5"

    # Guard against an empty glob before calling multiqc with no input
    fastqc_zips=(5_bwa_reads_fastqc/*_fastqc.zip)
    if [ ${#fastqc_zips[@]} -eq 0 ]; then
        echo "✗  ERROR: No *_fastqc.zip files found in 5_bwa_reads_fastqc/ for MultiQC." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate multiqc
    # Run main software
    multiqc "${fastqc_zips[@]}" --outdir 5_bwa_reads_fastqc_multiqc
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="5_bwa_reads_fastqc_multiqc.tar.gz"
    itens_to_compress=(5_bwa_reads_fastqc_multiqc)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 5_bwa_reads_fastqc 5_bwa_reads_fastqc_multiqc
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 5.6) SeqKit stats

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="5) SeqKit stats"
# Input directory and output file of this step
input_dir="5_bwa_reads"
output_file="5_bwa_reads_seqkit_stats.tsv"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "${output_file}" ] && [ -f "${output_file}.md5" ] && md5sum -c "${output_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${output_file} verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Guard against empty input (same glob that is passed to seqkit below)
    reads_files=("${input_dir}"/*.fq.gz)
    if [ ${#reads_files[@]} -eq 0 ]; then
        echo "✗  ERROR: No .fq.gz files found in ${input_dir}/ for Seqkit." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate seqkit
    # Run main software
    seqkit stats -a -b -T "${input_dir}"/*.fq.gz > "${output_file}"
    # Deactivate Conda environment
    conda deactivate

    # Check that there is exactly one row per input file
    expected_rows=${#reads_files[@]}
    actual_rows=$(( $(wc -l < "${output_file}") - 1 ))
    if [ "${actual_rows}" -ne "${expected_rows}" ]; then
        echo "✗  ERROR: ${output_file}: expected ${expected_rows} rows but got ${actual_rows} (check the [ERRO] message above; test the files with 'gzip -t')" | tee -a 0_workflow_progress.log
        rm -f "${output_file}"
        exit 1
    fi

    # Generate checksum file of the output file
    md5sum "${output_file}" > "${output_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${output_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${output_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 6) Taxonomic abundance profile
############################################################

############################################################
## 6.1) Kraken

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="6) Kraken"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Database
kraken_db="/db/kraken/k2_pluspf_16_GB_20260626"
# Use the parameter --memory-mapping in Kraken command line if the DB does not fit in RAM

# Read size
read_size=150

# Split threads: leave one core free, give a few to pigz, the rest to kraken2
pigz_threads=4
kraken_threads=$(( $(nproc --ignore=1) - pigz_threads ))
# Guard against machines with few cores
if [ "$kraken_threads" -lt 1 ]; then
    kraken_threads=1
fi

# Restore kraken reports from the archive if Bracken (6.2) already deleted the directory.
# Without this, a rerun would treat every sample as incomplete and reclassify all of them.
if [ ! -d "6_kraken_report" ] && [ -f "6_kraken_report.tar.gz" ] && [ -f "6_kraken_report.tar.gz.md5" ] \
    && md5sum -c "6_kraken_report.tar.gz.md5" >/dev/null 2>&1; then
    echo "${workflow_step}: Restoring 6_kraken_report from 6_kraken_report.tar.gz" | tee -a 0_workflow_progress.log
    tar -xzf "6_kraken_report.tar.gz"
fi

# Create output directories
mkdir -p 6_kraken_report
mkdir -p 6_kraken_output

# Calculate sample size
i=1
r1_files=(5_bwa_reads/*_1.fq.gz)
sample_count=${#r1_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: No input found matching 5_bwa_reads/*_1.fq.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Fail fast if the database is missing
if [ ! -s "${kraken_db}/hash.k2d" ]; then
    echo "✗ ERROR — ${workflow_step}: ${kraken_db}/hash.k2d not found." | tee -a 0_workflow_progress.log
    exit 1
fi
# Fail fast if the hash table does not fit in RAM (otherwise kraken2 thrashes re-reading it from disk for days)
db_bytes=$(stat -c %s "${kraken_db}/hash.k2d")
mem_bytes=$(awk '/MemTotal/ {print $2 * 1024}' /proc/meminfo)
if [ "$db_bytes" -gt $((mem_bytes * 85 / 100)) ]; then
    echo "✗ ERROR — ${workflow_step}: hash.k2d ($((db_bytes / 1024**3)) GB) does not fit in RAM ($((mem_bytes / 1024**3)) GB). Use a capped database or a machine with more RAM." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample, so the checksum/compression
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate kraken2
# Loop through a list of sample files
for r1 in "${r1_files[@]}"; do
    # Obtain r2 path
    r2=${r1/_1.fq.gz/_2.fq.gz}
    # Extract r1 file name
    filename=${r1##*/}
    # Extract sample name
    sample=${filename%_trimmed_nohost_1.fq.gz}

    # The report is only renamed from .tmp after the whole pipeline succeeds,
    # so its existence means the sample really finished
    output_file="6_kraken_report/${sample}_kreport.tsv"
    gz_file="6_kraken_output/${sample}.kraken.gz"
    if [ -f "$output_file" ] && [ -f "$gz_file" ] && gzip -t "$gz_file" 2>/dev/null; then
        echo "${workflow_step} output files already exist and are valid for sample: $sample. Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$output_file" ] || [ -f "$gz_file" ] || [ -f "${output_file}.tmp" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$output_file" "$gz_file" "${output_file}.tmp" "${gz_file}.md5"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Run main software
    kraken2 \
        --threads "$kraken_threads" \
        --db "$kraken_db" \
        --paired "${r1}" "${r2}" \
        --report "${output_file}.tmp" \
        --report-minimizer-data \
        --minimum-hit-groups 3 \
        --report-zero-counts \
        | pigz -p "$pigz_threads" -c > "$gz_file"

    # Only mark the sample as complete after the whole pipeline succeeded
    mv "${output_file}.tmp" "$output_file"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="6_kraken_report.tar.gz"
itens_to_compress=(6_kraken_report)

# Skip re-checksumming/recompressing/re-verifying if nothing changed and a valid
# archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Generate checksum files (skip files already verified against an existing .md5)
    (cd 6_kraken_output && for file in *.gz; do
        [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
        echo "Processing checksum of file: ${file}"
        md5sum "${file}" > "${file}.md5"
    done) | tee -a 0_workflow_progress.log
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! (cd 6_kraken_output && md5sum -c *.md5) | tee -a 0_workflow_progress.log; then
        echo "✗ ERROR — ${workflow_step}: checksum verification failed in 6_kraken_output" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗ ERROR — ${workflow_step}: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}.md5"
    # Check file integrity (checksum)
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}.md5" | tee -a 0_workflow_progress.log; then
        echo "✗ ERROR — ${workflow_step}: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Check archive integrity (verifies the tar.gz is not corrupted / can be fully read)
    echo "${workflow_step}: Checking archive integrity" | tee -a 0_workflow_progress.log
    if tar -tzf "${compressed_file}" > /dev/null; then
        echo "${compressed_file}: OK (valid tar.gz archive)" | tee -a 0_workflow_progress.log
    else
        echo "✗ ERROR — ${workflow_step}: ${compressed_file}: corrupted tar.gz archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 6.2) Kraken -> Bracken

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="6) Bracken"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Kraken2 database: must be the SAME database used in step 6.1 (Bracken uses its k-mer distribution)
kraken_db="/db/kraken/k2_pluspf_16_GB_20260626"

# Read size
read_size=150

# Restore kraken reports if a previous run already deleted them (step 6.2 deletes them at the end)
if [ ! -d "6_kraken_report" ] && [ -f "6_kraken_report.tar.gz" ] && [ -f "6_kraken_report.tar.gz.md5" ] \
    && md5sum -c "6_kraken_report.tar.gz.md5" >/dev/null 2>&1; then
    echo "${workflow_step}: Restoring 6_kraken_report from 6_kraken_report.tar.gz" | tee -a 0_workflow_progress.log
    tar -xzf "6_kraken_report.tar.gz"
fi
# Restore previous Bracken results so already finished samples are skipped
# (replaces the old whole-step skip, which ignored samples added later)
if [ ! -d "6_bracken_report" ] && [ -f "6_bracken_report.tar.gz" ] && [ -f "6_bracken_report.tar.gz.md5" ] \
    && md5sum -c "6_bracken_report.tar.gz.md5" >/dev/null 2>&1; then
    echo "${workflow_step}: Restoring 6_bracken_report from 6_bracken_report.tar.gz" | tee -a 0_workflow_progress.log
    tar -xzf "6_bracken_report.tar.gz"
fi

# Create an output directory
mkdir -p 6_bracken_report

# Remove legacy .bracken.gz copies from older versions of this step (redundant inside the tar.gz)
rm -f 6_bracken_report/*.bracken.gz

# Calculate sample size
i=1
reports=(6_kraken_report/*_kreport.tsv)
sample_count=${#reports[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: No input found matching 6_kraken_report/*_kreport.tsv. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Fail fast if the k-mer distribution for this database and read length (-r 150) is missing
kmer_distrib="${kraken_db}/database100mers.kmer_distrib"
if [ ! -s "$kmer_distrib" ]; then
    echo "✗ ERROR — ${workflow_step}: ${kmer_distrib} not found." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample
work_done=false

# Activate Conda environment
conda activate kraken2
# Loop through a list of sample files
for file in "${reports[@]}"; do
    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%_kreport.tsv}

    # Both outputs are only renamed from .tmp after Bracken succeeds,
    # so their existence means the sample really finished
    output_file="6_bracken_report/${sample}_breport.tsv"
    bracken_file="6_bracken_report/${sample}.bracken"
    if [ -f "$output_file" ] && [ -f "$bracken_file" ]; then
        echo "${workflow_step} output files already exist and are complete for sample: $sample. Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$output_file" ] || [ -f "$bracken_file" ] || [ -f "${output_file}.tmp" ] || [ -f "${bracken_file}.tmp" ]; then
        echo "${workflow_step} found incomplete output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$output_file" "$bracken_file" "${output_file}.tmp" "${bracken_file}.tmp"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Run main software
    bracken \
        -d "$kraken_db" \
        -i "$file" \
        -w "${output_file}.tmp" \
        -o "${bracken_file}.tmp" \
        -r "$read_size" \
        -l S \
        -t 0

    # Only mark the sample as complete after Bracken succeeded
    mv "${output_file}.tmp" "$output_file"
    mv "${bracken_file}.tmp" "$bracken_file"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="6_bracken_report.tar.gz"
itens_to_compress=(6_bracken_report)

# Skip recompressing/re-verifying if nothing changed and a valid archive already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗ ERROR — ${workflow_step}: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}.md5"
    # Check file integrity (checksum)
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}.md5" | tee -a 0_workflow_progress.log; then
        echo "✗ ERROR — ${workflow_step}: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Check archive integrity (verifies the tar.gz is not corrupted / can be fully read)
    echo "${workflow_step}: Checking archive integrity" | tee -a 0_workflow_progress.log
    if tar -tzf "${compressed_file}" > /dev/null; then
        echo "${compressed_file}: OK (valid tar.gz archive)" | tee -a 0_workflow_progress.log
    else
        echo "✗ ERROR — ${workflow_step}: ${compressed_file}: corrupted tar.gz archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Delete the raw Kraken report directory now that Bracken is done reading from it,
# but only if the archive from step 6.1 is present and valid (it is the only other copy)
if [ -f "6_kraken_report.tar.gz" ] && [ -f "6_kraken_report.tar.gz.md5" ] \
    && md5sum -c "6_kraken_report.tar.gz.md5" >/dev/null 2>&1 \
    && tar -tzf "6_kraken_report.tar.gz" >/dev/null; then
    echo "${workflow_step}: Deleting 6_kraken_report (kept as 6_kraken_report.tar.gz)" | tee -a 0_workflow_progress.log
    rm -r 6_kraken_report
else
    echo "⚠️ WARNING — ${workflow_step}: 6_kraken_report.tar.gz missing or invalid; keeping 6_kraken_report/" | tee -a 0_workflow_progress.log
fi

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 6.3) Kraken -> Bracken -> Comparison

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="6) Kraken -> Bracken -> Comparison"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "6_bracken_comparison.tar.gz" ] && [ -f "6_bracken_comparison.tar.gz.md5" ] && md5sum -c "6_bracken_comparison.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (6_bracken_comparison.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo,
    # since this step is a single call over all samples with no reliable partial resume.
    if [ -d "6_bracken_comparison" ]; then
        echo "${workflow_step}: Found incomplete 6_bracken_comparison directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "6_bracken_comparison"
    fi
    rm -f "6_bracken_comparison.tar.gz" "6_bracken_comparison.tar.gz.md5"

    # Guard against empty input
    bracken_files=(6_bracken_report/*.bracken)
    if [ ${#bracken_files[@]} -eq 0 ]; then
        echo "✗  ERROR: ${workflow_step}: No .bracken files found in 6_bracken_report/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Create an output directory
    mkdir -p 6_bracken_comparison

    # Activate Conda environment
    conda activate kraken2
    # Combine Bracken outputs of all samples
    combine_bracken_outputs.py \
        --files "${bracken_files[@]}" \
        -o 6_bracken_comparison/bracken_allsamples_breport.tsv
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="6_bracken_comparison.tar.gz"
    itens_to_compress=(6_bracken_comparison)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 6.4) Kraken -> Bracken -> Krona

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="6) Krona"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "6_bracken_krona.tar.gz" ] && [ -f "6_bracken_krona.tar.gz.md5" ] && md5sum -c "6_bracken_krona.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (6_bracken_krona.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 6_bracken_krona

    # Calculate sample size
    i=1
    reports=(6_bracken_report/*_breport.tsv)
    sample_count=${#reports[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 6_bracken_report/*_breport.tsv. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate kraken2
    # Loop through a list of sample files
    for file in "${reports[@]}"; do
        # Extract file name
        filename=${file##*/}
        # Extract sample name
        sample=${filename%_breport.tsv}

        # Skip sample if output files already exist and look complete
        txt_file="6_bracken_krona/${sample}_bkrona.txt"
        html_file="6_bracken_krona/${sample}_bkrona.html"
        if [ -s "$txt_file" ] && [ -s "$html_file" ]; then
            echo "${workflow_step} output files already exist and are valid for sample: $sample. Skipping sample."
            i=$((i + 1))
            continue
        elif [ -f "$txt_file" ] || [ -f "$html_file" ]; then
            echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
            rm -f "$txt_file" "$html_file"
        fi

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Generate .txt file
        kreport2krona.py \
            -r "${file}" \
            -o "$txt_file" \
            --no-intermediate-ranks

        # Generate .html file
        ktImportText "$txt_file" \
            -o "$html_file"

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="6_bracken_krona.tar.gz"
    itens_to_compress=(6_bracken_krona)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete output directory
    rm -r 6_bracken_krona
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 6.5) MetaPhlAn

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="6) MetaPhlAn"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 6_metaphlan

# Calculate sample size
i=1
r1_files=(5_bwa_reads/*_1.fq.gz)
sample_count=${#r1_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 5_bwa_reads/*_1.fq.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample, so the compression/checksum
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate metaphlan
# Loop through a list of sample files
for r1 in "${r1_files[@]}"; do

    # Obtain r2 path
    r2=${r1/_1.fq.gz/_2.fq.gz}
    # Extract r1 file name
    filename=${r1##*/}
    # Extract sample name
    sample=${filename%_trimmed_nohost_1.fq.gz}

    # Skip sample if output files already exist and look complete
    output_file="6_metaphlan/${sample}_mprofile.txt"
    mapout_file="6_metaphlan/${sample}_metaphlan_bowtie2.bz2"
    if [ -s "$output_file" ] && [ -f "$mapout_file" ]; then
        echo "${workflow_step} output file already exists for sample: $sample ($output_file). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$output_file" ] || [ -f "$mapout_file" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$output_file" "$mapout_file"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Run main software
    metaphlan \
        "${r1}","${r2}" \
        --input_type fastq \
        --nproc $(nproc --ignore=1) \
        --verbose \
        --db_dir /db/metaphlan/ \
        --mapout "$mapout_file" \
        -o "$output_file"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="6_metaphlan.tar.gz"
itens_to_compress=(6_metaphlan)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 6.6) MetaPhlAn -> Comparison

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="6) MetaPhlAn -> Comparison"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "6_metaphlan_comparison.tar.gz" ] && [ -f "6_metaphlan_comparison.tar.gz.md5" ] && md5sum -c "6_metaphlan_comparison.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (6_metaphlan_comparison.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo,
    # since this step is a single call over all samples with no reliable partial resume.
    if [ -d "6_metaphlan_comparison" ]; then
        echo "${workflow_step}: Found incomplete 6_metaphlan_comparison directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "6_metaphlan_comparison"
    fi
    rm -f "6_metaphlan_comparison.tar.gz" "6_metaphlan_comparison.tar.gz.md5"

    # Guard against empty input
    mprofile_files=(6_metaphlan/*_mprofile.txt)
    if [ ${#mprofile_files[@]} -eq 0 ]; then
        echo "✗  ERROR: ${workflow_step}: No *_mprofile.txt files found in 6_metaphlan/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Create an output directory
    mkdir -p 6_metaphlan_comparison

    # Merge abundance tables of all samples
    # Activate Conda environment
    conda activate metaphlan
    merge_metaphlan_tables.py "${mprofile_files[@]}" \
        > 6_metaphlan_comparison/metaphlan_allsamples_mprofile.txt
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="6_metaphlan_comparison.tar.gz"
    itens_to_compress=(6_metaphlan_comparison)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 7) Metagenome assembly
############################################################

############################################################
## 7.1) MEGAHIT

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="7) MEGAHIT"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 7_megahit

# Calculate sample size
i=1
r1_files=(5_bwa_reads/*_1.fq.gz)
sample_count=${#r1_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 5_bwa_reads/*_1.fq.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)assembled any sample, so the compression/checksum
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate megahit
# Loop through a list of sample files
for r1 in "${r1_files[@]}"; do

    # Obtain r2 path
    r2=${r1/_1.fq.gz/_2.fq.gz}
    # Extract r1 file name
    filename=${r1##*/}
    # Extract sample name
    sample=${filename%_trimmed_nohost_1.fq.gz}

    # Skip sample if output file already exists and looks complete (valid gzip + log present)
    output_file="7_megahit/${sample}_megahit.fasta"
    output_gz="${output_file}.gz"
    log_file="7_megahit/${sample}_megahit.log"
    if [ -f "$output_gz" ] && gzip -t "$output_gz" 2>/dev/null && [ -f "$log_file" ]; then
        echo "7) MEGAHIT output file already exists and is valid for sample: $sample ($output_gz). Skipping assembly."
        i=$((i + 1))
        continue
    elif [ -f "$output_file" ] || [ -f "$output_gz" ] || [ -f "$log_file" ]; then
        echo "7) MEGAHIT found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$output_file" "$output_gz" "${output_gz}.md5" "$log_file"
    fi

    # A sample will actually be (re)assembled
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Remove leftover output directory from a previous interrupted run
    [ -d "7_megahit/${sample}_megahit" ] && rm -rf "7_megahit/${sample}_megahit"

    # Run main software
    megahit \
        -t $(nproc --ignore=1) \
        -1 "${r1}" \
        -2 "${r2}" \
        -o "7_megahit/${sample}_megahit" \
        --min-contig-len 500

    # Move and rename assembly file
    mv "7_megahit/${sample}_megahit/final.contigs.fa" "$output_file"

    # Move and rename log file
    mv "7_megahit/${sample}_megahit/log" "$log_file"

    # Delete the sample directory
    rm -r "7_megahit/${sample}_megahit/"

    # Compress the assembly (always kept compressed at rest; downstream steps read .fasta.gz)
    pigz -p $(nproc --ignore=1) "$output_file"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="7_megahit.tar.gz"
itens_to_compress=(7_megahit)

# Skip re-checksumming/recompressing/re-verifying if nothing changed and a valid
# archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Generate checksum files for the compressed assemblies (skip files already verified against an existing .md5)
    (cd 7_megahit && for file in *.fasta.gz; do
        [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
        echo "Processing checksum of file: ${file}"
        md5sum ${file} > ${file}.md5
    done) | tee -a 0_workflow_progress.log
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    (cd 7_megahit && md5sum -c *.md5) | tee -a 0_workflow_progress.log

    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 7.2) MEGAHIT -> QUAST

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="7) QUAST"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "7_megahit_quast.tar.gz" ] && [ -f "7_megahit_quast.tar.gz.md5" ] && md5sum -c "7_megahit_quast.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (7_megahit_quast.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 7_megahit_quast

    # QUAST for each sample
    # Activate Conda environment
    conda activate quast
    #Loop
    fasta_files=(7_megahit/*.fasta.gz)
    if [ ${#fasta_files[@]} -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 7_megahit/*.fasta.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi
    i=1
    sample_count=${#fasta_files[@]}
    for file in "${fasta_files[@]}"; do

        # Extract file name
        filename=${file##*/}
        # Extract sample name
        sample=${filename%_megahit.fasta.gz}

        # Skip sample if output already exists and looks complete
        report_file="7_megahit_quast/${sample}_quast/report.tsv"
        if [ -s "$report_file" ]; then
            echo "${workflow_step} output already exists and is valid for sample: $sample. Skipping."
            i=$((i + 1))
            continue
        elif [ -d "7_megahit_quast/${sample}_quast" ]; then
            echo "${workflow_step} found incomplete output for sample: $sample. Removing partial directory and reprocessing."
            rm -rf "7_megahit_quast/${sample}_quast"
        fi

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Create output directory
        mkdir -p "7_megahit_quast/${sample}_quast"

        # Run main software
        quast.py \
            -t $(nproc --ignore=1) \
            -m 0 \
            -o "7_megahit_quast/${sample}_quast" \
            "${file}"

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

        i=$((i + 1))
    done
    # Deactivate Conda environment
    conda deactivate

    # QUAST for all samples
    all_report="7_megahit_quast/all_samples_quast/report.tsv"
    if [ -s "$all_report" ]; then
        echo "${workflow_step} combined all-samples output already exists and is valid. Skipping."
    else
        [ -d "7_megahit_quast/all_samples_quast" ] && rm -rf "7_megahit_quast/all_samples_quast"
        # Activate Conda environment
        conda activate quast
        quast.py \
            -t $(nproc --ignore=1) \
            -m 0 \
            -o "7_megahit_quast/all_samples_quast" \
            "${fasta_files[@]}"
        # Deactivate Conda environment
        conda deactivate
    fi

    # Compress the output directory
    compressed_file="7_megahit_quast.tar.gz"
    itens_to_compress=(7_megahit_quast)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 8) Functional abundance profile (per sample)
############################################################

############################################################
## 8.1) Aragorn

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) Aragorn"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_aragorn

# Calculate the sample count to display loop progress
i=1
fasta_files=(7_megahit/*.fasta.gz)
sample_count=${#fasta_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 7_megahit/*.fasta.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample, so the compression/checksum
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate aragorn
# Loop through a list of sample files
for file in "${fasta_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%_megahit.fasta.gz}

    # Skip sample if output file already exists and looks complete (non-empty)
    output_file="8_aragorn/${sample}_aragorn/${sample}_aragorn.txt"
    if [ -s "$output_file" ]; then
        echo "${workflow_step} output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -d "8_aragorn/${sample}_aragorn" ]; then
        echo "${workflow_step} found incomplete output for sample: $sample. Removing partial directory and reprocessing."
        rm -rf "8_aragorn/${sample}_aragorn"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create output directory
    mkdir -p "8_aragorn/${sample}_aragorn"

    # Run main software (aragorn cannot read gzip or stdin, decompress to a temp file first)
    tmp_fasta=$(mktemp --suffix=.fasta)
    zcat "$file" > "$tmp_fasta"
    aragorn \
        "$tmp_fasta" \
        > "$output_file"
    rm -f "$tmp_fasta"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="8_aragorn.tar.gz"
itens_to_compress=(8_aragorn)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 8.2) Pybarrnap

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) Pybarrnap"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_pybarrnap

# Calculate the sample count to display loop progress
i=1
fasta_files=(7_megahit/*.fasta.gz)
sample_count=${#fasta_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 7_megahit/*.fasta.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample
work_done=false

# Activate Conda environment
conda activate pybarrnap
# Loop through a list of sample files
for file in "${fasta_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%_megahit.fasta.gz}

    # Output files
    bac_output="8_pybarrnap/${sample}_pybarrnap/${sample}_bac_pybarrnap.fasta"
    arc_output="8_pybarrnap/${sample}_pybarrnap/${sample}_arc_pybarrnap.fasta"
    bac_gff="8_pybarrnap/${sample}_pybarrnap/${sample}_bac_pybarrnap.gff"
    arc_gff="8_pybarrnap/${sample}_pybarrnap/${sample}_arc_pybarrnap.gff"
    # Skip sample if BOTH GFF files already exist and are non-empty
    # (the GFF always has the "##gff-version 3" header, while the FASTA is empty when no rRNA is found,
    # e.g. no archaeal rRNA in the sample, so checking the FASTA would reprocess the sample on every run)
    if [ -s "$bac_gff" ] && [ -s "$arc_gff" ]; then
        echo "${workflow_step} output files already exist and are valid for sample: $sample. Skipping sample."
        i=$((i + 1))
        continue
    elif [ -d "8_pybarrnap/${sample}_pybarrnap" ]; then
        echo "${workflow_step} found incomplete output for sample: $sample. Removing partial directory and reprocessing."
        rm -rf "8_pybarrnap/${sample}_pybarrnap"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create output directory
    mkdir -p "8_pybarrnap/${sample}_pybarrnap"

    # Run barrnap for bacteria
    # The GFF is written to a temporary name and renamed only after pybarrnap succeeds,
    # so an interrupted run never leaves a GFF that looks complete
    zcat "$file" | pybarrnap \
        --threads $(nproc --ignore=1) \
        --quiet \
        --kingdom bac \
        --outseq "$bac_output" \
        > "${bac_gff}.tmp" \
        2> "8_pybarrnap/${sample}_pybarrnap/${sample}_bac_pybarrnap.log"
    mv "${bac_gff}.tmp" "$bac_gff"

    # Run barrnap for archaea
    zcat "$file" | pybarrnap \
        --threads $(nproc --ignore=1) \
        --quiet \
        --kingdom arc \
        --outseq "$arc_output" \
        > "${arc_gff}.tmp" \
        2> "8_pybarrnap/${sample}_pybarrnap/${sample}_arc_pybarrnap.log"
    mv "${arc_gff}.tmp" "$arc_gff"
    
    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="8_pybarrnap.tar.gz"
itens_to_compress=(8_pybarrnap)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 8.3) Pyrodigal

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) Pyrodigal"

# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_pyrodigal

# Calculate the sample count to display loop progress
i=1
files=(7_megahit/*.fasta.gz)
sample_count=${#files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 7_megahit/*.fasta.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample
work_done=false

# Activate Conda environment
conda activate pyrodigal
# Loop through a list of sample files
for file in "${files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%_megahit.fasta.gz}

    # Skip sample if all output files already exist and look complete
    faa_output="8_pyrodigal/${sample}_pyrodigal/${sample}.faa"
    ffn_output="8_pyrodigal/${sample}_pyrodigal/${sample}.ffn"
    gff_output="8_pyrodigal/${sample}_pyrodigal/${sample}.gff"
    if [ -s "$faa_output" ] && [ -s "$ffn_output" ] && [ -s "$gff_output" ]; then
        echo "${workflow_step} output files already exist and are valid for sample: $sample ($faa_output). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -d "8_pyrodigal/${sample}_pyrodigal" ]; then
        echo "${workflow_step} found incomplete output for sample: $sample. Removing partial directory and reprocessing."
        rm -rf "8_pyrodigal/${sample}_pyrodigal"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create output directory
    mkdir -p "8_pyrodigal/${sample}_pyrodigal"

    # Decompress to a temporary file, matching the bin-level Pyrodigal step's convention
    tmp_fasta="8_pyrodigal/${sample}_pyrodigal/${sample}.fsa"
    zcat "$file" > "$tmp_fasta"

    # Run main software
    pyrodigal \
        -j $(nproc --ignore=1) \
        -m \
        -p meta \
        --no-stop-codon \
        -f gff \
        -i "$tmp_fasta" \
        -d "$ffn_output" \
        -a "$faa_output" \
        -o "$gff_output"

    # Delete the temporary decompressed fasta
    rm -f "$tmp_fasta"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="8_pyrodigal.tar.gz"
itens_to_compress=(8_pyrodigal)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 8.4) Pyrodigal -> AMRFinderPlus

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) AMRFinderPlus"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_pyrodigal_amrfinder

# Calculate the sample count to display loop progress
i=1
faa_files=(8_pyrodigal/*/*.faa)
sample_count=${#faa_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 8_pyrodigal/*/*.faa. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample, so the compression/checksum
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate amrfinder
# Loop through a list of sample files
for file in "${faa_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}

    # Skip sample if output file already exists and looks complete (non-empty)
    output_file="8_pyrodigal_amrfinder/${sample}_amrfinder.tsv"
    format_faa="8_pyrodigal_amrfinder/${sample}_amrfinder_format.faa"
    nuc_out="8_pyrodigal_amrfinder/${sample}_amrfinder.fasta"
    prot_out="8_pyrodigal_amrfinder/${sample}_amrfinder.faa"
    if [ -s "$output_file" ] && [ ! -f "$format_faa" ]; then
        echo "${workflow_step} output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$output_file" ] || [ -f "$format_faa" ] || [ -f "$nuc_out" ] || [ -f "$prot_out" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$output_file" "$format_faa" "$nuc_out" "$prot_out"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log

    # Start counting the running time
    loop_start_time=$SECONDS

    # Format faa files for AMRFinderPlus
    gawk '{
      if ($0 ~ /^>/) {
        match($0, /^>([^ ]+)/, a)
        id=a[1]
        sub(/ID=[^;]+/, "ID="id)
        print
      } else print
    }' "${file}" > "$format_faa"

    # AMRFinderPlus cannot read gzipped FASTA — decompress the MEGAHIT assembly to a temp file first
    tmp_fasta=$(mktemp --suffix=.fasta)
    zcat "7_megahit/${sample}_megahit.fasta.gz" > "$tmp_fasta"

    # Run main software
    amrfinder \
        --threads $(nproc --ignore=1) \
        --database /db/amrfinder/latest \
        --plus \
        --annotation_format prodigal \
        --nucleotide "$tmp_fasta" \
        --protein "$format_faa"  \
        --gff "8_pyrodigal/${sample}_pyrodigal/${sample}.gff" \
        --name "${sample}" \
        --nucleotide_output "$nuc_out"\
        --protein_output "$prot_out"\
        --output "$output_file"

    # Remove intermediate files
    rm -f "$format_faa" "$tmp_fasta"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="8_pyrodigal_amrfinder.tar.gz"
itens_to_compress=(8_pyrodigal_amrfinder)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 8.5) Pyrodigal -> dbCAN

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) dbCAN"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_pyrodigal_dbcan

# Calculate the sample count to display loop progress
i=1
faa_files=(8_pyrodigal/*/*.faa)
sample_count=${#faa_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 8_pyrodigal/*/*.faa. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample, so the compression/checksum
# block below can be skipped entirely when nothing changed from a previous run
work_done=false

# Activate Conda environment
conda activate dbcan
# Loop through a list of sample files
for file in "${faa_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}

    # Skip sample if output file already exists and looks complete (non-empty)
    output_file="8_pyrodigal_dbcan/${sample}_dbcan/overview.tsv"
    if [ -s "$output_file" ]; then
        echo "${workflow_step} output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -d "8_pyrodigal_dbcan/${sample}_dbcan" ]; then
        echo "${workflow_step} found incomplete output for sample: $sample. Removing partial directory and reprocessing."
        rm -rf "8_pyrodigal_dbcan/${sample}_dbcan"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create output directory
    mkdir -p "8_pyrodigal_dbcan/${sample}_dbcan"

    # Run main software
    run_dbcan CAZyme_annotation \
        --threads $(nproc --ignore=1) \
        --db_dir /db/dbcan \
        --mode protein \
        --input_raw_data $file \
        --output_dir "8_pyrodigal_dbcan/${sample}_dbcan"

    # Delete unecessary file and directory
    rm -f "8_pyrodigal_dbcan/${sample}_dbcan/uniInput.faa"
    rm -rf "8_pyrodigal_dbcan/${sample}_dbcan/tmp"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="8_pyrodigal_dbcan.tar.gz"
itens_to_compress=(8_pyrodigal_dbcan)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 8.6) Pyrodigal -> eggNOG-mapper

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) eggNOG-mapper"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_pyrodigal_emapper

# Calculate the sample count to display loop progress
i=1
faa_files=(8_pyrodigal/*/*.faa)
sample_count=${#faa_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 8_pyrodigal/*/*.faa. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample
work_done=false

# Activate Conda environment
conda activate eggnog-mapper
# Loop through a list of sample files
for file in "${faa_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}

    # Skip sample if output files already exist and look complete (non-empty, no leftover original)
    output_file="8_pyrodigal_emapper/${sample}_emapper/${sample}_emapper.tsv"
    comments_file="8_pyrodigal_emapper/${sample}_emapper/${sample}_emapper_comments.tsv"
    original_file="8_pyrodigal_emapper/${sample}_emapper/${sample}.emapper.annotations"
    if [ -s "$output_file" ] && [ -f "$comments_file" ] && [ ! -f "$original_file" ]; then
        echo "${workflow_step} output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -d "8_pyrodigal_emapper/${sample}_emapper" ]; then
        echo "${workflow_step} found incomplete output for sample: $sample. Removing partial directory and reprocessing."
        rm -rf "8_pyrodigal_emapper/${sample}_emapper"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create output directory
    mkdir -p "8_pyrodigal_emapper/${sample}_emapper"

    # Run main software
    emapper.py \
        --cpu $(nproc --ignore=1) \
        -i $file \
        --output "${sample}" \
        --output_dir "8_pyrodigal_emapper/${sample}_emapper"

    # Adjust output table
    grep -v '^##' "$original_file" \
    > "$output_file"

    # Create a table of results comments
    grep '^##' "$original_file" \
    > "$comments_file"

    # Delete original table
    rm "$original_file"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="8_pyrodigal_emapper.tar.gz"
itens_to_compress=(8_pyrodigal_emapper)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 8.7) Pyrodigal -> VFDB (diamond)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="8) VFDB (diamond)"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 8_pyrodigal_vfdb

# Calculate the sample count to display loop progress
i=1
faa_files=(8_pyrodigal/*/*.faa)
sample_count=${#faa_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 8_pyrodigal/*/*.faa. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any sample
work_done=false

# Activate Conda environment
conda activate diamond
# Loop through a list of sample files
for file in "${faa_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}

    # Skip sample if output files already exist and look complete
    header_tsv="8_pyrodigal_vfdb/${sample}_vfdb.tsv"
    no_header_tsv="8_pyrodigal_vfdb/${sample}_vfdb_no_header.tsv"

    if [ -f "$no_header_tsv" ] && [ -s "$header_tsv" ]; then
        echo "${workflow_step} output file already exists and is valid for sample: $sample ($header_tsv). Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$no_header_tsv" ] || [ -f "$header_tsv" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$no_header_tsv" "$header_tsv"
    fi

    # A sample will actually be (re)processed
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log

    # Start counting the running time
    loop_start_time=$SECONDS

    # Run main software
    diamond \
        blastp \
        -p $(nproc --ignore=1) \
        --id 70 \
        --query-cover 70 \
        --evalue 1e-10 \
        --max-target-seqs 1 \
        -d /db/vfdb_full/vfdb_full.dmnd \
        -q "$file" \
        -o "$no_header_tsv" \
        -f 6 qseqid sseqid pident qcovhsp evalue bitscore mismatch gapopen qstart qend sstart send stitle

    # Insert header
    awk -F'\t' \
    'BEGIN{print "qseqid\tsseqid\tpident\tqcovhsp\tevalue\tbitscore\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tstitle"} \
    {print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $8 "\t" $9 "\t" $10 "\t" $11 "\t" $12 "\t" $13}' \
    "$no_header_tsv" \
    > "$header_tsv"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

# Build a single combined table with all samples (one header line only)
combined_file="8_pyrodigal_vfdb/vfdb_all.tsv"
if [ "$work_done" = true ] || [ ! -s "$combined_file" ]; then
    echo "${workflow_step}: Building combined table ${combined_file}" | tee -a 0_workflow_progress.log
    header_tsv_files=(8_pyrodigal_vfdb/*_vfdb.tsv)
    if [ "${#header_tsv_files[@]}" -eq 0 ]; then
        echo "✗  ${workflow_step}: No per-sample VFDB tables found to concatenate." | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Take the header from the first file, then append every file's data rows (skip their own header)
    head -n 1 "${header_tsv_files[0]}" > "$combined_file"
    for f in "${header_tsv_files[@]}"; do
        tail -n +2 "$f" >> "$combined_file"
    done
    # The combined file is new/changed, so force the archive below to be rebuilt too
    work_done=true
fi

compressed_file="8_pyrodigal_vfdb.tar.gz"
itens_to_compress=(8_pyrodigal_vfdb)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 9) Functional abundance profile (clustering)
############################################################

############################################################
## 9.1) MMseqs2 input (SeqKit)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) MMseqs2 input"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "9_mmseqs_input.tar.gz" ] && [ -f "9_mmseqs_input.tar.gz.md5" ] && md5sum -c "9_mmseqs_input.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (9_mmseqs_input.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left partial/duplicated concatenated files
    # (this step uses append, which is not safely resumable per-sample); wipe and redo entirely.
    if [ -d "9_mmseqs_input" ]; then
        echo "${workflow_step}: Found incomplete 9_mmseqs_input directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "9_mmseqs_input"
    fi
    rm -f "9_mmseqs_input.tar.gz" "9_mmseqs_input.tar.gz.md5"

    # Create an output directory
    mkdir -p 9_mmseqs_input

    # List of samples to exclude from MMseqs2 clustering, if necessary
    exclude_samples=()

    # Build the filtered list of files once (nucleotide + corresponding protein)
    ffn_files=()
    faa_files=()
    for f in 8_pyrodigal/*/*.ffn; do
        filename=${f##*/}
        sample=${filename%%.ffn}
        skip=false
        for ex in "${exclude_samples[@]}"; do
            if [ "$sample" = "$ex" ]; then
                skip=true
                break
            fi
        done
        [ "$skip" = true ] && continue
        ffn_files+=("$f")
        faa_files+=("${f%.ffn}.faa")
    done

    # Calculate the sample count to display loop progress (excluding filtered samples)
    i=1
    sample_count=${#ffn_files[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 8_pyrodigal/*/*.ffn (after sample exclusion filter). Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Remove existing contatenated files
    rm -f 9_mmseqs_input/all_samples.ffn
    rm -f 9_mmseqs_input/all_samples.faa

    # Create contatenated files
    # Loop through a list of sample files
    for file in "${ffn_files[@]}"; do

        # Extract file name
        filename=${file##*/}
        # Extract sample name
        sample=${filename%%.ffn}

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Concatenate nucleotide sequences and clean headers
        awk -v sample_awk="$sample" '/^>/ {print ">" sample_awk "_" substr($1,2); next} {print}' "$file" >> 9_mmseqs_input/all_samples.ffn
        # Corresponding protein file
        faa_file="${file%.ffn}.faa"
        # Concatenate protein sequences and clean headers
        awk -v sample_awk="$sample" '/^>/ {print ">" sample_awk "_" substr($1,2); next} {print}' "$faa_file" >> 9_mmseqs_input/all_samples.faa

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done

    # Verification of the number of sequences
    echo "9) MMseqs2 input: Sequences on all nucleotide files: $(grep -h '^>' "${ffn_files[@]}" | wc -l)" | tee -a 0_workflow_progress.log
    echo "9) MMseqs2 input: Sequences on concatenated nucleotide file: $(grep -h '^>' 9_mmseqs_input/all_samples.ffn | wc -l)" | tee -a 0_workflow_progress.log
    echo "9) MMseqs2 input: Sequences on all protein files: $(grep -h '^>' "${faa_files[@]}" | wc -l)" | tee -a 0_workflow_progress.log
    echo "9) MMseqs2 input: Sequences on concatenated protein file: $(grep -h '^>' 9_mmseqs_input/all_samples.faa | wc -l)" | tee -a 0_workflow_progress.log

    # Extract and clean the ids from protein files
    grep "^>" 9_mmseqs_input/all_samples.faa | awk '{print $1}' | sed 's/>//' | sort > 9_mmseqs_input/all_samples_faa_ids.txt
    # Extract and clean the ids from nucleotide files
    grep "^>" 9_mmseqs_input/all_samples.ffn | awk '{print $1}' | sed 's/>//' | sort > 9_mmseqs_input/all_samples_ffn_ids.txt
    # Protein ids absent in nucleotide ids
    comm -23 9_mmseqs_input/all_samples_faa_ids.txt 9_mmseqs_input/all_samples_ffn_ids.txt > 9_mmseqs_input/all_samples_faa_ids_exclusive.txt
    # Nucleotide ids absent in protein ids
    comm -23 9_mmseqs_input/all_samples_ffn_ids.txt 9_mmseqs_input/all_samples_faa_ids.txt > 9_mmseqs_input/all_samples_ffn_ids_exclusive.txt
    # Delete id files
    rm 9_mmseqs_input/all_samples_faa_ids.txt 9_mmseqs_input/all_samples_ffn_ids.txt

    # Warn if protein and nucleotide catalogs are not perfectly matched
    n_faa_exclusive=$(wc -l < 9_mmseqs_input/all_samples_faa_ids_exclusive.txt)
    n_ffn_exclusive=$(wc -l < 9_mmseqs_input/all_samples_ffn_ids_exclusive.txt)
    if [ "$n_faa_exclusive" -gt 0 ]; then
        echo "⚠️  $n_faa_exclusive protein IDs have no matching nucleotide sequence (see all_samples_faa_ids_exclusive.txt)" | tee -a 0_workflow_progress.log
    fi
    if [ "$n_ffn_exclusive" -gt 0 ]; then
        echo "⚠️  $n_ffn_exclusive nucleotide IDs have no matching protein sequence (see all_samples_ffn_ids_exclusive.txt)" | tee -a 0_workflow_progress.log
    fi

    # Filter 1: Sequence size (>= 100 nt)
    echo "9) MMseqs2 input: Filtering sequences by size"
    # Activate Conda environment
    conda activate seqkit
    # Extract the corresponding nucleotide sequences
    seqkit seq \
        -m 100 9_mmseqs_input/all_samples.ffn \
        > 9_mmseqs_input/all_samples_f1.ffn
    # Extract representative sequence IDs from the Filter 1 catalog
    seqkit seq \
        -n -i 9_mmseqs_input/all_samples_f1.ffn \
        > 9_mmseqs_input/all_samples_f1_ids.txt
    # Extract the corresponding protein sequences
    seqkit grep \
        --id-regexp "^(\S+)" \
        -f 9_mmseqs_input/all_samples_f1_ids.txt \
        9_mmseqs_input/all_samples.faa \
        > 9_mmseqs_input/all_samples_f1.faa
    # Deactivate Conda environment
    conda deactivate
    # Remove the temporary file
    rm 9_mmseqs_input/all_samples_f1_ids.txt

    # Compare the number of sequences before and after filtering
    n_before=$(grep -c '^>' 9_mmseqs_input/all_samples.ffn)
    n_after=$(grep -c '^>' 9_mmseqs_input/all_samples_f1.ffn)
    n_removed=$((n_before - n_after))
    pct_removed=$(awk -v b="$n_before" -v a="$n_after" 'BEGIN{printf "%.2f", (b-a)/b*100}')
    echo "Sequences before filtering by size: $n_before" | tee -a 0_workflow_progress.log
    echo "Sequences after filtering by size: $n_after" | tee -a 0_workflow_progress.log
    echo "Removed sequences: $n_removed ($pct_removed%)" | tee -a 0_workflow_progress.log

    # Compress original files
    echo "Compressing original concatenated files"
    pigz 9_mmseqs_input/all_samples.faa
    pigz 9_mmseqs_input/all_samples.ffn

    # Compress the output directory
    compressed_file="9_mmseqs_input.tar.gz"
    itens_to_compress=(9_mmseqs_input)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 9.2) MMseqs2 easy-linclust

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) MMseqs2 easy-linclust"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "9_mmseqs.tar.gz" ] && [ -f "9_mmseqs.tar.gz.md5" ] && md5sum -c "9_mmseqs.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (9_mmseqs.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left partial clustering output or temp files;
    # this step is a single call over the whole catalog with no reliable partial resume.
    if [ -d "9_mmseqs" ]; then
        echo "${workflow_step}: Found incomplete 9_mmseqs directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "9_mmseqs"
    fi
    rm -f "9_mmseqs.tar.gz" "9_mmseqs.tar.gz.md5"

    # MMseqs2
    echo "9) MMseqs2 is running on the concatenated database" | tee -a 0_workflow_progress.log

    # Create an output directory
    mkdir -p 9_mmseqs/tmp

    # Activate Conda environment
    conda activate mmseqs2
        # Run main software
        mmseqs easy-linclust \
            9_mmseqs_input/all_samples_f1.ffn \
            9_mmseqs/all_samples_f1_nr \
            9_mmseqs/tmp \
            --threads $(nproc --ignore=1) \
            --min-seq-id 0.95 \
            -c 0.9 --cov-mode 1 \
            --split-memory-limit 90G \
            --kmer-per-seq-scale 0.3
    # Deactivate Conda environment
    conda deactivate

    # Delete intermediary file
    rm -f 9_mmseqs/*_all_seqs.fasta

    # Rename nr result file
    mv 9_mmseqs/all_samples_f1_nr_rep_seq.fasta 9_mmseqs/all_samples_f1_nr.ffn

    echo "${workflow_step}: Extracting corresponding protein sequences..."
    # Activate Conda environment
    conda activate seqkit
    # Extract representative sequence IDs from the non-redundant sequences catalog
    seqkit seq \
        -n -i 9_mmseqs/all_samples_f1_nr.ffn \
        > 9_mmseqs/all_samples_f1_nr_ids.txt
    # Extract the corresponding protein sequences
    seqkit grep \
        --id-regexp "^(\S+)" \
        -f 9_mmseqs/all_samples_f1_nr_ids.txt \
        9_mmseqs_input/all_samples_f1.faa \
        > 9_mmseqs/all_samples_f1_nr.faa
    # Deactivate Conda environment
    conda deactivate

    echo "${workflow_step}: Number and percentage of redundant sequences"
    # Compare the number of sequences before and after clustering
    n_before=$(grep -c '^>' 9_mmseqs_input/all_samples_f1.ffn)
    n_after=$(grep -c '^>' 9_mmseqs/all_samples_f1_nr.ffn)
    n_removed=$((n_before - n_after))
    pct_removed=$(awk -v b="$n_before" -v a="$n_after" 'BEGIN{printf "%.2f", (b-a)/b*100}')
    echo "Sequences before clustering: $n_before" | tee -a 0_workflow_progress.log
    echo "Sequences after clustering: $n_after" | tee -a 0_workflow_progress.log
    echo "Removed redundant sequences: $n_removed ($pct_removed%)" | tee -a 0_workflow_progress.log

    # Compress the output directory
    compressed_file="9_mmseqs.tar.gz"
    itens_to_compress=(9_mmseqs)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the raw MMseqs2 input directory now that 9_mmseqs has been generated from it
    # (nothing later in the pipeline reads 9_mmseqs_input/ again; 9_mmseqs_input.tar.gz keeps the data)
    echo "${workflow_step}: Deleting 9_mmseqs_input (kept as 9_mmseqs_input.tar.gz)" | tee -a 0_workflow_progress.log
    rm -r 9_mmseqs_input
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
##  9.3) MMseqs2 -> AMRFinderPlus

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) MMseqs2 -> AMRFinderPlus"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "9_mmseqs_amrfinder.tar.gz" ] && [ -f "9_mmseqs_amrfinder.tar.gz.md5" ] && md5sum -c "9_mmseqs_amrfinder.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (9_mmseqs_amrfinder.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo,
    # since this is a single call with no reliable partial resume.
    if [ -d "9_mmseqs_amrfinder" ]; then
        echo "${workflow_step}: Found incomplete 9_mmseqs_amrfinder directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "9_mmseqs_amrfinder"
    fi
    rm -f "9_mmseqs_amrfinder.tar.gz" "9_mmseqs_amrfinder.tar.gz.md5"

    # Create an output directory
    mkdir -p 9_mmseqs_amrfinder

    # Recover the raw non-redundant gene catalog protein file from its archive if a previous
    # successful run already deleted 9_mmseqs/ at the end of step 9
    if [ ! -s "9_mmseqs/all_samples_f1_nr.faa" ]; then
        echo "${workflow_step}: 9_mmseqs/all_samples_f1_nr.faa not found — attempting to extract it from 9_mmseqs.tar.gz" | tee -a 0_workflow_progress.log
        if [ -f "9_mmseqs.tar.gz" ]; then
            tar -xzf 9_mmseqs.tar.gz
        fi
        if [ ! -s "9_mmseqs/all_samples_f1_nr.faa" ]; then
            echo "✗  ${workflow_step}: 9_mmseqs/all_samples_f1_nr.faa could not be found or recovered. Run the MMseqs2 easy-linclust step first." | tee -a 0_workflow_progress.log
            exit 1
        fi
    fi

    # Activate Conda environment
    conda activate amrfinder
    # Run main software
    amrfinder \
        --threads $(nproc --ignore=1) \
        --database /db/amrfinder/latest \
        --plus \
        --protein 9_mmseqs/all_samples_f1_nr.faa \
        --name "all_samples_f1_nr" \
        --protein_output "9_mmseqs_amrfinder/all_samples_f1_nr_amrfinder.faa" \
        --output "9_mmseqs_amrfinder/all_samples_f1_nr_amrfinder.tsv"
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="9_mmseqs_amrfinder.tar.gz"
    itens_to_compress=(9_mmseqs_amrfinder)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 9.4) MMseqs2 -> VFDB (diamond)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) MMseqs2 -> VFDB (diamond)"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 9_mmseqs_vfdb

# Track whether this step actually (re)processed any sample
work_done=false

# Define the single sample name based on the input file
sample="all_samples_f1_nr"

# Input file
input_faa="9_mmseqs/${sample}.faa"

# Output files
header_tsv="9_mmseqs_vfdb/${sample}_vfdb.tsv"
no_header_tsv="9_mmseqs_vfdb/${sample}_vfdb_no_header.tsv"

# Skip processing if output files already exist and look complete
# (checked before the input, so a finished step never extracts the gene catalog again)
if [ -f "$no_header_tsv" ] && [ -s "$header_tsv" ]; then
    echo "${workflow_step} output file already exists and is valid for sample: $sample ($header_tsv). Skipping Diamond run."
else
    if [ -f "$no_header_tsv" ] || [ -f "$header_tsv" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$no_header_tsv" "$header_tsv"
    fi

    # Recover the non-redundant gene catalog from its archive if step 9.8 already deleted 9_mmseqs/
    # extracted_here=true: the catalog was extracted only for this step and is deleted at the end
    extracted_here=false
    if [ ! -s "$input_faa" ]; then
        echo "${workflow_step}: ${input_faa} not found — attempting to extract it from 9_mmseqs.tar.gz" | tee -a 0_workflow_progress.log
        if [ -f "9_mmseqs.tar.gz" ]; then
            tar -xzf 9_mmseqs.tar.gz
            extracted_here=true
        fi
    fi
    if [ ! -s "$input_faa" ]; then
        echo "✗ ERROR — ${workflow_step}: ${input_faa} could not be found or recovered. Run the MMseqs2 easy-linclust step first." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Processing will actually happen
    work_done=true

    # Activate Conda environment
    conda activate diamond
    # Run main software
    diamond \
        blastp \
        -p $(nproc --ignore=1) \
        --id 70 \
        --query-cover 70 \
        --evalue 1e-10 \
        --max-target-seqs 1 \
        -d /db/vfdb_full/vfdb_full.dmnd \
        -q "$input_faa" \
        -o "$no_header_tsv" \
        -f 6 qseqid sseqid pident qcovhsp evalue bitscore mismatch gapopen qstart qend sstart send stitle
    # Deactivate Conda environment
    conda deactivate

    # Insert header
    awk -F'\t' \
    'BEGIN{print "qseqid\tsseqid\tpident\tqcovhsp\tevalue\tbitscore\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tstitle"} \
    {print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $8 "\t" $9 "\t" $10 "\t" $11 "\t" $12 "\t" $13}' \
    "$no_header_tsv" \
    > "$header_tsv"

    # Delete the catalog extracted only for this step (9_mmseqs.tar.gz keeps the data)
    if [ "$extracted_here" = true ]; then
        echo "${workflow_step}: Deleting 9_mmseqs extracted for this step (kept as 9_mmseqs.tar.gz)" | tee -a 0_workflow_progress.log
        rm -rf 9_mmseqs
    fi
fi

# Copy and rename the output file
cp "$header_tsv" 9_mmseqs_vfdb.tsv

compressed_file="9_mmseqs_vfdb.tar.gz"
itens_to_compress=(9_mmseqs_vfdb 9_mmseqs_vfdb.tsv)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
##  9.5) MMseqs2 -> eggNOG-mapper

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) MMseqs2 -> eggNOG-mapper"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "9_mmseqs_emapper.tar.gz" ] && [ -f "9_mmseqs_emapper.tar.gz.md5" ] && md5sum -c "9_mmseqs_emapper.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (9_mmseqs_emapper.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial directory or archive; wipe and redo,
    # since this is a single call with no reliable partial resume.
    if [ -d "9_mmseqs_emapper" ]; then
        echo "${workflow_step}: Found incomplete 9_mmseqs_emapper directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "9_mmseqs_emapper"
    fi
    rm -f "9_mmseqs_emapper.tar.gz" "9_mmseqs_emapper.tar.gz.md5"

    # Create an output directory
    mkdir -p 9_mmseqs_emapper

    # Recover the raw non-redundant gene catalog protein file from its archive if a previous
    # successful run already deleted 9_mmseqs/ at the end of step 9
    if [ ! -s "9_mmseqs/all_samples_f1_nr.faa" ]; then
        echo "${workflow_step}: 9_mmseqs/all_samples_f1_nr.faa not found — attempting to extract it from 9_mmseqs.tar.gz" | tee -a 0_workflow_progress.log
        if [ -f "9_mmseqs.tar.gz" ]; then
            tar -xzf 9_mmseqs.tar.gz
        fi
        if [ ! -s "9_mmseqs/all_samples_f1_nr.faa" ]; then
            echo "✗  ${workflow_step}: 9_mmseqs/all_samples_f1_nr.faa could not be found or recovered. Run the MMseqs2 easy-linclust step first." | tee -a 0_workflow_progress.log
            exit 1
        fi
    fi

    # Activate Conda environment
    conda activate eggnog-mapper
    # Run main software
    emapper.py \
        --cpu $(nproc --ignore=1) \
        -i 9_mmseqs/all_samples_f1_nr.faa \
        --output all_samples_f1_nr \
        --output_dir 9_mmseqs_emapper
    # Deactivate Conda environment
    conda deactivate

    # Create result table without comments
    grep -v '^##' 9_mmseqs_emapper/all_samples_f1_nr.emapper.annotations \
        > 9_mmseqs_emapper/all_samples_f1_nr_emapper.tsv

    # Create a table of results comments
    grep '^##' 9_mmseqs_emapper/all_samples_f1_nr.emapper.annotations \
        > 9_mmseqs_emapper/all_samples_f1_nr_emapper_comments.tsv

    # Delete original table
    rm 9_mmseqs_emapper/all_samples_f1_nr.emapper.annotations

    # Compress files
    find 9_mmseqs_emapper/ -maxdepth 1 -type f ! -name '*.gz' -print0 | \
        xargs -0 pigz -p $(nproc --ignore=1)

    # Compress the output directory
    compressed_file="9_mmseqs_emapper.tar.gz"
    itens_to_compress=(9_mmseqs_emapper)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 9.6) MMseqs2 -> dbCAN

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) MMseqs2 -> dbCAN"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "9_mmseqs_dbcan.tar.gz" ] && [ -f "9_mmseqs_dbcan.tar.gz.md5" ] && md5sum -c "9_mmseqs_dbcan.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (9_mmseqs_dbcan.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 9_mmseqs_dbcan/tmp

    # Split the input file (only if not already split from a previous run)
    faa_check=(9_mmseqs_dbcan/tmp/*.faa)
    if [ ${#faa_check[@]} -eq 0 ]; then
        # Recover the raw non-redundant gene catalog protein file from its archive if a previous
        # successful run already deleted 9_mmseqs/ at the end of step 9
        if [ ! -s "9_mmseqs/all_samples_f1_nr.faa" ]; then
            echo "${workflow_step}: 9_mmseqs/all_samples_f1_nr.faa not found — attempting to extract it from 9_mmseqs.tar.gz" | tee -a 0_workflow_progress.log
            if [ -f "9_mmseqs.tar.gz" ]; then
                tar -xzf 9_mmseqs.tar.gz
            fi
            if [ ! -s "9_mmseqs/all_samples_f1_nr.faa" ]; then
                echo "✗  ${workflow_step}: 9_mmseqs/all_samples_f1_nr.faa could not be found or recovered. Run the MMseqs2 easy-linclust step first." | tee -a 0_workflow_progress.log
                exit 1
            fi
        fi

        echo "${workflow_step}: Spliting input files in parts" | tee -a 0_workflow_progress.log
        conda activate seqkit
        seqkit split2 -s 100000 9_mmseqs/all_samples_f1_nr.faa -O 9_mmseqs_dbcan/tmp
        conda deactivate
    else
        echo "${workflow_step}: Split input files already present from a previous run. Reusing them." | tee -a 0_workflow_progress.log
    fi

    # Calculate the sample count to display loop progress
    i=1
    faa_files=(9_mmseqs_dbcan/tmp/*.faa)
    sample_count=${#faa_files[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 9_mmseqs_dbcan/tmp/*.faa. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate dbcan
    # Loop through a list of sample files
    for file in "${faa_files[@]}"; do
        # Extract file name
        filename=${file##*/}
        # Extract sample name
        sample=${filename%%.faa}

        # Skip part if output file already exists and looks complete (non-empty)
        output_file="9_mmseqs_dbcan/tmp/${sample}_dbcan/overview.tsv"
        if [ -s "$output_file" ]; then
            echo "${workflow_step} output file already exists and is valid for part: $sample ($output_file). Skipping part."
            i=$((i + 1))
            continue
        fi

        # Inform current part
        echo "▶  ${workflow_step} — part ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Delete a previous incomplete run
        rm -rf "9_mmseqs_dbcan/tmp/${sample}_dbcan"
        # Create output directory
        mkdir -p "9_mmseqs_dbcan/tmp/${sample}_dbcan"

        # Run main software
        run_dbcan CAZyme_annotation \
            --threads $(nproc --ignore=1) \
            --db_dir /db/dbcan \
            --mode protein \
            --input_raw_data "$file" \
            --output_dir "9_mmseqs_dbcan/tmp/${sample}_dbcan"

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — part ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done
    # Deactivate Conda environment
    conda deactivate

    # Concatenate output files
    echo "${workflow_step}: Concatenating result files" | tee -a 0_workflow_progress.log
    # List of tabular files generated by dbCAN
    output_files=(
        "dbCAN_hmm_results.tsv"
        "dbCANsub_hmm_raw.tsv"
        "dbCANsub_hmm_results.tsv"
        "diamond.out"
        "overview.tsv"
    )
    for output_file in "${output_files[@]}"; do
        # Capture all matching file paths into a Bash array
        files=(9_mmseqs_dbcan/tmp/*_dbcan/"$output_file")
        # Check if at least one valid file exists
        if (( ${#files[@]} )); then
            target_out="9_mmseqs_dbcan/$output_file"
            # Write the header from the first available file
            if [[ -s "${files[0]}" ]]; then
                head -n 1 "${files[0]}" > "$target_out"
            fi
            # Append data file by file to avoid 'Argument list too long' with awk
            for file_path in "${files[@]}"; do
                tail -n +2 "$file_path" >> "$target_out"
            done
        else
            echo "⚠️  ${workflow_step}: No ${output_file} files found under 9_mmseqs_dbcan/tmp/*_dbcan/." | tee -a 0_workflow_progress.log
        fi
    done

    # Delete temporary directory
    rm -rf 9_mmseqs_dbcan/tmp

    # Compress the output directory
    compressed_file="9_mmseqs_dbcan.tar.gz"
    itens_to_compress=(9_mmseqs_dbcan)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 9.7) MMseqs2 -> Salmon index
# conda create -n salmon -c bioconda -c conda-forge salmon -y

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) Salmon index"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "9_mmseqs_salmon_index.tar.gz" ] && [ -f "9_mmseqs_salmon_index.tar.gz.md5" ] && md5sum -c "9_mmseqs_salmon_index.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (9_mmseqs_salmon_index.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # A previous interrupted run may have left a partial index directory; wipe and redo,
    # since this is a single call with no reliable partial resume.
    if [ -d "9_mmseqs_salmon_index" ]; then
        echo "${workflow_step}: Found incomplete 9_mmseqs_salmon_index directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "9_mmseqs_salmon_index"
    fi
    rm -f "9_mmseqs_salmon_index.tar.gz" "9_mmseqs_salmon_index.tar.gz.md5"

    # Recover the raw non-redundant gene catalog from its archive if a previous successful
    # run already deleted 9_mmseqs/ at the end of step 9
    if [ ! -s "9_mmseqs/all_samples_f1_nr.ffn" ]; then
        echo "${workflow_step}: 9_mmseqs/all_samples_f1_nr.ffn not found — attempting to extract it from 9_mmseqs.tar.gz" | tee -a 0_workflow_progress.log
        if [ -f "9_mmseqs.tar.gz" ]; then
            tar -xzf 9_mmseqs.tar.gz
        fi
        if [ ! -s "9_mmseqs/all_samples_f1_nr.ffn" ]; then
            echo "✗  ${workflow_step}: 9_mmseqs/all_samples_f1_nr.ffn could not be found or recovered. Run the MMseqs2 easy-linclust step first." | tee -a 0_workflow_progress.log
            exit 1
        fi
    fi

    # Create output directory
    mkdir -p 9_mmseqs_salmon_index

    # Inform current step
    echo "${workflow_step} is creating the index of non-redundant gene catalog"

    # Activate Conda environment
    conda activate salmon
    # Run main software
    salmon index \
        -p $(nproc --ignore=1) \
        -t 9_mmseqs/all_samples_f1_nr.ffn \
        -i 9_mmseqs_salmon_index/nr_index
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="9_mmseqs_salmon_index.tar.gz"
    itens_to_compress=(9_mmseqs_salmon_index)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 9.8) MMseqs2 -> Salmon quant

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="9) Salmon quantification"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip the whole step if it already completed successfully (both final archives present and valid).
if [ -f "9_mmseqs_salmon_quant.tar.gz" ] && [ -f "9_mmseqs_salmon_quant.tar.gz.md5" ] && md5sum -c "9_mmseqs_salmon_quant.tar.gz.md5" >/dev/null 2>&1 \
    && [ -f "9_mmseqs_salmon_quant_merge.tar.gz" ] && [ -f "9_mmseqs_salmon_quant_merge.tar.gz.md5" ] && md5sum -c "9_mmseqs_salmon_quant_merge.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (both archives verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Recover the raw salmon index from its archive if a previous successful run already
    # deleted 9_mmseqs_salmon_index/ (this step needs the raw index, not just the .tar.gz)
    if [ ! -d "9_mmseqs_salmon_index/nr_index" ] || [ -z "$(ls -A 9_mmseqs_salmon_index/nr_index 2>/dev/null)" ]; then
        echo "${workflow_step}: 9_mmseqs_salmon_index/ not found — attempting to extract it from 9_mmseqs_salmon_index.tar.gz" | tee -a 0_workflow_progress.log
        if [ -f "9_mmseqs_salmon_index.tar.gz" ]; then
            tar -xzf 9_mmseqs_salmon_index.tar.gz
        fi
        if [ ! -d "9_mmseqs_salmon_index/nr_index" ] || [ -z "$(ls -A 9_mmseqs_salmon_index/nr_index 2>/dev/null)" ]; then
            echo "✗  ${workflow_step}: 9_mmseqs_salmon_index could not be found or recovered. Run the Salmon index step first." | tee -a 0_workflow_progress.log
            exit 1
        fi
    fi

    # Create an output directory
    mkdir -p 9_mmseqs_salmon_quant

    # Calculate sample size
    i=1
    r1_files=(5_bwa_reads/*_1.fq.gz)
    sample_count=${#r1_files[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 5_bwa_reads/*_1.fq.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate salmon
    # Loop through a list of sample files
    for r1 in "${r1_files[@]}"; do

        # Obtain r2 path
        r2=${r1/_1.fq.gz/_2.fq.gz}
        # Extract r1 file name
        filename=${r1##*/}
        # Extract sample name
        sample=${filename%_trimmed_nohost_1.fq.gz}

        # Skip sample if output already exists and looks complete (quant.sf non-empty via symlink,
        # plus lib_format_counts.json which Salmon writes only after a successful run)
        output_file="9_mmseqs_salmon_quant/${sample}/${sample}_salmon.tsv"
        completion_marker="9_mmseqs_salmon_quant/${sample}/lib_format_counts.json"
        if [ -s "$output_file" ] && [ -f "$completion_marker" ]; then
            echo "9) Salmon output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
            i=$((i + 1))
            continue
        elif [ -d "9_mmseqs_salmon_quant/${sample}" ]; then
            echo "9) Salmon found incomplete output for sample: $sample. Removing partial directory and reprocessing."
            rm -rf "9_mmseqs_salmon_quant/${sample}"
        fi

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Run main software
        salmon quant \
            -p $(nproc --ignore=1) \
            -i 9_mmseqs_salmon_index/nr_index \
            -l A \
            --meta \
            -1 "${r1}" \
            -2 "${r2}" \
            -o "9_mmseqs_salmon_quant/${sample}"

        # Rename count file
        ln -s "quant.sf" "$output_file"

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done

    # Merge results | tee -a 0_workflow_progress.log
    echo "Merging outputs" | tee -a 0_workflow_progress.log
    out_dir="9_mmseqs_salmon_quant_merge"
    mkdir -p ${out_dir}
    sample_dirs=(9_mmseqs_salmon_quant/*/)
    if [ ${#sample_dirs[@]} -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 9_mmseqs_salmon_quant/*/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi
    salmon quantmerge --quants "${sample_dirs[@]}" --column tpm      -o "${out_dir}/salmon_tpm.tsv"
    salmon quantmerge --quants "${sample_dirs[@]}" --column numreads -o "${out_dir}/salmon_numreads.tsv"
    salmon quantmerge --quants "${sample_dirs[@]}" --column len      -o "${out_dir}/salmon_length.tsv"

    # Deactivate Conda environment
    conda deactivate

    # Compress merged tables
    echo "${workflow_step}: Compressing merged Salmon tables" | tee -a 0_workflow_progress.log
    pigz -p $(nproc --ignore=1) -f "${out_dir}/salmon_tpm.tsv" "${out_dir}/salmon_numreads.tsv" "${out_dir}/salmon_length.tsv"

    # Compress the merged output directory
    compressed_file="9_mmseqs_salmon_quant_merge.tar.gz"
    itens_to_compress=(9_mmseqs_salmon_quant_merge)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Compress the quantification output directory
    compressed_file="9_mmseqs_salmon_quant.tar.gz"
    itens_to_compress=(9_mmseqs_salmon_quant)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Clean temporary files
    rm -rf 9_mmseqs_salmon_quant

    # Delete the raw salmon index now that quantification has been generated from it
    echo "${workflow_step}: Deleting 9_mmseqs_salmon_index (kept as 9_mmseqs_salmon_index.tar.gz)" | tee -a 0_workflow_progress.log
    rm -rf 9_mmseqs_salmon_index

    # Delete the raw MMseqs2 non-redundant catalog now that every step-9 substep that needs it
    # (AMRFinderPlus, dbCAN, eggNOG-mapper, Salmon index) has already run
    # (nothing later in the pipeline reads 9_mmseqs/ again; 9_mmseqs.tar.gz keeps the data)
    echo "${workflow_step}: Deleting 9_mmseqs (kept as 9_mmseqs.tar.gz)" | tee -a 0_workflow_progress.log
    rm -rf 9_mmseqs
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


# ###########################################################
# 10) Binning - Contig length filter and assembly distances
# ###########################################################

# This session uses information from file metagenomes.tsv (column 1: sample, column 4: isolation source / host)
# Every sample is binned against its OWN filtered assembly (no concatenation step)
# Coverage profiles come from mapping reads against that assembly; max_coverage_samples sets how many read sets are used:
#   - max_coverage_samples=1 -> single-sample binning (only the sample's own reads, 1 BAM per assembly)
#   - max_coverage_samples=k -> multi-sample binning with the sample's own reads + the k-1 same-host samples whose
#                               filtered assemblies are closest by Mash distance (Huang et al. 2024, Nat Microbiol)
#   - max_coverage_samples=0 -> multi-sample binning with ALL samples from the same host (N x N mappings per host)
# Hosts with a single sample always fall back to single-sample binning, whatever the value
# BAMs, alignment logs and flagstat files for each assembly are written to 11_minimap/<sample>_mapping/
# The logs and flagstat files always stay there; the BAMs are deleted after binning unless keep_bams=true (step 11)
# COMEBin reads only the selected BAMs through a link directory
# Using a GPU is highly recommended for COMEBin

############################################################
## 10.1) SeqKit

# Minimum contig size kept by SeqKit
msize=1000
# Threads for multithreaded tools
threads=$(nproc --ignore=1)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="10) SeqKit"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 10_seqkit

# Calculate the sample count to display loop progress
i=1
fasta_files=(7_megahit/*_megahit.fasta.gz)
sample_count=${#fasta_files[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: No input found matching 7_megahit/*_megahit.fasta.gz. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Activate Conda environment
conda activate seqkit
# Loop through a list of sample files
for file in "${fasta_files[@]}"; do

    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%_megahit.fasta.gz}

    # Skip sample if output already exists and is a valid, complete gzip file
    output_fasta="10_seqkit/${sample}_megahit_filtered.fasta"
    output_gz="${output_fasta}.gz"
    if [ -f "$output_gz" ] && gzip -t "$output_gz" 2>/dev/null; then
        echo "${workflow_step} output file already exists and is valid for sample: $sample. Skipping sample."
        i=$((i + 1))
        continue
    elif [ -f "$output_fasta" ] || [ -f "$output_gz" ]; then
        echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
        rm -f "$output_fasta" "$output_gz" "${output_gz}.md5"
    fi

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Run SeqKit
    seqkit seq \
        --min-len $msize \
        -g \
        "$file" \
        > "$output_fasta"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

# Compress filtered assembly files (skip ones already compressed in a previous run)
echo "Compressing files"
for file in 10_seqkit/*.fasta; do
    [ -f "${file}.gz" ] && gzip -t "${file}.gz" 2>/dev/null && continue
    pigz -k -p "$threads" "${file}"
done

# Generate checksum files (skip files already verified against an existing .md5)
(cd 10_seqkit && for file in *.fasta.gz; do
    [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
    echo "Processing checksum of file: ${file}"
    md5sum "${file}" > "${file}.md5"
done) | tee -a 0_workflow_progress.log
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
(cd 10_seqkit && md5sum -c *.md5) | tee -a 0_workflow_progress.log

# Delete the redundant plain .fasta copies in 10_seqkit/ (kept as .fasta.gz; COMEBin gets a temporary uncompressed copy in step 11)
raw_seqkit_fastas=(10_seqkit/*.fasta)
if [ ${#raw_seqkit_fastas[@]} -gt 0 ]; then
    echo "${workflow_step}: Deleting redundant plain .fasta copies in 10_seqkit/ (kept as .fasta.gz)" | tee -a 0_workflow_progress.log
    rm -f "${raw_seqkit_fastas[@]}"
fi
# Archive 10_seqkit (skip if a verified archive already exists)
if [ -d "10_seqkit" ] && ! { [ -f "10_seqkit.tar.gz" ] && [ -f "10_seqkit.tar.gz.md5" ] && md5sum -c "10_seqkit.tar.gz.md5" >/dev/null 2>&1; }; then
    seqkit_compressed_file="10_seqkit.tar.gz"
    seqkit_itens_to_compress=(10_seqkit)
    echo "${workflow_step}: Compressing 10_seqkit" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${seqkit_compressed_file}" "${seqkit_itens_to_compress[@]}"; then
        echo "✗ ERROR — ${seqkit_compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    md5sum "${seqkit_compressed_file}" > "${seqkit_compressed_file}".md5
    echo "${workflow_step}: Checking file integrity of ${seqkit_compressed_file}" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${seqkit_compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗ ERROR — ${seqkit_compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 10.2) SeqKit -> Mash (distances between filtered assemblies; used to pick the coverage samples in step 11)

# Mash settings (Huang et al. 2024, Nat Microbiol: -s 100000 -k 32)
mash_sketch_size=100000
mash_kmer=32
# Threads for multithreaded tools
threads=$(nproc --ignore=1)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="10) Mash"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

if [ ! -f "metagenomes.tsv" ]; then
    echo "✗ ERROR — ${workflow_step}: metagenomes.tsv not found." | tee -a 0_workflow_progress.log
    exit 1
fi

# Create output directory
mkdir -p 10_seqkit_mash

# Sample -> filtered assembly table (column 1 = sample from metagenomes.tsv, column 2 = file),
# used to translate Mash file names back to sample names (sample names may contain "_")
mash_inputs_tsv="10_seqkit_mash/mash_inputs.tsv"
: > "${mash_inputs_tsv}.tmp"
for sample in $(awk -F'\t' '{sub(/\r$/, "")} $1 != "" {print $1}' metagenomes.tsv); do
    assembly_files=(10_seqkit/"${sample}"_*megahit_filtered.fasta.gz)
    if [ ${#assembly_files[@]} -ne 1 ]; then
        echo "✗ ERROR — ${workflow_step}: expected 1 filtered assembly for sample ${sample} in 10_seqkit/, found ${#assembly_files[@]}." | tee -a 0_workflow_progress.log
        exit 1
    fi
    printf '%s\t%s\n' "$sample" "${assembly_files[0]}" >> "${mash_inputs_tsv}.tmp"
done

# Recompute only if the distance table is missing or the set of assemblies changed since the last run
mash_dist_file="10_seqkit_mash/mash_dist.tsv"
if [ -s "$mash_dist_file" ] && [ -f "$mash_inputs_tsv" ] && cmp -s "$mash_inputs_tsv" "${mash_inputs_tsv}.tmp"; then
    rm -f "${mash_inputs_tsv}.tmp"
    echo "✔  ${workflow_step}: distance table already exists for the same assemblies (${mash_dist_file}). Skipping." | tee -a 0_workflow_progress.log
else
    mv "${mash_inputs_tsv}.tmp" "$mash_inputs_tsv"
    n_assemblies=$(wc -l < "$mash_inputs_tsv")
    echo "▶  ${workflow_step} — ${n_assemblies} assemblies (-s ${mash_sketch_size} -k ${mash_kmer}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    loop_start_time=$SECONDS

    # Activate Conda environment
    conda activate mash
    mash sketch \
        -s "$mash_sketch_size" \
        -k "$mash_kmer" \
        -p "$threads" \
        -o 10_seqkit_mash/assemblies \
        $(cut -f2 "$mash_inputs_tsv")
    mash dist \
        -p "$threads" \
        10_seqkit_mash/assemblies.msh \
        10_seqkit_mash/assemblies.msh \
        > "${mash_dist_file}.tmp"
    # Deactivate Conda environment
    conda deactivate

    # Translate file names to sample names: sample1, sample2, distance (written only when complete)
    awk -F'\t' 'NR==FNR {name[$2] = $1; next} {print name[$1] "\t" name[$2] "\t" $3}' \
        "$mash_inputs_tsv" "${mash_dist_file}.tmp" > "${mash_dist_file}.named.tmp"
    if awk -F'\t' '$1 == "" || $2 == "" {bad = 1} END {exit !bad}' "${mash_dist_file}.named.tmp"; then
        echo "✗ ERROR — ${workflow_step}: could not match some Mash file names to samples." | tee -a 0_workflow_progress.log
        exit 1
    fi
    mv "${mash_dist_file}.named.tmp" "$mash_dist_file"
    rm -f "${mash_dist_file}.tmp"

    loop_elapsed_time=$((SECONDS - loop_start_time))
    loop_running_time=$(printf "%02d:%02d:%02d" $((loop_elapsed_time / 3600)) $(((loop_elapsed_time % 3600) / 60)) $((loop_elapsed_time % 60)))
    echo "✔  ${workflow_step} — ${n_assemblies} assemblies @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log
fi

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
running_time=$(printf "%02d:%02d:%02d" $((elapsed_time / 3600)) $(((elapsed_time % 3600) / 60)) $((elapsed_time % 60)))
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
# 11) Binning - Mapping and binning
############################################################

# For every sample: map the reads of the selected same-host samples against its assembly, bin it with COMEBin,
# keep the bins, the mapping statistics and the run records
# 11_minimap/<sample>_mapping/ always keeps the alignment logs and flagstat files
# keep_bams=false: BAMs are deleted after each assembly is binned (peak disk usage = BAMs of a single assembly)
# keep_bams=true : BAMs are kept too (disk usage grows with every assembly; reused by later runs)
# A sample is complete only when 11_minimap_comebin/<sample>_comebin/<sample>_comebin.log exists
# An interrupted sample resumes from its valid BAMs and reruns COMEBin from scratch

############################################################
## 11.1) Minimap2 index (one index per sample assembly)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="11) Minimap2 index"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Sample names from column 1 of metagenomes.tsv, in table order (\r removed in case the file was saved on Windows)
if [ ! -f "metagenomes.tsv" ]; then
    echo "✗ ERROR — ${workflow_step}: metagenomes.tsv not found." | tee -a 0_workflow_progress.log
    exit 1
fi
samples=($(awk -F'\t' '{sub(/\r$/, "")} $1 != "" {print $1}' metagenomes.tsv))
sample_count=${#samples[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: no samples found in metagenomes.tsv." | tee -a 0_workflow_progress.log
    exit 1
fi

# Create output directory
mkdir -p 11_minimap_index

# Track whether this step actually (re)built any index
work_done=false

# Activate conda environment
conda activate minimap2
i=1
for sample in "${samples[@]}"; do

    # Skip sample if index already exists (written to a temporary name and renamed only when complete)
    output_file="11_minimap_index/${sample}.mmi"
    if [ -s "$output_file" ]; then
        echo "${workflow_step}: file already exists for sample: $sample ($output_file). Skipping index."
        i=$((i + 1))
        continue
    fi
    rm -f "${output_file}.tmp" "${output_file}.md5"

    # Locate the filtered assembly of this sample (the file name may carry suffixes such as _trimmed_nohost)
    assembly_files=(10_seqkit/"${sample}"_*megahit_filtered.fasta.gz)
    if [ ${#assembly_files[@]} -ne 1 ]; then
        echo "✗ ERROR — ${workflow_step}: expected 1 filtered assembly for sample ${sample} in 10_seqkit/, found ${#assembly_files[@]}." | tee -a 0_workflow_progress.log
        exit 1
    fi
    assembly_file="${assembly_files[0]}"

    # An index will actually be (re)built for this sample
    work_done=true

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Run software
    minimap2 \
        -x sr \
        -d "${output_file}.tmp" \
        "$assembly_file"
    mv "${output_file}.tmp" "$output_file"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="11_minimap_index.tar.gz"
itens_to_compress=(11_minimap_index)

# Verifying large archives can take minutes; tell the user before it starts
echo "${workflow_step}: Verifying existing archive and index checksums (may take a while)" | tee -a 0_workflow_progress.log

# Skip re-checksumming/recompressing/re-verifying if nothing changed and a valid
# archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Generate checksum files for the index files (skip files already verified against an existing .md5)
    for file in 11_minimap_index/*.mmi; do
        [ -f "${file}.md5" ] && md5sum -c "${file}.md5" >/dev/null 2>&1 && continue
        echo "Processing checksum of file: ${file}"
        md5sum "${file}" > "${file}.md5"
    done

    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗ ERROR — ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗ ERROR — ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
## 11.2) Minimap2 -> COMEBin + SemiBin2 (coverage samples chosen by Mash, step 10.2)

# Both binners run on the same BAMs, one assembly at a time, before the BAMs are deleted.
# Each binner has its own completion marker, so a rerun only runs the binner that is missing
# (e.g. samples already binned by COMEBin are remapped and binned only by SemiBin2).

# Create output directories
mkdir -p 11_minimap 11_minimap_comebin 11_minimap_semibin

# Number of read sets (BAMs / coverage profiles) mapped against each assembly, the sample itself included
# 1 = single-sample
# k = sample itself + the k-1 same-host samples closest by Mash distance between filtered assemblies (step 10.2)
# 0 = no limit (all samples from the same host)
max_coverage_samples=10
if ! [[ "$max_coverage_samples" =~ ^[0-9]+$ ]]; then
    echo "✗ ERROR — max_coverage_samples must be a non-negative integer (got: ${max_coverage_samples})." | tee -a 0_workflow_progress.log
    exit 1
fi
# COMEBin settings
comebin_views=6
comebin_device="cuda"   # cuda, cuda:N or cpu
# Fixed random seed for reproducible runs (same hardware and device)
comebin_seed=42
# SemiBin2 settings
semibin_engine="auto"   # auto, gpu or cpu
semibin_seed=42
# SemiBin2 always trains its own model on each assembly (self-supervised); no pre-trained environment model is used
# Minimum contig length (bp) binned by SemiBin2
# Empty ("") = SemiBin2 chooses it for each assembly (1000 or 2500, depending on the contig length distribution)
# COMEBin has a fixed cutoff that run_comebin.sh cannot change (contig_len defaults in COMEBin/main.py):
# it only uses and bins contigs longer than 1000 bp; set 1001 here to give SemiBin2 the same contigs
semibin_min_len=""
# Threads for multithreaded tools
threads=$(nproc --ignore=1)
# Threads for samtools view/sort in the mapping pipe (minimap2 uses $threads)
samtools_threads=8
# Memory per samtools sort thread (total ≈ samtools_threads × this value; 8 × 3G = 24 GB)
# Larger values avoid writing temporary sort files to disk; use 1G on machines with less free RAM
samtools_sort_mem="3G"
# Temporary directory for samtools sort on the 12 TB HDD, unique per run
sort_tmp_root=$(mktemp -d "${PWD}/11_minimap/samtools_sort_tmp_XXXXXX")
# Concurrent Leiden worker processes in COMEBin clustering (lower it if clustering runs out of RAM)
comebin_leiden_workers=$threads
# Keep the BAMs after binning (true/false); kept BAMs are reused by later runs with other coverage samples
keep_bams=false

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="11) Minimap2 + COMEBin + SemiBin2"
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# metagenomes.tsv: column 1 = sample, column 4 = isolation source (host), which defines the binning groups
# In every awk call, -F'\t' splits columns by tab (empty columns are kept) and sub(/\r$/, "") removes
# the \r left at the end of lines when the file was saved on Windows
if [ ! -f "metagenomes.tsv" ]; then
    echo "✗ ERROR — ${workflow_step}: metagenomes.tsv not found." | tee -a 0_workflow_progress.log
    exit 1
fi

# Stop if any sample has no isolation source (column 4 empty, NA, none or -)
missing=$(awk -F'\t' '{sub(/\r$/, "")} $1 != "" && ($4 == "" || tolower($4) == "na" || tolower($4) == "none" || $4 == "-") {print $1}' metagenomes.tsv)
if [ -n "$missing" ]; then
    echo "✗ ERROR — ${workflow_step}: samples without isolation_source (column 4) in metagenomes.tsv: ${missing}" | tee -a 0_workflow_progress.log
    exit 1
fi

# Mash distances (step 10.2) are needed to rank the coverage samples
if [ ! -s "10_seqkit_mash/mash_dist.tsv" ]; then
    echo "✗ ERROR — ${workflow_step}: 10_seqkit_mash/mash_dist.tsv not found. Run step 10.2 first." | tee -a 0_workflow_progress.log
    exit 1
fi

# Sample names, in table order
samples=($(awk -F'\t' '{sub(/\r$/, "")} $1 != "" {print $1}' metagenomes.tsv))
sample_count=${#samples[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: no samples found in metagenomes.tsv." | tee -a 0_workflow_progress.log
    exit 1
fi
echo "${sample_count} assemblies (max_coverage_samples=${max_coverage_samples})" | tee -a 0_workflow_progress.log

# Track whether each binner actually (re)binned any sample (decides whether its archive is rebuilt)
comebin_work_done=false
semibin_work_done=false

i=1
for sample in "${samples[@]}"; do

    # Final per-sample directories and raw run directories of each binner
    comebin_dir="11_minimap_comebin/${sample}_comebin"
    comebin_run_dir="11_minimap_comebin/${sample}_comebin_run"
    semibin_dir="11_minimap_semibin/${sample}_semibin"
    semibin_run_dir="11_minimap_semibin/${sample}_semibin_run"
    # Temporary uncompressed assembly (COMEBin only) and temporary BAMs
    input_dir="11_minimap_comebin/${sample}_comebin_input"
    map_dir="11_minimap/${sample}_mapping"
    # Symlinks to the selected BAMs only (COMEBin reads every .bam in the directory given to -p)
    bam_links_dir="11_minimap/${sample}_bams"

    # Completion markers (the last file moved into each final directory)
    comebin_marker="${comebin_dir}/${sample}_comebin.log"
    semibin_marker="${semibin_dir}/${sample}_semibin_contig_bins.tsv"
    comebin_done=false
    semibin_done=false
    [ -f "$comebin_marker" ] && comebin_done=true
    [ -f "$semibin_marker" ] && semibin_done=true

    # Host (isolation source) of this sample
    host=$(awk -F'\t' -v s="$sample" '{sub(/\r$/, "")} $1 == s {print $4}' metagenomes.tsv)

    # Reads mapped against this assembly: the sample itself first, then the other samples of the same
    # host sorted by Mash distance to this assembly (closest first), up to max_coverage_samples (0 = all)
    cov_samples=("$sample")
    for other in $(awk -F'\t' -v h="$host" -v s="$sample" '
            NR == FNR { sub(/\r$/, ""); if ($4 == h && $1 != s) same_host[$1] = 1; next }
            $1 == s && ($2 in same_host) { print $2 "\t" $3 }' metagenomes.tsv 10_seqkit_mash/mash_dist.tsv \
            | sort -t$'\t' -k2,2g -k1,1 | cut -f1); do
        if [ "$max_coverage_samples" -gt 0 ] && [ ${#cov_samples[@]} -ge "$max_coverage_samples" ]; then
            break
        fi
        cov_samples+=("$other")
    done
    current_cov=$(echo "${cov_samples[@]}" | tr ' ' ',')

    # Warn if existing bins were built with a different set of coverage samples
    # (e.g. max_coverage_samples changed since that run); delete the final directory to rebin
    for cov_record in "${comebin_dir}/${sample}_coverage_samples.txt" "${semibin_dir}/${sample}_coverage_samples.txt"; do
        previous_cov=$(paste -sd, "$cov_record" 2>/dev/null || true)
        if [ -n "$previous_cov" ] && [ "$previous_cov" != "$current_cov" ]; then
            echo "⚠️ WARNING — ${workflow_step}: ${cov_record} lists coverage samples [${previous_cov}], current selection is [${current_cov}]. Delete $(dirname "$cov_record") to rebin, and also 12_binette_tables/${sample}_*.tsv, 12_binette_reports/${sample}_binette and 12_binette_bins/${sample}_binette so that Binette uses the new bins." | tee -a 0_workflow_progress.log
        fi
    done

    # If only COMEBin is done, SemiBin2 uses the same coverage samples as COMEBin,
    # so both binners (and Binette, step 12) work from the same coverage profiles
    comebin_cov_record="${comebin_dir}/${sample}_coverage_samples.txt"
    if [ "$comebin_done" = true ] && [ "$semibin_done" = false ] && [ -s "$comebin_cov_record" ]; then
        cov_samples=($(cat "$comebin_cov_record"))
    fi

    # Skip sample if both binners are done
    # Leftover directories from an interruption during the final cleanup are removed
    if [ "$comebin_done" = true ] && [ "$semibin_done" = true ]; then
        echo "${workflow_step}: sample ${sample} already binned by COMEBin and SemiBin2. Skipping."
        rm -rf "$comebin_run_dir" "$semibin_run_dir" "$input_dir" "$bam_links_dir"
        if [ "$keep_bams" != true ]; then
            rm -f "$map_dir"/*.bam "$map_dir"/*.bam.bai "$map_dir"/*.tmp.*.bam "$map_dir"/*.partial.bam
        fi
        i=$((i + 1))
        continue
    fi

    # Remove partial outputs from an interrupted run (valid BAMs are kept and reused)
    if [ "$comebin_done" = false ] && { [ -d "$comebin_dir" ] || [ -d "$comebin_run_dir" ]; }; then
        echo "${workflow_step}: found incomplete COMEBin output for sample ${sample}. Removing partial files and reprocessing."
        rm -rf "$comebin_dir" "$comebin_run_dir"
    fi
    if [ "$semibin_done" = false ] && { [ -d "$semibin_dir" ] || [ -d "$semibin_run_dir" ]; }; then
        echo "${workflow_step}: found incomplete SemiBin2 output for sample ${sample}. Removing partial files and reprocessing."
        rm -rf "$semibin_dir" "$semibin_run_dir"
    fi
    rm -rf "$input_dir" "$bam_links_dir"

    # Locate the filtered assembly and the index (built in step 11.1) of this sample (the file name may carry suffixes such as _trimmed_nohost)
    assembly_files=(10_seqkit/"${sample}"_*megahit_filtered.fasta.gz)
    if [ ${#assembly_files[@]} -ne 1 ]; then
        echo "✗ ERROR — ${workflow_step}: expected 1 filtered assembly for sample ${sample} in 10_seqkit/, found ${#assembly_files[@]}." | tee -a 0_workflow_progress.log
        exit 1
    fi
    assembly_file="${assembly_files[0]}"
    ref_index="11_minimap_index/${sample}.mmi"
    if [ ! -s "$ref_index" ]; then
        echo "✗ ERROR — ${workflow_step}: index not found for sample ${sample} (${ref_index}). Run step 11.1 first." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}, host ${host}, ${#cov_samples[@]} BAM(s): ${cov_samples[*]}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    ########################################################
    ### Mapping (reads of the sample itself and of the other samples from the same host)

    mkdir -p "$map_dir"

    # BAMs of other read sets already in this directory (e.g. from a run with another max_coverage_samples)
    # are kept: the binners only see the BAMs linked in ${bam_links_dir}

    # Activate conda environment
    conda activate minimap2
    for reads in "${cov_samples[@]}"; do

        # Skip pair if a valid BAM is left from an interrupted run
        output_file="${map_dir}/${reads}.mapped.sorted.bam"
        if [ -f "$output_file" ] && samtools quickcheck "$output_file" 2>/dev/null; then
            echo "${workflow_step}: mapping already exists and is valid for reads ${reads} vs assembly ${sample}. Skipping."
            continue
        fi
        rm -f "$output_file" "${output_file%.bam}.partial.bam" \
            "${map_dir}/${reads}_alignment.log" \
            "${map_dir}/${reads}_allreads_flagstat.txt" \
            "${map_dir}/${reads}_mappedreads_flagstat.txt"

        # Remove leftover samtools sort temporary files from an interrupted previous run
        # (otherwise samtools sort fails to create them with "File exists")
        stale_tmp=("${output_file}".tmp.*.bam)
        if [ ${#stale_tmp[@]} -gt 0 ]; then
            rm -f "${stale_tmp[@]}"
        fi

        # Locate the host-free reads of this read set (written by step 5.3 for every sample,
        # as files for host-associated samples or as links to the fastp reads otherwise)
        r1_files=(5_bwa_reads/"${reads}"_trimmed_nohost_1.fq.gz)
        r2_files=(5_bwa_reads/"${reads}"_trimmed_nohost_2.fq.gz)
        if [ ! -f "${r1_files[0]}" ] || [ ! -f "${r2_files[0]}" ]; then
            echo "✗ ERROR — ${workflow_step}: read pair of sample ${reads} not found (expected ${r1_files[0]} and ${r2_files[0]})." | tee -a 0_workflow_progress.log
            exit 1
        fi
        
        # Inform current pair
        echo "▶  Minimap2 — Mapping reads ${reads} → assembly ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        map_start_time=$SECONDS

        # Map the reads to contigs and generate bam file (no intermediate files, only mapped reads, header kept)
        # samtools view -u: uncompressed BAM inside the pipe (samtools sort would decompress it anyway)
        # samtools sort -m: memory per sort thread, to avoid (or reduce) temporary files on disk
        # samtools sort -T: temporary sort files in a directory unique to this run
        # The BAM is written as .partial.bam and renamed only after the whole pipe succeeded
        minimap2 \
            -t "$threads" \
            -ax sr \
            "$ref_index" \
            "${r1_files[0]}" \
            "${r2_files[0]}" \
            2> "${map_dir}/${reads}_alignment.log" \
            | tee >(samtools flagstat - > "${map_dir}/${reads}_allreads_flagstat.txt") \
            | samtools view -u -h -F 4 -@ "$samtools_threads" - \
            | tee >(samtools flagstat - > "${map_dir}/${reads}_mappedreads_flagstat.txt") \
            | samtools sort -@ "$samtools_threads" -m "$samtools_sort_mem" \
                -T "${sort_tmp_root}/${sample}_${reads}" \
                -o "${output_file%.bam}.partial.bam"
        mv "${output_file%.bam}.partial.bam" "$output_file"

        # Validate the resulting BAM file; binning must not run on an incomplete coverage profile
        if ! samtools quickcheck "$output_file" 2>>11_minimap_corrupted.txt; then
            echo "✗ ERROR — ${workflow_step}: BAM failed integrity check for reads ${reads} vs assembly ${sample}. Removed; rerun the script." | tee -a 0_workflow_progress.log
            rm -f "$output_file"
            exit 1
        fi

        # Show the running time of this mapping
        map_elapsed_time=$((SECONDS - map_start_time))
        map_running_time=$(printf "%02d:%02d:%02d" $((map_elapsed_time / 3600)) $(((map_elapsed_time % 3600) / 60)) $((map_elapsed_time % 60)))
        echo "✔  Minimap2 — Mapping reads ${reads} → assembly ${sample} @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${map_running_time}" | tee -a 0_workflow_progress.log

    done
    # Deactivate Conda environment
    conda deactivate

    # Directory with symlinks to the selected BAMs only, shared by COMEBin and SemiBin2,
    # so extra BAMs kept in ${map_dir} are ignored
    mkdir -p "$bam_links_dir"
    for reads in "${cov_samples[@]}"; do
        ln -s "$(realpath "${map_dir}/${reads}.mapped.sorted.bam")" "${bam_links_dir}/${reads}.mapped.sorted.bam"
    done
    n_links=$(find "$bam_links_dir" -name '*.bam' | wc -l)
    if [ "$n_links" -ne ${#cov_samples[@]} ]; then
        echo "✗ ERROR — ${workflow_step}: ${n_links} BAM links in ${bam_links_dir}, expected ${#cov_samples[@]}." | tee -a 0_workflow_progress.log
        exit 1
    fi

    ########################################################
    ### COMEBin

    if [ "$comebin_done" = true ]; then
        echo "${workflow_step}: COMEBin already completed for sample ${sample}. Skipping COMEBin."
    else
        comebin_work_done=true

        # COMEBin does not read gzipped FASTA: write a temporary uncompressed copy
        mkdir -p "$input_dir"
        pigz -dc -p "$threads" "$assembly_file" > "${input_dir}/${sample}.fasta"

        # Inform COMEBin start
        echo "▶  COMEBin — Binning ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        comebin_start_time=$SECONDS

        # Activate conda environment
        conda activate comebin

        # Run the software
        if ! run_comebin.sh \
            -a "${input_dir}/${sample}.fasta" \
            -p "$bam_links_dir" \
            -o "$comebin_run_dir" \
            -n "$comebin_views" \
            -d "$comebin_device" \
            -s "$comebin_seed" \
            -t "$threads" \
            -w "$comebin_leiden_workers"; then
            echo "✗ ERROR — ${workflow_step}: COMEBin failed for sample ${sample}. See ${comebin_run_dir}." | tee -a 0_workflow_progress.log
            exit 1
        fi
        # The wrapper may return 0 even when an inner stage fails: check the final outputs explicitly
        if [ ! -d "${comebin_run_dir}/comebin_res/comebin_res_bins" ] || [ ! -f "${comebin_run_dir}/comebin_res/comebin_res.tsv" ] \
            || [ ! -f "${comebin_run_dir}/comebin_res/comebin.log" ]; then
            echo "✗ ERROR — ${workflow_step}: COMEBin finished without final bins for sample ${sample}. See ${comebin_run_dir}." | tee -a 0_workflow_progress.log
            exit 1
        fi

        # Deactivate Conda environment
        conda deactivate

        # Rename, compress and organize bin files (<id>.fa -> <sample>Bin<id>.fasta.gz)
        mkdir -p "$comebin_dir"
        for file in "${comebin_run_dir}"/comebin_res/comebin_res_bins/*.fa; do
            bin_id=$(basename "$file" .fa)
            mv "$file" "${comebin_dir}/${sample}Bin${bin_id}.fasta"
        done
        bin_fastas=("${comebin_dir}"/*.fasta)
        if [ ${#bin_fastas[@]} -gt 0 ]; then
            pigz -p "$threads" "${bin_fastas[@]}"
        else
            echo "⚠️ WARNING — ${workflow_step}: COMEBin produced no bins for sample ${sample}." | tee -a 0_workflow_progress.log
        fi

        # Keep the contig-to-bin table, the clustering quality estimate and run records
        mv "${comebin_run_dir}/comebin_res/comebin_res.tsv" "${comebin_dir}/${sample}_comebin_res.tsv"
        [ -f "${comebin_run_dir}/comebin_res/cluster_res/estimate_res.txt" ] && mv "${comebin_run_dir}/comebin_res/cluster_res/estimate_res.txt" "${comebin_dir}/${sample}_estimate_res.txt"
        [ -f "${comebin_run_dir}/comebin_res/training.log" ] && mv "${comebin_run_dir}/comebin_res/training.log" "${comebin_dir}/${sample}_training.log"
        [ -f "${comebin_run_dir}/comebin_res/config.yml" ] && mv "${comebin_run_dir}/comebin_res/config.yml" "${comebin_dir}/${sample}_config.yml"

        # Record which read sets were mapped against this assembly (one per line, the sample itself first)
        printf '%s\n' "${cov_samples[@]}" > "${comebin_dir}/${sample}_coverage_samples.txt"

        # Main log is moved last: it marks COMEBin as complete for this sample
        mv "${comebin_run_dir}/comebin_res/comebin.log" "$comebin_marker"

        # Delete intermediate COMEBin files (augmented views, embeddings, checkpoint, clustering candidates)
        # and the temporary uncompressed assembly
        rm -rf "$comebin_run_dir" "$input_dir"

        # Show the running time of COMEBin
        comebin_elapsed_time=$((SECONDS - comebin_start_time))
        comebin_running_time=$(printf "%02d:%02d:%02d" $((comebin_elapsed_time / 3600)) $(((comebin_elapsed_time % 3600) / 60)) $((comebin_elapsed_time % 60)))
        echo "✔  COMEBin — Binning ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${comebin_running_time}" | tee -a 0_workflow_progress.log
    fi

    ########################################################
    ### SemiBin2

    if [ "$semibin_done" = true ]; then
        echo "${workflow_step}: SemiBin2 already completed for sample ${sample}. Skipping SemiBin2."
    else
        semibin_work_done=true

        # Minimum contig length option, only when semibin_min_len is set
        # (the variable is left unquoted in the command so that an empty value adds nothing)
        semibin_min_len_option=""
        if [ -n "$semibin_min_len" ]; then
            semibin_min_len_option="--min-len ${semibin_min_len}"
        fi

        # Inform SemiBin2 start
        echo "▶  SemiBin2 — Binning ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        semibin_start_time=$SECONDS

        # Activate conda environment
        conda activate semibin

        # Run the software (SemiBin2 reads the gzipped assembly directly)
        # --self-supervised: train a model on this assembly instead of using a pre-trained one
        # --min-len: minimum contig length used in binning, if set (see semibin_min_len above)
        if ! SemiBin2 single_easy_bin \
            --threads "$threads" \
            --engine "$semibin_engine" \
            --random-seed "$semibin_seed" \
            --self-supervised \
            $semibin_min_len_option \
            --input-fasta "$assembly_file" \
            --input-bam "$bam_links_dir"/*.bam \
            --output "$semibin_run_dir"; then
            echo "✗ ERROR — ${workflow_step}: SemiBin2 failed for sample ${sample}. See ${semibin_run_dir}." | tee -a 0_workflow_progress.log
            exit 1
        fi
        # Check the final outputs explicitly
        if [ ! -d "${semibin_run_dir}/output_bins" ] || [ ! -f "${semibin_run_dir}/contig_bins.tsv" ]; then
            echo "✗ ERROR — ${workflow_step}: SemiBin2 finished without final bins for sample ${sample}. See ${semibin_run_dir}." | tee -a 0_workflow_progress.log
            exit 1
        fi

        # Deactivate Conda environment
        conda deactivate

        # Rename and organize bin files (SemiBin_<id>.fa.gz -> <sample>Bin<id>.fasta.gz)
        mkdir -p "$semibin_dir"
        for file in "${semibin_run_dir}"/output_bins/SemiBin_*.fa.gz; do
            filename=$(basename "$file" .fa.gz)
            newname="${filename/#SemiBin_/${sample}Bin}"
            mv "$file" "${semibin_dir}/${newname}.fasta.gz"
        done
        bin_fastas=("${semibin_dir}"/*.fasta.gz)
        if [ ${#bin_fastas[@]} -eq 0 ]; then
            echo "⚠️ WARNING — ${workflow_step}: SemiBin2 produced no bins for sample ${sample}." | tee -a 0_workflow_progress.log
        fi

        # Keep the bin summary and the run log (file names vary between SemiBin2 versions)
        [ -f "${semibin_run_dir}/bins_info.tsv" ] && mv "${semibin_run_dir}/bins_info.tsv" "${semibin_dir}/${sample}_semibin_bins_info.tsv"
        [ -f "${semibin_run_dir}/recluster_bins_info.tsv" ] && mv "${semibin_run_dir}/recluster_bins_info.tsv" "${semibin_dir}/${sample}_semibin_bins_info.tsv"
        [ -f "${semibin_run_dir}/SemiBinRun.log" ] && mv "${semibin_run_dir}/SemiBinRun.log" "${semibin_dir}/${sample}_semibin.log"

        # Record which read sets were mapped against this assembly (one per line, the sample itself first)
        printf '%s\n' "${cov_samples[@]}" > "${semibin_dir}/${sample}_coverage_samples.txt"

        # Contig-to-bin table is moved last: it marks SemiBin2 as complete for this sample
        mv "${semibin_run_dir}/contig_bins.tsv" "$semibin_marker"

        # Delete intermediate SemiBin2 files (features, coverage tables, trained model)
        rm -rf "$semibin_run_dir"

        # Show the running time of SemiBin2
        semibin_elapsed_time=$((SECONDS - semibin_start_time))
        semibin_running_time=$(printf "%02d:%02d:%02d" $((semibin_elapsed_time / 3600)) $(((semibin_elapsed_time % 3600) / 60)) $((semibin_elapsed_time % 60)))
        echo "✔  SemiBin2 — Binning ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${semibin_running_time}" | tee -a 0_workflow_progress.log
    fi

    ########################################################
    ### Delete the BAMs (only after both binners finished)

    # Delete the link directory; the BAMs are deleted unless keep_bams=true
    # (alignment logs and flagstat files stay in ${map_dir})
    rm -rf "$bam_links_dir"
    if [ "$keep_bams" != true ]; then
        rm -f "$map_dir"/*.bam "$map_dir"/*.bam.bai "$map_dir"/*.partial.bam
    fi

    # Count the bins of each binner for the summary line
    comebin_bins=("${comebin_dir}"/*.fasta.gz)
    semibin_bins=("${semibin_dir}"/*.fasta.gz)

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}, ${#comebin_bins[@]} COMEBin bins, ${#semibin_bins[@]} SemiBin2 bins) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done

# Remove the temporary sort directory
rm -rf "$sort_tmp_root"

############################################################
## Bin listing and archive of each binner output directory

for binner in comebin semibin; do

    out_dir="11_minimap_${binner}"
    compressed_file="${out_dir}.tar"
    # Whether this binner (re)binned any sample in this run
    if [ "$binner" = comebin ]; then
        binner_work_done=$comebin_work_done
    else
        binner_work_done=$semibin_work_done
    fi

    # Verifying the archive can take a while; tell the user before it starts
    echo "${workflow_step}: Verifying existing archive checksum of ${compressed_file} (may take a while)" | tee -a 0_workflow_progress.log

    # Skip regenerating the bin listing and re-archiving the whole directory if nothing
    # changed and a valid archive from a previous run already exists
    if [ "$binner_work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
        && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
        echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping archiving." | tee -a 0_workflow_progress.log
        continue
    fi

    # Create a file listing all bins
    echo -e "Sample\tBin" > "${out_dir}/${binner}_all.tsv"
    for filepath in "${out_dir}"/*_"${binner}"/*.fasta.gz; do
        dir_name=$(basename "$(dirname "$filepath")")
        sample="${dir_name%_${binner}}"
        filename=$(basename "$filepath" .fasta.gz)
        echo -e "${sample}\t${filename}" >> "${out_dir}/${binner}_all.tsv"
    done

    # Archive the output directory (kept uncompressed — the bins inside are already
    # individually gzipped, so an extra pigz pass here would be wasted effort)
    echo "Archiving ${out_dir}" | tee -a 0_workflow_progress.log
    if ! tar -cf "${compressed_file}" "${out_dir}"; then
        echo "✗ ERROR — ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗ ERROR — ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

done

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 12) Bin refinement
############################################################

############################################################
## 12.1) Binette -> contig2bin tables
## One table (contig <tab> bin) per sample and binner (SemiBin2 and COMEBin)

# Output directory
tables_dir="12_binette_tables"

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="12) Binette tables"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p "$tables_dir"

# Sample list = column 1 of metagenomes.tsv (no header, skip empty lines)
samples=$(awk -F'\t' 'NF > 0 {print $1}' metagenomes.tsv)
# Calculate the sample count to display loop progress
i=1
sample_count=$(echo "$samples" | grep -c . || true)
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: No samples found in metagenomes.tsv." | tee -a 0_workflow_progress.log
    exit 1
fi

# Loop through samples
for sample in $samples; do

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    for tool in semibin comebin; do

        if [ "$tool" = "semibin" ]; then
            bin_dir="11_minimap_semibin/${sample}_semibin"
        else
            bin_dir="11_minimap_comebin/${sample}_comebin"
        fi
        table="${tables_dir}/${sample}_${tool}.tsv"

        # Skip if table already exists
        if [ -s "$table" ]; then
            echo "${workflow_step} table already exists for sample: ${sample} ${tool}. Skipping."
            continue
        fi

        # Count bins ("Bin" right after the sample name avoids NHP1 matching NHP10)
        if [ ! -d "$bin_dir" ]; then
            echo "⚠️  WARNING — ${workflow_step}: ${bin_dir} not found. Skipping ${sample} ${tool}" | tee -a 0_workflow_progress.log
            continue
        fi
        bin_count=$(find "$bin_dir" -maxdepth 1 -name "${sample}Bin*.fasta.gz" | wc -l)
        if [ "$bin_count" -eq 0 ]; then
            echo "⚠️  WARNING — ${workflow_step}: no bins in ${bin_dir}. Skipping ${sample} ${tool}" | tee -a 0_workflow_progress.log
            continue
        fi

        # Header: keep first word; remove SemiBin2 multi-sample prefix ("<sample>:")
        # Bin numbers are independent between binners (SemiBin2 NHP1Bin0 != COMEBin NHP1Bin0),
        # so the binner name is added to the bin name (e.g. semibin_NHP1Bin0)
        for bin in "$bin_dir"/${sample}Bin*.fasta.gz; do
            bin_name="${tool}_$(basename "$bin" .fasta.gz)"
            zcat "$bin" | awk -v b="$bin_name" '/^>/ {id = substr($1, 2); sub(/^.*:/, "", id); print id "\t" b}'
        done > "${table}.tmp"
        mv "${table}.tmp" "$table"
        echo "${workflow_step} — ${sample} ${tool}: ${bin_count} bins, $(wc -l < "$table") contigs"
    done

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 12.2) Binette
## Refines SemiBin2 + COMEBin bins per sample (one assembly at a time).
## Final bins are written as 12_binette_bins/<sample>_binette/<sample>Bin<N>.fasta.gz
## (N = Binette's number, bins ranked by score), the same layout as 11_minimap_comebin/,
## so step 13 (bin quality control) can be reused.

# Directories
tables_dir="12_binette_tables"
report_dir="12_binette_reports"      # Binette's own output (reports)
bins_dir="12_binette_bins"         # renamed bins, input of step 13
# CheckM2 database
checkm2_db="/db/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
# Threads for multithreaded tools
threads=$(nproc --ignore=1)

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="12) Binette"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create output directories
mkdir -p "$report_dir" "$bins_dir"

# Check CheckM2 database
if [ ! -s "$checkm2_db" ]; then
    echo "✗ ERROR — ${workflow_step}: CheckM2 database not found: ${checkm2_db}" | tee -a 0_workflow_progress.log
    exit 1
fi

# Sample list = column 1 of metagenomes.tsv (no header, skip empty lines)
samples=$(awk -F'\t' 'NF > 0 {print $1}' metagenomes.tsv)
# Calculate the sample count to display loop progress
i=1
sample_count=$(echo "$samples" | grep -c . || true)
if [ "$sample_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: No samples found in metagenomes.tsv." | tee -a 0_workflow_progress.log
    exit 1
fi

# Activate Conda environment
conda activate binette
# Loop through samples
for sample in $samples; do

    raw_out="${report_dir}/${sample}_binette"
    bins_out="${bins_dir}/${sample}_binette"
    names="${bins_out}/${sample}_binette_names.tsv"

    # Skip if already finished (names table is written last)
    if [ -s "$names" ]; then
        echo "${workflow_step} output already exists for sample: ${sample}. Skipping sample."
        i=$((i + 1))
        continue
    fi

    # Assembly of this sample (same pattern as steps 10.2, 11.1 and 11.2: "_" right after the sample name,
    # so NHP1 does not match NHP10 or NHP1ds; works with or without _trimmed_nohost)
    assembly_files=(10_seqkit/"${sample}"_*megahit_filtered.fasta.gz)
    if [ ${#assembly_files[@]} -ne 1 ]; then
        echo "✗ ERROR — ${workflow_step}: expected 1 filtered assembly for sample ${sample} in 10_seqkit/, found ${#assembly_files[@]}." | tee -a 0_workflow_progress.log
        exit 1
    fi
    contigs="${assembly_files[0]}"

    # Tables available for this sample
    tables=""
    for tool in semibin comebin; do
        if [ -s "${tables_dir}/${sample}_${tool}.tsv" ]; then
            tables="${tables} ${tables_dir}/${sample}_${tool}.tsv"
        fi
    done
    if [ -z "$tables" ]; then
        echo "⚠️  WARNING — ${workflow_step}: no contig2bin tables for ${sample}. Skipping sample." | tee -a 0_workflow_progress.log
        i=$((i + 1))
        continue
    fi

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Check that every binned contig exists in the assembly (Binette fails otherwise)
    missing=$(zcat "$contigs" | awk -F'\t' '
        FILENAME != "-" {need[$1] = 1; next}
        /^>/ {id = substr($1, 2); sub(/ .*/, "", id); if (id in need) found++}
        END {print length(need) - found}' $tables -)
    if [ "$missing" -gt 0 ]; then
        echo "✗ ERROR — ${workflow_step}: ${sample}: ${missing} binned contigs not found in ${contigs}" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Run Binette (skipped if a previous run already produced the report)
    if [ ! -s "${raw_out}/final_bins_quality_reports.tsv" ]; then
        binette \
            --contig2bin_tables $tables \
            --contigs "$contigs" \
            --checkm2_db "$checkm2_db" \
            --threads "$threads" \
            --outdir "$raw_out" \
            --verbose
    fi

    # Copy final bins as <sample>Bin<N>.fasta.gz and keep a name table (Binette name -> new name)
    rm -rf "$bins_out"
    mkdir -p "$bins_out"
    printf "binette_name\tbin\n" > "${names}.tmp"
    n=0
    for fa in "${raw_out}"/final_bins/*.fa; do
        if [ ! -e "$fa" ]; then
            echo "⚠️  WARNING — ${workflow_step}: ${sample}: Binette produced no final bins" | tee -a 0_workflow_progress.log
            break
        fi
        old=$(basename "$fa" .fa)
        # Keep Binette's number (binette_bin7 -> <sample>Bin7); Binette numbers bins by score
        new="${sample}Bin$(echo "$old" | sed 's/.*bin//')"
        pigz -p "$threads" -c "$fa" > "${bins_out}/${new}.fasta.gz"
        printf "%s\t%s\n" "$old" "$new" >> "${names}.tmp"
        n=$((n + 1))
    done
    mv "${names}.tmp" "$names"

    # Remove large intermediate files (DIAMOND, proteins) and the uncompressed bins
    rm -rf "${raw_out}/temporary_files" "${raw_out}/final_bins"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}, ${n} bins) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 12.3) Binette -> merge reports
## Merges the quality reports of all samples (with the new bin names)

# Directories and output file
report_dir="12_binette_reports"
bins_dir="12_binette_bins"
merged="12_binette.tsv"

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="12) Binette merge reports"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

report_count=$(find "$report_dir" -mindepth 2 -maxdepth 2 -name final_bins_quality_reports.tsv | wc -l)
if [ "$report_count" -eq 0 ]; then
    echo "✗ ERROR — ${workflow_step}: No Binette reports found in ${report_dir}/." | tee -a 0_workflow_progress.log
    exit 1
fi

# Name tables are read first; key = "<sample>_binette|<binette name>"
# Adds columns "sample" and "bin" (new name) before Binette's columns
awk -F'\t' -v OFS='\t' '
    FILENAME ~ /_binette_names\.tsv$/ {
        if (FNR > 1) {split(FILENAME, p, "/"); new[p[2] "|" $1] = $2}
        next
    }
    FNR == 1 {if (!header_done) {print "sample", "bin", $0; header_done = 1}; next}
    {
        split(FILENAME, p, "/"); s = p[2]; b = new[s "|" $1]
        if (b == "") no_name++
        sub(/_binette$/, "", s)
        print s, b, $0
    }
    END {if (no_name) print "⚠️  WARNING — " no_name " bins without new name in the merged report" > "/dev/stderr"}
' "$bins_dir"/*_binette/*_binette_names.tsv "$report_dir"/*_binette/final_bins_quality_reports.tsv > "$merged"

echo "${workflow_step}: ${report_count} reports merged -> ${merged}" | tee -a 0_workflow_progress.log

# Bins passing the project filter, by source: original SemiBin2 bin, original COMEBin bin,
# or new bin built by Binette (is_original / original_name columns; original names start with "semibin_" or "comebin_")
# Same thresholds as step 13.1, so the total here matches 13_checkm2_passed.txt (change both together)
min_completeness=70
max_contamination=5
# Quality score = completeness - 5 x contamination (Parks et al. 2017)
min_quality_score=50
min_n50=5000
awk -F'\t' -v c="$min_completeness" -v x="$max_contamination" -v q="$min_quality_score" -v n50="$min_n50" '
    NR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; next}
    {
        if ($col["is_original"] == "True") {source = $col["original_name"]; sub(/_.*/, "", source)}
        else source = "binette_new"
        all[source]++
        if ($col["completeness"] >= c && $col["contamination"] <= x \
            && $col["completeness"] - 5 * $col["contamination"] >= q && $col["N50"] >= n50) {pass[source]++; n++}
    }
    END {
        print "source\tfinal_bins\tpassed_filter"
        for (s in all) print s "\t" all[s] "\t" pass[s] + 0
        print "Total bins passing the filter (completeness >= " c ", contamination <= " x ", quality score >= " q ", N50 >= " n50 "): " n + 0
    }
' "$merged" | tee -a 0_workflow_progress.log

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 13) Bin quality filters, taxonomy and clustering
############################################################

############################################################
## 13.1) CheckM2 from Binette
## Binette already ran CheckM2 on the final bins (12_binette.tsv), so CheckM2 is not run again.
## Bins passing the filter go to the next QC steps.

# Input and output files
binette_tsv="12_binette.tsv"
checkm2_passed_list="13_checkm2_passed.txt"

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="13) CheckM2 from Binette"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

if [ ! -s "$binette_tsv" ]; then
    echo "✗ ERROR — ${workflow_step}: ${binette_tsv} not found. Check that step 12 completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Create list of filtered genomes
# Quality thresholds
min_completeness=70
max_contamination=5
# Quality score = completeness - 5 x contamination (Parks et al. 2017); 0 = not applied
min_quality_score=50
min_n50=5000
# Columns of 12_binette.tsv are looked up by header name (bin, completeness, contamination, N50)
echo "${workflow_step}: Filtering genomes from ${binette_tsv} (Completeness >= ${min_completeness}%, Contamination <= ${max_contamination}%, Completeness - 5 x Contamination >= ${min_quality_score}, N50 >= ${min_n50} bp)" | tee -a 0_workflow_progress.log
# Names are written as <bin>.fasta, the same format as CheckM2's Name column used by the next steps
awk -F'\t' -v c="$min_completeness" -v x="$max_contamination" -v q="$min_quality_score" -v n="$min_n50" '
    NR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; next}
    $col["completeness"] >= c && $col["contamination"] <= x && $col["completeness"] - 5 * $col["contamination"] >= q && $col["N50"] >= n {print $col["bin"] ".fasta"}
' "$binette_tsv" > "$checkm2_passed_list"
echo "${workflow_step}: $(wc -l < "$checkm2_passed_list") of $(($(wc -l < "$binette_tsv") - 1)) bins passed -> ${checkm2_passed_list}" | tee -a 0_workflow_progress.log

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 13.2) GUNC
## Runs GUNC on the bins that passed the CheckM2 filter (step 13.1) and writes 13_checkm2_gunc_passed.txt,
## the bins that passed CheckM2 and GUNC (pass.GUNC == True), used by step 14 when its GUNC filter is on.
## Steps 13.3 to 13.5 use every bin of 13_checkm2_passed.txt; GUNC results are only reported there.

# Avoid literal glob pattern
shopt -s nullglob

# Input and output files
checkm2_passed_list="13_checkm2_passed.txt"
gunc_tsv="13_gunc.tsv"
gunc_passed_list="13_checkm2_gunc_passed.txt"

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="13) GUNC"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip the whole step if it already completed successfully (final archive present and valid).
if [ -f "13_gunc.tar.gz" ] && [ -f "13_gunc.tar.gz.md5" ] && md5sum -c "13_gunc.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (13_gunc.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 13_gunc

    # Ensure the CheckM2 filter list from step 13.1 is present
    if [ ! -s "13_checkm2_passed.txt" ]; then
        echo "✗  ${workflow_step}: 13_checkm2_passed.txt not found or empty. Run step 13.1 first." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Filter genomes based on CheckM2 quality thresholds:
    checkm2_passed_list="13_checkm2_passed.txt"

    # Calculate the sample count to display loop progress
    i=1
    sample_dirs=(12_binette_bins/*_binette/)
    sample_count=${#sample_dirs[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 12_binette_bins/*_binette/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate gunc
    # Loop through a list of sample directories
    for dir in "${sample_dirs[@]}"; do

        # Extract directory name
        dirname=${dir#*/}
        # Extract sample name
        sample=${dirname%%_binette/}

        # Skip sample if output file already exists and looks complete (header + at least one data line)
        output_file="13_gunc/${sample}_gunc.tsv"
        if [ -f "$output_file" ] && [ "$(wc -l < "$output_file")" -ge 2 ]; then
            echo "${workflow_step} output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
            i=$((i + 1))
            continue
        elif [ -f "$output_file" ] || [ -d "13_gunc/${sample}_gunc" ] || [ -d "13_gunc/${sample}_gunc_temp" ]; then
            echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
            rm -f "$output_file"
            rm -rf "13_gunc/${sample}_gunc" "13_gunc/${sample}_gunc_temp"
        fi

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Create an output directory
        mkdir -p "13_gunc/${sample}_gunc" "13_gunc/${sample}_gunc_temp"

        # Build a filtered input directory with symlinks only to bins that passed the CheckM2 quality filter
        filtered_input_dir="13_gunc/${sample}_gunc_input"
        mkdir -p "$filtered_input_dir"
        for bin in 12_binette_bins/${sample}_binette/*.fasta.gz; do
            [ -f "$bin" ] || continue
            bin_filename=$(basename "$bin")
            bin_basename_raw="${bin_filename%.gz}"
            if grep -qxF "$bin_filename" "$checkm2_passed_list" || grep -qxF "$bin_basename_raw" "$checkm2_passed_list"; then
                ln -sf "$(readlink -f "$bin")" "${filtered_input_dir}/${bin_filename}"
            fi
        done

        # Skip sample if no bins passed the CheckM2 quality filter
        if [ -z "$(ls -A "$filtered_input_dir" 2>/dev/null)" ]; then
            echo "${workflow_step}: no bins passed the CheckM2 quality filter for sample $sample. Skipping sample." | tee -a 0_workflow_progress.log
            rm -rf "13_gunc/${sample}_gunc" "13_gunc/${sample}_gunc_temp" "$filtered_input_dir"
            i=$((i + 1))
            continue
        fi

        # Run main software
        gunc run \
            --threads $(nproc --ignore=1) \
            --contig_taxonomy_output \
            --file_suffix .fasta.gz \
            --input_dir "$filtered_input_dir" \
            --temp_dir "13_gunc/${sample}_gunc_temp" \
            --out_dir "13_gunc/${sample}_gunc"

        # Copy and rename the output file
        cp 13_gunc/${sample}_gunc/*maxCSS_level.tsv "13_gunc/${sample}_gunc.tsv"

        # # Plotting the data
        # # Create an output directory
        # mkdir -p 13_gunc/${sample}_gunc_plot
        # # Loop through a list of files
        # j=1
        # bin_count=$(ls -1 13_gunc/${sample}_gunc/diamond_output/*.out | wc -l)
        # for plotfile in 13_gunc/${sample}_gunc/diamond_output/*.out; do\
        #    plotfilename=${plotfile##*/}
        #    plotfilename=${plotfilename%%.diamond*}
        #    echo "GUNC is ploting bin ${plotfilename} from sample: ${sample} (${j}/${bin_count})"
        #    gunc plot \
        #    --contig_display_num 0 \
        #    --diamond_file $plotfile \
        #    --out_dir 13_gunc/${sample}_gunc_plot/;\
        #    j=$((j + 1))
        # done

        # Delete the intermediary directories
        rm -r 13_gunc/${sample}_gunc 13_gunc/${sample}_gunc_temp "$filtered_input_dir"

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done
    # Deactivate Conda environment
    conda deactivate

    # Concatenate results
    shopt -s nullglob
    files=(13_gunc/*_gunc.tsv)
    if [ ${#files[@]} -gt 0 ]; then
        first_file="${files[0]}"
        head -n 1 "$first_file" > 13_gunc/gunc_all.tsv
        for f in "${files[@]}"; do
            tail -n +2 "$f" >> 13_gunc/gunc_all.tsv
        done
    else
        echo "⚠️  ${workflow_step}: No 13_gunc/*_gunc.tsv files found. gunc_all.tsv was not created." | tee -a 0_workflow_progress.log
    fi

    # Copy the concatenated results file to the main directory
    cp 13_gunc/gunc_all.tsv 13_gunc.tsv

    # Compress the output directory
    compressed_file="13_gunc.tar.gz"
    itens_to_compress=(13_gunc 13_gunc.tsv)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 13_gunc
fi

# CheckM2 + GUNC filter (runs every time, also when GUNC itself was skipped)
# The list (<bin>.fasta, one per line) has the same format as 13_checkm2_passed.txt
if [ ! -s "$checkm2_passed_list" ]; then
    echo "✗  ${workflow_step}: ${checkm2_passed_list} not found or empty. Run step 13.1 (CheckM2 from Binette) first." | tee -a 0_workflow_progress.log
    exit 1
fi
if [ ! -s "$gunc_tsv" ]; then
    echo "✗  ${workflow_step}: ${gunc_tsv} not found or empty. Check the GUNC run above (or delete 13_gunc.tar.gz to rerun it)." | tee -a 0_workflow_progress.log
    exit 1
fi

# Files read in order: CheckM2 list (<bin>.fasta), GUNC table (columns looked up by header name: genome, pass.GUNC)
# Bins of the CheckM2 list missing from the GUNC table are counted and left out
awk -F'\t' '
    NR == FNR {bin = $1; sub(/\.fasta$/, "", bin); checkm2[bin] = 1; next}
    FNR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; next}
    {in_gunc[$col["genome"]] = 1; if ($col["pass.GUNC"] == "True") gunc_pass[$col["genome"]] = 1}
    END {
        for (bin in checkm2) {
            if (bin in gunc_pass) print bin ".fasta"
            if (!(bin in in_gunc)) missing++
        }
        if (missing) print "⚠️  WARNING — " missing " CheckM2-passed bins not found in the GUNC table" > "/dev/stderr"
    }
' "$checkm2_passed_list" "$gunc_tsv" | sort > "$gunc_passed_list"

echo "${workflow_step}: $(wc -l < "$gunc_passed_list") of $(wc -l < "$checkm2_passed_list") CheckM2-passed bins also passed GUNC -> ${gunc_passed_list}" | tee -a 0_workflow_progress.log

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 13.3) QUAST
 
# Avoid literal glob pattern
shopt -s nullglob
 
# Software name for tracking progress in 0_workflow_progress.log
workflow_step="13) QUAST"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS
 
# Skip the whole step if it already completed successfully
if [ -f "13_quast.tar.gz" ] && [ -f "13_quast.tar.gz.md5" ] && md5sum -c "13_quast.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (13_quast.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 13_quast
 
    # Ensure the CheckM2 filter list from step 13.1 is present
    if [ ! -s "13_checkm2_passed.txt" ]; then
        echo "✗  ${workflow_step}: 13_checkm2_passed.txt not found or empty. Run step 13.1 first." | tee -a 0_workflow_progress.log
        exit 1
    fi
 
    # Filter genomes based on CheckM2 quality thresholds:
    checkm2_passed_list="13_checkm2_passed.txt"
 
    # Calculate the sample count to display loop progress
    i=1
    sample_dirs=(12_binette_bins/*_binette/)
    sample_count=${#sample_dirs[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 12_binette_bins/*_binette/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi
 
    # Activate Conda environment
    conda activate quast
    # Loop through a list of sample directories
    for dir in "${sample_dirs[@]}"; do
        # Extract directory name
        dirname=${dir#*/}
        # Extract sample name
        sample=${dirname%%_binette/}
 
        # Skip sample if output file already exists and looks complete (header + at least one data line)
        output_file="13_quast/${sample}_quast.tsv"
        if [ -f "$output_file" ] && [ "$(wc -l < "$output_file")" -ge 2 ]; then
            echo "${workflow_step} output file already exists and is valid for sample: $sample ($output_file). Skipping sample."
            i=$((i + 1))
            continue
        elif [ -f "$output_file" ] || [ -d "13_quast/${sample}_quast" ]; then
            echo "${workflow_step} found incomplete/corrupted output for sample: $sample. Removing partial files and reprocessing."
            rm -f "$output_file"
            rm -rf "13_quast/${sample}_quast"
        fi
 
        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS
 
        # Build a list of bin fasta files that passed the CheckM2 quality filter
        filtered_bins=()
        for bin in 12_binette_bins/${sample}_binette/*.fasta.gz; do
            [ -f "$bin" ] || continue
            bin_filename=$(basename "$bin")
            bin_basename_raw="${bin_filename%.gz}"
            if grep -qxF "$bin_filename" "$checkm2_passed_list" || grep -qxF "$bin_basename_raw" "$checkm2_passed_list"; then
                filtered_bins+=("$bin")
            fi
        done
 
        # Skip sample if no bins passed the CheckM2 quality filter
        if [ ${#filtered_bins[@]} -eq 0 ]; then
            echo "${workflow_step}: no bins passed the CheckM2 quality filter for sample $sample. Skipping sample." | tee -a 0_workflow_progress.log
            i=$((i + 1))
            continue
        fi
 
        # Create an output directory
        mkdir -p "13_quast/${sample}_quast"
        # Run main software
        quast.py -t $(nproc --ignore=1) -m 0 -o \
            "13_quast/${sample}_quast" \
            "${filtered_bins[@]}"
        # Copy transposed report
        cp "13_quast/${sample}_quast/transposed_report.tsv" "13_quast/${sample}_quast.tsv"
        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log
        i=$((i + 1))
    done
    # Deactivate Conda environment
    conda deactivate
 
    # Concatenate results
    shopt -s nullglob
    files=(13_quast/*_quast.tsv)
    if [ ${#files[@]} -gt 0 ]; then
        first_file="${files[0]}"
        head -n 1 "$first_file" > 13_quast/quast_all.tsv
        for f in "${files[@]}"; do
            tail -n +2 "$f" >> 13_quast/quast_all.tsv
        done
        # Copy the concatenated results file to the main directory
        cp 13_quast/quast_all.tsv 13_quast.tsv
    else
        echo "⚠️  ${workflow_step}: No 13_quast/*_quast.tsv files found. quast_all.tsv was not created." | tee -a 0_workflow_progress.log
    fi
    # Compress the output directory
    compressed_file="13_quast.tar.gz"
    itens_to_compress=(13_quast 13_quast.tsv)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Delete the output directory
    rm -r 13_quast
fi
 
# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 13.4) GTDB-Tk

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="13) GTDB-Tk"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Check if this step already completed successfully (final archive present and valid)
if [ -f "13_gtdbtk.tar.gz" ] && [ -f "13_gtdbtk.tar.gz.md5" ] && md5sum -c "13_gtdbtk.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (13_gtdbtk.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # If 13_gtdbtk exists without a valid final archive, a previous run was interrupted.
    # GTDB-Tk has no per-genome resume, so the only safe option is to wipe and restart.
    if [ -d "13_gtdbtk" ]; then
        echo "${workflow_step}: Found incomplete 13_gtdbtk directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "13_gtdbtk"
    fi
    # Also remove any leftover partial archive/checksum from an interrupted compression step
    rm -f "13_gtdbtk.tar.gz" "13_gtdbtk.tar.gz.md5"

    # Create an output directory
    mkdir -p 13_gtdbtk

    # Batchfile listing every bin passing QC (path<TAB>genome_id), plus a
    # mapping file (genome_id<TAB>sample) used later to split results back per sample.
    batchfile="13_gtdbtk/all_bins_batchfile.tsv"
    mapfile_tsv="13_gtdbtk/genome_sample_map.tsv"
    # Filter genomes based on CheckM2 quality thresholds:
    checkm2_passed_list="13_checkm2_passed.txt"

    # Ensure the CheckM2 filter list from step 13.1 is present
    if [ ! -s "13_checkm2_passed.txt" ]; then
        echo "✗  ${workflow_step}: 13_checkm2_passed.txt not found or empty. Run step 13.1 first." | tee -a 0_workflow_progress.log
        exit 1
    fi


    n_passed=$(wc -l < "$checkm2_passed_list")
    echo "${workflow_step}: ${n_passed} bins passed quality control filtering." | tee -a 0_workflow_progress.log

    echo "${workflow_step}: Building batchfile from 12_binette_bins/*_binette/"
    > "$batchfile"
    > "$mapfile_tsv"

    sample_dirs=(12_binette_bins/*_binette/)
    if [ ${#sample_dirs[@]} -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 12_binette_bins/*_binette/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi
    for dir in "${sample_dirs[@]}"; do
        # Extract directory name
        dirname=${dir#*/}
        # Extract sample name
        sample=${dirname%%_binette/}

        for bin in "${dir}"*.fasta.gz; do
            [ -f "$bin" ] || continue
            bin_filename=$(basename "$bin")
            bin_basename_raw="${bin_filename%.gz}"

            # Check if the current bin passed the CheckM2 quality filter (matching with or without .gz extension)
            if grep -qxF "$bin_filename" "$checkm2_passed_list" || grep -qxF "$bin_basename_raw" "$checkm2_passed_list"; then
                binname=$(basename "$bin" .fasta.gz)
                genome_id="${binname}"
                printf '%s\t%s\n' "$(readlink -f "$bin")" "$genome_id" >> "$batchfile"
                printf '%s\t%s\n' "$genome_id" "$sample" >> "$mapfile_tsv"
            fi
        done
    done

    n_genomes=$(wc -l < "$batchfile")
    echo "${workflow_step} batchfile has ${n_genomes} quality-filtered genomes across $(ls -d 12_binette_bins/*_binette/ | wc -l) samples"

    # Inform the beginning of the workflow
    echo "▶  ${workflow_step} started the workflow @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log

    # Scratch directory in the home directory (avoid /tmp: it is a RAM-backed tmpfs on Ubuntu >= 25.10)
    scratch_dir="$HOME/scratch/gtdbtk_scratch_${USER}_$$"
    # Create scratch directory
    mkdir -p "$scratch_dir"
    # Safety net: delete scratch directory if the script exits early
    trap 'rm -rf "$scratch_dir"' EXIT

    # Activate Conda environment
    conda activate gtdbtk
    # Run main software
    gtdbtk classify_wf \
        --cpus $(nproc --ignore=1) \
        --pplacer_cpus 12 \
        --scratch_dir "$scratch_dir" \
        --batchfile "$batchfile" \
        --out_dir "13_gtdbtk/all_samples_gtdbtk"
    # Deactivate Conda environment
    conda deactivate

    # Delete scratch directory right away to free SSD space
    rm -rf "$scratch_dir"

    # Copy the combined summary files
    for map in "classify/gtdbtk.bac120.summary.tsv:13_gtdbtk_bacteria.tsv" \
               "classify/gtdbtk.ar53.summary.tsv:13_gtdbtk_archaea.tsv" \
               "gtdbtk.log:13_gtdbtk.log" ; do
        src="13_gtdbtk/all_samples_gtdbtk/${map%%:*}"
        dst="13_gtdbtk/${map#*:}"
        [ -f "$src" ] && cp "$src" "$dst"
    done

    # Combined bacteria+archaea file
    if [ -f "13_gtdbtk/13_gtdbtk_bacteria.tsv" ] || [ -f "13_gtdbtk/13_gtdbtk_archaea.tsv" ]; then
        first_file=""
        for f in "13_gtdbtk/13_gtdbtk_bacteria.tsv" "13_gtdbtk/13_gtdbtk_archaea.tsv"; do
            [ -f "$f" ] && first_file="$f" && break
        done
        head -n 1 "$first_file" > "13_gtdbtk/13_gtdbtk_archaea_bacteria.tsv"
        for f in "13_gtdbtk/13_gtdbtk_bacteria.tsv" "13_gtdbtk/13_gtdbtk_archaea.tsv"; do
            [ -f "$f" ] || continue
            tail -n +2 "$f" >> "13_gtdbtk/13_gtdbtk_archaea_bacteria.tsv"
        done
    fi

    # Split the combined summaries back into one file per sample
    for domain in bacteria archaea; do
        src="13_gtdbtk/13_gtdbtk_${domain}.tsv"
        [ -f "$src" ] || continue
        awk -F'\t' -v domain="$domain" '
            NR==FNR { sample[$1] = $2; next }
            FNR==1  { header = $0; next }
            {
                s = sample[$1]
                if (s != "") {
                    out = "13_gtdbtk/" s "_gtdbtk_" domain ".tsv"
                    if (!(out in seen)) { print header > out; seen[out] = 1 }
                    print $0 > out
                }
            }
        ' "$mapfile_tsv" "$src"
    done

    # Copy the combined results file to the main directory (quick access without extracting the archive)
    cp 13_gtdbtk/13_gtdbtk_archaea_bacteria.tsv 13_gtdbtk.tsv

    # Delete the raw gtdbtk output directory now that the summaries are copied
    rm -r "13_gtdbtk/all_samples_gtdbtk"

    # Compress the output directory
    compressed_file="13_gtdbtk.tar.gz"
    itens_to_compress=(13_gtdbtk 13_gtdbtk.tsv)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 13_gtdbtk
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 13.5) dRep
## Two dRep dereplicate runs on the same bins, both with primary clusters at 90% Mash ANI:
##   species level (secondary clusters at 95% skani ANI): number of species, including the bins
##     without a GTDB-Tk species (s__ empty)
##   strain level (secondary clusters at 99% skani ANI): non-redundant set, one bin per group of
##     near-identical genomes (e.g. the same strain recovered from several samples)
## Tables of each level (<level> = species or strain):
##   13_drep_compare_<level>.tsv: every bin with its cluster (secondary_cluster) and a representative flag
##   13_drep_drep_<level>.tsv: only the representative of each cluster, with the cluster size
## Every bin that passed the CheckM2 filter (step 13.1) is clustered; the GUNC result of each bin is added
## to the tables (pass.GUNC, gunc_taxonomic_level), and the GUNC filter is applied only in step 14.
## No genome is removed from the compare tables; the best bin of each cluster is flagged as its
## representative (CheckM2 results from Binette, so CheckM is not run).

# Avoid literal glob pattern
shopt -s nullglob

# Input files
checkm2_passed_list="13_checkm2_passed.txt"
gunc_tsv="13_gunc.tsv"
binette_tsv="12_binette.tsv"           # CheckM2 completeness/contamination computed by Binette
# Output directories and files
drep_dir="13_drep"
input_dir="${drep_dir}/drep_input"      # uncompressed copies of the selected bins
paths_file="${drep_dir}/drep_input_paths.txt"
genome_info="${drep_dir}/genome_info.csv"
# dRep settings
s_algorithm=skani
primary_ani=0.90        # For primary clusters
# Secondary clusters of each run, as level:ANI (species level and strain level)
drep_levels=("species:0.95" "strain:0.99")
# Minimum aligned fraction for two genomes to be compared in secondary clustering
# (dRep default is 0.1; 0.5 follows the GTDB species criterion, AF >= 50%)
min_coverage=0.5
# Threads for multithreaded tools
threads=$(nproc --ignore=1)

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="13) dRep"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Output tables of both levels (used to check whether the step already completed)
drep_tables=()
for level_ani in "${drep_levels[@]}"; do
    level="${level_ani%%:*}"
    drep_tables+=("13_drep_compare_${level}.tsv" "13_drep_drep_${level}.tsv")
done
tables_present=true
for table in "${drep_tables[@]}"; do
    [ -s "$table" ] || tables_present=false
done

# Skip the dRep runs if they already completed successfully (tables and final archive present and valid)
if [ "$tables_present" = true ] && [ -f "${drep_dir}.tar.gz" ] && [ -f "${drep_dir}.tar.gz.md5" ] && md5sum -c "${drep_dir}.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${drep_dir}.tar.gz verified). Skipping dRep." | tee -a 0_workflow_progress.log
else
    # dRep has no resume: remove leftovers from an interrupted run and start fresh
    if [ -d "$drep_dir" ]; then
        echo "${workflow_step}: Found incomplete ${drep_dir} directory from a previous interrupted run. Removing it to start fresh." | tee -a 0_workflow_progress.log
        rm -rf "$drep_dir"
    fi
    rm -f "${drep_tables[@]}" "${drep_dir}.tar.gz" "${drep_dir}.tar.gz.md5"

    # Ensure the CheckM2 filter list (step 13.1) and the GUNC results (step 13.2) are present
    if [ ! -s "$checkm2_passed_list" ]; then
        echo "✗  ${workflow_step}: ${checkm2_passed_list} not found or empty. Run step 13.1 (CheckM2 from Binette) first." | tee -a 0_workflow_progress.log
        exit 1
    fi
    if [ ! -s "$gunc_tsv" ]; then
        echo "✗  ${workflow_step}: ${gunc_tsv} not found or empty. Run 13.2 (GUNC) first." | tee -a 0_workflow_progress.log
        exit 1
    fi
    if [ ! -s "$binette_tsv" ]; then
        echo "✗  ${workflow_step}: ${binette_tsv} not found or empty. Run step 12 (Binette) first." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Create output directories
    mkdir -p "$input_dir"

    # Bins come from 13_checkm2_passed.txt (step 13.1 filter, <bin>.fasta)
    pass_bins=($(sed 's/\.fasta$//' "$checkm2_passed_list" | sort -u))
    bin_count=${#pass_bins[@]}
    echo "${workflow_step}: ${bin_count} bins selected (CheckM2 filter)." | tee -a 0_workflow_progress.log
    if [ "$bin_count" -lt 2 ]; then
        echo "✗  ${workflow_step}: dRep needs at least 2 bins (found ${bin_count})." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Write uncompressed copies of the selected bins (dRep names genomes after the file name, e.g. NHP1Bin3.fasta)
    # The sample name is the part of the bin name before "Bin" (NHP1Bin3 -> NHP1)
    > "$paths_file"
    for bin in "${pass_bins[@]}"; do
        sample="${bin%Bin*}"
        bin_file="12_binette_bins/${sample}_binette/${bin}.fasta.gz"
        if [ ! -s "$bin_file" ]; then
            echo "✗  ${workflow_step}: ${bin_file} not found." | tee -a 0_workflow_progress.log
            exit 1
        fi
        pigz -dc -p "$threads" "$bin_file" > "${input_dir}/${bin}.fasta"
        realpath "${input_dir}/${bin}.fasta" >> "$paths_file"
    done
    echo "${workflow_step}: $(wc -l < "$paths_file") bins written to ${input_dir}/" | tee -a 0_workflow_progress.log

    # Genome quality table for dRep (genome,completeness,contamination), from Binette's CheckM2 results
    # "genome" is the file name dRep sees (<bin>.fasta); only the selected bins are written
    # Columns of 12_binette.tsv are looked up by header name (bin, completeness, contamination)
    printf '%s\n' "${pass_bins[@]}" | awk -F'\t' -v OFS=',' '
        NR == FNR {selected[$1] = 1; next}
        FNR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; print "genome", "completeness", "contamination"; next}
        $col["bin"] in selected {print $col["bin"] ".fasta", $col["completeness"], $col["contamination"]}
    ' - "$binette_tsv" > "$genome_info"
    info_count=$(($(wc -l < "$genome_info") - 1))
    if [ "$info_count" -ne "$bin_count" ]; then
        echo "✗  ${workflow_step}: ${genome_info} has ${info_count} genomes, expected ${bin_count}. Check ${binette_tsv}." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # One dRep run per level (same bins and primary clusters, different secondary ANI)
    for level_ani in "${drep_levels[@]}"; do

        level="${level_ani%%:*}"
        secondary_ani="${level_ani#*:}"
        out_dir="${drep_dir}/drep_${level}"
        compare_tsv="13_drep_compare_${level}.tsv"      # every bin and its cluster
        drep_tsv="13_drep_drep_${level}.tsv"            # one representative bin per cluster

        # Inform the beginning of this run
        echo "▶  ${workflow_step} — ${level} level (secondary ANI ${secondary_ani}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Activate Conda environment
        conda activate drep
        # Run main software
        # dereplicate: clusters every genome (Cdb.csv) and picks the best genome of each cluster (Wdb.csv)
        # --genomeInfo: CheckM2 results from Binette (CheckM is not run)
        # --completeness 0, --contamination 100, --length 0: turn off dRep's own filters
        # (the bins already passed step 13.1; the defaults would drop bins below 75% completeness)
        dRep dereplicate \
            --processors "$threads" \
            --genomes "$paths_file" \
            --genomeInfo "$genome_info" \
            --completeness 0 \
            --contamination 100 \
            --length 0 \
            --S_algorithm "$s_algorithm" \
            --P_ani "$primary_ani" \
            --S_ani "$secondary_ani" \
            --cov_thresh "$min_coverage" \
            "$out_dir"
        # Deactivate Conda environment
        conda deactivate

        # Check the final output: every selected bin must have a cluster
        cdb="${out_dir}/data_tables/Cdb.csv"
        if [ ! -s "$cdb" ]; then
            echo "✗  ${workflow_step}: dRep finished but ${cdb} was not created." | tee -a 0_workflow_progress.log
            exit 1
        fi
        cdb_count=$(($(wc -l < "$cdb") - 1))
        if [ "$cdb_count" -ne "$bin_count" ]; then
            echo "⚠️  ${workflow_step}: ${cdb} has ${cdb_count} genomes, expected ${bin_count}." | tee -a 0_workflow_progress.log
        fi
        # Count secondary clusters; column looked up by header name
        cluster_count=$(awk -F',' '
            NR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; next}
            {clusters[$col["secondary_cluster"]] = 1}
            END {print length(clusters)}
        ' "$cdb")
        echo "${workflow_step}: ${level} level — ${cdb_count} genomes in ${cluster_count} clusters at ${secondary_ani} ANI" | tee -a 0_workflow_progress.log

        # Representatives chosen by dRep (one per secondary cluster)
        wdb="${out_dir}/data_tables/Wdb.csv"
        if [ ! -s "$wdb" ]; then
            echo "✗  ${workflow_step}: dRep finished but ${wdb} was not created." | tee -a 0_workflow_progress.log
            exit 1
        fi

        # Cluster table in the main directory (quick access without extracting the archive), as TSV:
        # genome (bin name), primary_cluster, secondary_cluster, representative (True/False),
        # completeness, contamination, pass.GUNC, gunc_taxonomic_level
        # Files are read in this order: GUNC (tab), genome_info (comma), Wdb (comma), Cdb (comma)
        awk -v OFS='\t' '
            FNR == 1 {file++; FS = (file == 1 ? "\t" : ","); $0 = $0; for (k = 1; k <= NF; k++) col[file, $k] = k; if (file == 4) print "genome", "primary_cluster", "secondary_cluster", "representative", "completeness", "contamination", "pass.GUNC", "gunc_taxonomic_level"; next}
            file == 1 {gunc_pass[$col[1, "genome"]] = $col[1, "pass.GUNC"]; gunc_level[$col[1, "genome"]] = $col[1, "taxonomic_level"]; next}
            file == 2 {completeness_of[$col[2, "genome"]] = $col[2, "completeness"]; contamination_of[$col[2, "genome"]] = $col[2, "contamination"]; next}
            file == 3 {rep[$col[3, "genome"]] = 1; next}
            {
                g = $col[4, "genome"]; bin = g; sub(/\.fasta$/, "", bin)
                print bin, $col[4, "primary_cluster"], $col[4, "secondary_cluster"], (g in rep ? "True" : "False"), completeness_of[g], contamination_of[g], gunc_pass[bin], gunc_level[bin]
            }
        ' "$gunc_tsv" "$genome_info" "$wdb" "$cdb" > "$compare_tsv"

        # Representatives only, with the number of bins in each cluster (cluster_size)
        # Columns of the compare table are looked up by header name; the file is read twice
        # (first pass counts the bins per cluster, second pass prints the representatives)
        awk -F'\t' -v OFS='\t' '
            FNR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; if (NR != FNR) print "genome", "secondary_cluster", "cluster_size", "completeness", "contamination", "pass.GUNC", "gunc_taxonomic_level"; next}
            NR == FNR {size[$col["secondary_cluster"]]++; next}
            $col["representative"] == "True" {
                print $col["genome"], $col["secondary_cluster"], size[$col["secondary_cluster"]], $col["completeness"], $col["contamination"], $col["pass.GUNC"], $col["gunc_taxonomic_level"]
            }
        ' "$compare_tsv" "$compare_tsv" > "$drep_tsv"
        rep_count=$(($(wc -l < "$drep_tsv") - 1))

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${level} level: ${compare_tsv} (${cdb_count} bins) and ${drep_tsv} (${rep_count} representatives) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.log

    done

    # Delete the uncompressed bins (the originals stay in 12_binette_bins/)
    rm -rf "$input_dir"

    # Compress the output directory
    compressed_file="${drep_dir}.tar.gz"
    itens_to_compress=("$drep_dir" "${drep_tables[@]}")
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r "$drep_dir"
fi

# Stop counting the running time
elapsed_time=$((SECONDS - start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log


############################################################
# 14) Bin functional annotation
############################################################

############################################################
## Bins to annotate (written before step 14.1, used by steps 14.1 to 14.3; 14.4 to 14.7 use the Pyrodigal output)
## CheckM2 filter (step 13.1) is always applied; GUNC filter and redundancy removal are optional.
##   drep_compare_strain_filter=false: every bin of 13_checkm2_passed.txt, or of 13_checkm2_gunc_passed.txt if gunc_filter=true
##   drep_compare_strain_filter=true: one bin per strain-level dRep cluster (99% ANI, 13_drep_compare_strain.tsv):
##     the dRep representative; with gunc_filter=true, the representative if it passed GUNC, otherwise the
##     cluster member with the highest quality score (completeness - 5 x contamination) that passed GUNC
##     (clusters without any bin that passed GUNC are left out)
## After changing these options, delete the outputs of step 14 so that it runs again with the new list.

# Input and output files
checkm2_passed_list="13_checkm2_passed.txt"
gunc_passed_list="13_checkm2_gunc_passed.txt"
drep_compare_strain="13_drep_compare_strain.tsv"
annotation_list="14_annotation_bins.txt"   # bins annotated in step 14 (<bin>.fasta, one per line)
# Annotate only bins that passed GUNC (true) or every bin that passed CheckM2 (false)
gunc_filter=true
# Annotate one bin per strain-level dRep cluster (true) or every selected bin (false)
drep_compare_strain_filter=false

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) Bins to annotate"

if [ "$drep_compare_strain_filter" = true ]; then
    if [ ! -s "$drep_compare_strain" ]; then
        echo "✗  ${workflow_step}: ${drep_compare_strain} not found or empty. Run step 13.5 (dRep) first." | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Columns of the compare table are looked up by header name
    # (genome, secondary_cluster, representative, completeness, contamination, pass.GUNC)
    awk -F'\t' -v use_gunc="$gunc_filter" '
        NR == 1 {for (k = 1; k <= NF; k++) col[$k] = k; next}
        {
            cluster = $col["secondary_cluster"]; g = $col["genome"]
            passed = (use_gunc != "true" || $col["pass.GUNC"] == "True")
            if ($col["representative"] == "True" && passed) {rep[cluster] = g}
            score = $col["completeness"] - 5 * $col["contamination"]
            if (passed && (!(cluster in best) || score > best_score[cluster])) {best[cluster] = g; best_score[cluster] = score}
        }
        END {
            for (cluster in best) print (cluster in rep ? rep[cluster] : best[cluster]) ".fasta"
        }
    ' "$drep_compare_strain" | sort > "$annotation_list"
    echo "${workflow_step}: $(wc -l < "$annotation_list") bins, one per strain-level cluster (GUNC filter: ${gunc_filter}) -> ${annotation_list}" | tee -a 0_workflow_progress.log
else
    if [ "$gunc_filter" = true ]; then
        selection_list="$gunc_passed_list"
    else
        selection_list="$checkm2_passed_list"
    fi
    if [ ! -s "$selection_list" ]; then
        echo "✗  ${workflow_step}: ${selection_list} not found or empty. Run steps 13.1 and 13.2 first." | tee -a 0_workflow_progress.log
        exit 1
    fi
    cp "$selection_list" "$annotation_list"
    echo "${workflow_step}: $(wc -l < "$annotation_list") bins (CheckM2 filter; GUNC filter: ${gunc_filter}) -> ${annotation_list}" | tee -a 0_workflow_progress.log
fi

############################################################
## 14.1) Aragorn

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) Aragorn"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "14_aragorn.tar.gz" ] && [ -f "14_aragorn.tar.gz.md5" ] && md5sum -c "14_aragorn.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (14_aragorn.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 14_aragorn

    # Bins to annotate, written at the start of step 14 (<bin>.fasta, one per line)
    annotation_list="14_annotation_bins.txt"
    if [ ! -s "$annotation_list" ]; then
        echo "✗  ${workflow_step}: ${annotation_list} not found or empty. Check the list of bins to annotate at the start of step 14." | tee -a 0_workflow_progress.log
        exit 1
    fi
    echo "${workflow_step}: $(wc -l < "$annotation_list") bins listed in ${annotation_list}" | tee -a 0_workflow_progress.log

    # Calculate the sample count to display loop progress
    i=1
    sample_dirs=(12_binette_bins/*_binette/)
    sample_count=${#sample_dirs[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 12_binette_bins/*_binette/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate aragorn
    # Loop through a list of sample directories
    for dir in "${sample_dirs[@]}"; do

        # Extract directory name
        dirname=${dir#*/}
        # Extract sample name
        sample=${dirname%%_binette/}

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Create an output directory
        mkdir -p "14_aragorn/${sample}_aragorn"

        # Loop through a list of files
        for file in 12_binette_bins/${sample}_binette/*.fasta.gz; do

            # Extract sample name
            prefix=$(basename ${file} .fasta.gz)

            # Skip bin if it is not in the list of bins to annotate
            bin_filename=$(basename "$file")
            bin_basename_raw="${bin_filename%.gz}"
            if ! grep -qxF "$bin_filename" "$annotation_list" && ! grep -qxF "$bin_basename_raw" "$annotation_list"; then
                continue
            fi

            # Skip bin if output already exists and looks complete (non-empty)
            bin_output="14_aragorn/${sample}_aragorn/${prefix}_aragorn.txt"
            if [ -s "$bin_output" ]; then
                echo "${workflow_step} output already exists and is valid for bin: $prefix. Skipping bin."
                continue
            fi

            # Run software (aragorn cannot read gzip or stdin, decompress to a temp file first)
            tmp_fasta=$(mktemp --suffix=.fasta)
            zcat "$file" > "$tmp_fasta"
            aragorn \
                "$tmp_fasta" \
                > "$bin_output"
            rm -f "$tmp_fasta"

        done

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="14_aragorn.tar.gz"
    itens_to_compress=(14_aragorn)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 14_aragorn
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 14.2) Pybarrnap

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) Pybarrnap"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Skip if this step already completed successfully (final archive present and valid)
if [ -f "14_pybarrnap.tar.gz" ] && [ -f "14_pybarrnap.tar.gz.md5" ] && md5sum -c "14_pybarrnap.tar.gz.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (14_pybarrnap.tar.gz verified). Skipping step." | tee -a 0_workflow_progress.log
else
    # Create an output directory
    mkdir -p 14_pybarrnap

    # Bins to annotate, written at the start of step 14 (<bin>.fasta, one per line)
    annotation_list="14_annotation_bins.txt"
    if [ ! -s "$annotation_list" ]; then
        echo "✗  ${workflow_step}: ${annotation_list} not found or empty. Check the list of bins to annotate at the start of step 14." | tee -a 0_workflow_progress.log
        exit 1
    fi
    echo "${workflow_step}: $(wc -l < "$annotation_list") bins listed in ${annotation_list}" | tee -a 0_workflow_progress.log

    # Calculate the sample count to display loop progress
    i=1
    sample_dirs=(12_binette_bins/*_binette/)
    sample_count=${#sample_dirs[@]}
    if [ "$sample_count" -eq 0 ]; then
        echo "✗  ${workflow_step}: No input found matching 12_binette_bins/*_binette/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Activate Conda environment
    conda activate pybarrnap
    # Loop through a list of sample directories
    for dir in "${sample_dirs[@]}"; do

        # Extract directory name
        dirname=${dir#*/}
        # Extract sample name
        sample=${dirname%%_binette/}

        # Inform current sample
        echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
        # Start counting the running time
        loop_start_time=$SECONDS

        # Create an output directory
        mkdir -p "14_pybarrnap/${sample}_pybarrnap"

        # Loop through a list of files
        for file in 12_binette_bins/${sample}_binette/*.fasta.gz; do

            # Extract sample name
            prefix=$(basename ${file} .fasta.gz)

            # Skip bin if it is not in the list of bins to annotate
            bin_filename=$(basename "$file")
            bin_basename_raw="${bin_filename%.gz}"
            if ! grep -qxF "$bin_filename" "$annotation_list" && ! grep -qxF "$bin_basename_raw" "$annotation_list"; then
                continue
            fi

            # Skip bin if both bac and arc runs already finished
            # (the GFF files are checked: they always have a header, while the FASTA files
            # are empty when no rRNA gene is found, which is common for the archaeal model)
            bac_output="14_pybarrnap/${sample}_pybarrnap/${prefix}_bac_pybarrnap.fasta"
            arc_output="14_pybarrnap/${sample}_pybarrnap/${prefix}_arc_pybarrnap.fasta"
            bac_gff="14_pybarrnap/${sample}_pybarrnap/${prefix}_bac_pybarrnap.gff"
            arc_gff="14_pybarrnap/${sample}_pybarrnap/${prefix}_arc_pybarrnap.gff"
            if [ -s "$bac_gff" ] && [ -s "$arc_gff" ]; then
                echo "${workflow_step} outputs already exist and are valid for bin: $prefix. Skipping bin."
                continue
            fi

            # Run barrnap for bacteria
            # The GFF is written to a temporary name and renamed only after pybarrnap succeeds,
            # so an interrupted run never leaves a GFF that looks complete
            zcat "$file" | pybarrnap \
                --threads $(nproc --ignore=1) \
                --quiet \
                --kingdom bac \
                -o "$bac_output" \
                > "${bac_gff}.tmp" \
                2> "14_pybarrnap/${sample}_pybarrnap/${prefix}_bac_pybarrnap.log"
            mv "${bac_gff}.tmp" "$bac_gff"

            # Run barrnap for archaea
            zcat "$file" | pybarrnap \
                --threads $(nproc --ignore=1) \
                --quiet \
                --kingdom arc \
                -o "$arc_output" \
                > "${arc_gff}.tmp" \
                2> "14_pybarrnap/${sample}_pybarrnap/${prefix}_arc_pybarrnap.log"
            mv "${arc_gff}.tmp" "$arc_gff"
        done

        # Stop counting the running time
        loop_elapsed_time=$((SECONDS - $loop_start_time))
        # Calculate the running time
        loop_hours=$((loop_elapsed_time / 3600))
        loop_minutes=$(((loop_elapsed_time % 3600) / 60))
        loop_seconds=$((loop_elapsed_time % 60))
        loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
        # Show the running time
        echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

        i=$((i + 1))

    done
    # Deactivate Conda environment
    conda deactivate

    # Compress the output directory
    compressed_file="14_pybarrnap.tar.gz"
    itens_to_compress=(14_pybarrnap)
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi

    # Delete the output directory
    rm -r 14_pybarrnap
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 14.3) Pyrodigal

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) Pyrodigal"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 14_pyrodigal

# Bins to annotate, written at the start of step 14 (<bin>.fasta, one per line)
annotation_list="14_annotation_bins.txt"
if [ ! -s "$annotation_list" ]; then
    echo "✗  ${workflow_step}: ${annotation_list} not found or empty. Check the list of bins to annotate at the start of step 14." | tee -a 0_workflow_progress.log
    exit 1
fi
echo "${workflow_step}: $(wc -l < "$annotation_list") bins listed in ${annotation_list}" | tee -a 0_workflow_progress.log

# Calculate the sample count to display loop progress
i=1
sample_dirs=(12_binette_bins/*_binette/)
sample_count=${#sample_dirs[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 12_binette_bins/*_binette/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any bin
work_done=false

# Activate Conda environment
conda activate pyrodigal
# Loop through a list of sample directories
for dir in "${sample_dirs[@]}"; do

    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%%_binette/}

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create an output directory
    mkdir -p "14_pyrodigal/${sample}_pyrodigal"

    # Loop through a list of files
    for file in 12_binette_bins/${sample}_binette/*.fasta.gz; do

        # Extract bin file name
        filename=${file##*/}
        # Extract bin name
        binname=${filename%%.fasta.gz}

        # Skip bin if it is not in the list of bins to annotate
        if ! grep -qxF "$filename" "$annotation_list" && ! grep -qxF "${filename%.gz}" "$annotation_list"; then
            continue
        fi

        # Skip bin if all output files already exist and look complete (non-empty)
        bin_dir="14_pyrodigal/${sample}_pyrodigal/${binname}"
        if [ -s "${bin_dir}/${binname}.fsa" ] && \
           [ -s "${bin_dir}/${binname}.ffn" ] && \
           [ -s "${bin_dir}/${binname}.faa" ] && \
           [ -s "${bin_dir}/${binname}.gff" ] && \
           [ -s "${bin_dir}/${binname}.gbk" ]; then
           echo "${workflow_step} output files (.fsa, .ffn, .faa, .gff, .gbk) already exist and are valid for sample $sample -> bin $binname. Skipping bin." | tee -a 0_workflow_progress.log
           continue
        elif [ -d "$bin_dir" ]; then
           echo "${workflow_step} found incomplete output for sample $sample -> bin $binname. Removing partial directory and reprocessing." | tee -a 0_workflow_progress.log
           rm -rf "$bin_dir"
        fi

        # A bin will actually be (re)processed
        work_done=true

        # Create output file
        mkdir -p "14_pyrodigal/${sample}_pyrodigal/${binname}"

        # Extract input file
        zcat "${file}" > "14_pyrodigal/${sample}_pyrodigal/${binname}/${binname}.fsa"

        # Run Pyrodigal with gff output (plus nucleotide and protein fasta)
        pyrodigal \
            -j $(nproc --ignore=1) \
            -m \
            -p single \
            --no-stop-codon \
            -f gff \
            -i "${bin_dir}/${binname}.fsa" \
            -d "${bin_dir}/${binname}.ffn" \
            -a "${bin_dir}/${binname}.faa" \
            -o "${bin_dir}/${binname}.gff"

        # Run Pyrodigal with gbk output (same parameters -> identical gene predictions and IDs)
        pyrodigal \
            -j $(nproc --ignore=1) \
            -m \
            -p single \
            --no-stop-codon \
            -f gbk \
            -i "${bin_dir}/${binname}.fsa" \
            -o "${bin_dir}/${binname}.gbk"

        # Rewrite LOCUS lines to strict GenBank layout (4-digit year, fixed columns)
        # to avoid BiopythonParserWarning in downstream tools (e.g. antiSMASH)
        awk '/^LOCUS/{
                split($8, d, "-"); if (length(d[3]) == 2) d[3] = "20" d[3]
                printf "LOCUS       %-16s %11s bp    %-6s  %-8s %s %s-%s-%s\n", $2, $3, $5, $6, $7, d[1], d[2], d[3]
                next }
             { print }' "${bin_dir}/${binname}.gbk" > "${bin_dir}/${binname}.gbk.tmp" \
          && mv "${bin_dir}/${binname}.gbk.tmp" "${bin_dir}/${binname}.gbk"
    done

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="14_pyrodigal.tar.gz"
itens_to_compress=(14_pyrodigal 14_pyrodigal.tsv)

# Skip regenerating the gene-count summary and re-compressing if nothing changed and
# a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Gene count per bin
    echo -e "Sample\tBin\tGene_count" > 14_pyrodigal/pyrodigal_all.tsv
    # Files loop
    shopt -s nullglob
    for filepath in 14_pyrodigal/*_pyrodigal/*/*.faa; do
        dir_sample=$(basename "$(dirname "$(dirname "$filepath")")")
        sample="${dir_sample%_pyrodigal}"
        filename=$(basename "$filepath" .faa)
        gene_count=$(grep -c ">" "$filepath")
        echo -e "${sample}\t${filename}\t${gene_count}" >> 14_pyrodigal/pyrodigal_all.tsv
    done

    # Copy gene count table to main directory
    cp 14_pyrodigal/pyrodigal_all.tsv 14_pyrodigal.tsv

    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 14.4) Pyrodigal -> AMRFinderPlus

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) AMRFinderPlus"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 14_pyrodigal_amrfinder

# Calculate the sample count to display loop progress
i=1
sample_dirs=(14_pyrodigal/*_pyrodigal/)
sample_count=${#sample_dirs[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 14_pyrodigal/*_pyrodigal/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any bin
work_done=false

# Activate Conda environment
conda activate amrfinder
# Loop through a list of sample directories
for dir in "${sample_dirs[@]}"; do

    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%%_pyrodigal/}

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create an output directory
    mkdir -p "14_pyrodigal_amrfinder/${sample}_amrfinder"

    # Loop through a list of files
    for file in ${dir}/*/*.faa; do
        # Extract bin file name
        filename=${file##*/}
        # Extract bin name
        binname=${filename%%.faa}

        # Skip bin if output already exists and looks complete (non-empty, no leftover format file)
        output_tsv="14_pyrodigal_amrfinder/${sample}_amrfinder/${binname}_amrfinder.tsv"
        format_faa="14_pyrodigal_amrfinder/${sample}_amrfinder/${binname}_amrfinder_format.faa"
        nuc_out="14_pyrodigal_amrfinder/${sample}_amrfinder/${binname}_amrfinder.fasta"
        prot_out="14_pyrodigal_amrfinder/${sample}_amrfinder/${binname}_amrfinder.faa"
        if [ -s "$output_tsv" ] && [ ! -f "$format_faa" ]; then
            echo "${workflow_step} output already exists and is valid for bin: $binname from sample $sample. Skipping bin."
            continue
        elif [ -f "$output_tsv" ] || [ -f "$format_faa" ] || [ -f "$nuc_out" ] || [ -f "$prot_out" ]; then
            echo "${workflow_step} found incomplete/corrupted output for bin: $binname from sample $sample. Removing partial files and reprocessing."
            rm -f "$output_tsv" "$format_faa" "$nuc_out" "$prot_out"
        fi

        # A bin will actually be (re)processed
        work_done=true

        # Format faa files for AMRFinderPlus
        awk '{
          if ($0 ~ /^>/) {
            match($0, /^>([^ ]+)/, a)
            id=a[1]
            sub(/ID=[^;]+/, "ID="id)
            print
          } else print
        }' "${file}" > "$format_faa"

        #Inform bin
        echo "${workflow_step} is processing bin: ${binname} from sample ${sample}"
        # Run main software
        amrfinder \
            --threads $(nproc --ignore=1) \
            --database /db/amrfinder/latest \
            --plus \
            --annotation_format prodigal \
            --nucleotide "14_pyrodigal/${sample}_pyrodigal/${binname}/${binname}.fsa" \
            --protein "$format_faa" \
            --gff "14_pyrodigal/${sample}_pyrodigal/${binname}/${binname}.gff" \
            --name "${binname}" \
            --nucleotide_output "$nuc_out" \
            --protein_output "$prot_out" \
            --output "$output_tsv"

        # Remove intermediate file
        rm "$format_faa"
    done

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))

done
# Deactivate Conda environment
conda deactivate

compressed_file="14_pyrodigal_amrfinder.tar.gz"
itens_to_compress=(14_pyrodigal_amrfinder)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    # Compress the output directory
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 14.5) Pyrodigal -> VFDB (diamond)

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) VFDB (diamond)"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 14_pyrodigal_vfdb

# Calculate the sample count to display loop progress
i=1
sample_dirs=(14_pyrodigal/*_pyrodigal/)
sample_count=${#sample_dirs[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 14_pyrodigal/*_pyrodigal/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any bin
work_done=false

# Activate Conda environment
conda activate diamond
# Loop through a list of sample directories
for dir in "${sample_dirs[@]}"; do

    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%%_pyrodigal/}

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log

    # Start counting the running time
    loop_start_time=$SECONDS
    # Loop through a list of files
    for file in ${dir}/*/*.faa; do
        # Extract bin file name
        filename=${file##*/}
        # Extract bin name
        binname=${filename%%.faa}

        # Skip bin if output already exists and looks complete
        bin_dir="14_pyrodigal_vfdb/${sample}_vfdb/${binname}_vfdb"
        header_tsv="${bin_dir}/${binname}_vfdb.tsv"
        no_header_tsv="${bin_dir}/${binname}_vfdb_no_header.tsv"
        if [ -f "$no_header_tsv" ] && [ -s "$header_tsv" ]; then
            echo "${workflow_step} output already exists and is valid for bin: $binname from sample $sample. Skipping bin."
            continue
        elif [ -d "$bin_dir" ]; then
            echo "${workflow_step} found incomplete output for bin: $binname from sample $sample. Removing partial directory and reprocessing."
            rm -rf "$bin_dir"
        fi

        # A bin will actually be (re)processed
        work_done=true

        # Create an output directory
        mkdir -p "$bin_dir"

        #Inform bin
        echo "${workflow_step} is processing bin: ${binname} from sample ${sample}"
        # Run main software
        diamond \
            blastp \
            -p $(nproc --ignore=1) \
            --id 70 \
            --query-cover 70 \
            --evalue 1e-10 \
            --max-target-seqs 1 \
            -d /db/vfdb_full/vfdb_full.dmnd \
            -q "$file" \
            -o "$no_header_tsv" \
            -f 6 qseqid sseqid pident qcovhsp evalue bitscore mismatch gapopen qstart qend sstart send stitle

        # Insert header
        awk -F'\t' \
        'BEGIN{print "qseqid\tsseqid\tpident\tqcovhsp\tevalue\tbitscore\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tstitle"} \
        {print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $8 "\t" $9 "\t" $10 "\t" $11 "\t" $12 "\t" $13}' \
        "$no_header_tsv" \
        > "$header_tsv"

    done
    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))
done
# Deactivate Conda environment
conda deactivate

# Build a single combined table with all bins from all samples
combined_file="14_pyrodigal_vfdb/vfdb_all.tsv"
if [ "$work_done" = true ] || [ ! -s "$combined_file" ]; then
    echo "${workflow_step}: Building combined table ${combined_file}" | tee -a 0_workflow_progress.log
    header_tsv_files=(14_pyrodigal_vfdb/*/*/*_vfdb.tsv)
    if [ "${#header_tsv_files[@]}" -eq 0 ]; then
        echo "✗  ${workflow_step}: No per-bin VFDB tables found to concatenate." | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Take the header from the first file, then append every file's data rows (skip their own header)
    head -n 1 "${header_tsv_files[0]}" > "$combined_file"
    for f in "${header_tsv_files[@]}"; do
        tail -n +2 "$f" >> "$combined_file"
    done
    # The combined file is new/changed, so force the archive below to be rebuilt too
    work_done=true
fi

# Copy and rename the output file
cp 14_pyrodigal_vfdb/vfdb_all.tsv 14_pyrodigal_vfdb.tsv

# Compress the output directory
compressed_file="14_pyrodigal_vfdb.tar.gz"
itens_to_compress=(14_pyrodigal_vfdb 14_pyrodigal_vfdb.tsv)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 14.6) Pyrodigal -> eggNOG-mapper

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) eggNOG-mapper"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 14_pyrodigal_emapper

# Calculate the sample count to display loop progress
i=1
sample_dirs=(14_pyrodigal/*_pyrodigal/)
sample_count=${#sample_dirs[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 14_pyrodigal/*_pyrodigal/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any bin
work_done=false

# Activate Conda environment
conda activate eggnog-mapper
# Loop through a list of sample directories
for dir in "${sample_dirs[@]}"; do

    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%%_pyrodigal/}

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log

    # Start counting the running time
    loop_start_time=$SECONDS
    # Loop through a list of files
    for file in ${dir}/*/*.faa; do
        # Extract bin file name
        filename=${file##*/}
        # Extract bin name
        binname=${filename%%.faa}

        # Skip bin if output already exists and looks complete (tsv present, everything compressed, nothing left uncompressed)
        bin_dir="14_pyrodigal_emapper/${sample}_emapper/${binname}_emapper"
        output_tsv="${bin_dir}/${binname}_emapper.tsv"
        annotations_gz="${bin_dir}/${binname}.emapper.annotations.gz"
        hits_gz="${bin_dir}/${binname}.emapper.hits.gz"
        seed_gz="${bin_dir}/${binname}.emapper.seed_orthologs.gz"
        if [ -s "$output_tsv" ] && [ -f "$annotations_gz" ] && [ -f "$hits_gz" ] && [ -f "$seed_gz" ] \
            && [ ! -f "${bin_dir}/${binname}.emapper.annotations" ]; then
            echo "${workflow_step} output already exists and is valid for bin: $binname from sample $sample. Skipping bin."
            continue
        elif [ -d "$bin_dir" ]; then
            echo "${workflow_step} found incomplete output for bin: $binname from sample $sample. Removing partial directory and reprocessing."
            rm -rf "$bin_dir"
        fi

        # A bin will actually be (re)processed
        work_done=true

        # Create an output directory
        mkdir -p "$bin_dir"

        #Inform bin
        echo "${workflow_step} is processing bin: ${binname} from sample ${sample}"
        # Run main software
        emapper.py \
            --cpu $(nproc --ignore=1) \
            -i $file \
            --output "${binname}" \
            --output_dir "$bin_dir"

        # Adjust output table
        grep -v '^##' "${bin_dir}/${binname}.emapper.annotations" \
        > "$output_tsv"

        # Compress original annotation files
        pigz -f "${bin_dir}/${binname}.emapper."{annotations,hits,seed_orthologs}

    done
    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))
done
# Deactivate Conda environment
conda deactivate

# Compress the output directory
compressed_file="14_pyrodigal_emapper.tar.gz"
itens_to_compress=(14_pyrodigal_emapper)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log

############################################################
## 14.7) Pyrodigal -> dbCAN

# Avoid literal glob pattern
shopt -s nullglob

# Software name for tracking progress in 0_workflow_progress.log
workflow_step="14) dbCAN"
# Update the file 0_workflow_progress.log
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.log
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir -p 14_pyrodigal_dbcan

# Calculate the sample count to display loop progress
i=1
sample_dirs=(14_pyrodigal/*_pyrodigal/)
sample_count=${#sample_dirs[@]}
if [ "$sample_count" -eq 0 ]; then
    echo "✗  ${workflow_step}: No input found matching 14_pyrodigal/*_pyrodigal/. Check that the previous step completed successfully." | tee -a 0_workflow_progress.log
    exit 1
fi

# Track whether this step actually (re)processed any bin
work_done=false

# Activate Conda environment
conda activate dbcan
# Loop through a list of sample directories
for dir in "${sample_dirs[@]}"; do

    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%%_pyrodigal/}

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.log
    # Start counting the running time
    loop_start_time=$SECONDS

    # Create an output directory
    mkdir -p "14_pyrodigal_dbcan/${sample}_dbcan"

    # Loop through a list of files
    for file in ${dir}/*/*.faa; do
        # Extract bin file name
        filename=${file##*/}
        # Extract bin name
        binname=${filename%%.faa}

        # Skip bin if output already exists and looks complete (non-empty)
        output_file="14_pyrodigal_dbcan/${sample}_dbcan/${binname}/overview.tsv"
        if [ -s "$output_file" ]; then
            echo "${workflow_step} output already exists and is valid for bin: $binname from sample $sample. Skipping bin."
            continue
        elif [ -d "14_pyrodigal_dbcan/${sample}_dbcan/${binname}" ]; then
            echo "${workflow_step} found incomplete output for bin: $binname from sample $sample. Removing partial directory and reprocessing."
            rm -rf "14_pyrodigal_dbcan/${sample}_dbcan/${binname}"
        fi

        # A bin will actually be (re)processed
        work_done=true

        # Create an output directory
        mkdir -p "14_pyrodigal_dbcan/${sample}_dbcan/${binname}"

        #Inform bin
        echo "${workflow_step} is processing bin: ${binname} from sample ${sample}"
        # Run main software
        run_dbcan CAZyme_annotation \
            --threads $(nproc --ignore=1) \
            --db_dir /db/dbcan \
            --mode protein \
            --input_raw_data $file \
            --output_dir "14_pyrodigal_dbcan/${sample}_dbcan/${binname}"

        # Delete uniInput.faa
        rm -f "14_pyrodigal_dbcan/${sample}_dbcan/${binname}/uniInput.faa"
        # Delete temporary directory
        rm -rf "14_pyrodigal_dbcan/${sample}_dbcan/${binname}/tmp"
    done

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} (${i}/${sample_count}) @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time} " | tee -a 0_workflow_progress.log

    i=$((i + 1))
done
# Deactivate Conda environment
conda deactivate

# Compress the output directory
compressed_file="14_pyrodigal_dbcan.tar.gz"
itens_to_compress=(14_pyrodigal_dbcan)

# Skip recompressing/re-verifying if nothing changed and a valid archive from a previous run already exists
if [ "$work_done" = false ] && [ -f "$compressed_file" ] && [ -f "${compressed_file}.md5" ] \
    && md5sum -c "${compressed_file}.md5" >/dev/null 2>&1; then
    echo "✔  ${workflow_step} already completed successfully (${compressed_file} verified). Skipping compression." | tee -a 0_workflow_progress.log
else
    echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.log
    if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
        echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.log
        exit 1
    fi
    # Generate checksum file of compressed directory file
    md5sum "${compressed_file}" > "${compressed_file}".md5
    # Check file integrity
    echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.log
    if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.log; then
        echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.log
        exit 1
    fi
fi

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.log
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.log
