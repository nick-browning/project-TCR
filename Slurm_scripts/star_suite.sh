#!/bin/bash
#SBATCH --job-name=star-suite.sh
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=star-suite%j.out
#SBATCH --error=star-suite%j.err

# Align every sample in a GEX FASTQ folder made by sra_tools_final.sh to the
# prebuilt STAR index that ships with the cellranger reference, so no
# genomeGenerate step is needed.
#
# Input: the GEX assay folder from sra_tools_final.sh, containing
#   <SRR>_S1_L001_R1_001.fastq.gz   (10x R1: cell barcode + UMI, NOT aligned)
#   <SRR>_S1_L001_R2_001.fastq.gz   (10x R2: the cDNA read, aligned)
#
# Usage (from Slurm_scripts/):
#   sbatch star_suite.sh                                   # uses FASTQ_DIR below
#   sbatch star_suite.sh /path/to/sra_tools_output/GEX     # any other GEX folder
#
# Output: $OUTROOT/<SRR>/Aligned.sortedByCoord.out.bam, Log.final.out, ...

set -euo pipefail

module load GCC/11.3.0
module load STAR/2.7.10b

# Hardcoded directories, will need to change to nextflow parameters in future
FASTQ_DIR=${1:-/data/scratch/projects/punim1612/nick/sra_tools_sample_run_2_BCR/GEX}
OUTROOT=/data/scratch/projects/punim1612/nick/star-suite_output

REF=/data/projects/punim1612/references/human/refdata-gex-GRCh38-2020-A
INDEX=$REF/star

# Each sample has one R2 file; get the SRR from its name
for R2 in "$FASTQ_DIR"/*_S1_L001_R2_001.fastq.gz; do
    SRR=$(basename "$R2" _S1_L001_R2_001.fastq.gz)
    OUTDIR=$OUTROOT/$SRR

    echo "Processing $SRR..."

    if [[ ! -s $R2 ]]; then
        echo "ERROR: R2 FASTQ not found or empty: $R2 - skipping" >&2
        continue
    fi
    if [[ -e $OUTDIR/Aligned.sortedByCoord.out.bam ]]; then
        echo "ERROR: $OUTDIR already has a BAM - skipping" >&2
        continue
    fi

    mkdir -p "$OUTDIR"

    STAR --runMode alignReads \
        --runThreadN "$SLURM_CPUS_PER_TASK" \
        --genomeDir "$INDEX" \
        --readFilesIn "$R2" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$OUTDIR/" \
        --outSAMtype BAM SortedByCoordinate \
        --limitBAMsortRAM 16000000000

    echo "  done: $OUTDIR"
    cat "$OUTDIR/Log.final.out"
done
