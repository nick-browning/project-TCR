#!/bin/bash
#SBATCH --job-name=TRUST4.sh
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=TRUST4%j.out
#SBATCH --error=TRUST4%j.err

# Run TRUST4 (TCR/BCR assembly) on every sample in a BCR/TCR FASTQ folder made by sra_tools_final.sh.
#
# Input: one assay folder from sra_tools_final.sh, containing
#   <SRR>_S1_L001_R1_001.fastq.gz   (10x R1: 16 bp cell barcode + UMI)
#   <SRR>_S1_L001_R2_001.fastq.gz   (10x R2: the cDNA read)
#
# Usage (from Slurm_scripts/):
#   sbatch TRUST4.sh                                   # uses FASTQ_DIR below
#   sbatch TRUST4.sh /path/to/sra_tools_output/TCR     # any other assay folder
#
# Output: $OUTROOT/<SRR>/<SRR>_report.tsv, <SRR>_barcode_report.tsv, <SRR>_barcode_airr.tsv, ...

# Hardcoded directories and files, will need to change to nextflow parameters in future
FASTQ_DIR=
OUTROOT=/data/scratch/projects/punim1612/nick/trust4_output
TRUST4_DIR=/data/projects/punim1612/CSI/Nick-project/TRUST4
WL_DIR=/apps/easybuild-2022/easybuild/software/Core/CellRanger/9.0.1/lib/python/cellranger/barcodes

# Reference files that ship with TRUST4 (human, GRCh38)
GENE_FA=$TRUST4_DIR/hg38_bcrtcr.fa
IMGT_REF=$TRUST4_DIR/human_IMGT+C.fa

# 10x barcode whitelist. 737K-august-2016 is for 5' v1/v2 and 3' v2 kits.
# For 5' v3 kits use 3M-5pgex-jan-2023 (gunzip a copy first).
WHITELIST=$WL_DIR/737K-august-2016.txt

# Each sample has one R1 file; get the SRR from its name
for R1 in "$FASTQ_DIR"/*_S1_L001_R1_001.fastq.gz; do
    SRR=$(basename "$R1" _S1_L001_R1_001.fastq.gz)
    R2=$FASTQ_DIR/${SRR}_S1_L001_R2_001.fastq.gz
    OUTDIR=$OUTROOT/$SRR

    echo "Processing $SRR..."

    if [[ ! -f "$R2" ]]; then
        echo "ERROR: no R2 for $SRR - skipping" >&2
        continue
    fi

    mkdir -p "$OUTDIR"

    # R2 is the cDNA read, so it goes in as single-end (-u).
    # R1 holds the cell barcode (bases 0-15) and the UMI (bases 16 to the end).
    "$TRUST4_DIR"/run-trust4 \
        -f "$GENE_FA" \
        --ref "$IMGT_REF" \
        -u "$R2" \
        --barcode "$R1" \
        --UMI "$R1" \
        --readFormat bc:0:15,um:16:-1 \
        --barcodeWhitelist "$WHITELIST" \
        -t 8 \
        -o "$SRR" \
        --od "$OUTDIR"

    echo "  done: $OUTDIR"
done
