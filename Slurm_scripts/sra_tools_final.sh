#!/bin/bash
#SBATCH --job-name=sra_tools_final.sh
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=sra_tools%j.out
#SBATCH --error=sra_tools%j.err

# Download SRA runs and convert them to FASTQ, sorted into one folder per assay.
#
# Input: the output of pysradb_metadata_cleaner.py, one "SRR<tab>assay" per line.
# Make it first with:
#   python3 pysradb_metadata_cleaner.py > sample_assays.tsv
#
# Output: $OUTDIR/<assay>/<SRR>_S1_L001_R1_001.fastq.gz (and R2)

# Load prerequisite modules, then load SRA-tools
module load GCC/11.3.0
module load OpenMPI/4.1.4
module load SRA-Toolkit/3.0.5

# Hardcoded directories and files, will need to change to nextflow parameters in future
OUTDIR=/data/scratch/projects/punim1612/nick/sra_tools_sample_run_2_BCR
ASSAY_LIST=/data/projects/punim1612/CSI/Nick-project/Slurm_scripts/sample_assays.tsv
DETECT_R1=/data/projects/punim1612/CSI/Nick-project/Slurm_scripts/detect_r1.py
WL_DIR=/apps/easybuild-2022/easybuild/software/Core/CellRanger/9.0.1/lib/python/cellranger/barcodes

# Each line of the list has an SRR and its assay, separated by a tab
while read -r SRR ASSAY; do
    echo "Processing $SRR ($ASSAY)..."

    # Make a folder for this assay, and a temporary folder for the download
    ASSAY_DIR=$OUTDIR/$ASSAY
    TMPDIR=$OUTDIR/temp/${SRR}_temp
    mkdir -p "$ASSAY_DIR"
    mkdir -p "$TMPDIR"

    # Download the run, then convert it to FASTQ.
    # fasterq-dump is pointed at the prefetched copy, otherwise it downloads again from NCBI.
    # </dev/null stops these commands reading the rest of the accession list.
    prefetch "$SRR" -O "$TMPDIR" --max-size 1000g </dev/null
    fasterq-dump "$TMPDIR/$SRR" --include-technical --split-files --outdir "$TMPDIR" --temp "$TMPDIR" --threads 8 </dev/null

    # Compress the FASTQs, move them into the assay folder, and delete the temp folder
    gzip "$TMPDIR"/*.fastq
    mv "$TMPDIR"/*.fastq.gz "$ASSAY_DIR"/
    rm -rf "$TMPDIR"

    # Find the two real reads. Index reads are shorter than 20 bp, so delete those.
    reads=()
    lens=()
    for i in 1 2 3 4; do
        f=$ASSAY_DIR/${SRR}_${i}.fastq.gz
        if [[ ! -f "$f" ]]; then
            continue
        fi
        # Most common read length in the first 100 reads
        len=$(zcat "$f" | head -n 400 | awk 'NR%4==2 {print length($0)}' | sort -n | uniq -c | sort -rn | head -n 1 | awk '{print $2}')
        echo "  ${SRR}_${i}: read length is $len"
        if (( len >= 20 )); then
            reads+=("$f")
            lens+=("$len")
        else
            echo "  - index read, removing"
            rm "$f"
        fi
    done

    if (( ${#reads[@]} != 2 )); then
        echo "ERROR: expected 2 reads for $SRR, found ${#reads[@]} - leaving files unrenamed" >&2
        continue
    fi

    # Work out which read is R1: its first 16 bp should match a 10x barcode whitelist.
    # If detect_r1.py can't tell, use the shorter read as R1 (only if the lengths differ).
    if call=$(python3 -I "$DETECT_R1" "$WL_DIR" "${reads[0]}" "${reads[1]}" </dev/null); then
        r1=$(echo "$call" | cut -f1)
        r2=$(echo "$call" | cut -f2)
    elif (( lens[0] < lens[1] )); then
        r1=${reads[0]}
        r2=${reads[1]}
    elif (( lens[1] < lens[0] )); then
        r1=${reads[1]}
        r2=${reads[0]}
    else
        echo "ERROR: can't tell R1 from R2 for $SRR (both ${lens[0]} bp) - leaving files unrenamed" >&2
        continue
    fi
    echo "  R1 is $(basename "$r1"), R2 is $(basename "$r2")"

    # Rename to the format cellranger needs.
    # -n means never overwrite (an earlier run overwrote R1 with R2).
    mv -n "$r1" "$ASSAY_DIR/${SRR}_S1_L001_R1_001.fastq.gz"
    mv -n "$r2" "$ASSAY_DIR/${SRR}_S1_L001_R2_001.fastq.gz"

done < "$ASSAY_LIST"
