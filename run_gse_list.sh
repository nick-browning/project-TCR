#!/bin/bash
# Run the Nextflow pipeline once for each GSE in gse_files.txt (one GSE per line).
# Usage: bash run_gse_list.sh            (from the project root)

GSE_LIST=gse_files.txt

cd Nextflow

while read gse; do
    if [ -z "$gse" ]; then
        continue
    fi
    echo "=== Running $gse ==="
    nextflow run main.nf --gse "$gse"
done < ../$GSE_LIST
