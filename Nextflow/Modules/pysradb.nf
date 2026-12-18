process PYSRADB {
    tag "${gse}"
    label 'process_low'

    input:
    val gse

    output:
    path "sample_assays.tsv", emit: assays

    script:
    """
    python3 ${projectDir}/../Slurm_scripts/pysradb_metadata_cleaner.py ${gse} > sample_assays.tsv
    """
}