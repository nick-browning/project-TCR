#!/usr/bin/env python3
import pandas as pd

PYSRADB_DATA = "/data/scratch/projects/punim1612/nick/GSE311585_metadata.tsv"
ASSAY_LIST = ["GEX", "TCR", "BCR"]


def assign_assays(metadata_path, assays=ASSAY_LIST):
    """Return (run_accession, assay) pairs for each assay named in a run's experiment_title."""
    data = pd.read_csv(metadata_path, sep="\t")
    pairs = []
    for srr, title in zip(data["run_accession"], data["experiment_title"]):
        for assay in assays:
            if assay in str(title):
                pairs.append((srr, assay))
    return pairs


if __name__ == "__main__":
    for srr, assay in assign_assays(PYSRADB_DATA):
        print(f"{srr}\t{assay}")
