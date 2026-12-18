#!/usr/bin/env python3
# Usage: python3 pysradb_metadata_cleaner.py GSE311585 > sample_assays.tsv
# Downloads the GSE's run metadata with pysradb, saves it as OUTDIR/<GSE>_metadata.tsv,
# then prints <SRR>\t<assay> for each run. With no GSE given, it cleans PYSRADB_DATA instead.
import sys
import pandas as pd

PYSRADB_DATA = "/data/scratch/projects/punim1612/nick/GSE311585_metadata.tsv"
OUTDIR = "/data/scratch/projects/punim1612/nick"
ASSAY_LIST = ["GEX", "TCR", "BCR"] #Can add others to search for later


def download_metadata(gse, outdir=OUTDIR):
    """Save the pysradb metadata for a GSE as <outdir>/<GSE>_metadata.tsv and return the path."""
    from pysradb.sraweb import SRAweb
    db = SRAweb()
    # A GSE can map to more than one SRA study (SRP), so fetch them all.
    srps = list(db.gse_to_srp(gse)["study_accession"].unique())
    metadata = db.sra_metadata(srps, detailed=True)
    metadata_path = f"{outdir}/{gse}_metadata.tsv"
    metadata.to_csv(metadata_path, sep="\t", index=False)
    # Messages go to stderr so stdout stays a clean SRR/assay list.
    print(f"{gse} -> {', '.join(srps)}: {len(metadata)} runs saved to {metadata_path}", file=sys.stderr)
    return metadata_path


def assign_assays(metadata_path, assays=ASSAY_LIST):
    """Return (run_accession, assay) pairs for each assay named in a run's experiment_title."""
    data = pd.read_csv(metadata_path, sep="\t")
    pairs = []
    flag_counter = 0
    for srr, title in zip(data["run_accession"], data["experiment_title"]):
        matched = False
        for assay in assays:
            if assay in str(title):
                pairs.append((srr, assay))
                matched = True
        # Flag once per SRR, only if none of the assays matched
        if not matched:
            flag_counter += 1
            print(f"FLAG: {srr} matched no assay (title: {title})", file=sys.stderr)
    print(f"{flag_counter} runs matched no assay", file=sys.stderr)
    return pairs


if __name__ == "__main__":
    if len(sys.argv) > 1:
        PYSRADB_DATA = download_metadata(sys.argv[1]) #Does GSE for 2nd input into terminal (argv[1]), otherwise uses default file path
    for srr, assay in assign_assays(PYSRADB_DATA):
        print(f"{srr}\t{assay}")
    