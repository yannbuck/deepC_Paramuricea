#!/usr/bin/env python3

# parse metadata straight out of .fa headers, only necessary for metadata table built from seq. files
# headers should follow: >SAMPLE_GENE_REGION_SITE_DEPTH like e.g. >Par001_AAA29213_GOM_GC246_845m
# command: python parse_metadata_from_headers.py <fasta_dir> -o metadata_from_headers.csv

import argparse
import csv
import glob
import re
from pathlib import Path
from Bio import SeqIO

def parse_header(header):
    # split headers by underscores, SAMPLE_GENE_REGION_SITE_DEPTH
    parts = header.split("_")
    # ignore headers not matching correct format
    if len(parts) < 5:
        return None
    # sample is the first field, region/site/depth should be last three; gene in between can contain underscores
    sample, region, site, depth_str = parts[0], parts[-3], parts[-2], parts[-1]
    gene = "_".join(parts[1:-3])
    # remove trailing characters/non-numerics and convert depth to floating #
    try:
        depth_m = float(re.sub(r"[^\d.]", "", depth_str))
    except ValueError:
        return None
    return {"sample": sample, "gene": gene, "region": region, "site": site, "depth_m": depth_m}

def main():
    # skim arguments
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta_dir")
    ap.add_argument("-o", "--out", default="metadata_from_headers.csv")
    args = ap.parse_args()

    # read in fastas in input dir (.fa, .fasta, .fas)
    fastas = sorted(glob.glob(str(Path(args.fasta_dir) / "*.fa")) + glob.glob(str(Path(args.fasta_dir) / "*.fas*")))
    if not fastas:
        raise SystemExit(f"No .fa/.fasta files found in {args.fasta_dir} ❌")

    # dictionary logged by sample ID to avoid dupes, overwrite loci
    rows = {}
    for fasta in fastas:
        # parse every seq. record
        for rec in SeqIO.parse(fasta, "fasta"):
            # pull info from seq. identifiers
            info = parse_header(rec.id)
            # skip bunked-up headers
            if info is None:
                print(f"  skipping unparsable header: {rec.id} ⚠️")
                continue
            # store one metadata record per sample
            rows[info["sample"]] = info

    # write metadata table, one row per sample to output CSV
    with open(args.out, "w", newline="") as fh:
        # column names
        writer = csv.DictWriter(fh, fieldnames=["sample", "region", "site", "depth_m"])
        writer.writeheader()
        # sort samples alphabetically
        for sample in sorted(rows):
            info = rows[sample]
            writer.writerow({k: info[k] for k in ["sample", "region", "site", "depth_m"]})
    # report # of unique samples found
    print(f"Wrote metadata for {len(rows)} samples to {args.out} ✅")


if __name__ == "__main__":
    # execute
    main()
