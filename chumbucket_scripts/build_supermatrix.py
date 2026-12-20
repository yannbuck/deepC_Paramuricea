#!/usr/bin/env python3

# concats the filtered per-locus alignments from the trimmed/filtered loci into one supermatrix
# organized by sample ID for matching individuals across loci, w/ region/site/depth metadata in header
# missing loci for a given sample are filled with gaps so all seq. same length

# command: python build_supermatrix.py exons_aligned_trimmed/ keep_loci.txt keep_samples.txt -o supermatrix.fasta

import argparse
from pathlib import Path
from Bio import AlignIO

def sample_id(header):
    # key used to match the same individual across different locus files: sample ID is always the first field before _
    return header.split("_")[0]


def full_id(header):
    # sample ID with metadata kept, gene token removed: Par001_ACA58319_GOM_GC246_845m to Par001_GOM_GC246_845m
    parts = header.split("_")
    # sample is the first field, r/s/d the last three, gene inbetween can contain underscores
    return "_".join([parts[0]] + parts[-3:]) if len(parts) >= 5 else parts[0]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("aligned_dir")
    ap.add_argument("keep_loci")
    ap.add_argument("keep_samples")
    ap.add_argument("-o", "--out", default="supermatrix.fa")
    args = ap.parse_args()

    # read in filter_recovery_and_paralogs.py
    keep_loci = [l.strip() for l in Path(args.keep_loci).read_text().splitlines() if l.strip()]
    keep_samples = sorted(s.strip() for s in Path(args.keep_samples).read_text().splitlines() if s.strip())
    if not keep_loci or not keep_samples:
        raise SystemExit("Empty keep_loci or keep_samples list ❌")

    # storage for concat. sequences, each sample gets one element per locus
    seq_parts = {s: [] for s in keep_samples}
    # sample: full header (metadata kept, gene token removed)
    full_ids = {}
    # total alignment length and loci actually used
    total_len, n_loci = 0, 0

    for locus in keep_loci:
        # find trimmed alignment file
        f = Path(args.aligned_dir) / f"{locus}_trimmed.fa"
        if not f.exists():
            print(f"[skip] {locus}: no {f.name} in {args.aligned_dir} ❌")
            continue
        # read MSA
        aln = AlignIO.read(f, "fasta")
        aln_len = aln.get_alignment_length()
        # sample: sequence, and sample: header with metadata
        by_sample = {sample_id(rec.id): str(rec.seq) for rec in aln}
        by_sample_full_id = {sample_id(rec.id): full_id(rec.id) for rec in aln}

        # add locus sequence to each retained sample
        for s in keep_samples:
            # if sample not recovered at locus, insert gaps to maintain seq alignment
            seq_parts[s].append(by_sample.get(s, "-" * aln_len))
            # metadata is the same across loci, just needs capturing once
            if s in by_sample_full_id:
                full_ids[s] = by_sample_full_id[s]
        total_len += aln_len
        n_loci += 1

    # write out concat. supermatrix, each sample should have one continuous seq. w/ all loci
    with open(args.out, "w") as fh:
        for s in keep_samples:
            # falls back to bare sample ID if the sample never appeared in any locus
            if s not in full_ids:
                print(f"  {s}: not found in any locus, all gaps ⚠️")
            fh.write(f">{full_ids.get(s, s)}\n{''.join(seq_parts[s])}\n")

    # samples x total concatenated base pairs
    print(f"Wrote supermatrix: {len(keep_samples)} samples x {total_len} bp ({n_loci} loci) -> {args.out} ✅")

if __name__ == "__main__":
    main()
