#!/usr/bin/env python3

# for already aligned/trimmed test-set. should filter loci and samples by recovery completeness and flag loci with outlier fraction of variable sites as candidate paralogs 
# i.e. copy IQR-based logic as HybPhaser's dataset optimization step
# used instead of HybPiper paralog retrieval (when lacking raw reads/BAM assemblies), this is a just an initial diagnostic
 
# command: python filter_recovery_and_paralogs.py exon_aligned_trimmed --min_locus_frac 0.2 --min_sample_frac 0.2 --paralog_iqr 1.5
# produce: keep_loci.txt: genes retained after recovery + candidate-paralog filtering & keep_samples.txt: individuals retained after recovery filtering at those kept loci

import argparse
import glob
from pathlib import Path

import numpy as np
from Bio import AlignIO

# pull sample ID from .fa header
# expected SAMPLE_GENE_REGION_SITE_DEPTH
# ex: Par001_AXK93390_GOM_GC246_845m TO Par001
def sample_id(header):
    # sample name always first field
    return header.split("_")[0]

# calc. properties of alignment columns, ignore gaps/N's when determining whether column is variable
def variable_site_fraction(aln):
    # total number of alignment columns
    n_cols = aln.get_alignment_length()
    # avoid dividing by zero for empty alignment
    if n_cols == 0:
        return 0.0
    # count variable alignment positions
    var_cols = 0
    # examine each alignment column independently
    for i in range(n_cols):
        # collect unique nucs. present at that position
        col = {str(rec.seq[i]).upper() for rec in aln}
        # remove missing data characters
        col.discard("-")
        col.discard("N")
        # flag as variable site if more than one nuc.
        if len(col) > 1:
            var_cols += 1
    # return proportion so we can compare loci of dif. lengths
    return var_cols / n_cols

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("aligned_dir")
    ap.add_argument("--min_locus_frac", type=float, default=0.2, help="Drop loci recovered in fewer than this fraction of all samples")
    ap.add_argument("--min_sample_frac", type=float, default=0.2, help="Drop samples recovered at fewer than this fraction of kept loci")
    ap.add_argument("--paralog_iqr", type=float, default=1.5, help="IQR multiplier above Q3 for flagging high-variability loci as candidate paralogs")
    args = ap.parse_args()
    # find all trimmed alignments (renamed by st1b + st2b)
    files = sorted(glob.glob(str(Path(args.aligned_dir) / "*_trimmed.fa")))
    if not files:
        raise SystemExit(f"No *_trimmed.fa files found in {args.aligned_dir} ❌")
    # store all samples in set
    all_samples = set()
    # which samples occur in each locus
    locus_samples = {}
    # proportion of variable sites for each locus
    locus_var_frac = {}

    for f in files:
        # use filename (w/o "trimmed")
        locus = Path(f).stem.replace("_trimmed", "")
        # read in MSA
        aln = AlignIO.read(f, "fasta")
        # record which samples present where
        samples = {sample_id(rec.id) for rec in aln}
        locus_samples[locus] = samples
        # build big sample list
        all_samples |= samples
        # calc. alignment variability
        locus_var_frac[locus] = variable_site_fraction(aln)

    n_samples_total = len(all_samples)

    # CHUNK ONE: REMOVE BUNKED-UP LOCI
    
    # remove loci only in small number of samples
    keep_loci = [l for l, s in locus_samples.items() if len(s) / n_samples_total >= args.min_locus_frac]
    print(f"Total samples seen across all loci: {n_samples_total}")
    print(f"Loci passing recovery filter: {len(keep_loci)} / {len(locus_samples)} ✅")
    if not keep_loci:
        raise SystemExit(f"No loci pass the recovery filter (--min_locus_frac {args.min_locus_frac}) ❌")

    # CHUNK TWO: ID CANDIDATE PARALOGS
    
    # flag loci found w/ unusually high # of variable sites, acc. to Tukey IQR outlier rule
    vals = np.array([locus_var_frac[l] for l in keep_loci])
    q1, q3 = np.percentile(vals, [25, 75])
    # interquartile range
    iqr = q3 - q1
    # cutoff = Q3 + (IQR * multiplier)
    cutoff = q3 + args.paralog_iqr * iqr
    keep_loci_final = [l for l in keep_loci if locus_var_frac[l] <= cutoff]
    dropped_paralogs = [l for l in keep_loci if locus_var_frac[l] > cutoff]

    print(f"Variable-site cutoff for candidate-paralog flag: {cutoff:.3f}")
    print(f"Loci flagged as candidate paralogs (dropped): {len(dropped_paralogs)}{' ⚠️' if dropped_paralogs else ''}")
    # print most variable loci for manual check
    for l in sorted(dropped_paralogs, key=lambda x: -locus_var_frac[x]):
        print(f"    {l}: variable-site fraction = {locus_var_frac[l]:.3f} ⚠️")
    print(f"Loci retained after paralog filter: {len(keep_loci_final)} ✅")

    # CHUNK THREE: REMOVE SAMPLES W/ BUNKED UP RECOVERY
    
    # count # retained loci for each sample
    sample_locus_count = {s: 0 for s in all_samples}
    for l in keep_loci_final:
        for s in locus_samples[l]:
            sample_locus_count[s] += 1
    # retain samples in enough # of loci
    keep_samples = [s for s, n in sample_locus_count.items() if n / len(keep_loci_final) >= args.min_sample_frac]
    dropped_samples = sorted(all_samples - set(keep_samples))

    print(f"Samples retained: {len(keep_samples)} / {n_samples_total} ✅")
    if dropped_samples:
        print(f"Samples dropped for low recovery: {', '.join(dropped_samples)} ⚠️")

    # write final lists for downstream
    Path("keep_loci.txt").write_text("\n".join(sorted(keep_loci_final)) + "\n")
    Path("keep_samples.txt").write_text("\n".join(sorted(keep_samples)) + "\n")
    print("\nWrote keep_loci.txt and keep_samples.txt ✅")

if __name__ == "__main__":
    # execute
    main()
