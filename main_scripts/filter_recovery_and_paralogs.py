#!/usr/bin/env python3

# for already aligned and trimmed test set, should filter loci and samples by recovery completeness and flag loci with outlier fraction of variable sites as candidate paralogs
# copies the IQR logic of HybPhaser's dataset optimization step
# used instead of HybPiper paralog retrieval when lacking raw reads or BAMs, just an initial diagnostic

# command: python filter_recovery_and_paralogs.py
# makes keep_loci.txt with genes kept after recovery and paralog filtering and keep_samples.txt with individuals kept at those loci

import glob
from datetime import datetime
from pathlib import Path
import numpy as np
from Bio import AlignIO

####### STATIC PARAMETERS #######
TRACKER_LOG = "03-data_rerun_2027/paramuricea_tracker_log.txt"

ALIGNED_DIR = "03-data_rerun_2027/02-alignments_loci/02-exons_renamed"
OUT_DIR = "03-data_rerun_2027/02-alignments_loci/03-recovery_paralogs"
# drop loci recovered in fewer than this fraction of samples
MIN_LOCUS_FRAC = 0.2
# drop samples recovered at fewer than this fraction of kept loci
MIN_SAMPLE_FRAC = 0.2
# IQR multiplier above Q3 for flagging very variable loci as candidate paralogs
PARALOG_IQR = 1.5

####### TRACKER LOG #######
# print on screen and add the line to the tracker log
def log(msg):
    print(msg)
    with open(TRACKER_LOG, "a") as fh:
        fh.write(msg + "\n")

# same with the time in front for step lines
def log_step(msg):
    log(f"{datetime.now():%a %b %d %H:%M:%S %Y}: {msg}")

# pull sample ID from the header, Par001_AXK93390_GOM_GC246_845m to Par001
def sample_id(header):
    # sample name always first field
    return header.split("_")[0]

# check alignment columns ignoring gaps and Ns when deciding if a column is variable
def variable_site_fraction(aln):
    # total number of alignment columns
    n_cols = aln.get_alignment_length()
    # avoid dividing by zero for an empty alignment
    if n_cols == 0:
        return 0.0
    # count variable alignment positions
    var_cols = 0
    # look at each column on its own
    for i in range(n_cols):
        # collect the different bases at that position
        col = set()
        for rec in aln:
            col.add(str(rec.seq[i]).upper())
        # remove missing data
        col.discard("-")
        col.discard("N")
        # variable site if more than one base
        if len(col) > 1:
            var_cols += 1
    # return a proportion since loci have different lengths
    return var_cols / n_cols

# run the three chunks and write the two lists
def main():
    with open(TRACKER_LOG, "a") as fh:
        fh.write(f"\n##### filter_recovery_and_paralogs.py #####\nscript started: {datetime.now():%a %b %d %H:%M:%S %Y}\n")
    # settings for this run on screen and in the log
    log(f"alignments: {ALIGNED_DIR} / output: {OUT_DIR} / min locus fraction: {MIN_LOCUS_FRAC} / min sample fraction: {MIN_SAMPLE_FRAC} / paralog IQR: {PARALOG_IQR}")
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    # find all trimmed alignments renamed by rename_headers.sh exons
    files = sorted(glob.glob(str(Path(ALIGNED_DIR) / "*_trimmed.fa")))
    if not files:
        log(f"no *_trimmed.fa files found in {ALIGNED_DIR} ❌")
        raise SystemExit(1)
    # store all samples in a set
    all_samples = set()
    # which samples are in each locus
    locus_samples = {}
    # proportion of variable sites for each locus
    locus_var_frac = {}

    for f in files:
        # locus name is the file name without trimmed
        locus = Path(f).stem.replace("_trimmed", "")
        # read in the alignment
        aln = AlignIO.read(f, "fasta")
        # record which samples are where
        samples = set()
        for rec in aln:
            samples.add(sample_id(rec.id))
        locus_samples[locus] = samples
        # build the big sample list
        all_samples |= samples
        # alignment variability
        locus_var_frac[locus] = variable_site_fraction(aln)

    n_samples_total = len(all_samples)

    ####### CHUNK 1 - REMOVE BUNKED-UP LOCI #######
    # remove loci found in only a few samples
    keep_loci = []
    for l, s in locus_samples.items():
        if len(s) / n_samples_total >= MIN_LOCUS_FRAC:
            keep_loci.append(l)
    log(f"total samples seen across all loci: {n_samples_total}")
    log_step(f"loci passing recovery filter: {len(keep_loci)} / {len(locus_samples)} ✅")
    if not keep_loci:
        log(f"no loci pass the recovery filter (MIN_LOCUS_FRAC {MIN_LOCUS_FRAC}) ❌")
        raise SystemExit(1)

    ####### CHUNK 2 - ID CANDIDATE PARALOGS #######
    # flag loci with unusually many variable sites by the Tukey IQR outlier rule
    vals = []
    for l in keep_loci:
        vals.append(locus_var_frac[l])
    vals = np.array(vals)
    q1, q3 = np.percentile(vals, [25, 75])
    # interquartile range
    iqr = q3 - q1
    # cutoff is Q3 plus IQR times the multiplier
    cutoff = q3 + PARALOG_IQR * iqr
    keep_loci_final = []
    dropped_paralogs = []
    for l in keep_loci:
        if locus_var_frac[l] <= cutoff:
            keep_loci_final.append(l)
        else:
            dropped_paralogs.append(l)

    log(f"variable-site cutoff for candidate-paralog flag: {cutoff:.3f}")
    log_step(f"loci flagged as candidate paralogs (dropped): {len(dropped_paralogs)}{' ⚠️' if dropped_paralogs else ''}")
    # print the most variable loci to check by hand
    # most variable first
    by_var = sorted(dropped_paralogs, key=locus_var_frac.get, reverse=True)
    for l in by_var:
        log(f"    {l}: variable-site fraction = {locus_var_frac[l]:.3f} ⚠️")
    log_step(f"loci retained after paralog filter: {len(keep_loci_final)} ✅")

    ####### CHUNK 3 - REMOVE SAMPLES W/ BUNKED UP RECOVERY #######
    # count kept loci for each sample
    sample_locus_count = {}
    for s in all_samples:
        sample_locus_count[s] = 0
    for l in keep_loci_final:
        for s in locus_samples[l]:
            sample_locus_count[s] += 1
    # keep samples found in enough loci
    keep_samples = []
    for s, n in sample_locus_count.items():
        if n / len(keep_loci_final) >= MIN_SAMPLE_FRAC:
            keep_samples.append(s)
    dropped_samples = sorted(all_samples - set(keep_samples))

    log_step(f"samples retained: {len(keep_samples)} / {n_samples_total} ✅")
    if dropped_samples:
        log_step(f"samples dropped for low recovery: {', '.join(dropped_samples)} ⚠️")

    # write the final lists into the output folder, used to land wherever it was run from
    Path(OUT_DIR, "keep_loci.txt").write_text("\n".join(sorted(keep_loci_final)) + "\n")
    Path(OUT_DIR, "keep_samples.txt").write_text("\n".join(sorted(keep_samples)) + "\n")
    log_step(f"wrote keep_loci.txt and keep_samples.txt in {OUT_DIR} ✅")
    # last line in the log for this run
    with open(TRACKER_LOG, "a") as fh:
        fh.write(f"{datetime.now():%a %b %d %H:%M:%S %Y}: script finished ✅\n")

if __name__ == "__main__":
    # run it
    main()
