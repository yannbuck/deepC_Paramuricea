#!/usr/bin/env python3

# outgroup check for troubleshooting: how far DW013 and other DW are from Paramuricea

# p distance at sites w/ GATC in both on every 4th trimmed exon alignment plus HybPiper recovery per DW
# command: python3 outgroup_check.py

import csv
import glob
import re
from datetime import datetime
from pathlib import Path
import numpy as np

####### STATIC PARAMETERS #######
TRACKER_LOG = "03-data_rerun_2027/paramuricea_tracker_log.txt"
ALN_DIR = "03-data_rerun_2027/02-alignments_loci/01-aligned_trim"
STATS = "03-data/hybpiper_stats.tsv"
OUT_DIR = "03-data_rerun_2027/03-samples_paralogs/02-clone_free"
# every 4th alignment enough for the check and much quicker
EVERY = 4
# loci with fewer Paramuricea than this are skipped
MIN_PAR = 5
# Paramuricea picked randomly per locus
MAX_PAR = 8

####### TRACKER LOG #######
# print on screen and add the line to the tracker log
def log(msg):
    print(msg)
    with open(TRACKER_LOG, "a") as fh:
        fh.write(msg + "\n")

# same with the time in front for step lines
def log_step(msg):
    log(f"{datetime.now():%a %b %d %H:%M:%S %Y}: {msg}")

####### HELPERS #######
# alignment into sample name to sequence (Par### or DW### from header)
def read_aln(path):
    seqs = {}
    name = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                match = re.search(r"(Par\d{3}|DW\d{3})", line)
                name = None
                if match:
                    name = match.group(1)
                    seqs[name] = ""
            elif name is not None:
                seqs[name] = seqs[name] + line.strip().upper()
    # numpy arrays so comparing two sequences is quick
    arrays = {}
    for s in seqs:
        arrays[s] = np.array(list(seqs[s]))
    return arrays

# differences and sites compared between two sequences at sites w/ a real base in both
def pdist(a, b):
    bases = ["A", "C", "G", "T"]
    ok = np.isin(a, bases) & np.isin(b, bases)
    n_diff = int(np.sum(a[ok] != b[ok]))
    n_sites = int(np.sum(ok))
    return n_diff, n_sites

# add difs and sites to running total that starts at 0 0
def add(totals, key, diff_sites):
    if key not in totals:
        totals[key] = [0, 0]
    totals[key][0] += diff_sites[0]
    totals[key][1] += diff_sites[1]

# share of sites differing or 0 if nothing was compared
def p_distance(total):
    if total[1] == 0:
        return 0.0
    return total[0] / total[1]

# 4 decs for tables (like pandas rounded them before)
def fmt(x):
    return str(float(np.round(x, 4)))

# sort key for group table (smallest distance)
def by_distance(row):
    return row[1]

# sort key for candidate table (most genes at 75 percent)
def by_genes75(row):
    return -int(row[6])

def main():
    with open(TRACKER_LOG, "a") as fh:
        fh.write(f"\n##### outgroup_check.py #####\nscript started: {datetime.now():%a %b %d %H:%M:%S %Y}\n")
    log(f"alignments: {ALN_DIR} / stats: {STATS} / output: {OUT_DIR} / every: {EVERY} / min Par: {MIN_PAR} / max Par: {MAX_PAR}")
    # stop if input is missing
    if not Path(STATS).is_file():
        log(f"HybPiper stats {STATS} doesn't exist ❌")
        raise SystemExit(1)
    # all trimmed exon alignments
    all_files = sorted(glob.glob(f"{ALN_DIR}/*_trimmed.fa"))
    if not all_files:
        log(f"no *_trimmed.fa files found in {ALN_DIR} ❌")
        raise SystemExit(1)
    # both tables
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    # every 4th alignment, speed
    files = all_files[::EVERY]

    ####### DISTANCES #######
    # running totals per comparison group and per DW sample
    groups = {}
    per_dw = {}
    n_loci = 0
    # fixed seed so random picks are the same every run
    rng = np.random.default_rng(1)
    for path in files:
        seqs = read_aln(path)
        # skip files w/ different sequence lengths since they aren't aligned
        lengths = set()
        for s in seqs:
            lengths.add(len(seqs[s]))
        if len(lengths) != 1:
            continue
        # split samples into Paramuricea and DW w/ DW013 kept apart
        par = []
        dw = []
        other_dw = []
        for s in seqs:
            if s.startswith("Par"):
                par.append(s)
            elif s.startswith("DW"):
                dw.append(s)
                if s != "DW013":
                    other_dw.append(s)
        # skip loci with too few Paramuricea
        if len(par) < MIN_PAR:
            continue
        n_loci += 1
        # random pick of up to MAX_PAR Paramuricea for this locus
        par_sub = list(rng.choice(par, min(MAX_PAR, len(par)), replace=False))

        # each DW sample against picked Paramuricea
        for d in dw:
            group = "otherDW vs Par"
            if d == "DW013":
                group = "DW013 vs Par"
            for p in par_sub:
                x = pdist(seqs[d], seqs[p])
                add(per_dw, d, x)
                add(groups, group, x)

        # DW013 against other DW
        if "DW013" in seqs:
            for d in other_dw:
                add(groups, "DW013 vs otherDW", pdist(seqs["DW013"], seqs[d]))

        # other DW among themselves
        for i in range(len(other_dw)):
            for j in range(i + 1, len(other_dw)):
                add(groups, "otherDW vs otherDW", pdist(seqs[other_dw[i]], seqs[other_dw[j]]))

        # picked Paramuricea among themselves
        for i in range(len(par_sub)):
            for j in range(i + 1, len(par_sub)):
                add(groups, "Par vs Par", pdist(seqs[par_sub[i]], seqs[par_sub[j]]))
    # loci kept after length and MIN_PAR checks
    log_step(f"loci used: {n_loci} of {len(files)} ✅")

    ####### GROUP TABLE #######
    # overall p-distance per comparison group smallest first
    dist_rows = []
    for g in groups:
        dist_rows.append([g, p_distance(groups[g]), groups[g][1]])
    dist_rows.sort(key=by_distance)
    # group table, print each row
    with open(Path(OUT_DIR, "outgroup_distances.tsv"), "w") as fh:
        fh.write("comparison\tp_distance\tsites\n")
        for r in dist_rows:
            fh.write(f"{r[0]}\t{fmt(r[1])}\t{r[2]}\n")
            log(f"    {r[0]} / p-distance {fmt(r[1])} / {r[2]} sites ✅")

    ####### CANDIDATE TABLE #######
    # HybPiper recovery per sample
    stats = {}
    with open(STATS, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            stats[row["Name"]] = row
    # p-distance to Paramuricea & recovery for each DW
    cand_rows = []
    for d in per_dw:
        s = stats[d]
        cand_rows.append([d, fmt(p_distance(per_dw[d])), str(per_dw[d][1]), s["NumReads"], s["PctOnTarget"], s["GenesWithSeqs"], s["GenesAt75pct"]])
    # most genes at 75 percent, best outgroup on top
    cand_rows.sort(key=by_genes75)
    # candidate table
    with open(Path(OUT_DIR, "outgroup_candidates.tsv"), "w") as fh:
        fh.write("sample\tp_dist_to_Par\tsites_compared\tNumReads\tPctOnTarget\tGenesWithSeqs\tGenesAt75pct\n")
        for r in cand_rows:
            fh.write("\t".join(r) + "\n")
    log_step(f"wrote {OUT_DIR}/outgroup_distances.tsv and outgroup_candidates.tsv / {len(cand_rows)} DW samples ✅")
    # last line in log 
    with open(TRACKER_LOG, "a") as fh:
        fh.write(f"{datetime.now():%a %b %d %H:%M:%S %Y}: script finished ✅\n")

if __name__ == "__main__":
    main()
