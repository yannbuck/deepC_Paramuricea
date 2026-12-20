#!/usr/bin/env python3

# per-locus dN/dS (omega) scan on exon FASTAs, codon-aware (protein-guided) alignment/Nei/Gojobori (1986)
# no PAML/HyPhy dependency, just biopython + mafft

# prev. st6 (do not reuse alignments from align_trim.sh, trimAl removes gap-heavy columns w/o counting codon boundaries)
# input exon_fastas = raw unaligned per-locus FASTAs
# command: python dnds_scan.py exon_fastas/ keep_loci.txt keep_samples.txt metadata.csv -o dnds_by_locus.csv --group_col depth_group --sep ";"

import argparse
import re
import subprocess
import tempfile
from itertools import permutations
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Data.CodonTable import unambiguous_dna_by_id
from Bio.Seq import Seq

# standard, mito loci need a different table
CODON_TABLE = unambiguous_dna_by_id[1]
STOP_CODONS = set(CODON_TABLE.stop_codons)
# codon to amino acid lookup
FORWARD_TABLE = CODON_TABLE.forward_table
BASES = "ACGT"

####### CLEANING #######
def sample_id(header):
    # sample id is the first bit of the header before the first underscore, so Par001_GOM_etc gives Par001
    return header.split("_")[0]

def normalize_col(c):
    # tidy a metadata column name, lower case and underscores instead of spaces or symbols
    c = c.strip().lower()
    c = re.sub(r"[^\w]+", "_", c)
    # drop underscores at the start or end
    return c.strip("_")

####### CODONS AND SITES #######
def codon_to_aa(codon):
    # missing data, can't call an aa
    if "N" in codon or "-" in codon:
        return None
    # stop codons come back as a star
    if codon in STOP_CODONS:
        return "*"
    # everything else from the lookup
    return FORWARD_TABLE.get(codon)

def potential_sites(codon):
    # how many synonymous and nonsynonymous sites a codon has, the two always add up to 3
    aa0 = codon_to_aa(codon)
    # can't do it for a codon with missing data
    if aa0 is None:
        return None
    syn = 0.0
    # go through the three codon positions
    for pos in range(3):
        syn_count = 0
        # try swapping in every other base, does the aa change
        for b in BASES:
            # skip base that's already there
            if b == codon[pos]:
                continue
            # codon with the one base swapped
            new_codon = codon[:pos] + b + codon[pos + 1:]
            aa1 = codon_to_aa(new_codon)
            # same aa means a synonymous change
            if aa1 is not None and aa1 == aa0:
                syn_count += 1
        # each position adds the share of its 3 possible changes that are synonymous
        syn += syn_count / 3.0
    # synonymous sites, and the rest are nonsynonymous
    return syn, 3.0 - syn

def observed_diffs(c1, c2):
    # counts nonsynonymous (Nd) and synonymous (Sd) differences between two codons, Nei-Gojobori style
    if c1 == c2:
        return 0.0, 0.0
    # positions where the codons differ
    diffs = [i for i in range(3) if c1[i] != c2[i]]
    # only one difference, either syn. or nonsyn.
    if len(diffs) == 1:
        aa1, aa2 = codon_to_aa(c1), codon_to_aa(c2)
        # missing data in either codon
        if aa1 is None or aa2 is None:
            return None
        # same aa is synonymous, different aa is nonsynonymous
        return (0.0, 1.0) if aa1 == aa2 else (1.0, 0.0)
        
    # 2 or 3 differences, order of mutations unknown, so avg. over all possible paths just in case
    all_paths, clean_paths = [], []
    for order in permutations(diffs):
        cur = list(c1)
        # codons along this path, starting from c1
        codons = [c1]
        hit_stop = False
        for pos in order:
            cur[pos] = c2[pos]
            new_codon = "".join(cur)
            # flag paths go through a stop codon
            if codon_to_aa(new_codon) == "*" and new_codon != c2:
                hit_stop = True
            codons.append(new_codon)
        all_paths.append(codons)
        # keep paths without a stop separately
        if not hit_stop:
            clean_paths.append(codons)

    # only use stop codon paths if there's nothing else
    use_paths = clean_paths if clean_paths else all_paths
    nd_total = sd_total = 0.0
    # count syn and nonsyn steps along every path
    for codons in use_paths:
        for i in range(len(codons) - 1):
            aa_a, aa_b = codon_to_aa(codons[i]), codon_to_aa(codons[i + 1])
            # skip steps with missing data
            if aa_a is None or aa_b is None:
                continue
            # same aa is a syn step, different is nonsyn
            if aa_a == aa_b:
                sd_total += 1
            else:
                nd_total += 1
    # average over the paths
    n = len(use_paths)
    return nd_total / n, sd_total / n

def jukes_cantor(p):
    # JC69 correction for multiple hits, undefined once saturated (p of 0.75 or more)
    # if p is None or p >= 0.70:
    if p is None or p >= 0.75:
        return None
    import math
    return -0.75 * math.log(1 - (4.0 / 3.0) * p)

####### SEQS #######
def to_codons(seq):
    # treat Ns as missing, same as gaps
    seq = seq.upper().replace("N", "-")
    # chop into codons, dropping any leftover bases at the end
    return [seq[i:i + 3] for i in range(0, len(seq) - len(seq) % 3, 3)]

def translate_cds(seq):
    # translate to protein for the alignment, stops at the first in-frame stop codon
    # drop gaps first
    seq = seq.upper().replace("-", "")
    # trim to a multiple of 3
    seq = seq[: len(seq) - len(seq) % 3]
    # nothing left to translate
    if not seq:
        return None
    prot = str(Seq(seq).translate(to_stop=True))
    return prot

####### ALIGNMENT #######
def align_proteins_mafft(records):
    # takes a list of sample ids with their proteins, gives back the aligned protein for each sample id
    # write the proteins to a temporary fasta for mafft
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as tf:
        for rid, prot in records:
            tf.write(f">{rid}\n{prot}\n")
        in_path = tf.name
    result = subprocess.run(
        # let mafft pick the strategy
        ["mafft", "--auto", "--quiet", in_path], capture_output=True, text=True, check=True
    )
    # parse the aligned fasta from mafft's output
    aligned = {}
    cur_id, cur_seq = None, []
    for line in result.stdout.splitlines():
        # header, save the last sequence and start a new one
        if line.startswith(">"):
            if cur_id is not None:
                aligned[cur_id] = "".join(cur_seq)
            cur_id = line[1:].strip()
            cur_seq = []
        # sequence line, add it on
        else:
            cur_seq.append(line.strip())
    # save the last sequence
    if cur_id is not None:
        aligned[cur_id] = "".join(cur_seq)
    # clean up the temporary file
    Path(in_path).unlink(missing_ok=True)
    return aligned

def back_translate(prot_aligned, nucl_codons):
    # put the original codons back onto the protein alignment, a gap in the protein becomes a gap codon
    out = []
    # which codon we're on in the original sequence
    ci = 0
    for aa in prot_aligned:
        # protein gap, three gap bases
        if aa == "-":
            out.append("---")
        else:
            # each aa uses up one codon
            out.append(nucl_codons[ci])
            ci += 1
    return out

####### PAIRWISE COUNTS #######
def pairwise_omega(codons_a, codons_b):
    # adds up Nd, Sd and the N and S sites over every codon both samples have, for one pair
    Nd = Sd = Nsites = Ssites = 0.0
    # go through the aligned codons side by side
    for ca, cb in zip(codons_a, codons_b):
        # skip codons with missing data in either sample
        # if "-" in ca or "-" in ca.replace("-", "") == "" or "-" in cb:
        if "-" in ca or "-" in cb:
            continue
        # skip anything that isn't a full codon
        if len(ca) != 3 or len(cb) != 3:
            continue
        # syn and nonsyn sites for each codon
        sites_a = potential_sites(ca)
        sites_b = potential_sites(cb)
        if sites_a is None or sites_b is None:
            continue
        # observed differences between the two codons
        diffs = observed_diffs(ca, cb)
        if diffs is None:
            continue
        # average number of sites between the two samples
        Ssites += (sites_a[0] + sites_b[0]) / 2.0
        Nsites += (sites_a[1] + sites_b[1]) / 2.0
        # add up the differences
        Nd += diffs[0]
        Sd += diffs[1]
    return Nd, Sd, Nsites, Ssites
def main():

    ####### ARGUMENTS #######
    ap = argparse.ArgumentParser()
    # folder with the raw per-locus exon fastas
    ap.add_argument("exon_dir")
    # list of loci to use, one per line
    ap.add_argument("keep_loci")
    # list of samples to use, one per line
    ap.add_argument("keep_samples")
    # sample metadata, only read if group_col is given
    ap.add_argument("metadata_csv")
    ap.add_argument("-o", "--out", default="dnds_by_locus.csv")
    ap.add_argument("--sep", default=";", help="metadata CSV delimiter")
    # metadata column with the sample ids
    ap.add_argument("--id_col", default="arbor")
    ap.add_argument("--group_col", default=None,
                     help="optional metadata column to split within- vs. between-group omega, e.g. depth_group")
    args = ap.parse_args()

    ####### LOAD LOCI, SAMPLES AND METADATA #######
    # read in retained loci and samples from filtering step
    keep_loci = [l.strip() for l in Path(args.keep_loci).read_text().splitlines() if l.strip()]
    keep_samples = set(s.strip() for s in Path(args.keep_samples).read_text().splitlines() if s.strip())

    meta = None
    # metadata only needed if splitting by GROUP
    if args.group_col:
        meta = pd.read_csv(args.metadata_csv, sep=args.sep)
        meta.columns = [normalize_col(c) for c in meta.columns]
        # look samples up by their id
        meta = meta.set_index(args.id_col)

    ####### MAIN LOCUS LOOP #######
    rows = []
    for locus in keep_loci:
        fasta_candidates = list(Path(args.exon_dir).glob(f"{locus}.fa*"))
        if not fasta_candidates:
            print(f"[skip] {locus}: no FASTA found in {args.exon_dir} ❌")
            continue
        # only the sequences from kept samples
        recs = [r for r in SeqIO.parse(fasta_candidates[0], "fasta") if sample_id(r.id) in keep_samples]
        # need at least a pair
        if len(recs) < 2:
            print(f"[skip] {locus}: fewer than 2 kept samples ⚠️")
            continue

       # store protein for aligning, codons for swapping back in later
        prot_records, nucl_codons_by_sample = [], {}
        for r in recs:
            nucl = str(r.seq)
            prot = translate_cds(nucl)
            # skip sequences that don't translate to anything
            if not prot:
                continue
            sid = sample_id(r.id)
            prot_records.append((sid, prot))
            nucl_codons_by_sample[sid] = to_codons(nucl)

        # still need at least a pair after translating
        if len(prot_records) < 2:
            print(f"[skip] {locus}: fewer than 2 translatable sequences ⚠️")        
            continue
        
        try:
            aligned_prot = align_proteins_mafft(prot_records)
        except (subprocess.CalledProcessError, FileNotFoundError) as e:
            print(f"[skip] {locus}: mafft failed ({e.stderr.strip()}) ❌") 
            raise SystemExit("mafft not found on PATH ❌")     
            continue
        
        # back to nucleotides, assumes exon starts at codon pos. 1
        codon_aln = {
            sid: back_translate(aligned_prot[sid], nucl_codons_by_sample[sid])
            for sid, _ in prot_records if sid in aligned_prot
        }

        # samples in a fixed order
        sids = sorted(codon_aln)
        # dN, dS and omega for every pair
        pair_dN, pair_dS, pair_omega = [], [], []
        # omega for pairs in the same group and in different groups
        within_omega, between_omega = [], []

        ####### PAIRWISE dN dS #######
        # every pair of samples once
        for i in range(len(sids)):
            for j in range(i + 1, len(sids)):
                Nd, Sd, Nsites, Ssites = pairwise_omega(codon_aln[sids[i]], codon_aln[sids[j]])
                # no comparable sites, skip the pair
                if Nsites == 0 or Ssites == 0:
                    continue
                # proportion of nonsyn. and syn. sites that differ
                pN, pS = Nd / Nsites, Sd / Ssites
                # correct for multiple hits
                dN, dS = jukes_cantor(pN), jukes_cantor(pS)
                # saturated, skip the pair
                if dN is None or dS is None:
                    continue
                pair_dN.append(dN)
                pair_dS.append(dS)
                # no syn. changes means omega is undefined, we skip the pair here
                if dS > 0:
                    omega = dN / dS
                    pair_omega.append(omega)
                    # both samples in the metadata, so we can check their groups
                    if meta is not None and sids[i] in meta.index and sids[j] in meta.index:
                        gi, gj = meta.loc[sids[i], args.group_col], meta.loc[sids[j], args.group_col]
                        # both have a group
                        if pd.notna(gi) and pd.notna(gj):
                            # same group or different group?
                            (within_omega if gi == gj else between_omega).append(omega)

        # nothing usable for this locus
        if not pair_dN:
            print(f"[skip] {locus}: no usable codon pairs (all sites saturated or missing) ⚠️")
            continue

        ####### LOCUS SUMMARY #######
        # mean dN and dS over all pairs
        mean_dN = sum(pair_dN) / len(pair_dN)
        mean_dS = sum(pair_dS) / len(pair_dS)
        # ratio of means, less noisy than averaging omega per pair
        omega = mean_dN / mean_dS if mean_dS > 0 else float("nan")

        # result row for this locus
        row = {
            "locus": locus, "n_pairs": len(pair_dN),
            "mean_dN": mean_dN, "mean_dS": mean_dS, "omega": omega,
        }
        # mean omega within and between groups, if we split by group
        if meta is not None:
            row["omega_within_group"] = sum(within_omega) / len(within_omega) if within_omega else float("nan")
            row["omega_between_group"] = sum(between_omega) / len(between_omega) if between_omega else float("nan")
        rows.append(row)
        print(f"[ok]   {locus}: omega={omega:.3f} ({len(pair_dN)} pairs) ✅")

    ####### OUTPUT #######
    # highest omega at top
    df = pd.DataFrame(rows).sort_values("omega", ascending=False)
    df.to_csv(args.out, index=False)
    print(f"\nWrote {len(df)} loci to {args.out}, ranked by omega (fastest-evolving first) ✅")

if __name__ == "__main__":
    main()
