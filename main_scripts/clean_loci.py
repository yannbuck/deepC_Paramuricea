#!/usr/bin/env python3

# drop loci flagged by the genome mapping: paralogs and CDS / supercontig discordance

# excluded loci, clean locus list and the contigs to drop
# command: python clean_loci.py 04-genome_mapping/03-locus_map/locus_genome_map.tsv 03-data/exonFasta/keep_loci.txt 03-data/targetcapture/pbiscaya_reference.fasta.fai -o 04-genome_mapping/04-clean_loci

# drop those contigs from the SNP set
# command: plink2 --bfile 03-data/PAR_snps_final --exclude bed0 04-genome_mapping/04-clean_loci/exclude_contigs.bed --allow-extra-chr --make-bed --out 04-genome_mapping/04-clean_loci/PAR_snps_clean

# argparse for the inputs, pandas for the locus map
import argparse
import re
from pathlib import Path
import pandas as pd

####### HELPERS #######
# letters and digits only, upper case, so XP_015756818 and 015756818 can be matched
def norm(name):
    return re.sub(r"[^A-Za-z0-9]", "", name).upper()

####### ARGUMENTS #######
ap = argparse.ArgumentParser()
ap.add_argument("locus_map", help="locus_genome_map.tsv from place_loci_on_genome.py")
ap.add_argument("keep_loci", help="exon keep_loci.txt from filter_recovery_and_paralogs.py")
ap.add_argument("ref_fai", help="pbiscaya_reference.fasta.fai, for contig lengths")
ap.add_argument("-o", "--outdir", required=True, help="output folder")
args = ap.parse_args()
print(f"locus map: {args.locus_map} | keep loci: {args.keep_loci} | reference index: {args.ref_fai} | output: {args.outdir}")

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)

####### FLAG LOCI #######
# locus map from place_loci_on_genome.py --steps map, one row per bait locus
m = pd.read_csv(args.locus_map, sep="\t")
# paralog flag from the locus map: a secondary genome hit scoring 90% or more of the best, CDS or supercontig
para = m.paralog_flag.astype(bool)
# discordant: CDS and supercontig best hits on different contigs or more than 50 kb apart, unplaced loci are empty here so they stay in
disc = m.concordant.astype(str).eq("False")
# anything flagged either way gets excluded
ex = m[para | disc].copy()
# reason column: paralog, cds_sc_discordant, or both
ex["reason"] = [";".join(r for r, f in (("paralog", p), ("cds_sc_discordant", d)) if f)
                for p, d in zip(para[para | disc], disc[para | disc])]

####### MATCH CONTIGS TO EXON LOCI #######
# exon loci that passed filter_recovery_and_paralogs.py
keep = [l.strip() for l in open(args.keep_loci) if l.strip()]
# keyed on the accession part of the name, so the reference contig names can be matched back to them
exon_by_key = {norm(k.split("_")[0]): k for k in keep}

# match on the label after _Pbis_ (XP_015756818 also matches 015756818), empty if there is no exon locus
def exon_name(query):
    label = query.split("_Pbis_")[-1]
    return exon_by_key.get(norm(label)) or exon_by_key.get(norm(label.split("_")[-1])) or ""

# some excluded contigs have no exon locus, they still go in the bed
ex.insert(1, "exon_locus", ex.query_id.map(exon_name))

####### WRITE OUTPUTS #######
# excluded loci with the placements behind each call
cols = ["query_id", "exon_locus", "reason", "cds_chrom", "cds_start", "cds_end", "cds_n_secondary",
        "sc_chrom", "sc_start", "sc_end", "sc_n_secondary", "cds_ident", "sc_ident", "sc_qcov"]
ex[cols].sort_values(["reason", "query_id"]).to_csv(out / "excluded_loci.tsv", sep="\t", index=False)

# exon loci matched to an excluded contig come out of the keep list, the rest stay
drop = set(ex.exon_locus) - {""}
with open(out / "keep_loci_clean.txt", "w") as fh:
    fh.writelines(k + "\n" for k in keep if k not in drop)

# contig lengths from the .fai, so the bed covers each contig end to end
lens = dict(l.split("\t")[:2] for l in open(args.ref_fai))
# whole contigs to drop from the SNP set (plink2 --exclude bed0)
with open(out / "exclude_contigs.bed", "w") as fh:
    for q in sorted(ex.query_id):
        # only contigs that are in the reference go in the bed
        if q in lens:
            fh.write(f"{q}\t0\t{lens[q]}\n")

# counts for the log
print(f"excluded {len(ex)} loci: paralog only {(para & ~disc).sum()}, discordant only {(disc & ~para).sum()}, both {(para & disc).sum()} ✅")
print(f"exon loci: {len(keep)} to {len(keep) - len(drop & set(keep))} kept, {(ex.exon_locus == '').sum()} excluded contigs have no exon locus ✅")
print(f"wrote {out}/excluded_loci.tsv, keep_loci_clean.txt, exclude_contigs.bed ✅")
