#!/usr/bin/env python3

# drop loci flagged by genome mapping for paralogs and cds supercontig discordance

# excluded loci, clean locus list and contigs to drop
# command: python clean_loci.py

# drop those contigs from SNP set
# command: plink2 --bfile 03-data_rerun_2027/01-reference_genotyping/PAR_snps_final --exclude bed0 03-data_rerun_2027/02-alignments_loci/05-clean_loci/exclude_contigs.bed --allow-extra-chr --make-bed --out 03-data_rerun_2027/02-alignments_loci/05-clean_loci/PAR_snps_clean

# pandas for locus map
import re
from datetime import datetime
from pathlib import Path
import pandas as pd

####### HELPERS #######
# upper case letters and digits only so XP_015756818 and 015756818 match
def norm(name):
    return re.sub(r"[^A-Za-z0-9]", "", name).upper()

# print on screen and add the line to the tracker log
def log(msg):
    print(msg)
    with open(TRACKER_LOG, "a") as fh:
        fh.write(msg + "\n")

# same with the time in front for step lines
def log_step(msg):
    log(f"{datetime.now():%a %b %d %H:%M:%S %Y}: {msg}")

####### STATIC PARAMETERS #######
TRACKER_LOG = "03-data_rerun_2027/paramuricea_tracker_log.txt"
LOCUS_MAP = "03-data_rerun_2027/02-alignments_loci/04-genome_mapping/03-locus_map/locus_genome_map.tsv"
KEEP_LOCI = "03-data_rerun_2027/02-alignments_loci/03-recovery_paralogs/keep_loci.txt"
REF_FAI = "03-data_rerun_2027/01-reference_genotyping/pbiscaya_reference.fasta.fai"
OUT_DIR = "03-data_rerun_2027/02-alignments_loci/05-clean_loci"

####### TRACKER LOG #######
with open(TRACKER_LOG, "a") as fh:
    fh.write(f"\n##### clean_loci.py #####\nscript started: {datetime.now():%a %b %d %H:%M:%S %Y}\n")
# paths for this run on screen and in the log
log(f"locus map: {LOCUS_MAP} / keep loci: {KEEP_LOCI} / reference index: {REF_FAI} / output: {OUT_DIR}")
# stop if an input is missing
for path in (LOCUS_MAP, KEEP_LOCI, REF_FAI):
    if not Path(path).exists():
        log(f"{path} doesn't exist ❌")
        raise SystemExit(1)

# folder for outputs
out = Path(OUT_DIR)
out.mkdir(parents=True, exist_ok=True)

####### FLAG LOCI #######
# locus map from place_loci_on_genome.sh map w/ one row per bait locus
m = pd.read_csv(LOCUS_MAP, sep="\t")
# paralog flag from locus map is a second hit scoring 90 percent or more of best
para = m["paralog_flag"].astype(bool)
# discordant means cds and supercontig on different contigs or over 50 kb apart (CONCORD_BP in place_loci_on_genome.sh), unplaced loci stay in
disc = m["concordant"].astype(str) == "False"
# anything flagged either way gets excluded
ex = m[para | disc].copy()
# reason column is paralog or cds_sc_discordant or both
reasons = []
for p, d in zip(para[para | disc], disc[para | disc]):
    if p and d:
        reasons.append("paralog;cds_sc_discordant")
    elif p:
        reasons.append("paralog")
    else:
        reasons.append("cds_sc_discordant")
ex["reason"] = reasons

####### MATCH CONTIGS TO EXON LOCI #######
# exon loci that passed filter_recovery_and_paralogs.py
keep = []
for line in open(KEEP_LOCI):
    name = line.strip()
    # skipping empty lines
    if name:
        keep.append(name)
# key on accession part of name to match ref contigs back
exon_by_key = {}
for k in keep:
    exon_by_key[norm(k.split("_")[0])] = k

# match on label after _Pbis_ so XP_0101WHATEVER matches 0101WHATEVER, empty if no exon
def exon_name(query):
    label = query.split("_Pbis_")[-1]
    # try whole label first then its last part
    whole = norm(label)
    last = norm(label.split("_")[-1])
    if exon_by_key.get(whole):
        return exon_by_key[whole]
    elif exon_by_key.get(last):
        return exon_by_key[last]
    else:
        return ""

# some excluded contigs have no exon locus but still go in bed
exon_loci = []
for q in ex["query_id"]:
    exon_loci.append(exon_name(q))
ex.insert(1, "exon_locus", exon_loci)

####### WRITE OUTPUTS #######
# excluded loci w/ placements behind each call
cols = ["query_id", "exon_locus", "reason", "cds_chrom", "cds_start", "cds_end", "cds_n_secondary", "sc_chrom", "sc_start", "sc_end", "sc_n_secondary", "cds_ident", "sc_ident", "sc_qcov"]
# sorted by reason then contig so it's easy to read
table = ex[cols].sort_values(["reason", "query_id"])
table.to_csv(out / "excluded_loci.tsv", sep="\t", index=False)

# exon loci matched to an excluded contig come out of keep list
drop = set()
for e in ex["exon_locus"]:
    if e != "":
        drop.add(e)
# keep list w/o dropped loci
with open(out / "keep_loci_clean.txt", "w") as fh:
    for k in keep:
        if k not in drop:
            fh.write(k + "\n")

# contig lengths from fai so bed covers each whole contig
lens = {}
for line in open(REF_FAI):
    fields = line.split("\t")
    lens[fields[0]] = fields[1]
# whole contigs to drop from SNP set w/ plink2 exclude bed0
with open(out / "exclude_contigs.bed", "w") as fh:
    for q in sorted(ex["query_id"]):
        # only ref contigs go in bed
        if q in lens:
            fh.write(f"{q}\t0\t{lens[q]}\n")

# counts for the log
n_para_only = (para & ~disc).sum()
n_disc_only = (disc & ~para).sum()
n_both = (para & disc).sum()
log_step(f"excluded {len(ex)} loci: paralog only {n_para_only}, discordant only {n_disc_only}, both {n_both} ✅")
# exon loci left after drop
n_kept = len(keep) - len(drop & set(keep))
# excluded contigs that have no exon locus
n_no_exon = (ex["exon_locus"] == "").sum()
log_step(f"exon loci: {len(keep)} to {n_kept} kept, {n_no_exon} excluded contigs have no exon locus ✅")
log_step(f"wrote {out}/excluded_loci.tsv, keep_loci_clean.txt, exclude_contigs.bed ✅")
# last line in the log for this run
with open(TRACKER_LOG, "a") as fh:
    fh.write(f"{datetime.now():%a %b %d %H:%M:%S %Y}: script finished ✅\n")
