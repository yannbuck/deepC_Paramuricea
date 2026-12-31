#!/usr/bin/env bash
set -euo pipefail

# align bait locus queries to genome w/ minimap2 and miniprot

# run between place_loci_on_genome.sh queries and map
# command: bash align_to_genome.sh

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt
GENOME=04-genome_mapping/00-genome/jaParBisc1.1.fna
BASE=03-data_rerun_2027/02-alignments_loci/04-genome_mapping

# threads for minimap2 miniprot and samtools
THREADS=8
Q="$BASE/01-queries"
A="$BASE/02-alignments"

# folder for alignments
mkdir -p "$A"

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in the log
echo "genome: $GENOME / queries: $Q / output: $A / threads: $THREADS" | tee -a "$TRACKER_LOG"

# stop if an input is missing
if [ ! -f "${GENOME}" ]
then
    echo "genome ${GENOME} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ ! -d "${BASE}/01-queries" ]
then
    echo "query folder ${BASE}/01-queries doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR

# needs samtools 1 or newer to sort from a pipe
if ! samtools --version > /dev/null 2>&1
then
    echo "$(date): samtools 1.x or newer needed ❌" | tee -a "$TRACKER_LOG" >&2
    exit 1
fi

####### GENOME #######
# index genome if there's no file yet
if [ ! -f "$GENOME.fai" ]
then
    samtools faidx "$GENOME"
fi

# genome size N50 and contig counts for record
seqkit stats -a -T "$GENOME" | column -t > "$A/genome_stats.tsv"
echo "$(date): genome stats in $A/genome_stats.tsv ✅" | tee -a "$TRACKER_LOG"

####### CDS #######
# PAF w/ base level differences for locus map
minimap2 -x splice -t "$THREADS" -c --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_ref_cds.fa" > "$A/cds_splice.paf"

# same alignment sorted into a BAM for IGV
minimap2 -x splice -t "$THREADS" -a --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_ref_cds.fa" | samtools sort -@ "$THREADS" -o "$A/cds_splice.bam" -

# index BAM
samtools index "$A/cds_splice.bam"

# how many CDS queries found a spot
echo "$(date): cds: $(cut -f1 "$A/cds_splice.paf" | sort -u | wc -l | tr -d ' ') of $(grep -c '>' "$Q/pbis_ref_cds.fa") queries aligned ✅" | tee -a "$TRACKER_LOG"

####### SUPERCONTIGS #######
# PAF for locus map, asm20 allows about 5 to 10 percent divergence
minimap2 -x asm20 -t "$THREADS" -c --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_supercontigs.fa" > "$A/sc_asm20.paf"

# same alignment as a sorted BAM
minimap2 -x asm20 -t "$THREADS" -a --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_supercontigs.fa" | samtools sort -@ "$THREADS" -o "$A/sc_asm20.bam" -

# index BAM
samtools index "$A/sc_asm20.bam"

# how many supercontig queries found a place
echo "$(date): supercontigs: $(cut -f1 "$A/sc_asm20.paf" | sort -u | wc -l | tr -d ' ') of $(grep -c '>' "$Q/pbis_supercontigs.fa") queries aligned ✅" | tee -a "$TRACKER_LOG"

####### PROTEINS #######
# only if miniprot is installed
if command -v miniprot > /dev/null
then
    # protein to genome alignment as GFF
    miniprot -t "$THREADS" --gff -N 10 -p 0.8 "$GENOME" "$Q/pbis_targets.pep" > "$A/pep_miniprot.gff"

    # # of protein alignments
    echo "$(date): proteins: $(grep -c 'mRNA' "$A/pep_miniprot.gff") protein alignments ✅" | tee -a "$TRACKER_LOG"
else
    # no miniprot so locus map only uses cds and supercontigs
    echo "$(date): miniprot not installed, protein alignment skipped ⚠️" | tee -a "$TRACKER_LOG"
fi

# last line in the log for this run
echo "$(date): script finished ✅" >> "$TRACKER_LOG"
