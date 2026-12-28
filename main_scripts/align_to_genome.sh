#!/usr/bin/env bash
set -euo pipefail

# align the bait-locus queries to the genome with minimap2 and miniprot

# run between place_loci_on_genome.py --steps queries and --steps map
# command: bash align_to_genome.sh 04-genome_mapping/00-genome/jaParBisc1.1.fna 04-genome_mapping 8

####### BASE #######
# read input from CL, use these if not given
GENOME="$1"
BASE="${2:-04-genome_mapping}"
THREADS="${3:-8}"
# queries come from place_loci_on_genome.py --steps queries
Q="$BASE/01-queries"
# alignments go here, read by place_loci_on_genome.py --steps map
A="$BASE/02-alignments"
mkdir -p "$A"
echo "genome: $GENOME | queries: $Q | output: $A | threads: $THREADS"

# samtools 1.x or newer is needed to sort from a pipe
samtools --version > /dev/null 2>&1 || { echo "samtools 1.x or newer needed ❌" >&2; exit 1; }

####### GENOME #######
# index the genome if it has no .fai yet
[ -f "$GENOME.fai" ] || samtools faidx "$GENOME"
# genome size, N50 and contig counts, for the record
seqkit stats -a -T "$GENOME" | column -t > "$A/genome_stats.tsv"
echo "genome stats in $A/genome_stats.tsv ✅"

####### CDS #######
# PAF with the base-level difference string (--cs), for the locus map
minimap2 -x splice -t "$THREADS" -c --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_ref_cds.fa" > "$A/cds_splice.paf"
# the same alignment as SAM, sorted into a BAM for IGV
minimap2 -x splice -t "$THREADS" -a --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_ref_cds.fa" | samtools sort -@ "$THREADS" -o "$A/cds_splice.bam" -
# index the BAM
samtools index "$A/cds_splice.bam"
# how many CDS queries found a place on the genome
echo "cds: $(cut -f1 "$A/cds_splice.paf" | sort -u | wc -l | tr -d ' ') of $(grep -c '>' "$Q/pbis_ref_cds.fa") queries aligned ✅"

####### SUPERCONTIGS #######
# PAF for the locus map (asm20 allows about 5-10% divergence)
minimap2 -x asm20 -t "$THREADS" -c --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_supercontigs.fa" > "$A/sc_asm20.paf"
# the same alignment as a sorted BAM
minimap2 -x asm20 -t "$THREADS" -a --cs -N 10 -p 0.8 --secondary=yes "$GENOME" "$Q/pbis_supercontigs.fa" | samtools sort -@ "$THREADS" -o "$A/sc_asm20.bam" -
# index the BAM
samtools index "$A/sc_asm20.bam"
# how many supercontig queries found a place on the genome
echo "supercontigs: $(cut -f1 "$A/sc_asm20.paf" | sort -u | wc -l | tr -d ' ') of $(grep -c '>' "$Q/pbis_supercontigs.fa") queries aligned ✅"

####### PROTEINS #######
# only if miniprot is installed
if command -v miniprot > /dev/null; then
  # protein-to-genome alignment as GFF
  miniprot -t "$THREADS" --gff -N 10 -p 0.8 "$GENOME" "$Q/pbis_targets.pep" > "$A/pep_miniprot.gff"
  # number of protein alignments
  echo "proteins: $(grep -c 'mRNA' "$A/pep_miniprot.gff") protein alignments ✅"
else
  echo "miniprot not installed, protein alignment skipped ⚠️"
fi
