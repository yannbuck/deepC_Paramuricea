#!/usr/bin/env bash
set -euo pipefail

# rebuild the missing vendor ref from the bait targets file using contig IDs and lengths in the GVCF headers

# contig IDs are Pbis LABEL then the bait name like the old reconstruct_ref.py, left out contigs in reconstruct_reference_notes.md
# command: bash reconstruct_reference.sh

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt
GVCF_DIR=03-data/VariantCalling
# bait targets file the ref gets rebuilt from
TARGETS=03-data/targetcapture/pbiscaya_targets_21apr.fa

# rebuilt ref for the rerun, match report and fai go next to it
OUT=03-data_rerun_2027/01-reference_genotyping/pbiscaya_reference.fasta
mkdir -p "$(dirname "$OUT")"

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in the log
echo "gvcfs: $GVCF_DIR / targets: $TARGETS / output: $OUT" | tee -a "$TRACKER_LOG"

# stop if an input is missing
if [ ! -d "${GVCF_DIR}" ]
then
    echo "gvcf folder ${GVCF_DIR} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ ! -f "${TARGETS}" ]
then
    echo "bait targets file ${TARGETS} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR

####### TEMP FOLDER #######
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

####### CONTIGS FROM THE GVCFS #######
# contig lines from the Paramuricea GVCF headers, stops at the CHROM line since no need to read the rest
for g in "$GVCF_DIR"/Par*.g.vcf.gz
do
    # gzip complains when sed stops early, true keeps it going
    gzip -dc "$g" | sed '/^#CHROM/q' | grep '^##contig' || true
done > "$WORK/contig_lines.txt"

# contig ID and declared length, each contig once in header order
sed -E 's/^##contig=<ID=([^,]+),length=([0-9]+).*/\1\t\2/' "$WORK/contig_lines.txt" | awk '!seen[$0]++' > "$WORK/contigs.tsv"
echo "$(date): contigs in the GVCF headers: $(wc -l < "$WORK/contigs.tsv" | tr -d ' ') ✅" | tee -a "$TRACKER_LOG"

####### RENAME THE BAITS #######
# give every bait its contig name, Transcript_29015_Pbis_100 to Pbis-100-Transcript_29015_Pbis_100
seqkit replace -p '^(\S*_Pbis_([^.\s]+))$' -r 'Pbis-${2}-${1}' "$TARGETS" > "$WORK/renamed.fa"

# length of each renamed bait
seqkit fx2tab -n -i -l "$WORK/renamed.fa" > "$WORK/bait_lengths.tsv"

####### MATCH TO THE GVCF CONTIGS #######
# one sequence per contig only when bait length matches the GVCF length
echo -n "" > "$OUT"
echo -n "" > "$WORK/report.tsv"
while IFS=$'\t' read -r contig length
do
    bait_length=$(awk -v c="$contig" '$1 == c {print $2}' "$WORK/bait_lengths.tsv")
    if [ "$bait_length" = "$length" ]
    then
        seqkit grep -p "$contig" "$WORK/renamed.fa" >> "$OUT"
        echo -e "$contig\t$length\t$bait_length\tmatch" >> "$WORK/report.tsv"
    else
        echo -e "$contig\t$length\t${bait_length:-missing}\tno match" >> "$WORK/report.tsv"
    fi
done < "$WORK/contigs.tsv"

####### REPORT #######
# match report next to the ref
REPORT="${OUT%.*}_contig_match.tsv"
echo -e "contig\tdeclared_length\tbait_length\tresult" | cat - "$WORK/report.tsv" > "$REPORT"

# count the matches
n_match=$(cut -f4 "$REPORT" | grep -c -x 'match' || true)
n_all=$(wc -l < "$WORK/report.tsv" | tr -d ' ')
echo "$(date): matched by name and length: $n_match of $n_all contigs, wrote $OUT and $REPORT ✅" | tee -a "$TRACKER_LOG"

# index GATK needs
samtools faidx "$OUT"
echo "$(date): wrote $OUT.fai ✅" | tee -a "$TRACKER_LOG"

# last line in the log for this run
echo "$(date): script finished ✅" >> "$TRACKER_LOG"
