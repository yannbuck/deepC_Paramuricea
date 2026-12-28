#!/usr/bin/env bash
set -euo pipefail

# rename headers in each locus FASTA with seqkit

# exons Par022 to Par022_GENE_REGION_SITE_DEPTH and supercontigs Par056 to Par056_SC_GENE
# command: bash rename_headers.sh exons / command: bash rename_headers.sh supercontigs

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt

# exons or supercontigs typed after the script name
MODE="${1:-}"

META=metadata_deepc_clean.csv
if [ "$MODE" = "exons" ]
then
    IN_DIR=03-data_rerun_2027/02-alignments_loci/01-aligned_trim
    OUT_DIR=03-data_rerun_2027/02-alignments_loci/02-exons_renamed
elif [ "$MODE" = "supercontigs" ]
then
    IN_DIR=03-data/superContigFasta/superContigFasta
    OUT_DIR=03-data_rerun_2027/02-alignments_loci/02-supercontigs_renamed
    META=""
else
    echo "$(date): type exons or supercontigs after the script name ❌" | tee -a "$TRACKER_LOG" >&2
    exit 1
fi

mkdir -p "$OUT_DIR"

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in the log
echo "mode: $MODE / input: $IN_DIR / output: $OUT_DIR ${META:+/ metadata: $META}" | tee -a "$TRACKER_LOG"

# stop if an input is missing
if [ ! -d "${IN_DIR}" ]
then
    echo "input folder ${IN_DIR} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ "$MODE" = "exons" ] && [ ! -f "${META}" ]
then
    echo "metadata ${META} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR

shopt -s nullglob

####### EXONS #######
if [ "$MODE" = "exons" ]
then
    files=("$IN_DIR"/*.fasta "$IN_DIR"/*.fa)

    # stop if nothing found
    if [ ${#files[@]} -eq 0 ]
    then
        echo "$(date): no .fasta/.fa files in $IN_DIR ❌" | tee -a "$TRACKER_LOG" >&2
        exit 1
    fi

    # temp sample table removed at the end
    kv=$(mktemp)
    trap 'rm -f "$kv"' EXIT

    # sample and REGION_SITE_DEPTH from the metadata skipping header and windows line endings, spaces to dashes and whole depths get a .0
    tail -n +2 "$META" | tr -d '\r' | tr ' ' '-' | awk -F';' '
        {
            depth = $7
            if (depth !~ /\./) depth = depth ".0"
            print $1 "\t" $4 "_" $3 "_" depth
        }
    ' > "$kv"
    echo "$(date): metadata for $(wc -l < "$kv" | tr -d ' ') samples ✅" | tee -a "$TRACKER_LOG"

    # loop through each locus
    for f in "${files[@]}"
    do
        gene=$(basename "$f")
        gene="${gene%.*}"
        gene="${gene%_trimmed}"
        gene="${gene%_aligned}"

        # add GENE and sample info to each header, dashes if the sample isn't in the table
        if ! seqkit replace -w 0 -p '^(([^_\s]+)\S*).*$' -r "\${1}_${gene}_{kv}" -k "$kv" -I 2 -m '-_-_-' "$f" > "$OUT_DIR/$(basename "$f")" 2>/dev/null
        then
            echo "$(date): [exons] $gene failed ❌" | tee -a "$TRACKER_LOG" >&2
            exit 1
        fi
        echo "[exons] $gene ✅"
    done

####### SUPERCONTIGS #######
elif [ "$MODE" = "supercontigs" ]
then
    files=("$IN_DIR"/*_SC.fasta "$IN_DIR"/*_SC.fa)

    # stop if nothing found
    if [ ${#files[@]} -eq 0 ]
    then
        echo "$(date): no *_SC.fasta/*_SC.fa files in $IN_DIR ❌" | tee -a "$TRACKER_LOG" >&2
        exit 1
    fi

    # loop through each locus
    for f in "${files[@]}"
    do
        gene=$(basename "$f")
        gene="${gene%_SC.*}"

        # keep sample name and add SC and GENE
        if ! seqkit replace -w 0 -p '^(\S+).*$' -r "\${1}_SC_${gene}" "$f" > "$OUT_DIR/$(basename "$f")"
        then
            echo "$(date): [supercontigs] $gene failed ❌" | tee -a "$TRACKER_LOG" >&2
            exit 1
        fi
        echo "[supercontigs] $gene ✅"
    done

else
    echo "$(date): mode must be exons or supercontigs ❌" | tee -a "$TRACKER_LOG" >&2
    exit 1
fi

echo "$(date): done, ${#files[@]} files with renamed headers in $OUT_DIR/ ✅" | tee -a "$TRACKER_LOG"

# last line in the log for this run
echo "$(date): script finished ✅" >> "$TRACKER_LOG"
