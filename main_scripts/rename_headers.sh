#!/usr/bin/env bash
set -euo pipefail

# rename sequence headers in each per-locus FASTA with seqkit

# exons: >Par022 ... to >Par022_GENE_REGION_SITE_DEPTH
# command: bash rename_headers.sh exons exon_aligned_trimmed/ exon_renamed/ metadata_deepc_clean.csv

# supercontigs: >Par056 ... to >Par056_SC_GENE
# command: bash rename_headers.sh supercontigs superContigFasta/ supercontigs_with_headers/

# read input from CL
MODE="$1"
IN_DIR="$2"
OUT_DIR="$3"
META="${4:-}"

mkdir -p "$OUT_DIR"
echo "mode: $MODE | input: $IN_DIR | output: $OUT_DIR ${META:+| metadata: $META}"

shopt -s nullglob

####### EXONS #######
if [ "$MODE" = "exons" ]; then
  files=("$IN_DIR"/*.fasta "$IN_DIR"/*.fa)
  # stop if nothing found
  if [ ${#files[@]} -eq 0 ]; then
    echo "no .fasta/.fa files in $IN_DIR ❌" >&2
    exit 1
  fi

  # temporary sample table, removed when the script ends
  kv=$(mktemp)
  trap 'rm -f "$kv"' EXIT
  # SAMPLE  REGION_SITE_DEPTH from the metadata: skip header, remove windows line endings, spaces to "-", add ".0" to whole depths
  tail -n +2 "$META" | tr -d '\r' | tr ' ' '-' | awk -F';' '{ depth = $7; if (depth !~ /\./) depth = depth ".0"; print $1 "\t" $4 "_" $3 "_" depth }' > "$kv"
  echo "metadata for $(wc -l < "$kv" | tr -d ' ') samples ✅"

  # loop through each locus
  for f in "${files[@]}"; do
    gene=$(basename "$f")
    gene="${gene%.*}"
    gene="${gene%_trimmed}"
    gene="${gene%_aligned}"
    # add GENE and the sample info to each header, "-_-_-" if the sample is not in the table
    seqkit replace -w 0 -p '^(([^_\s]+)\S*).*$' -r "\${1}_${gene}_{kv}" -k "$kv" -I 2 -m '-_-_-' "$f" > "$OUT_DIR/$(basename "$f")" 2>/dev/null || { echo "[exons] $gene failed ❌" >&2; exit 1; }
    echo "[exons] $gene ✅"
  done

####### SUPERCONTIGS #######
elif [ "$MODE" = "supercontigs" ]; then
  files=("$IN_DIR"/*_SC.fasta "$IN_DIR"/*_SC.fa)
  # stop if nothing found
  if [ ${#files[@]} -eq 0 ]; then
    echo "no *_SC.fasta/*_SC.fa files in $IN_DIR ❌" >&2
    exit 1
  fi

  # loop through each locus
  for f in "${files[@]}"; do
    gene=$(basename "$f")
    gene="${gene%_SC.*}"
    # keep the sample name, add _SC_GENE
    seqkit replace -w 0 -p '^(\S+).*$' -r "\${1}_SC_${gene}" "$f" > "$OUT_DIR/$(basename "$f")" || { echo "[supercontigs] $gene failed ❌" >&2; exit 1; }
    echo "[supercontigs] $gene ✅"
  done

else
  echo "mode must be exons or supercontigs ❌" >&2
  exit 1
fi

echo "done, ${#files[@]} files with renamed headers in $OUT_DIR/ ✅"
