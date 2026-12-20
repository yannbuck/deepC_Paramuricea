#!/usr/bin/env bash
set -euo pipefail

# align and trim each per-locus FASTA (one file per gene, all samples inside).
# command: align_trim.sh exon_fa/ exon_aligned_trimmed/

# read input from CL, use these if no default
IN_DIR="${1:-exon_fastas}"
OUT_DIR="${2:-aligned_trimmed}"
mkdir -p "$OUT_DIR"

shopt -s nullglob
files=("$IN_DIR"/*.fasta "$IN_DIR"/*.fa)
# stop if nothing found
if [ ${#files[@]} -eq 0 ]; then
  echo "No .fasta/.fa files in $IN_DIR ❌" >&2
  exit 1
fi

# loop through each locus
for f in "${files[@]}"; do
  gene=$(basename "$f")
  gene="${gene%.*}"
  # MAFFT on --auto
  mafft --auto --quiet "$f" > "$OUT_DIR/${gene}_aligned.fa" || { echo "[align] $gene failed ❌" >&2; exit 1; }
  echo "[align] $gene ✅"
  # -gt 0.9 (keep columns with less than 10% gaps, should match trimming from HybPiper/HybPhaser workflows)
  trimal -in "$OUT_DIR/${gene}_aligned.fa" -out "$OUT_DIR/${gene}_trimmed.fa" -gt 0.9 || { echo "[trim]  $gene failed ❌" >&2; exit 1; }
  echo "[trim]  $gene ✅"
done

echo "Done. Trimmed alignments in $OUT_DIR/ ✅"
