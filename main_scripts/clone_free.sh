#!/usr/bin/env bash
set -euo pipefail

# clone-free SNP set from clean bed w/ only sample_qc keep-list samples

# plink2 keeps keep-list samples, bim stays same
# command: bash clone_free.sh

# outgroup check separate for troubleshooting
# command: python3 outgroup_check.py

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt
BED=03-data_rerun_2027/02-alignments_loci/05-clean_loci/PAR_snps_clean
KEEP=03-data_rerun_2027/03-samples_paralogs/01-sample_qc/keep_samples_noclones_plink.txt
OUT=03-data_rerun_2027/03-samples_paralogs/02-clone_free

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in log
echo "bed: $BED / keep-list: $KEEP / output: $OUT" | tee -a "$TRACKER_LOG"

# stop if input missing
if [ ! -f "${BED}.bed" ]
then
    echo "plink bed ${BED}.bed doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ ! -f "${KEEP}" ]
then
    echo "keep-list ${KEEP} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR
# folder for clone-free bed
mkdir -p "$OUT"

####### CLONE-FREE BED #######
# keep-list samples only, clones out and SNPs stay the same
plink2 --bfile "$BED" --keep "$KEEP" --allow-extra-chr --make-bed --out "$OUT/PAR_snps_clean_noclones" > /dev/null
# log samples and SNPs left
echo "$(date): clone-free bed: $OUT/PAR_snps_clean_noclones / $(wc -l < "$OUT/PAR_snps_clean_noclones.fam" | tr -d ' ') samples / $(wc -l < "$OUT/PAR_snps_clean_noclones.bim" | tr -d ' ') SNPs ✅" | tee -a "$TRACKER_LOG"

# last line in the log for this run
echo "$(date): script finished ✅" >> "$TRACKER_LOG"
