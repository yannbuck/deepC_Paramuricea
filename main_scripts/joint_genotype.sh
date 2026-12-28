#!/usr/bin/env bash
set -euo pipefail

# joint genotyping of the Paramuricea GVCFs, then heterozygosity and the SNP bed for later

# sample map, GenomicsDBImport, GenotypeGVCFs, vcftools het and plink2 bed, in that order
# command: bash joint_genotype.sh

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt
GVCF_DIR=03-data/VariantCalling
REF=03-data_rerun_2027/01-reference_genotyping/pbiscaya_reference.fasta

# samples for vcftools het
HET_KEEP=03-data/exonFasta/par_samples_clean.txt
# samples kept in the final plink bed
PLINK_KEEP=03-data/keep_samples_plink.txt

OUT=03-data_rerun_2027/01-reference_genotyping
mkdir -p "$OUT"

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in the log
echo "gvcfs: $GVCF_DIR / reference: $REF / het samples: $HET_KEEP / plink samples: $PLINK_KEEP / output: $OUT" | tee -a "$TRACKER_LOG"

# stop if an input is missing
if [ ! -d "${GVCF_DIR}" ]
then
    echo "gvcf folder ${GVCF_DIR} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ ! -f "${REF}" ]
then
    echo "reference ${REF} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ ! -f "${HET_KEEP}" ]
then
    echo "het sample list ${HET_KEEP} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ ! -f "${PLINK_KEEP}" ]
then
    echo "plink sample list ${PLINK_KEEP} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR

####### SAMPLE MAP #######
# Paramuricea GVCFs only, DW used other refs, sample name is the file name up to the first underscore
for g in "$GVCF_DIR"/Par*.g.vcf.gz
do
    echo -e "$(basename "$g" | cut -d_ -f1)\t$g"
done > "$OUT/sample_map.tsv"
echo "$(date): sample map: $(wc -l < "$OUT/sample_map.tsv" | tr -d ' ') samples ✅" | tee -a "$TRACKER_LOG"

####### GENOMICSDB IMPORT #######
# GATK needs the ref index and dictionary, only made if missing
if [ ! -f "$REF.fai" ]
then
    samtools faidx "$REF"
fi

# dictionary has the ref name with dict instead of fasta
if [ ! -f "${REF%.*}.dict" ]
then
    gatk CreateSequenceDictionary -R "$REF" > "$OUT/create_dict.log" 2>&1
fi

# whole ref as intervals, no target bed for this step
awk '{print $1":1-"$2}' "$REF.fai" > "$OUT/genomicsdb_workspace.intervals.list"

# GenomicsDBImport fails if the workspace exists
if [ -d "$OUT/genomicsdb_workspace" ]
then
    echo "$(date): $OUT/genomicsdb_workspace exists already ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
gatk --java-options "-Xmx16g" GenomicsDBImport --sample-name-map "$OUT/sample_map.tsv" --genomicsdb-workspace-path "$OUT/genomicsdb_workspace" -L "$OUT/genomicsdb_workspace.intervals.list" --batch-size 50 --reader-threads 4 > "$OUT/genomicsdb_import.log" 2>&1
echo "$(date): GenomicsDB workspace: $OUT/genomicsdb_workspace ✅" | tee -a "$TRACKER_LOG"

####### GENOTYPE GVCFS #######
gatk --java-options "-Xmx16g" GenotypeGVCFs -R "$REF" -V "gendb://$OUT/genomicsdb_workspace" -O "$OUT/PAR_SNPS.vcf.gz" > "$OUT/genotype_gvcfs.log" 2>&1
echo "$(date): joint VCF: $OUT/PAR_SNPS.vcf.gz ✅" | tee -a "$TRACKER_LOG"

####### HETEROZYGOSITY AND BED #######
# heterozygosity per sample for sample_qc.py
vcftools --gzvcf "$OUT/PAR_SNPS.vcf.gz" --keep "$HET_KEEP" --het --out "$OUT/PAR_heterozygosity_clean"
echo "$(date): heterozygosity: $OUT/PAR_heterozygosity_clean.het ✅" | tee -a "$TRACKER_LOG"

# biallelic SNPs only, plink bed
plink2 --vcf "$OUT/PAR_SNPS.vcf.gz" --snps-only --max-alleles 2 --double-id --allow-extra-chr --make-bed --out "$OUT/PAR_snps"

# just the kept samples, for clean_loci.py
plink2 --bfile "$OUT/PAR_snps" --keep "$PLINK_KEEP" --make-bed --out "$OUT/PAR_snps_final"
echo "$(date): bed: $OUT/PAR_snps_final ✅" | tee -a "$TRACKER_LOG"

# last line in the log for this run
echo "$(date): script finished ✅" >> "$TRACKER_LOG"
