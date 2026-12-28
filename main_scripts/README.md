# `main_scripts`

The pipeline needed to repeat the analyses, run from the project root. Run order and what each script does are in the main README. Scripts are added here once they have been tested against the original runs.

- `reconstruct_reference.sh`: rebuild the missing vendor reference from the bait targets file, keeping each bait whose name and length match a GVCF contig (seqkit, samtools); 1,696 of 1,703 contigs
- `joint_genotype.sh`: GATK GenomicsDBImport and GenotypeGVCFs on the Paramuricea GVCFs, then vcftools heterozygosity and the plink2 bed
- `align_trim.sh`: MAFFT and trimAl per locus
- `rename_headers.sh`: sample, gene and site metadata in every exon header; SAMPLE_SC_GENE headers for supercontigs (seqkit)
- `filter_recovery_and_paralogs.py`: drop low-recovery loci and samples, flag candidate paralogs (IQR of variable sites, as in HybPhaser)
