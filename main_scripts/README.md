# `main_scripts`

The pipeline needed to repeat the analyses, run from the project root. Run order and what each script does are in the main README. Scripts are added here once they have been tested against the original runs.

- `reconstruct_reference.sh`: rebuild the missing vendor reference from the bait targets file, keeping each bait whose name and length match a GVCF contig (seqkit, samtools); 1,696 of 1,703 contigs
- `joint_genotype.sh`: GATK GenomicsDBImport and GenotypeGVCFs on the Paramuricea GVCFs, then vcftools heterozygosity and the plink2 bed
- `align_trim.sh`: MAFFT and trimAl per locus
- `rename_headers.sh`: sample, gene and site metadata in every exon header; SAMPLE_SC_GENE headers for supercontigs (seqkit)
- `filter_recovery_and_paralogs.py`: drop low-recovery loci and samples, flag candidate paralogs (IQR of variable sites, as in HybPhaser)
- `place_loci_on_genome.sh`: queries for placing every bait locus on jaParBisc1.1, then one locus map with placements, cds and supercontig concordance and paralog flags (seqkit, bedtools)
- `align_to_genome.sh`: align the cds, supercontig and protein queries to the genome, run between the queries and map steps of place_loci_on_genome.sh (minimap2, miniprot, samtools)
- `clean_loci.py`: drop loci with a genome paralog hit or discordant cds and supercontig placement, write the clean locus list and the contigs to drop from the SNP set
- `clone_free.sh`: clone-free SNP set from the clean bed and the sample_qc keep list (plink2)
- `species_tree.sh` and `species_tree.py`: IQ-TREE gene trees, ASTRAL-IV species and individual trees, concatenated cross-check, monophyly table and tree figures; deep or shallow typed after the script name
