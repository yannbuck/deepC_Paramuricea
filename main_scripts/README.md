# `main_scripts`

The pipeline needed to repeat the analyses, run from the project root. Run order and what each script does are in the main README. Scripts are added here once they have been tested against the original runs.

- `align_trim.sh`: MAFFT and trimAl per locus
- `rename_headers.sh`: sample, gene and site metadata in every exon header; SAMPLE_SC_GENE headers for supercontigs (seqkit)
- `filter_recovery_and_paralogs.py`: drop low-recovery loci and samples, flag candidate paralogs (IQR of variable sites, as in HybPhaser)
- `place_loci_on_genome.py`: build the bait-locus queries (`--steps queries`), then one table of genome placements and paralog flags per locus (`--steps map`)
- `align_to_genome.sh`: align the queries to jaParBisc1.1 with minimap2 and miniprot, run between the two `place_loci_on_genome.py` steps
- `clean_loci.py`: drop loci flagged by the genome mapping (paralogs, CDS / supercontig discordance); writes the clean locus list and the contigs to drop from the SNP set
