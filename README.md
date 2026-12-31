# Selection and divergence in stress-response genes in deep-water _Paramuricea_

Population genomics of deep-water octocorals (Gulf of Mexico, Whittard Canyon) from target-capture short-read data, focused on stress-response genes. Shallow _P. clavata_ and _P. grayi_ are added from public RNA-Seq for shallow vs deep comparisons.

Scripts are split by role:

- `main_scripts`: pipeline needed to repeat the analyses
- `troubleshooting_scripts`: checks that informed decisions but feed nothing downstream
- `chumbucket_scripts/retired_scripts`: abandoned scripts/earlier approaches that were replaced, kept for the record

<img height="160" alt="paramuricea" src="images/Asset%201-8.png" />

## `main_scripts`

Run from the project root, sections and steps are in run order.

### Reference and genotyping
1. `reconstruct_reference.sh`: rebuild the missing vendor reference from the bait targets file and the GVCF contig IDs (seqkit)
2. `joint_genotype.sh`: joint VCF, heterozygosity and plink bed

### Alignments and locus filtering
1. `align_trim.sh`: MAFFT and trimAl per locus
2. `rename_headers.sh`: sample, gene and site metadata in every header
3. `filter_recovery_and_paralogs.py`: drop low-recovery loci and samples, flag paralogs
4. `place_loci_on_genome.sh` and `align_to_genome.sh`: place every bait locus on jaParBisc1.1
5. `clean_loci.py`: drop loci with genome paralogs or discordant hits

### Samples and paralog checks
1. `sample_qc.py`: heterozygosity, missingness, clones
2. `clone_free.sh`: clone-free SNP set (outgroup choice in `troubleshooting_scripts/outgroup_check.py`)
3. `hdplot.py`: within-species HDplot paralog check
4. `final_gene_list.py`: final locus list and gene sets
5. `realign.py`: alignments in one consistent orientation
6. `gene_sets.py`: gene families, tiers and final focal and control sets

### Deep-water analyses
1. `species_tree.sh` / `species_tree.py`: gene trees, ASTRAL and concatenated trees
2. `fst_dxy.py`: per-gene FST and dxy, focal vs control
3. `codeml.py`: codeml, deep species
4. `mk_test.py`: McDonald-Kreitman, deep species

### Shallow - still troubleshooting
1. `shallow_rnaseq.sh`: shallow CDS from RNA-Seq with HybPiper, RNA-editing flags, QC
2. `shallow_editing.py`: mask RNA-editing clusters, merge shallow and deep fastas
3. `realign.py`: realign the 9-taxon set
4. `species_tree.sh`: species trees with the shallow species
5. `codeml.py`: 9-taxon codon alignments and labelled trees
6. `focal_sets.py`: strict and extended gene sets
7. `codeml.py`: key-model codeml
8. `shallow_codeml_report.py`: strict vs extended report, significant genes
9. `bs_validate.py`: validate branch-site hits (HyPhy, masked codons)
10. `mk_test.py`: McDonald-Kreitman with the shallow species

## `troubleshooting_scripts`

- `parse_metadata_from_headers.py`

## `chumbucket_scripts/retired_scripts`

- `build_supermatrix.py`
- `popgen_stats.py`
- `dnds_scan.py`

## Folders and file names

Scripts run from the project root. Each shell script starts with a `STATIC PARAMETERS` block with its fixed paths, and every script adds its steps to one run log, `03-data_rerun_2027/paramuricea_tracker_log.txt`.

Raw inputs are read where they are (`03-data/`, the genome in `04-genome_mapping/00-genome/`, `metadata_deepc_clean.csv`). The rerun writes into `03-data_rerun_2027/`, one folder per section:

- `01-reference_genotyping/`: rebuilt reference, joint VCF, heterozygosity, plink bed
- `02-alignments_loci/`: `01-aligned_trim`, `02-exons_renamed`, `02-supercontigs_renamed`, `03-recovery_paralogs`, `04-genome_mapping` (`01-queries`, `02-alignments`, `03-locus_map`), `05-clean_loci`
- `03-samples_paralogs/`: `01-sample_qc` to `06-gene_sets`
- `04-deep_analyses/`: `01-species_tree`, `02-fst_dxy`, `03-codeml`, `04-mk`
- `05-shallow/`

Output files have plain names (no `stNN_` step prefix). Inputs made by hand carry the month and year they were made, e.g. `nov2026_DW_samples_species.tsv`.

## Metadata

## Raw data

## Gene annotations
