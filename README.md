# Selection and divergence in stress-response genes in deep-water _Paramuricea_

Population genomics of deep-water octocorals (Gulf of Mexico, Whittard Canyon) from target-capture short-read data, focused on stress-response genes. Shallow _P. clavata_ and _P. grayi_ are added from public RNA-Seq for shallow vs deep comparisons.

Scripts are split by role:

- `main_scripts`: pipeline needed to repeat the analyses
- `troubleshooting_scripts`: checks that informed decisions but feed nothing downstream
- `chumbucket_scripts/retired_scripts`: abandoned scripts/earlier approaches that were replaced, kept for the record

<img height="240" alt="paramuricea_clip" src="https://github.com/user-attachments/assets/48a37df8-9051-4259-8eb6-7f953e86e9eb" />


## `main_scripts`

Run from the project root, sections and steps are in run order.

### Reference and genotyping
1. `reconstruct_reference.py`: rebuild the missing vendor reference from the assembly and GVCF contig IDs
2. `joint_genotype.sh`: joint VCF, heterozygosity and plink bed

### Alignments and locus filtering
1. `align_trim.sh`: MAFFT and trimAl per locus
2. `rename_headers.sh`: sample, gene and site metadata in every header
3. `filter_recovery_and_paralogs.py`: drop low-recovery loci and samples, flag paralogs
4. `place_loci_on_genome.py` and `align_to_genome.sh`: place every bait locus on jaParBisc1.1
5. `clean_loci.py`: drop loci with genome paralogs or discordant hits

### Samples and paralog checks
1. `sample_qc.py`: heterozygosity, missingness, clones
2. `clone_free_bed_outgroup.py`: clone-free SNP set and outgroup choice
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

## Metadata

## Raw data

## Gene annotations
