# BugBuster Parameter Reference

Complete reference for all BugBuster pipeline parameters.

---

## Table of Contents

1. [Input/Output Parameters](#inputoutput-parameters)
2. [Pipeline Execution Parameters](#pipeline-execution-parameters)
3. [Database Selection Parameters](#database-selection-parameters)
4. [Output & Cleanup Options](#output--cleanup-options)
5. [Custom Database Paths](#custom-database-paths)
6. [Quality Control Parameters](#quality-control-parameters)
7. [Taxonomy Profiling Parameters](#taxonomy-profiling-parameters)
8. [Taxonomy Visualization Parameters](#taxonomy-visualization-parameters)
9. [Results Summary Parameters](#results-summary-parameters)
10. [Assembly Parameters](#assembly-parameters)
11. [Binning Parameters](#binning-parameters)
12. [Contig Taxonomy Parameters](#contig-taxonomy-parameters)
13. [ARG Prediction Parameters](#arg-prediction-parameters)
14. [Functional Annotation Parameters](#functional-annotation-parameters)
15. [Alignment Parameters](#alignment-parameters)
16. [Resource Limit Parameters](#resource-limit-parameters)
17. [Advanced Parameters](#advanced-parameters)
18. [Cloud & HPC Profile Parameters](#cloud--hpc-profile-parameters)
19. [Parameter Usage Examples](#parameter-usage-examples)

---

**Text values made of digits.** Names, labels and paths may be digits only: `--output 2024`,
`--summary_group_by 1` (a column named `1`), `--slurm_account 12345`. Leading and trailing zeros
depend on how the value is given:

| Given as | Nextflow 25.10 | Nextflow 26.04 |
|---|---|---|
| `--summary_batch_label 01` on the command line | `1` | `01` |
| `--summary_batch_label 1.10` on the command line | `1.1` | `1.10` |
| `summary_batch_label: "01"` in a `-params-file` | `01` | `01` |
| `summary_batch_label: 01` in a `-params-file`, no quotes | `1` | `1` |
| `summary_batch_label: 0110` in a `-params-file`, no quotes | `72` (read as octal) | `72` |

So write such a value in quotes in a `-params-file`; quotes on the command line make no difference.
The number `0` stops the run at launch, because it would count as not set.
`--max_memory`, `--max_time`, `--taxonomic_profiler`, `--input` and `--sample_metadata` do not accept a
bare number.

---

## Input/Output Parameters

### `--input`
- **Type**: String (file path)
- **Required**: Yes
- **Description**: Path to CSV samplesheet containing sample information
- **Format**: CSV file with columns: `sample`, `r1`, `r2`, `s` (optional)
- **Rules** (checked at launch): `sample` starts with a letter or digit and holds only letters, digits, `_`, `.` or `-` (it becomes file and directory names); sample ids are unique; read files end in `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`; `r1` and `r2` are different files, and `s` differs from both. An id is also rejected when it reads as a number (`001`, `1.5`, `1e5`, `inf`), is a missing-value or true/false word in any case (`NA`, `N/A`, `NaN`, `null`, `None`, `true`, `false`), contains `__`, ends in `_`, or is `coassembly` or `multisample`. The reasons: [manual, Input Requirements](manual.md#input-requirements)
- **Checked later**: in co-assembly with `--quality_control false` each read file name must carry its role (R1, R2 or singleton); a name without one stops the `MEGAHIT` task, not the launch ([manual](manual.md#input-requirements))
- **Example**: `--input samplesheet.csv`

### `--output`
- **Type**: String (directory path)
- **Required**: Yes
- **Description**: Output directory where results will be saved
- **Example**: `--output ./results`

### `--publish_dir_mode`
- **Type**: String
- **Default**: `copy`
- **Options**: `copy`, `symlink`, `link`, `move`, `copyNoFollow`, `rellink`
- **Description**: Method used to save pipeline results to output directory.
  `link` makes hard links: no extra space, results survive deleting the work directory,
  and copying the results folder elsewhere copies full files. It needs the work directory
  and `--output` on the same filesystem; otherwise the first publish fails with an
  "Invalid cross-device link" error and the run stops (Nextflow does not fall back to
  copying), hence the `copy` default. `symlink` and `rellink` point into the work
  directory and break when it is deleted (`low_disk`, `nextflow clean`). Don't use `move`
  (later tasks still read the published outputs from the work directory). See the
  [manual](manual.md#66-output-directory-and-publishing-mode)
- **Example**: `--publish_dir_mode link`

---

## Pipeline Execution Parameters

In the paths below, `<sample>` is `coassembly` under `--assembly_mode coassembly`, and `coassembly/<group>` with `--coassembly_group_by`.

### `--quality_control`
- **Type**: Boolean
- **Default**: `true`
- **Description**: Enable quality control and host read filtering steps
- **Example**: `--quality_control true`

### `--nonpareil`
- **Type**: Boolean
- **Default**: `true`
- **Description**: Estimate each sample's sequencing coverage with Nonpareil 3.5.5 (k-mer mode, `-k 24 -X 10000 -n 1024`) on R1 of the clean reads (the input reads with `--quality_control false`): coverage (0-1), the sequence diversity index Nd and the read pairs needed for 95 % coverage. Outputs in `01_quality_control/nonpareil/<sample>/` and the summary's `samples_qc` and `nonpareil_curves`. Non-fatal: a sample whose run fails gets no values. What the values and the figure mean, and the cost (about 3 min and 5 CPU-minutes per 10 M read pairs): [manual, section 7.3](manual.md#73-quality-control-sequencing-coverage-and-taxonomy)
- **Example**: `--nonpareil false`

### `--assembly_mode`
- **Type**: String
- **Default**: `assembly`
- **Options**: `assembly`, `coassembly`, `none`
- **Description**: Genome assembly strategy
  - `assembly`: Per-sample assembly
  - `coassembly`: Pool all samples for single assembly (or one assembly per group, `--coassembly_group_by`)
  - `none`: Skip assembly
- **Example**: `--assembly_mode coassembly`

### `--coassembly_group_by`
- **Type**: String (a column name)
- **Default**: none (every sample in one co-assembly)
- **Description**: Co-assemble the samples in groups: one co-assembly per distinct value of this column of `--sample_metadata` (a `sample` column, or sample names in the first column; TSV, or CSV by its `.csv` extension).
- **Outputs**: The group's label is the value with every character outside `A-Z`, `a-z`, `0-9`, `.`, `_` and `-` replaced by `_` (`site 1` becomes `site_1`); its outputs go under `<stage>/coassembly/<label>/`, and `pipeline_info/coassembly_groups.tsv` lists each sample's group.
- **Launch checks**: Stops at launch: without `--assembly_mode coassembly` or `--sample_metadata`; when the table has no such column; when a samplesheet sample has no row or no value (all such samples are listed); when two values give the same label or labels that differ only in letter case (`SiteA` and `sitea`: one folder on a case-insensitive filesystem); when a label breaks the sample-name rules ([manual, section 4](manual.md#input-requirements)) or is a sample id.
- **Notes**: Rows for samples not in the samplesheet are ignored. Independent of `--summary_group_by`, which only groups the summary's figures (both may name the same column). How each group is assembled and binned, and why a group's samples belong in one run: [manual, section 5.6](manual.md#56-assembly)
- **Example**: `--assembly_mode coassembly --sample_metadata samples.tsv --coassembly_group_by site`

### `--taxonomic_profiler`
- **Type**: String
- **Default**: `sylph` (was `sourmash` before 2.0.0)
- **Options**: `kraken2`, `sourmash`, `sylph`, `motus`, a comma-separated list of them (`sylph,kraken2`), or `none`
- **Description**: Tool, or tools, for taxonomic profiling at read level. With a list, every listed profiler runs on the same clean reads and keeps its own files under `02_taxonomy/`, its own summary tables and its own report section; nothing is combined across profilers.
- **Primary profiler**: The first listed is the primary one: it keeps the names of a one-profiler run (`Reads_report_taxonomy.csv`, the summary's `taxonomy_*` tables and the `samples_qc` columns `n_species`, `shannon`, `classified_fraction`, `taxonomy_db`), and each further profiler gets `Reads_report_taxonomy_<profiler>.csv`, `taxonomy_<profiler>_*`, `watchlist_<profiler>` and the same four sample columns ending in `_<profiler>`. A list writes `pipeline_info/taxonomic_profilers.tsv` (profiler, database, primary).
- **Launch checks**: Each listed profiler needs its database; a name listed twice, an unknown name or `none` in a list stops the launch, as do two listed profilers with the same database label under `--create_phyloseq_rds` (their `<db>_phyloseq.RDS` would share a name).
- **Sylph and mOTUs**: `sylph` profiles the paired clean reads by containment ANI against a sylph genome database (`sylph profile -u`) and turns the genome hits into lineages with sylph-tax; like `kraken2`, it uses R1/R2 only (a singleton file would be a separate sylph sample). `motus` profiles them with mOTUs 4.1 on marker genes (R1/R2 only; database `--motus_db`, 5.6 GB): its classified fraction is a share of marker-gene inserts, not of reads, and a profile on few inserts is low-confidence ([section 7.3](manual.md#taxonomy-tables-02_taxonomytables)). The default `sylph` downloads its database (GTDB r232, 20 GB) unless `--custom_sylph_db` and `--custom_sylph_taxonomy` are set.
- **Comparability**: Results from different profilers (or databases) are not comparable, so keep `--taxonomic_profiler sourmash` to extend a series of runs made with the old default
- **Example**: `--taxonomic_profiler kraken2`, `--taxonomic_profiler sylph,kraken2`

### `--include_binning`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Enable metagenomic binning and refinement steps. Needs an assembly (`--assembly_mode assembly` or `coassembly`); rejected at launch with `--assembly_mode none`
- **Example**: `--include_binning true`

### `--binners`
- **Type**: String (comma-separated)
- **Default**: `semibin`
- **Options**: Any combination of `comebin`, `semibin`, `metabat2` (at least one required)
- **Description**: Binners to run with `--include_binning`; two or more enable Binette refinement. Full entry under [Binning Parameters](#--binners-1); which binners to choose, and what COMEBin costs: [manual, Binner Selection](manual.md#binner-selection)

### `--multisample_binning`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Multi-sample binning of per-sample assemblies: MetaBAT2 bins each assembly with one depth column per sample of its group (`--multisample_group_by`, or the whole run), from one extra bwa-mem3 alignment of each sample to the concatenation of its group's assemblies. SemiBin2, COMEBin, the MAG depth, featureCounts and BlobTools keep the sample's own alignment. Needs `--assembly_mode assembly`, `--include_binning`, `metabat2` in `--binners` and `--read_aligner bwamem3`; rejected at launch otherwise. A launch warning when a group has more than 20 samples. Nothing new is published apart from `pipeline_info/multisample_groups.tsv` with `--multisample_group_by`. How it works, what it gained in the benchmark and what it costs: [manual, section 5.7](manual.md#57-binning)
- **Example**: `--include_binning true --binners semibin,metabat2 --multisample_binning true`

### `--multisample_group_by`
- **Type**: String (a column name)
- **Default**: none (the whole run is one group)
- **Description**: Multi-sample binning within groups: each sample is aligned to the concatenation of its own group's assemblies only, one depth column per sample of the group. A column of `--sample_metadata`, with the rules of `--coassembly_group_by`: every samplesheet sample needs a row and a value; labels are the values with characters outside `A-Z`, `a-z`, `0-9`, `.`, `_` and `-` replaced by `_`; they follow the sample-name rules ([manual, Input Requirements](manual.md#input-requirements): a value such as `1`, `2021` or `NA` stops the launch) and may not clash with each other (also by letter case) or be a sample id. `pipeline_info/multisample_groups.tsv` lists each sample's group. Groups bound the concatenation each sample is aligned to. Needs `--multisample_binning`
- **Example**: `--include_binning true --binners semibin,metabat2 --multisample_binning true --sample_metadata samples.tsv --multisample_group_by site`

### `--dereplicate_mags`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Run-level dereplication of the refined MAGs and their abundance in every sample. galah 0.6.2 (skani 0.4.0) clusters the refined MAGs of every assembly of the run at `--dereplicate_ani` and keeps one representative per cluster, chosen by completeness − 5 × contamination (`--quality-formula completeness-5contamination`, from Binette's CheckM2 reports; the MAGs below `--bin_min_completeness` / above `--bin_max_contamination` are left out, as Binette leaves them out). CoverM 0.8.0 `genome` then gives each representative's abundance in every sample. Outputs in `04_binning/dereplicated/` (`mag_clusters.tsv`, `representatives/`, `abundance/`); the summary gains `mag_clusters` and `mag_cluster_abundance`. **The clusters cover this run's samples only.** Either assembly mode, with or without `--multisample_binning`; needs `--include_binning` and at least two `--binners` (rejected at launch otherwise). How it works and what it costs: [manual, section 5.7](manual.md#57-binning)
- **Example**: `--include_binning true --binners semibin,metabat2 --dereplicate_mags true`

### `--dereplicate_ani`
- **Type**: Number (80-100)
- **Default**: `95`
- **Description**: Average nucleotide identity (%) at which `--dereplicate_mags` clusters MAGs: 95 for species, 99 for strains (galah `--ani`; below 90 its 90 % pre-clustering is lowered to the same value). In the [multi-sample binning benchmark](benchmarks/multisample_binning_2026.md), 99 split one species of four samples' MAGs into two clusters
- **Example**: `--dereplicate_ani 99`

### `--gunc_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Check each assembly's refined MAGs (Binette's, or the single binner's bins) for chimerism with GUNC 1.1.1 (DIAMOND 2.1.24, Prodigal 2.6.3) against `--gunc_db`. Needs `--include_binning` (rejected at launch otherwise); an assembly without refined bins is skipped with a warning. GUNC's maxCSS-level table goes to `04_binning/<per_sample/<sample> | coassembly[/<group>]>/quality/gunc/<assembly>_gunc_maxCSS_level.tsv`, and the summary's `mags` table gains `gunc_pass`, `clade_separation_score`, `contamination_portion` and `reference_representation_score`. A GUNC fail flags the MAG and does not change its MIMAG `quality_tier`. What the scores mean: [manual, section 7.5](manual.md#75-mags); cost (8 CPUs and 16 GB requested; 15-35 min and ~9 GB per assembly measured): manual, section 5.7
- **Example**: `--include_binning true --gunc_prediction true --custom_gunc_db /shared/databases/gunc/gunc_db_progenomes2.1.dmnd`

### `--args_oap_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Run [ARGs-OAP](https://github.com/xinehc/args_oap) 4.0.0 at read level: stage one (16S and cell-number estimates, ARG-like reads) and stage two (SARG search, normalised by type, subtype and gene: copies per cell, per 16S copy, ppm). Results in `05_arg_prediction/read_level/args_oap/` and `args_oap_summary/`; what they hold: [manual, section 7.4](manual.md#74-read-level-arg-outputs); cost: manual, section 5.4
- **Example**: `--args_oap_prediction true`
- **Note**: Independent of `--rgi_prediction` and `--kmarvel_prediction`; the three read-level ARG tools each have their own switch

#### `--read_arg_prediction`
- **Deprecated** alias of `--args_oap_prediction`. It used to run KARGA, KARGVA and ARGs-OAP together; KARGA and KARGVA were removed, so `true` now runs ARGs-OAP only, with a warning at launch

### `--rgi_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Find antimicrobial resistance genes in the clean reads with RGI 6.0.8 (`rgi bwt`) against CARD, and predict the pathogen each may come from (`rgi kmer_query`, needs WildCARD). Needs no assembly; for contigs use `--rgi_contig_prediction`. Results in `05_arg_prediction/read_level/rgi/<sample>/`, `rgi_kmer/<sample>/` and `rgi_summary/`
- **Example**: `--rgi_prediction true`
- **Note**: See [`docs/RGI_WILDCARD_USAGE.md`](RGI_WILDCARD_USAGE.md) for manual database preparation

### `--kmarvel_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Enable read-level ARG detection with [K-MARVEL](https://bitbucket.org/amr-avengers/k-marvel): CARD protein ARGs are assembled from each sample's host-removed reads (R1, R2 and singletons pooled), chimeric assemblies are removed, variant models are kept only with a CARD resistance SNP, and every ARG is confirmed with blastp. Needs no assembly. Results in `05_arg_prediction/read_level/kmarvel/` and `kmarvel_summary/`
- **Example**: `--kmarvel_prediction true`
- **Note**: Runs from the pipeline-built image `ghcr.io/gene2dis/bugbuster-kmarvel` (no bioconda package). Independent of `--args_oap_prediction` and `--rgi_prediction`

### `--contig_tax_and_arg`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Enable contig-level taxonomy and ARG prediction. Needs an assembly (`--assembly_mode assembly` or `coassembly`); rejected at launch with `--assembly_mode none`. Metabuli 1.2.0 classifies every contig against `--metabuli_db` (score cutoffs `--metabuli_min_score` / `--metabuli_min_sp_score`); BlobTools turns its calls and the read coverage into the contig tables and the phylum blob plot; DeepARG predicts ARGs on the proteins of the shared Pyrodigal gene calling (`07_functional_annotation/gene_calling/`, the gene set `--contig_level_functional` uses too). The combined table is `05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv` ([its columns](manual.md#76-contig-taxonomy-and-arg-table)); how it works and what it costs: [manual, section 5.8](manual.md#58-contig-taxonomy-args-mobile-elements-metal-and-biocide-genes). The BLAST options of 1.1 (`--blast_db`, `--custom_blast_db`, `--taxdump_files`, `--custom_taxdump_files`) no longer exist
- **Example**: `--contig_tax_and_arg true --custom_metabuli_db /shared/databases/metabuli/refseq_standard`

### `--genomad_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Classify each assembly's contigs as chromosome, plasmid or virus and find proviruses with geNomad 1.13.0 against `--genomad_db` (1.9, a 0.84 GB download). Needs an assembly (`--assembly_mode assembly` or `coassembly`; rejected at launch otherwise). Results in `06_contig_taxonomy/genomad/<sample>/` (`genomad/coassembly/<group>/` with `--coassembly_group_by`). With `--contig_tax_and_arg` too, `Contig_tax_and_arg_prediction.tsv` gains the geNomad columns ([manual, section 7.6](manual.md#76-contig-taxonomy-and-arg-table)) and `00_summary/tables/arg_contig_mobile.tsv` counts ARG genes per class on plasmid and virus contigs and in proviruses. Cost: [manual, section 5.8](manual.md#58-contig-taxonomy-args-mobile-elements-metal-and-biocide-genes) (~18 GB and 1.1-5.5 CPU-hours per assembly)
- **Example**: `--genomad_prediction true --custom_genomad_db /shared/databases/genomad_db`

### `--checkv_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Estimate the quality of geNomad's virus calls with CheckV 1.1.1 (`end_to_end`; DIAMOND 2.1.8, HMMER 3.4) against `--checkv_db`: completeness, host contamination and a quality tier for each assembly's virus contigs and geNomad's provirus regions. Needs `--genomad_prediction` (rejected at launch otherwise). Results in `06_contig_taxonomy/checkv/<sample>/<sample>_checkv/` (co-assembly: `checkv/coassembly/coassembly_checkv/`, or `checkv/coassembly/<group>/<group>_checkv/` with `--coassembly_group_by`); an assembly without virus calls gets a header-only `quality_summary.tsv`. With `--contig_tax_and_arg` too, the contig table gains the `checkv_*` columns and `arg_contig_mobile.tsv` counts ARG genes on virus contigs and in proviruses by tier. CheckV only reads its database. The tiers and the cost (8 CPUs and 8 GB requested): [manual, section 5.8](manual.md#58-contig-taxonomy-args-mobile-elements-metal-and-biocide-genes)
- **Example**: `--genomad_prediction true --checkv_prediction true --custom_checkv_db /shared/databases/checkv/checkv-db-v1.5`

### `--rgi_contig_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Predict ARGs on the genes of each assembly's contigs with RGI 6.0.8 (`rgi main --input_type protein`) against CARD: the Pyrodigal proteins of the shared gene calling (`07_functional_annotation/gene_calling/`), with BLAST as the aligner, Perfect and Strict hits only (no Loose hits, no `--include_nudge`). BLAST and not DIAMOND, because DIAMOND's sequence masking scores some exact matches below the model's cutoff and misses them. Needs an assembly (rejected at launch otherwise).
- **Outputs**: Results in `05_arg_prediction/contig_level/rgi/<sample>/<sample>.rgi_main.txt` (RGI's table; `ORF_ID` starts with the Pyrodigal gene id). With `--contig_tax_and_arg` too, its hits join `Contig_tax_and_arg_prediction.tsv` (the `rgi_*` columns, one row per gene, shared with DeepARG and AMRFinderPlus when they call the same gene) and the summary gains `arg_contig_rgi` and the RGI values of `arg_contig_method_overlap`.
- **Reading the hits**: Many genes only RGI reports are Strict hits at low identity (distant homologs): read `rgi_identity` before naming them. Its hits do not select contigs for `--isescan_prediction`, which still needs DeepARG or AMRFinderPlus.
- **Database**: The CARD database of `--rgi_card_version` or `--custom_rgi_card_db`, shared with `--rgi_prediction`; WildCARD is not used by this stage, so without `--rgi_prediction` the pipeline loads CARD alone (stored under `<databases_dir>/rgi/<version>/`) and `--custom_rgi_wildcard` is ignored.
- **Cost**: About 0.016 CPU-hours per Mbp of assembly and under 2 GB.
- **Example**: `--contig_tax_and_arg true --rgi_contig_prediction true --custom_rgi_card_db /shared/databases/rgi/card_db`

### `--amrfinderplus_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Predict ARGs on each assembly's contigs with AMRFinderPlus 4.2.7 against `--amrfinderplus_db`, in combined mode: the contigs together with their Pyrodigal proteins and GFF (`-n -p -g`, the shared gene calling of `07_functional_annotation/gene_calling/`), so allele names and exact matches found in the nucleotide sequence are kept (protein mode alone reports the gene family wherever Pyrodigal's start codon differs from the reference's). `--plus` adds the stress-response and virulence genes to its own table; no `--organism` (a metagenome). Needs an assembly (rejected at launch otherwise).
- **Outputs**: Results in `05_arg_prediction/contig_level/amrfinderplus/<sample>/`: `<sample>.amrfinderplus.tsv` and its argNorm CARD mapping `<sample>.amrfinderplus.argnorm.tsv`. With `--contig_tax_and_arg` too, its AMR rows join `Contig_tax_and_arg_prediction.tsv` (the `amrfinderplus_*` columns, one row per ARG gene of either tool, [manual, section 7.6](manual.md#76-contig-taxonomy-and-arg-table)) and `00_summary/` gains `arg_contig_amrfinderplus` and `arg_contig_method_overlap`.
- **Notes**: AMRFinderPlus also runs inside Bakta on the MAGs (`--mag_level_functional`); this flag is the contig run.
- **Cost**: [manual, section 5.8](manual.md#58-contig-taxonomy-args-mobile-elements-metal-and-biocide-genes) (8 CPUs, about 5 GB and 9 minutes on a 166 Mbp co-assembly)
- **Example**: `--amrfinderplus_prediction true --custom_amrfinderplus_db /shared/databases/amrfinder/data/2026-10-29.1`

### `--metal_biocide_contigs`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Report the metal and biocide resistance genes on each assembly's contigs, as two classes, from two sources joined by Pyrodigal gene: AMRFinderPlus's stress genes of subtype METAL or BIOCIDE (the flag turns AMRFinderPlus on, as `--amrfinderplus_prediction` does, and the launch log says so) and the best DIAMOND 2.1.13 `blastp --very-sensitive` hit of each gene among the metal / biocide proteins of PanRes (`--panres_db`), kept at `--metal_biocide_min_identity` and `--metal_biocide_min_coverage`.
- **Needs**: An assembly (rejected at launch otherwise); not `--contig_tax_and_arg`.
- **Outputs**: Results in `05_arg_prediction/contig_level/metal_biocide/<sample>/` (`<sample>.panres.blastp.tsv`, `<sample>.metal_biocide_genes.tsv`, `<sample>.metal_biocide_identity_bands.tsv`) and `05_arg_prediction/contig_level/summary/Contig_metal_biocide_genes.tsv`, which adds the bin, geNomad's call, the integron, the nearest IS element and the ARG genes of the contig, each from the tool that ran.
- **With `--isescan_prediction`**: ISEScan also reads the contigs of these genes (`06_contig_taxonomy/isescan/<sample>/<sample>.isescan_contigs.tsv` says why each contig was chosen). ISEScan's E-values depend on the size of its input, so an IS element close to the cutoff can then change on an ARG-bearing contig as well.
- **Summary**: These genes are in no ARG table, tier or count. The summary gains `metal_biocide_contig`, `metal_biocide_cooccurrence` and `metal_biocide_contig_identity`.
- **Example**: `--metal_biocide_contigs true --integronfinder_prediction true --custom_panres_db /shared/databases/panres/3.0.0`

### `--metal_biocide_mags`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Report the metal and biocide resistance genes of each refined bin (MAG). It runs no search: it takes the genes of `--metal_biocide_contigs` whose contig is in a bin (Binette's refined bins with two or more binners, the binner's own bins with one). Needs `--include_binning` and `--metal_biocide_contigs` (rejected at launch otherwise). Results in `05_arg_prediction/bin_level/metal_biocide/`: `Mag_metal_biocide_genes.tsv`, one row per bin and gene with the columns of the contig table, and `Mag_metal_biocide_counts.tsv`, the genes per bin and class (a gene of both classes counts in each). The summary gains the table `metal_biocide_mags`, with each MAG's quality tier, GTDB-Tk classification and, with `--dereplicate_mags`, its cluster, and the `mags` columns `n_metal_genes` and `n_biocide_genes`. A gene on a contig that is in no bin stays in the contig table only.
- **Example**: `--include_binning true --metal_biocide_contigs true --metal_biocide_mags true`

### `--metal_biocide_reads`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Quantify the metal and biocide resistance genes in each sample's clean reads, as two classes: ARGs-OAP 4.0.0 (stage one and two, its defaults) with the metal / biocide proteins of PanRes (`--panres_db`) as a custom database, in copies per cell and per 16S copy. Needs no assembly and no other option.
- **Cell estimates**: With `--args_oap_prediction` each sample takes the read, 16S and cell estimates of the SARG run and stage one only extracts the candidate reads (`--skip`); without it stage one makes the estimates itself (same values; about 5 min instead of 2 min for a sample of 3.8 M read pairs).
- **Outputs**: Results in `05_arg_prediction/read_level/metal_biocide/<sample>_metal_biocide_args_oap/` and `05_arg_prediction/read_level/metal_biocide_summary/` (`metal_biocide_read_genes.tsv`, one row per sample and PanRes protein with reads; `metal_biocide_read_cells.tsv`, the estimates and the outcome per sample).
- **Reading the values**: A read is assigned among the metal / biocide proteins only, so a read of a related gene outside that set can be counted (measured against the whole of PanRes on three samples: at most 0.6 % of the metal and 2.8 % of the biocide copies per cell belong to proteins PanRes types as antimicrobial only, and up to 3 % and 10 % to PanRes entries with another gene name and no resistance type). A gene of class `metal+biocide` counts in both class totals.
- **Summary**: These genes are in no ARG table, tier or count. The summary gains `metal_biocide_read_long` and five `samples_qc` columns: four class totals (`metal_copies_per_cell`, `biocide_copies_per_cell`, `metal_copies_per_16S`, `biocide_copies_per_16S`) and `metal_biocide_read_status` (`ok`, `no_hit` or `not_normalised`; blank where the stage did not run), which tells why a total is blank.
- **Example**: `--metal_biocide_reads true --custom_panres_db /shared/databases/panres/3.0.0`

### `--metal_biocide_min_identity`
- **Type**: Number
- **Default**: `90`
- **Description**: Lowest % identity of a gene's best PanRes hit for `--metal_biocide_contigs` (0-100). AMRFinderPlus's stress genes keep AMRFinderPlus's own cutoffs. The identity-band table counts every hit at the coverage cutoff in fixed bands (50-70, 70-90, >= 90 %) whatever this cutoff, and records the cutoff in its `min_identity` column: with a value other than 90 a band holds reported and unreported genes. Hits below it stay in `<sample>.panres.blastp.tsv`.
- **Example**: `--metal_biocide_min_identity 80`

### `--metal_biocide_min_coverage`
- **Type**: Number
- **Default**: `80`
- **Description**: Lowest % of the PanRes protein that the best hit's alignment must cover for `--metal_biocide_contigs` (0-100); it also applies to the identity-band counts.
- **Example**: `--metal_biocide_min_coverage 90`

### `--integronfinder_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Find integrons on each assembly's contigs with IntegronFinder 2.0.5 (nf-core `integronfinder`, default mode; it ships its models, so no database). Needs an assembly (rejected at launch otherwise).
- **Outputs**: Results in `06_contig_taxonomy/integronfinder/<sample>/Results_Integron_Finder_<sample>_filtered_contigs/` (`.integrons`, `.summary`, `integron_finder.out`), and `00_summary/tables/contig_integrons.tsv` counts complete integrons, In0 (an integrase without cassettes) and CALIN (attC clusters without an integrase) per assembly. With `--contig_tax_and_arg` too, the contig table's ARG genes inside an integron get `integron_id` and `integron_type`, and `arg_contig_mobile.tsv` counts them (`arg_genes_in_integron`).
- **Cost**: IntegronFinder uses one CPU whatever it is given: about 0.2 s per contig, so about 1.5 h for a 28,000-contig co-assembly ([manual, section 5.8](manual.md#58-contig-taxonomy-args-mobile-elements-metal-and-biocide-genes)).
- **Notes**: Its more sensitive `--local-max` search is not used (it found only weak CALINs that change with the assembly); to add it, put `process { withName: 'NFCORE_INTEGRONFINDER' { ext.args = '--local-max' } }` in a `-c` file
- **Example**: `--integronfinder_prediction true`

### `--isescan_prediction`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Find insertion sequence (IS) elements with ISEScan 1.7.3 (nf-core `isescan`; it ships its models, so no database) on the contigs of each assembly that carry an ARG gene: a DeepARG hit or an AMRFinderPlus AMR row (`ARG_CONTIG_SUBSET`); with `--metal_biocide_contigs`, also on those with a metal / biocide resistance gene (`ISESCAN_CONTIG_SUBSET`).
- **Needs**: A gene tool on the contigs, `--contig_tax_and_arg` or `--arg_bin_clustering` (DeepARG), `--amrfinderplus_prediction` or `--metal_biocide_contigs`, and an assembly (rejected at launch otherwise); an assembly without such a contig is skipped.
- **Cost**: On whole assemblies ISEScan costs about 26 h per Gbp at 8 CPUs; the ARG-bearing contigs were 7-8 % of the bases on the test assemblies (15-32 min).
- **Outputs**: Results in `06_contig_taxonomy/isescan/<sample>/` (`<sample>.isescan.tsv`, `.sum`, `.gff`, the IS and ORF sequences; empty files when no element is found), and `00_summary/tables/arg_contig_is_elements.tsv` counts the elements on those contigs per family, complete and partial. With `--contig_tax_and_arg` too, every ARG gene on a contig with an element gets `is_nearest_family`, `is_nearest_type` and `is_distance_bp` (0 = overlapping) in the contig table, and `arg_contig_mobile.tsv` counts the ARG genes within 5 kb of one (`arg_genes_near_is`).
- **Notes**: The set of contigs, and so the near-cutoff calls, depend on which gene tools ran ([manual, section 5.8](manual.md#58-contig-taxonomy-args-mobile-elements-metal-and-biocide-genes))
- **Example**: `--contig_tax_and_arg true --amrfinderplus_prediction true --isescan_prediction true`

### `--contig_level_functional`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Enable the contig-level functional annotation branch: the shared Pyrodigal gene calling, eggNOG-mapper v3 annotation of the predicted proteins, run_dbcan v5 CAZy annotation (`--functional_cazy`, on by default), featureCounts per-gene read counts (`--featurecounts_multimap`), MicrobeCensus average genome size (`--microbecensus`, on by default) and study-level TPM and CPGE (reads per kb per genome equivalent) tables per ontology (KO, COG, EC, Pfam, CAZy, with dbCAN's CAZy calls as a separate backend). Outputs under `07_functional_annotation/` ([manual, section 7.7](manual.md#77-functional-annotation-tables)). Downloads eggNOG 7 (~46 GB) and dbCAN (~7.4 GB) on first use. Needs an assembly (`--assembly_mode assembly` or `coassembly`; rejected at launch otherwise). Runs on every container engine (image note in [manual, section 5.9](manual.md#59-contig-and-mag-functional-annotation)). The eggNOG-mapper search requests 96 GB (up to ~80 GB used): see [Functional annotation branches](manual.md#functional-annotation-branches)
- **Example**: `--contig_level_functional true`

### `--mag_level_functional`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Enable MAG-level functional annotation: Bakta annotates every refined bin, one task per bin, publishing GFF3, GBFF, FAA, FNA, TSV and a summary per bin to `07_functional_annotation/mags/<sample>/` (files named `<sample>_<bin>.*`). Requires `--include_binning` **and at least two `--binners`** — Binette refinement and its completeness/contamination quality filter only run with ≥2 binners, and only quality-filtered bins are annotated (both requirements are validated at launch). Downloads the Bakta database on first use (`--bakta_db`: full 31.9 GB or light 1.3 GB download). Bins are expected to be bacterial; the pipeline does not detect or exclude archaeal/eukaryotic/viral bins — check the GTDB-Tk bin taxonomy report before interpreting annotations of non-bacterial bins. Independent of `--contig_level_functional`, and runs on any container engine (docker included)
- **Example**: `--mag_level_functional true --include_binning --binners semibin,metabat2`

### `--read_level_functional`
- **Type**: String
- **Default**: `none`
- **Options**: `woltka`, `superfocus`, `humann`, `none`
- **Description**: Read-level functional profiling of the host-removed reads, one backend per run (validated at launch): `woltka` (Bowtie2 against the Web of Life release 2 genomes, then Woltka: KO, EC, COG category, Pfam and MetaCyc read counts, with CPGE, reads per kb per genome equivalent), `superfocus` (SUPER-FOCUS 1.8 against DB_90 with DIAMOND or MMseqs2, `--superfocus_aligner`: SEED subsystem levels 1-3 read counts, no CPGE) or `humann` (HUMAnN 4.0.0a2, an alpha release, with a MetaPhlAn 4.1.2 prescreen: MetaCyc pathways, KO and EC in RPK, with CPGE; its KO tables are sparse). Needs no assembly (works with `--assembly_mode none`); runs on any container engine.
- **Outputs**: Per-sample tables in `07_functional_annotation/reads/<backend>/<sample>/`, study-level `read_*` tables in `07_functional_annotation/summary/`, reported **separately** from the assembly-based tables, never merged.
- **Databases and memory**: Downloads WoLr2 (~94 GB), DB_90 for the selected aligner (~0.74 GB DIAMOND / ~0.9 GB MMseqs2) or the HUMAnN databases (~71 GB, or ~33 GB with `--humann_db v4_alpha-ec_filtered`) unless the matching `--custom_*` is given; the Woltka alignment needs **≥ 68 GB RAM**.
- **Details**: How each backend counts reads, and its caveats: [manual, section 5.5](manual.md#55-read-level-functional-profiling); its tables: [manual, section 7.7](manual.md#77-functional-annotation-tables)
- **Note**: Independent of `--contig_level_functional` and `--mag_level_functional` — all three can be enabled in the same launch. MicrobeCensus then runs once per sample and feeds the CPGE of both the contig and the read tables, and the read tables stay in their own `read_*` files.
- **Example**: `--read_level_functional woltka --custom_woltka_db /shared/databases/wol2`; `--read_level_functional superfocus --custom_superfocus_db /shared/databases/superfocus`; `--read_level_functional humann --custom_humann_db /shared/databases/humann`

### `--arg_bin_clustering`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Enable bin-level ARGs and their clustering for horizontal gene transfer inference. Requires `--include_binning`. The ARGs are DEEPARG_CONTIGS' hits on the whole assembly (shared Pyrodigal proteins) split by refined bin (`BIN_ARG_SPLIT`), not a DeepARG run per bin: DeepARG min-max scales its features over its input file, so per-bin runs gave probabilities that depended on the bin. Per-bin hits and proteins in `05_arg_prediction/bin_level/{deeparg,proteins}/<sample>/`, the ARG proteins per bin (the clustering input, headers `<gene>_from_<sample>_<bin>_gene_<ARG>_ARG_class_<class>`) in `bin_level/arg_fasta/<sample>/`, MMseqs2 clusters in `bin_level/clustering/`
- **Example**: `--include_binning true --arg_bin_clustering true`

### `--min_read_sample`
- **Type**: Integer
- **Default**: `0`
- **Minimum**: `0`
- **Description**: Minimum number of reads per sample after fastp filtering, counted as single reads: R1 + R2 of the paired files (fastp's `after_filtering` total), so twice the read pairs; singleton reads do not count. Samples below it are dropped with a warning before decontamination; `Reads_report.csv` marks them in a `Status` column with blank clean reads, and the summary lists them under Attention. `0` disables the filter. Only with `--quality_control true` (the default): the filter is part of the QC step, and with `false` a launch warning says it has no effect. Not the unit of the summary's `--summary_min_clean_pairs`, which counts read pairs after decontamination.
- **Example**: `--min_read_sample 20000000` (keeps samples with at least 10 M read pairs after fastp)

---

## Database Selection Parameters

### `--phiX_index`
- **Type**: String
- **Default**: `phiX174`
- **Options**: `phiX174` (the only built-in entry; a `-c` file can add one to the phix_ref_db registry; use `--custom_phiX_fasta` for another genome). Checked against the registry at launch
- **Description**: PhiX genome selection for automatic download (genome FASTA; the pipeline builds the decontamination index for `--read_aligner`)
- **Size**: 5.4 kB
- **Example**: `--phiX_index phiX174`

### `--host_db`
- **Type**: String
- **Default**: `human`
- **Options**: `human` (T2T-CHM13v2.0, the only built-in entry; a `-c` file can add one to the host_ref_db registry; other hosts are passed with `--custom_host_fasta`). Checked against the registry at launch
- **Description**: Host genome for read filtering (genome FASTA; the pipeline builds the decontamination index for `--read_aligner`)
- **Size**: 940 MB (T2T-CHM13v2.0)
- **Example**: `--host_db human`

### `--kraken2_db`
- **Type**: String
- **Default**: `standard-8`
- **Options**: `standard-8`, `gtdb_220`
- **Description**: Kraken2 database selection
- **Size**: `standard-8` 6.0 GB to download, 7.5 GB on disk; `gtdb_220` **415 GB to download**, 497 GB on disk. The download may take up to 48 h before the task is stopped and tried again from the start: for `gtdb_220`, download it once yourself and pass it with `--custom_kraken_db`, or keep `--databases_dir` between runs
- **Memory**: `KRAKEN2` requests 72 GB, or about 1.1 × the size of the database's `hash.k2d` + 2 GB when that is more, capped by `--max_memory` (default 128 GB): `gtdb_220` needs a node with several hundred GB of RAM ([KRAKEN2 is killed ...](troubleshooting.md#kraken2-is-killed-exit-137-or-runs-for-hours-with-a-large-kraken2-database))
- **Example**: `--kraken2_db standard-8`

### `--sourmash_db`
- **Type**: String
- **Default**: `gtdb_220_k31`
- **Options**: `gtdb_220_k31`
- **Description**: Sourmash database selection
- **Size**: 3.0 GB
- **Example**: `--sourmash_db gtdb_220_k31`

### `--sylph_db`
- **Type**: String
- **Default**: `gtdb_r232`
- **Options**: `gtdb_r232` (two-stage `.syl2db`, 20 GB), `gtdb_r226` (`.syldb`, 18.4 GB), `gtdb_r220` (`.syldb`, 14.1 GB)
- **Description**: Sylph database selection: GTDB representative genomes (c200 builds), downloaded together with the sylph-tax taxonomy metadata of the same release (~5-13 MB) into `<databases_dir>/sylph/<key>/sylph_db/`
- **Example**: `--sylph_db gtdb_r226`

### `--motus_db`
- **Type**: String
- **Default**: `v4.1`
- **Options**: `v4.1` (mOTUs database release 4.1; a key that reads as a number would fail the launch check)
- **Description**: mOTUs marker gene database, used when `--taxonomic_profiler` lists `motus`: `db_mOTU.tar.gz` of Zenodo record 20322482 (size and md5 checked), extracted into `<databases_dir>/motus/<key>/motus_db/db_mOTU/`. 124,295 mOTUs with GTDB R226 lineages; CC BY 4.0
- **Size**: 5.6 GB download, 9.1 GB stored
- **Example**: `--motus_db v4.1`

### `--kmarvel_db`
- **Type**: String
- **Default**: `card_v4.0.1`
- **Options**: `card_v4.0.1`
- **Description**: CARD release for K-MARVEL: the CARD 4.0.1 data tarball (md5-verified), from which the protein homolog, overexpression and variant model FASTAs are concatenated into `CARD_protein_all.fasta`, with `aro_index.tsv` (as `metadata.tsv`) and `snps.txt`. CARD is free for academic use; commercial use needs a CARD licence. Also prepared without `--kmarvel_prediction` when the results summary is on and `--args_oap_prediction`, `--contig_tax_and_arg` or `--arg_bin_clustering` runs: the summary takes the CARD gene families and tiers from it
- **Size**: 4.6 MB download, 4.1 MB stored
- **Example**: `--kmarvel_db card_v4.0.1`

### `--metabuli_db`
- **Type**: String
- **Default**: `refseq_standard`
- **Options**: `refseq_standard`, `gtdb232`
- **Description**: Metabuli database for contig taxonomy (`--contig_tax_and_arg`). `refseq_standard`: the Kraken2 PlusPF genome set (RefSeq archaea, bacteria, viruses, plasmids, protozoa, fungi and human) with NCBI taxonomy, built 2026-04-03. `gtdb232`: GTDB R232 species representatives with human and RefSeq viruses, GTDB names; not benchmarked in the pipeline. Each database ships the taxdump it was built with, which BlobTools reads
- **Size**: `refseq_standard` 80 GB download, 110 GB unpacked (streamed: no extra disk for the tarball); `gtdb232` 634 / 744 GB
- **Example**: `--metabuli_db refseq_standard`

### `--genomad_db`
- **Type**: String
- **Default**: `v1.9`
- **Options**: `v1.9`
- **Description**: geNomad database release for `--genomad_prediction`: the pinned Zenodo file (record 14886553), md5- and version-checked (geNomad's own `download-database` always takes the latest release)
- **Size**: 0.84 GB download, 2.2 GB unpacked
- **Example**: `--genomad_db v1.9`

### `--checkv_db`
- **Type**: String
- **Default**: `v1.5`
- **Options**: `v1.5`
- **Description**: CheckV database release for `--checkv_prediction`: the pinned NERSC file (`checkv-db-v1.5.tar.gz`; CheckV's own `download_database` takes whatever release is current). CheckV publishes no checksum: the download's size, the release in its `README.txt` and the files CheckV checks are verified, and the DIAMOND index is built with the image's DIAMOND, as `download_database` does
- **Size**: 1.68 GB download, 6.4 GB unpacked with its DIAMOND index
- **Example**: `--checkv_db v1.5`

### `--amrfinderplus_db`
- **Type**: String
- **Default**: `2026-10-29.1`
- **Options**: `2026-10-29.1`, `2025-12-03.1`
- **Description**: AMRFinderPlus database version for `--amrfinderplus_prediction` and `--metal_biocide_contigs`: NCBI's folder of that version (`database/4.2/<version>/`), downloaded file by file and indexed with the image's `amrfinder_index`; `amrfinder_update` would fetch whatever version is current. NCBI publishes no checksum: each file's size is checked against the registry's, the version in `version.txt` is checked and the database must load in `amrfinder` as that version. AMRFinderPlus 4.2.7 reads database format 4.2
- **Size**: about 127 MB download, 245 MB indexed
- **Example**: `--amrfinderplus_db 2026-10-29.1`

### `--panres_db`
- **Type**: String
- **Default**: `v3.0.0`
- **Options**: `v3.0.0`
- **Description**: PanRes release for `--metal_biocide_contigs` and `--metal_biocide_reads`: the sequence and annotation files of its Zenodo record (10.5281/zenodo.24012302: `panres_proteins.faa`, `panres_genes.fa`, `PanGenes.tsv`, `PanProteins.tsv`, `version.txt`), each checked against its md5, stored under `<databases_dir>/panres/v3.0.0/`. Each run takes from them the retained genes PanRes labels as metal or biocide resistance genes (748 proteins in 3.0.0; a release with another number stops the run). Licence: CC BY-NC 4.0.
- **Size**: 19 MB download
- **Example**: `--panres_db v3.0.0`

### `--checkm2_db`
- **Type**: String
- **Default**: `v3`
- **Options**: `v3`
- **Description**: CheckM2 database version
- **Size**: 2.9 GB
- **Example**: `--checkm2_db v3`

### `--gunc_db`
- **Type**: String
- **Default**: `progenomes_2.1`
- **Options**: `progenomes_2.1`, `gtdb_214`
- **Description**: GUNC reference for `--gunc_prediction`: the DIAMOND database GUNC 1.1.1's `download_db` fetches (Zenodo records 19631736 and 19632326), checked against both md5s it records. `gtdb_214` is the GTDB-based reference (GTDB release 214); both are older than the GTDB r232 that GTDB-Tk classifies against
- **Size**: `progenomes_2.1` 7.2 GB download, 13.5 GB unpacked; `gtdb_214` 37.9 GB download
- **Example**: `--gunc_db progenomes_2.1`

### `--gtdbtk_db`
- **Type**: String
- **Default**: `release_232`
- **Options**: `release_232`
- **Description**: GTDB-TK database release version. The pinned GTDB-Tk 2.8.0 accepts only GTDB R232 data (older R220/R226 packages require GTDB-Tk ≤ 2.6.1 and no longer work)
- **Size**: ~61 GB download, ~94 GB unpacked
- **Example**: `--gtdbtk_db release_232`

### `--eggnog_db`
- **Type**: String
- **Default**: `emapper-3.0`
- **Options**: `emapper-3.0`
- **Description**: eggNOG 7 data selection for eggNOG-mapper v3 (contig-level functional annotation). The whole emapper 3.0.x series reuses this data directory
- **Size**: 46 GB (uncompressed)
- **Example**: `--eggnog_db emapper-3.0`

### `--dbcan_db`
- **Type**: String
- **Default**: `db_v5-2-9_5-5-2026`
- **Options**: `db_v5-2-9_5-5-2026`
- **Description**: dbCAN database release selection for run_dbcan v5 CAZy annotation (`--contig_level_functional` branch with `--functional_cazy`, the default). Downloads the four protein-mode CAZyme files (`CAZy.dmnd`, `dbCAN.hmm`, `dbCAN-sub.hmm`, `fam-substrate-mapping.tsv`) from the pinned dbCAN S3 release
- **Size**: 7.4 GB (uncompressed)
- **Example**: `--dbcan_db db_v5-2-9_5-5-2026`

### `--bakta_db`
- **Type**: String
- **Default**: `v6.0-full`
- **Options**: `v6.0-full`, `v6.0-light`
- **Description**: Bakta database flavor for MAG-level functional annotation (`--mag_level_functional`). Both are the pinned Zenodo v6.0 release (schema 6, required by Bakta 1.12.x). The light database has reduced annotation sources and **changes annotation results**: selecting it is always an explicit user choice and is recorded in provenance (the `bakta_db` entry in `pipeline_info/software_versions.yml`); no profile (including `low_disk`) ever switches it automatically
- **Size**: full 31.9 GB download / light 1.3 GB download
- **Example**: `--bakta_db v6.0-light`

### `--cog_db`
- **Type**: String
- **Default**: `cog-24`
- **Options**: `cog-24`
- **Description**: NCBI COG definitions table for the contig functional branch (`--contig_level_functional`) and the Woltka read backend (`--read_level_functional woltka`, which maps the COG ids of WoLr2's KO → COG map the same way, so `cog` means COG functional categories in both branches). eggNOG-mapper v3 / eggNOG 7 reports most genes' `COG_category` as a COG ortholog id (e.g. `COG1629`) rather than a functional category; the pipeline maps each id to its COG functional-category letters with this table (a COG with several categories contributes to each). Downloaded from `https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/cog-24.def.tab` and verified against the release's `checksums.md5`; it covers every COG id of the eggNOG 7 database
- **Size**: ~410 KB
- **Example**: `--cog_db cog-24`

### `--woltka_db`
- **Type**: String
- **Default**: `wolr2`
- **Options**: `wolr2`
- **Description**: Web of Life release for the Woltka read-level backend (`--read_level_functional woltka`). Downloads, from the official public host (`https://ftp.microbio.me/pub/wol2`), only the files the backend reads, in the FTP layout: the Bowtie2 index (`databases/bowtie2/WoLr2.*.bt2l`, 93.6 GB), ORF coordinates and lengths (`proteins/`), and the KEGG / MetaCyc / Pfam function maps (`function/`). The published md5 checksums are verified; the pipeline bundles none of this data
- **Size**: ~94 GB
- **Example**: `--woltka_db wolr2`

### `--superfocus_db`
- **Type**: String
- **Default**: `db90`
- **Options**: `db90`
- **Description**: SUPER-FOCUS database for the SUPER-FOCUS read-level backend (`--read_level_functional superfocus`). Downloads the prebuilt DB_90 archive for the selected `--superfocus_aligner` only from figshare (open.flinders.edu.au, CC0): DIAMOND format 3 `90_clusters.db.dmnd` (zip ~0.74 GB, ~1.9 GB unpacked) or MMseqs2 `mmseqs_90.zip` (~0.9 GB, ~2.5 GB unpacked), plus `database_PKs.txt` (SEED subsystem levels per subsystem) from the SUPER-FOCUS v1.8 tag; both md5-verified. Stored as a database root at `<databases_dir>/superfocus/db90/<aligner>/superfocus_db`. The cluster level is fixed at DB_90
- **Size**: ~0.74 GB (DIAMOND) / ~0.9 GB (MMseqs2) download
- **Example**: `--superfocus_db db90`

### `--humann_db`
- **Type**: String
- **Default**: `v4_alpha-full`
- **Options**: `v4_alpha-full`, `v4_alpha-ec_filtered`
- **Description**: HUMAnN database set for the HUMAnN read-level backend (`--read_level_functional humann`). Both keys download the HUMAnN v4_alpha UniRef90 EC-filtered DIAMOND database (0.94 GB), the v4 utility mapping (2.8 GB; KO / EC maps and the MetaCyc pathway files) and the MetaPhlAn database `mpa_vOct22_CHOCOPhlAnSGB_202403` with its prebuilt Bowtie2 index (~22.5 GB, md5-verified); they differ in the ChocoPhlAn pangenome database: `v4_alpha-full` (44.8 GB) or `v4_alpha-ec_filtered` (6.9 GB, only EC-annotated genes — fewer gene families and KOs). The choice is recorded in provenance (`read_sample_summary.tsv`, `software_versions.yml`). Stored as a database root at `<databases_dir>/humann/<key>/humann_db`; HUMAnN publishes no checksums for its own archives, so those are checked for layout only
- **Size**: ~71 GB (`v4_alpha-full`) / ~33 GB (`v4_alpha-ec_filtered`) download
- **Example**: `--humann_db v4_alpha-ec_filtered`

### `--databases_dir`
- **Type**: String (directory path)
- **Default**: `<output>/../databases`
- **Description**: Directory for storing downloaded databases (separate from results output). Each database is stored with Nextflow's `storeDir` in `<databases_dir>/<database>/<key>/`, the key being its registry key (`--kraken2_db`, `--sylph_db`, ...): a later run with the same directory skips the download, and another version goes into its own folder. Delete a folder to download that database again. Databases are kept here only, never copied into the results directory.
- **Stub runs and own files**: `-stub` runs store their placeholder files under `<databases_dir>/stub/`. Builds from your own files (`--custom_host_fasta` / `--custom_phiX_fasta`, `--custom_rgi_wildcard`, a `--custom_sourmash_db` lineages file) are rebuilt every run and copied here for reuse through `--custom_*` (also under `stub/` in a `-stub` run).
- **With a `-c` file**: The default follows `output` when it comes from the command line, a `-params-file` or a profile; when `output` is set in a `-c` config file, set `databases_dir` in the same file (a launch warning says so), otherwise no database is stored and each new work directory downloads them again.
- **Layout**: [manual, Database Storage Directory](manual.md#database-storage-directory)
- **Example**: `--databases_dir /shared/databases/bugbuster`

---

## Output & Cleanup Options

### `--store_clean_reads`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Publish decontaminated reads to `<output>/clean_reads/<sample>/`. This is publishing only, not caching — `-resume` remains the mechanism for reusing completed work. `-profile low_disk` turns it on. With `--quality_control false` there are no decontaminated reads, so nothing is published.
- **Example**: `--store_clean_reads true`

### `--publish_intermediates`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Also publish the files that a later step replaces: MEGAHIT's contigs before the `--bbmap_length` filter (`03_assembly/.../<assembly>_contigs.fa`) and, with two or more binners, each binner's bins before Binette refines them (`04_binning/.../raw_bins/`). No later stage reads them from the results. With one binner its bins are the final ones and are always published. To get the files of a finished run, repeat it with this option and `-resume` while its work directory exists (`-profile low_disk` deletes it).
- **Example**: `--publish_intermediates true`

> **Note**: Automatic work-dir cleanup is not a pipeline parameter — it comes from Nextflow's `cleanup = true` setting, enabled by `-profile low_disk` (or a custom config). See [`DISK_OPTIMIZATION.md`](DISK_OPTIMIZATION.md).

---

## Custom Database Paths

Override automatic downloads by providing custom database paths:

### `--custom_decontamination_index`
- **Type**: String (directory path)
- **Description**: Path to a pre-built combined decontamination index directory (host + phiX) matching `--read_aligner`: a bwa-mem3/bwa-mem2 index (`*.bwt.2bit.64`) under the default `bwamem3`, or a Bowtie2 index under `--read_aligner bowtie2`. A Bowtie2 index under `bwamem3` is rejected at launch: add `--read_aligner bowtie2` to keep using an index built by an earlier release. Skips both the genome downloads and the index build. An index the pipeline builds from the registry genomes is stored in `<databases_dir>/bwamem3_index/phiX174_human/` (`bowtie_index/` under `bowtie2`) and reused automatically; one built from `--custom_host_fasta` / `--custom_phiX_fasta` is rebuilt every run and copied to `<databases_dir>/bwamem3_index/contaminants_index` (`bowtie_index/contaminants_index`), which you can pass here to skip the rebuild.
- **Example**: `--custom_decontamination_index /path/to/bwamem3_index/contaminants_index`
- **Note**: `--custom_host_fasta` and `--custom_phiX_fasta` are ignored when this is given (a launch warning says so): the index is used as it is
- **Note**: See [`docs/DECONTAMINATION_QUICK_REFERENCE.md`](DECONTAMINATION_QUICK_REFERENCE.md) for details

### `--custom_phiX_fasta`
- **Type**: String (file path)
- **Description**: Path to a custom phiX genome FASTA; the pipeline builds the decontamination index (`--read_aligner`) from it
- **Example**: `--custom_phiX_fasta /path/to/phiX174.fasta`

### `--custom_host_fasta`
- **Type**: String (file path)
- **Description**: Path to a custom host genome FASTA, plain or gzipped (e.g. a non-human host), or a comma-separated list of them (spaces around the commas are ignored; paths may not contain commas or spaces). The pipeline builds one decontamination index (`--read_aligner`) from them and the phiX genome. The bwa-mem3 build requests ~24 GB RAM per Gbp of genome, capped by `--max_memory`, and the launch memory warning covers only the built-in `--host_db`, so size `--max_memory` yourself for large or several genomes. See [Multiple Host Genomes in a Params File](DECONTAMINATION_QUICK_REFERENCE.md#multiple-host-genomes-in-a-params-file)
- **Example**: `--custom_host_fasta /path/to/mouse_genome.fa` or `--custom_host_fasta /path/to/human.fa.gz,/path/to/mouse.fa.gz`

> **Removed**: the old `--custom_phiX_index` and `--custom_bowtie_host_index` parameters no longer exist (passing them aborts the run) — use `--custom_decontamination_index`, `--custom_phiX_fasta`, or `--custom_host_fasta` instead.

### `--custom_kraken_db`
- **Type**: String (directory path)
- **Description**: Path to custom Kraken2 database directory. Outputs are then labelled with the directory's name (e.g. `kraken2_k2_standard_otu_table.tsv` and `k2_standard` in the `Kraken DB` column) instead of the `--kraken2_db` key
- **Example**: `--custom_kraken_db /path/to/kraken2_db`

### `--custom_sourmash_db`
- **Type**: Array of strings (a list in a params file or config; on the command line, a comma-separated pair or a quoted list)
- **Description**: Paths to custom Sourmash database files [kmer_file, lineages_file]: exactly two, checked at launch. Outputs are then labelled with the k-mer file's name without its extension (e.g. `gtdb-reps-rs226-k31.dna` for `gtdb-reps-rs226-k31.dna.zip`, in file names and the `Sourmash DB` column) instead of the `--sourmash_db` key
- **Example**: `--custom_sourmash_db '/path/to/kmers.zip,/path/to/lineages.csv'` or `--custom_sourmash_db '["/path/to/kmers.zip", "/path/to/lineages.csv"]'`; in a params file, `custom_sourmash_db: [/path/to/kmers.zip, /path/to/lineages.csv]`

### `--custom_sylph_db`
- **Type**: String (file path)
- **Description**: Path to a local sylph genome database (`.syldb` or `.syl2db`, e.g. a [pre-built database](https://sylph-docs.github.io/pre%E2%80%90built-databases/) or one made with `sylph sketch`). Must be given together with `--custom_sylph_taxonomy` (checked at launch), so a custom database is never paired with the registry's taxonomy; the two skip both downloads. Outputs are then labelled with the database's file name without extension (e.g. `sylph_gtdb-r232-c200-dbv2_otu_table.tsv` and `gtdb-r232-c200-dbv2` in the `Sylph DB` column) instead of the `--sylph_db` key
- **Example**: `--custom_sylph_db /path/to/gtdb-r232-c200-dbv2.syl2db --custom_sylph_taxonomy /path/to/gtdb_r232_metadata.tsv.gz`

### `--custom_sylph_taxonomy`
- **Type**: String (file path)
- **Description**: Path to a local sylph-tax metadata file matching the sylph database: genome accession, a tab, and a `d__...;p__...;...;s__...` lineage per line (`.tsv` or `.tsv.gz`). Use the file `sylph-tax download` fetches for a pre-built database (e.g. `gtdb_r232_metadata.tsv.gz`), or write your own for custom genomes. Must be given together with `--custom_sylph_db`
- **Example**: `--custom_sylph_taxonomy /path/to/gtdb_r232_metadata.tsv.gz --custom_sylph_db /path/to/gtdb-r232-c200-dbv2.syl2db`

### `--custom_motus_db`
- **Type**: String (directory path)
- **Description**: Path to a local mOTUs database: the directory that holds `db_mOTU/` (what `motus profile -db` takes), not `db_mOTU/` itself. It skips the download. A copy extracted by hand needs the empty file `db_mOTU/db_mOTU.downloaded`, which `motus downloadMGDB` writes and `motus profile` asks for; both are checked at launch. Outputs are then labelled with the directory's name (`motus_<name>_otu_table.tsv`, `<name>` in the `mOTUs DB` column) instead of the `--motus_db` key
- **A copy stored by an earlier run**: pass `<databases_dir>/motus/v4.1/motus_db`, the folder that holds `db_mOTU/`; outputs are then labelled `motus_db` (`motus_motus_db_otu_table.tsv`). To keep the label `v4.1`, give the run the same `--databases_dir` instead
- **Example**: `--custom_motus_db /path/to/motus/4.1`

### `--custom_checkm2_db`
- **Type**: String (file path)
- **Description**: Path to the CheckM2 DIAMOND file (`uniref100.KO.1.dmnd`), not its folder; skips the download
- **Example**: `--custom_checkm2_db /path/to/uniref100.KO.1.dmnd`

### `--custom_gunc_db`
- **Type**: String (file path)
- **Description**: Path to a local GUNC DIAMOND database file (`.dmnd`); skips the download. Keep GUNC's file name (`gunc_db_progenomes2.1.dmnd`, `gunc_db_gtdb214.dmnd`): GUNC reads which reference it is, and so which taxonomy to map the genes to, from the file name, and takes any other name for proGenomes 2.1. The reference is recorded as `gunc_db` in `software_versions.yml`
- **Example**: `--custom_gunc_db /shared/databases/gunc/gunc_db_progenomes2.1.dmnd`

### `--custom_gtdbtk_db`
- **Type**: String (directory path)
- **Description**: Path to the directory that **directly contains** the unarchived GTDB-Tk reference data (`markers/`, `skani/`, `taxonomy/`, `msa/`, ...) — the pipeline sets `GTDBTK_DATA_PATH` to this directory. For the official packages that is the extracted release directory itself (e.g. `release232/`), not its parent. The pipeline pins GTDB-Tk 2.8.0, which per the upstream compatibility table accepts **only GTDB R232** data; older R220/R226 packages require GTDB-Tk ≤ 2.6.1 and will not work
- **Example**: `--custom_gtdbtk_db /path/to/release232`

### `--custom_deeparg_db`
- **Type**: String (directory path)
- **Description**: Path to a DeepARG data directory, as `deeparg download_data -o <dir>` (DeepARG 1.0.4) writes it; skips the download (4.8 GB). A copy stored by an earlier run is `<databases_dir>/deeparg/1.0.4/deeparg_db`
- **Example**: `--custom_deeparg_db /path/to/deeparg_db`

### `--custom_metabuli_db`
- **Type**: String (directory path)
- **Description**: Path to a local Metabuli database directory; skips the download
- **Requirements**: `db.parameters`, `diffIdx`, `info`, `taxonomyDB`, and the taxdump the database was built with (`nodes.dmp`, `names.dmp`) in the directory or one level down (`refseq_standard` has them in `ncbi-taxdump/`); a launch error otherwise. BlobTools reads that taxdump so every Metabuli taxid resolves
- **Example**: `--custom_metabuli_db /shared/databases/metabuli/refseq_standard`

### `--custom_genomad_db`
- **Type**: String (directory path)
- **Description**: Path to a local geNomad database directory (`genomad_db`, `genomad_marker_metadata.tsv`, `version.txt`, ...); skips the download. geNomad 1.10-1.13 take database 1.9; its `version.txt` is recorded in `software_versions.yml`
- **Example**: `--custom_genomad_db /shared/databases/genomad_db`

### `--custom_checkv_db`
- **Type**: String (directory path)
- **Description**: Path to a local CheckV database directory; skips the download. It must hold `genome_db/checkv_reps.dmnd`, `genome_db/checkv_reps.tsv`, `genome_db/checkv_error.tsv`, `hmm_db/checkv_hmms.tsv` and `hmm_db/checkv_hmms/` (CheckV checks these before a run) and the release's `README.txt`, from which the version in `software_versions.yml` is read. A `checkv_reps.dmnd` built by an older DIAMOND 2.x reads fine (format version 3)
- **Example**: `--custom_checkv_db /shared/databases/checkv/checkv-db-v1.5`

### `--custom_amrfinderplus_db`
- **Type**: String (directory path)
- **Description**: Path to a local, indexed AMRFinderPlus database directory (`AMRProt.fa` and its BLAST files, `AMR.LIB` and its HMMER files, `version.txt`, ...); skips the download. A `<version>/` folder written by `amrfinder_update`, or the `amrfinderplus-db/<version>/` folder of a Bakta database, works; both are only read. AMRFinderPlus 4.2.7 takes database format 4.2; the version is recorded in `software_versions.yml`
- **Example**: `--custom_amrfinderplus_db /shared/databases/amrfinder/data/2026-10-29.1`

### `--custom_panres_db`
- **Type**: String (path)
- **Default**: `null`
- **Description**: A directory of the PanRes files as Zenodo provides them, in place of the download: it must hold `panres_proteins.faa`, `PanGenes.tsv`, `PanProteins.tsv` and `version.txt`, which names the release. The metal / biocide subset is built from it in each run.
- **Example**: `--custom_panres_db /shared/databases/panres/3.0.0`

### `--custom_rgi_card_db`
- **Type**: String (directory path)
- **Description**: Path to a CARD database directory prepared for RGI (it holds `localDB/`, created by `rgi load --local`), used by `--rgi_prediction` and `--rgi_contig_prediction`. `--rgi_contig_prediction` needs CARD alone. For the pathogen-of-origin step of `--rgi_prediction`, `localDB/` must also hold WildCARD and the k-mer database for `--rgi_kmer_size` (`localDB/61mer_database.json`, `localDB/amr_61mer.txt`); without them that step is skipped with a warning (rgi bwt still runs). KMA indices are built by RGI when absent. Used alone, the directory is linked, not copied
- **Example**: `--custom_rgi_card_db /path/to/card_database`
- **Note**: See [`docs/RGI_WILDCARD_USAGE.md`](RGI_WILDCARD_USAGE.md) for database preparation instructions

### `--custom_rgi_wildcard`
- **Type**: String (directory path)
- **Description**: Path to WildCARD directory containing variant files. Use together with `--custom_rgi_card_db` to combine separate databases
- **Example**: `--custom_rgi_wildcard /path/to/wildcard_directory`
- **Note**: ignored (with a launch warning) without `--custom_rgi_card_db`
- **Requirements**: Directory must contain `index-for-model-sequences.txt`, the variant FASTA files and the k-mer database for `--rgi_kmer_size` (`61_kmer_db.json`, `all_amr_61mers.txt`; without them the pathogen-of-origin step is skipped with a warning), all decompressed. Both directories are copied into the preparation task and the combined database is published as a full copy, so loading the database once by hand and passing `--custom_rgi_card_db` alone saves that space
- **Note**: See [`docs/RGI_WILDCARD_USAGE.md`](RGI_WILDCARD_USAGE.md) for detailed usage examples

### `--custom_kmarvel_db`
- **Type**: String (directory path)
- **Description**: Path to a K-MARVEL database directory; skips the download (also the one the results summary needs without `--kmarvel_prediction`, see `--kmarvel_db`). A database stored by an earlier run (`<databases_dir>/kmarvel/card_v4.0.1_blastdb/kmarvel_db`) can be reused as is (with the same `--databases_dir` it is reused without this option)
- **Example**: `--custom_kmarvel_db /path/to/databases/kmarvel/card_v4.0.1_blastdb/kmarvel_db`
- **Requirements**: Directory must contain `CARD_protein_all.fasta` (CARD protein homolog + overexpression + variant model FASTAs), `metadata.tsv` (CARD `aro_index.tsv`) and `snps.txt` (CARD `snps.txt`). A BLAST index of the FASTA (`CARD_protein_all.fasta.p*`, as `makeblastdb -in CARD_protein_all.fasta -dbtype prot -blastdb_version 5 -out CARD_protein_all.fasta` writes it; FORMAT_KMARVEL_DB builds one) is optional: without one, or with one whose sequence and residue counts do not match the FASTA, each task indexes its own copy of the FASTA (under a second). An optional `DB_VERSION` file (its first line) is recorded as `card:` under `KMARVEL` in `pipeline_info/software_versions.yml`; without it the entry is `custom (CARD_protein_all.fasta md5 <md5>)`, so the reference can still be traced

### `--custom_dbcan_db`
- **Type**: String (directory path)
- **Description**: Path to custom dbCAN database directory in the run_dbcan v5 layout: `CAZy.dmnd`, `dbCAN.hmm`, `dbCAN-sub.hmm` (hyphen — the tool's expected filename), `fam-substrate-mapping.tsv`. An optional `DB_VERSION` file (one line, the release string) feeds provenance; without it the recorded database version is `custom`
- **Example**: `--custom_dbcan_db /path/to/dbcan_db`

### `--custom_eggnog_db`
- **Type**: String (directory path)
- **Description**: Path to custom eggNOG 7 data directory in the emapper-3.0 layout: `eggnog.db` (plus its `.fieldpresence.bin` and `.taxids.bin` caches), `eggnog.taxa.db` (plus `.traverse.pkl`), `eggnog_proteins.dmnd`, `go-basic.obo`. Must be eggNOG 7 data — eggNOG-mapper v3 rejects eggNOG 5 databases
- **Example**: `--custom_eggnog_db /path/to/emapper-3.0/data`

### `--custom_bakta_db`
- **Type**: String (directory path)
- **Description**: Path to custom Bakta database directory in the schema 6 layout (the content of an extracted `db.tar.xz`/`db-light.tar.xz`: `version.json`, `amrfinderplus-db/`, and the Bakta annotation databases). Must be schema 6 — Bakta 1.12.x rejects older schemas. An optional `DB_VERSION` file (one line) feeds provenance; without it the recorded database version is `custom`. **Note:** the official v6.0 tarball bundles an AMRFinderPlus database too old for the AMRFinderPlus in the pinned bakta container — refresh it once with `amrfinder_update --force_update --database <db>/amrfinderplus-db` (run inside the bakta container; see `docs/troubleshooting.md`), otherwise every annotation fails at the AMR expert step. The pipeline's auto-download path does this refresh automatically
- **Example**: `--custom_bakta_db /path/to/bakta_db`

### `--custom_cog_db`
- **Type**: String (file path)
- **Description**: Path to a local NCBI COG definitions table in the `cog-24.def.tab` layout (tab-separated, no header: COG id, functional-category letters, name, ...). It must cover every COG id the eggNOG database reports — an id missing from the table stops the aggregation with an error naming it — and, with `--read_level_functional woltka`, every COG id of the WoLr2 `function/kegg/ko-to-cog.map` (apart from nine known WoLr2 defects that are skipped; any other unmapped id stops `WOLTKA_CLASSIFY`)
- **Example**: `--custom_cog_db /shared/databases/cog/cog-24.def.tab`

### `--custom_woltka_db`
- **Type**: String (directory path)
- **Description**: Path to a local Web of Life release 2 mirror in the FTP layout of `https://ftp.microbio.me/pub/wol2` — at least `databases/bowtie2/WoLr2.{1,2,3,4,rev.1,rev.2}.bt2l`, `proteins/coords.txt.xz`, `proteins/length.map.xz`, `function/kegg/{orf-to-ko.map.xz,ko-to-ec.map,ko-to-cog.map,ko_name.txt}`, `function/metacyc/{orf-to-protein.map.xz,protein-to-enzrxn.map,enzrxn-to-reaction.map,reaction-to-pathway.map,pathway_name.txt}` and `function/pfam/{orf-to-pfam.map.xz,pfam_name.txt}` (a download recipe is in `docs/manual.md`, Manual Database Download). The index and the coordinate/map files must come from the same release. An optional `DB_VERSION` file (one line) feeds provenance; without it the recorded version is `custom (<index name>)`
- **Example**: `--custom_woltka_db /shared/databases/wol2`

### `--custom_superfocus_db`
- **Type**: String (directory path)
- **Description**: Path to a local SUPER-FOCUS database **root** — the directory that CONTAINS `db/`: `db/database_PKs.txt` plus `db/static/diamond/90_clusters.db.dmnd` (for `--superfocus_aligner diamond`) or `db/static/mmseqs2/90_clusters.db*` (for `mmseqs2`). Pointing at the `db/` folder itself fails with an explicit message, as does a database without the selected aligner's DB_90 files. A database root from an existing SUPER-FOCUS install (e.g. made with an older SUPER-FOCUS version; DIAMOND format 3 `.dmnd`) works unmodified. A download recipe is in `docs/manual.md`, Manual Database Download. An optional `DB_VERSION` file (one line) feeds provenance; without it the recorded version is `custom (<aligner> DB_90)`
- **Example**: `--custom_superfocus_db /shared/databases/superfocus`

### `--custom_humann_db`
- **Type**: String (directory path)
- **Description**: Path to a local HUMAnN database **root** containing `chocophlan/` (ChocoPhlAn v4_alpha pangenomes), `uniref/` (the UniRef90 EC-filtered `.dmnd`), `utility_mapping/` (the `full_mapping_v4_alpha` files: `map_ko_uniref90.txt.gz`, `map_level4ec_uniclust90.txt.gz`, their name maps and the two MetaCyc pathway files) and `metaphlan/` (`mpa_vOct22_CHOCOPhlAnSGB_202403.pkl` plus its `.bt2l` Bowtie2 index — HUMAnN 4.0.0a2 refuses any other MetaPhlAn database, e.g. vJun23). This is the layout `humann_databases --download` produces for the three HUMAnN archives, plus the MetaPhlAn files in their own folder. An optional `DB_VERSION` file (one line) feeds provenance; without it the recorded version is `custom`
- **Example**: `--custom_humann_db /shared/databases/humann`

---

## Quality Control Parameters

FastP's filters below; the switches are `--quality_control` and `--nonpareil` (sequencing coverage per sample, from the clean reads) under [Pipeline Execution Parameters](#pipeline-execution-parameters), and the low-coverage note's cutoff is `--summary_min_nonpareil_coverage` (Results Summary Parameters). The minimum number of reads per sample is `--min_read_sample`, also under Pipeline Execution Parameters.

### `--fastp_n_base_limit`
- **Type**: Integer
- **Default**: `5`
- **Description**: Maximum number of N bases allowed in a read
- **Example**: `--fastp_n_base_limit 10`

### `--fastp_unqualified_percent_limit`
- **Type**: Integer
- **Default**: `10`
- **Range**: 0-100
- **Description**: Maximum percentage of unqualified bases allowed
- **Example**: `--fastp_unqualified_percent_limit 15`

### `--fastp_qualified_quality_phred`
- **Type**: Integer
- **Default**: `20`
- **Description**: Phred quality score threshold for qualified bases
- **Example**: `--fastp_qualified_quality_phred 25`

### `--fastp_cut_front_window_size`
- **Type**: Integer
- **Default**: `4`
- **Description**: Window size for cutting from front of reads
- **Example**: `--fastp_cut_front_window_size 5`

### `--fastp_cut_front_mean_quality`
- **Type**: Integer
- **Default**: `20`
- **Description**: Mean quality threshold for front cutting
- **Example**: `--fastp_cut_front_mean_quality 25`

### `--fastp_cut_right_window_size`
- **Type**: Integer
- **Default**: `4`
- **Description**: Window size for cutting from right of reads
- **Example**: `--fastp_cut_right_window_size 5`

### `--fastp_cut_right_mean_quality`
- **Type**: Integer
- **Default**: `20`
- **Description**: Mean quality threshold for right cutting
- **Example**: `--fastp_cut_right_mean_quality 25`

---

## Taxonomy Profiling Parameters

### `--kraken_confidence`
- **Type**: Number
- **Default**: `0.1`
- **Range**: 0-1
- **Description**: Kraken2 confidence threshold for taxonomic assignment
- **Example**: `--kraken_confidence 0.2`

### `--bracken_read_len`
- **Type**: Integer
- **Default**: `150`
- **Description**: Read length for Bracken abundance estimation
- **Example**: `--bracken_read_len 100`

### `--bracken_tax_level`
- **Type**: String
- **Default**: `S`
- **Options**: `D`, `P`, `C`, `O`, `F`, `G`, `S`
- **Description**: Taxonomic level for Bracken (D=Domain, P=Phylum, C=Class, O=Order, F=Family, G=Genus, S=Species). The taxonomy tables hold the taxa of this level. Above `S` there are no species: in the summary `n_species` and `shannon` are blank, the profiler has no species table, species figure or `diversity` row, and the watchlist's species rows read `NA_not_evaluated`
- **Example**: `--bracken_tax_level G`

### `--sourmash_tax_rank`
- **Type**: String
- **Default**: `species`
- **Options**: `genus`, `species`, `strain`
- **Description**: Taxonomic rank for Sourmash classification, which sets the k-mer size: `genus` 21, `species` 31, `strain` 51. The `--sourmash_db` databases are built with 31, so `genus` and `strain` need a `--custom_sourmash_db` of that k-mer size (checked at launch)
- **Example**: `--sourmash_tax_rank species`

### `--sylph_read_seq_id`
- **Type**: Number (percent, > 0 and <= 100)
- **Default**: unset (sylph's automatic estimate)
- **Description**: Read sequence identity passed to `sylph profile --read-seq-id`. It drives sylph's unknown-fraction estimate (`-u`), i.e. the `Classified` column of `02_taxonomy/tables/Reads_report_taxonomy.csv` and the estimated read pairs per genome; relative abundance is not affected. Reads from genomes absent from the database can skew the automatic estimate towards 100% classified (on simulated reads with 1/3 unknown: automatic 100%, `100` gave 66.1% against a true 66.7%), so set it when `Classified` looks too high
- **Example**: `--sylph_read_seq_id 99.5` (typical Illumina)

### `--motus_min_marker_genes`
- **Type**: Integer (1 to 10)
- **Default**: `3` (mOTUs' default)
- **Description**: `motus profile -g`: the number of marker genes that must be detected to call a mOTU. Higher is stricter (fewer mOTUs, fewer false positives), lower more sensitive
- **Example**: `--motus_min_marker_genes 5`

### `--motus_count_mode`
- **Type**: String
- **Default**: `INSERT_SCALED` (mOTUs' default)
- **Options**: `INSERT_RAW`, `INSERT_NORM`, `INSERT_SCALED`, `BASE_RAW`, `BASE_NORM`
- **Description**: `motus profile -y`: the unit of mOTUs' counts (`02_taxonomy/motus/<sample>*.motus`, `motus_<db>_read_counts.tsv`, the summary's `motus_count`): inserts or bases on the marker genes, raw, normalised by gene length, or scaled back to whole numbers. The same mOTUs are detected in every mode, but mOTUs computes its relative abundance and its unassigned share from the chosen unit: the OTU table, the summary's `relative_abundance` and `Classified` change with it (on 10,000 public read pairs: up to 3 percentage points per mOTU, unassigned 3.5 % with `INSERT_SCALED` against 1.9 % with `INSERT_RAW`). Use one mode for all the batches of a study; the summary does not check it when merging batches. The marker-insert count of the sample (`Marker inserts`, `motus_marker_inserts`) is always `INSERT_RAW`
- **Example**: `--motus_count_mode INSERT_RAW`

### mOTUs outputs
What mOTUs' tables hold (marker-gene inserts, the meaning of `Classified`, abundance among the
assigned mOTUs, GTDB R226) is explained in the manual, [section 7.3](manual.md#taxonomy-tables-02_taxonomytables).

### Sylph outputs
The sylph tables (relative abundance, estimated read pairs per genome, the `Classified`
column) are explained in the manual, [section 7.3](manual.md#taxonomy-tables-02_taxonomytables).

---

## Taxonomy Visualization Parameters

### `--taxonomy_plot_levels`
- **Type**: String
- **Default**: `Phylum,Family,Genus,Species`
- **Description**: Comma-separated list of taxonomic levels to plot, from `Kingdom`, `Phylum`, `Class`, `Order`, `Family`, `Genus` and `Species` (capitalised as here; any other name is skipped with a warning)
- **Example**: `--taxonomy_plot_levels "Phylum,Class,Order,Family"`

### `--taxonomy_top_n_taxa`
- **Type**: Integer
- **Default**: `10`
- **Minimum**: `1`
- **Description**: Maximum taxa per plot. Each sample's most abundant taxa are included first, then the most abundant overall, so a taxon that dominates a few samples is not hidden in "Other"
- **Example**: `--taxonomy_top_n_taxa 20`

### `--create_phyloseq_rds`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Generate R phyloseq RDS files for downstream analysis
- **Example**: `--create_phyloseq_rds true`

---

## Results Summary Parameters

The run-level summary (`00_summary/`) consolidates the QC, taxonomy, read-level ARG (K-MARVEL, RGI,
ARGs-OAP), read functional and MicrobeCensus results, and the assembly-based stages, into TSV tables, an Excel
workbook, figures (PDF, SVG, PNG and their values as CSV), a multi-page offline HTML report (`report/`), the same
report as a PDF (`results_summary.pdf`), a `README.md` and `LLM_GUIDE.md`. Counts are read pairs, ARG abundance is RPM/RPKM of
clean read pairs, and ARG calls carry a reporting tier. See the manual, section 7.2, for how the results are reported.

### `--results_summary`
- **Type**: Boolean
- **Default**: `true`
- **Description**: Write the run-level summary to `00_summary/`
- **Example**: `--results_summary false`

### `--sample_metadata`
- **Type**: String (path to a `.tsv`, `.csv` or `.txt` file)
- **Default**: none
- **Description**: Table with a `sample` column (or sample names in the first column) and any metadata columns; the columns are carried into every summary table
- **Example**: `--sample_metadata samples.tsv`

### `--summary_group_by`
- **Type**: String
- **Default**: none
- **Description**: Metadata column that groups samples (e.g. subject, site) in the summary figures and in `group_arg_detection.tsv`. Needs `--sample_metadata`
- **Example**: `--sample_metadata samples.tsv --summary_group_by subject`

### `--summary_order_by`
- **Type**: String
- **Default**: none
- **Description**: Metadata column that orders samples within a group (e.g. visit, day; `V2` sorts before `V10`). With `--summary_group_by` it orders the samples of each group and the per-group detection patterns of tier 1 and 2 genes (`group_arg_detection`). Needs `--sample_metadata`
- **Example**: `--sample_metadata samples.tsv --summary_group_by subject --summary_order_by visit`

### `--summary_batch_label`
- **Type**: String (letters, digits, `.`, `_`, `-`)
- **Default**: the name of the `--output` directory, or of its parent when it is called `results` (so `--output results` launched from `batch1/` gives `batch1`, as `bin/results_summary.py` labels a directory), with any character outside the pattern replaced by `_`
- **Description**: Label written in the `batch` column of the summary tables. Set it when the default does not tell the batches of a project apart, so that merged summaries do
- **Example**: `--summary_batch_label batch1`

### `--summary_min_clean_pairs`
- **Type**: Integer
- **Default**: `1000000`
- **Minimum**: `0`
- **Description**: Samples with fewer clean read pairs are flagged as low depth. A gene or taxon not found in such a sample is reported as `NA_low_depth`, not as absent. Samples are never dropped
- **Example**: `--summary_min_clean_pairs 5000000`

### `--summary_min_nonpareil_coverage`
- **Type**: Number (0-1)
- **Default**: `0.6`
- **Description**: With `--nonpareil`: samples whose Nonpareil coverage is below this are listed under Attention in the report's overview and in the README (a large part of their community is unsampled, so a taxon or gene missing there is weak evidence, and an assembly recovers mainly the dominant populations). It does not change the low-depth flag (`--summary_min_clean_pairs`) or any table value
- **Example**: `--summary_min_nonpareil_coverage 0.8`

### `--summary_min_arg_saturation`
- **Type**: Number (0-1)
- **Default**: `0.8`
- **Description**: With a read-level ARG method (`--kmarvel_prediction`, `--rgi_prediction`, `--args_oap_prediction`): the summary's `sequencing_depth` table gives each sample and method a half-depth ratio (`arg_saturation_<method>`), the genes the method would be expected to report with half the sample's reads over the genes it reports now. Samples whose ARGs-OAP ratio (`arg_saturation_args_oap`) is below this value are listed under Attention ("ARG sequencing depth"): more reads would probably add genes. The K-MARVEL and RGI ratios come from a coverage model that reads low against real subsamples, so they are shown but raise no item, and a run without `--args_oap_prediction` has no ARG depth item. `0` turns the item off. It changes no table value
- **Example**: `--summary_min_arg_saturation 0.7`

### `--summary_top_n`
- **Type**: Integer
- **Default**: `40`
- **Minimum**: `1`
- **Description**: Maximum rows in the summary ARG heatmap (the taxonomy heatmaps use `--summary_taxa_per_sample`)
- **Example**: `--summary_top_n 60`

### `--summary_taxa_per_sample`
- **Type**: Integer
- **Default**: `5`
- **Minimum**: `1`
- **Description**: The summary species and genus heatmaps show the union of each sample's N most abundant taxa, with no row cap, grouped by phylum and alphabetical within each phylum
- **Example**: `--summary_taxa_per_sample 10`

### `--summary_depth_marks`
- **Type**: String (comma-separated read-pair counts)
- **Default**: `10000000,20000000`
- **Description**: Clean read-pair depths drawn as dotted reference lines in the summary QC figure, counted in the report header ("samples with >=10M clean pairs") and used for the `depth_class` column. `''` for none. The low-depth threshold (`--summary_min_clean_pairs`) is always drawn
- **Example**: `--summary_depth_marks 5000000,10000000,20000000`

### `--summary_args_oap_min_hits`
- **Type**: Integer
- **Default**: `3`
- **Minimum**: `1`
- **Description**: ARGs-OAP in the summary's read-level method comparison (`arg_method_comparison`, with K-MARVEL or RGI). argNorm maps each ARGs-OAP read hit to a CARD gene; a sample x gene counts as an ARGs-OAP detection when at least this many hits map to it with a Perfect, Strict or Manual mapping. Loose mappings, which often name a homolog, never count. ARGs-OAP reports any read with a filtered hit, so with `1` a gene can enter on a single read
- **Example**: `--summary_args_oap_min_hits 5`

### `--card_prevalence`
- **Type**: String (path)
- **Default**: none
- **Description**: WildCARD `card_prevalence.txt` (in an RGI WildCARD database: `wildcard/card_prevalence.txt`). Adds to each ARG call the species of the same sample that CARD finds carrying that ARO, with their abundance, and whether CARD finds the ARO on plasmids. This is co-occurrence, not linkage
- **Example**: `--card_prevalence /dbs/rgi/wildcard/card_prevalence.txt`

### `--arg_priority_table`
- **Type**: String (path)
- **Default**: `assets/arg_priority_tiers.tsv`
- **Description**: Pipeline-defined ARG reporting tier rules (1 high-concern acquired, 2 other acquired, 3 intrinsic, efflux or regulator, 4 mutation dependent): regular expressions on CARD ARO names or gene families, first match wins. Columns `match`, `pattern`, `tier`, `category`, an optional `note` and an optional `basis` (why a tier 1 rule is there; shown in the report's Methods). The tiers also apply to the ARGs-OAP and DeepARG hits argNorm maps to CARD. Copy and edit the default to change the tiers
- **Example**: `--arg_priority_table my_tiers.tsv`

### `--summary_watchlist`
- **Type**: String (path)
- **Default**: `assets/summary_watchlist.tsv`
- **Description**: Taxa (species or genus) reported in the summary watchlist table and figure; GTDB suffixes are ignored when matching
- **Example**: `--summary_watchlist my_taxa.tsv`

---

## Assembly Parameters

### `--assembly_read_reduction`
- **Type**: String
- **Default**: `none`
- **Options**: `none`, `normalize`
- **Description**: Reduce the reads MEGAHIT assembles. `normalize` runs BBNorm (`bbnorm.sh target=100 min=2 prefilter=t`, heap from the task memory) on the assembler input only: BBMap, the read alignments, coverage, binning and gene counting use the full clean reads. Under co-assembly the pooled reads of every sample are normalized together; singletons pass through unchanged. Pairs in and kept are written to `03_assembly/per_sample/<sample>/` or `03_assembly/coassembly/` (`coassembly/<group>/` with `--coassembly_group_by`) (`*_read_reduction.tsv`), with BBNorm's log next to it. Requires `--assembly_mode assembly` or `coassembly`.
- **When to use it**: deep co-assemblies, where most reads come from a few highly covered genomes. In the [assembly benchmark](benchmarks/assembly_2026.md) (a 5-sample co-assembly of 19.4 M pairs) it kept 84 % of the pairs and cost 11.7 CPU-hours to save 2.1 in MEGAHIT, with the same bins; the saving grows with depth.
- **Example**: `--assembly_read_reduction normalize`

### `--megahit_k_list`
- **Type**: String (comma-separated odd k values)
- **Default**: empty (MEGAHIT's own list, `21,29,39,59,79,99,119,141`)
- **Description**: MEGAHIT `--k-list`. For large co-assemblies, `21,41,61,81,101,121,141` gave 0.7 % less assembled sequence and no fewer bins in the assembly benchmark, both on the subsampled co-assembly and in one run at full depth. Its CPU saving is uncertain: 12 % less assembly CPU time on the subsampled co-assembly, but 10 % more in the full-depth run, both on a heavily loaded host. The values must be odd, from 15 to 255 and at most 28 apart (MEGAHIT's own rules, checked at launch).
- **Example**: `--megahit_k_list 21,41,61,81,101,121,141`

### `--megahit_min_count`
- **Type**: Integer
- **Default**: `2` (MEGAHIT's default)
- **Minimum**: `1`
- **Description**: MEGAHIT `--min-count`, the minimum multiplicity of a k-mer kept in the graph. `3` is a setting for co-assemblies that run out of memory in the graph build or run too long: in the assembly benchmark it lowered the graph-build memory by 17 % and the CPU time by 11 %, for 5 % less sequence in contigs of at least 1 kb.
- **Example**: `--megahit_min_count 3`

**MEGAHIT memory:** per-sample assembly requests 72 GB on the first attempt. Co-assembly requests 6 GB per GB of gzipped pooled reads (an uncompressed FASTQ counts as a quarter of its size), at least 72 GB, times the attempt. Every request is capped by `--max_memory` (default 128 GB), so a large co-assembly needs `--max_memory` raised to the node's RAM: a 404 M-read co-assembly needed ~86 GB just for MEGAHIT's graph build. This request is set by name (`withName: 'MEGAHIT'` in `config/modules.config`), so a site config that raises `process_high` memory does not reach MEGAHIT; set `withName: 'MEGAHIT' { memory = ... }` in a `-c` file instead.

### `--bbmap_length`
- **Type**: Integer
- **Default**: `1000`
- **Minimum**: `0`
- **Description**: Minimum contig length after BBMap filtering; `0` keeps every contig. An assembly with no contig of this length goes no further than the filter: it gets no alignment, binning, contig taxonomy, contig ARG or contig functional annotation, a warning in the run log and a row in `pipeline_info/empty_assemblies.tsv`, while its samples keep their read-level results
- **Example**: `--bbmap_length 1500`

---

## Binning Parameters

The switches are under [Pipeline Execution Parameters](#pipeline-execution-parameters): `--include_binning`, `--binners`, `--multisample_binning` and `--multisample_group_by` (multi-sample binning of per-sample assemblies), `--dereplicate_mags` and `--dereplicate_ani` (run-level MAG clusters), `--gunc_prediction` (chimerism); co-assembly groups are `--coassembly_group_by`. The parameters below tune the binners and the refinement.

### Basic Binning Parameters

#### `--binners`
- **Type**: String (comma-separated list)
- **Default**: `semibin`
- **Options**: Any combination of `comebin`, `semibin`, `metabat2` (at least one required)
- **Description**: Controls which binning tools are run. When ≥2 binners are selected, Binette bin refinement is automatically enabled. When only one binner is selected, its output is used directly (no refinement). Only takes effect when `--include_binning true`.
- **CLI examples**:
  ```bash
  --binners semibin                    # single binner, no refinement (default)
  --binners semibin,metabat2           # two binners + Binette refinement
  --binners semibin,metabat2,comebin   # all three binners + Binette refinement
  ```
- **YAML example**:
  ```yaml
  include_binning: true
  binners: "semibin,metabat2"
  ```
- **Note**: COMEBin runs on CPU only and is costly: 38 CPU-hours on a 37 Mbp assembly, about 370 times SemiBin2 ([manual, Binner Selection](manual.md#binner-selection))

#### `--metabat_minContig`
- **Type**: Integer
- **Default**: `2500`
- **Description**: Minimum contig length for MetaBAT2 binning; 1500 or more, MetaBAT2's own lowest value (rejected at launch below it)
- **Example**: `--metabat_minContig 3000`

#### `--bin_min_completeness`
- **Type**: Integer
- **Default**: `50`
- **Range**: 0-100
- **Description**: Minimum CheckM2 completeness (%) of a refined bin. Binette builds and keeps refined bins at or above it; used only when ≥2 binners are selected
- **Example**: `--bin_min_completeness 70`

#### `--bin_max_contamination`
- **Type**: Integer
- **Default**: `10`
- **Range**: 0-100
- **Description**: Maximum CheckM2 contamination (%) of a refined bin (Binette; used only when ≥2 binners are selected)
- **Example**: `--bin_max_contamination 5`

#### `--metawrap_completeness`, `--metawrap_contamination`
- **Deprecated** aliases of `--bin_min_completeness` and `--bin_max_contamination` (MetaWRAP was replaced by Binette). A value given this way is used, with a warning at launch; giving an alias and its new parameter with different values stops the run at launch

#### `--semibin_env_model`
- **Type**: String
- **Default**: `human_gut` (when not set)
- **Options**: `human_gut`, `dog_gut`, `ocean`, `soil`, `cat_gut`, `human_oral`, `mouse_gut`, `pig_gut`, `built_environment`, `wastewater`, `chicken_caecum`, `global`
- **Description**: SemiBin2 pre-trained environment model for per-sample assemblies (co-assemblies use `--semibin_coassembly_env_model`). When it is not set, SemiBin2 uses `human_gut` and the run warns at launch: choose the model that matches the samples, or `global` for samples that are not from a human gut. Setting it, `human_gut` included, removes the warning
- **Example**: `--semibin_env_model ocean`

#### `--semibin_random_seed`
- **Type**: Integer
- **Default**: `11`
- **Description**: SemiBin2 `--random-seed`. With a fixed seed, reruns on the same input give the same bins; without one, SemiBin2 2.6.0 gave one bin more or less between reruns of the same sample
- **Example**: `--semibin_random_seed 42`

#### `--comebin_random_seed`
- **Type**: Integer
- **Default**: `11`
- **Description**: COMEBin `-s` random seed, so reruns on the same input give the same bins (COMEBin left unseeded gave 7 and 8 bins in two runs of the same sample)
- **Example**: `--comebin_random_seed 42`

#### `--semibin_coassembly_mode`
- **Type**: String
- **Default**: `pretrained`
- **Options**: `pretrained`, `train_self`
- **Description**: How SemiBin2 bins a co-assembly (`--assembly_mode coassembly`). `pretrained` runs `single_easy_bin` with the pre-trained model `--semibin_coassembly_env_model` on the pooled BAM; `train_self` trains a model on the co-assembly first (the pipeline's behaviour before 2.0.0). On a five-sample co-assembly `train_self` took 24.8 CPU-hours (8.5 h) against 0.65 for the pre-trained model, more than the MEGAHIT assembly itself; after Binette refinement both gave 36 bins (25 and 23 MIMAG high quality, within CheckM2's noise near the threshold). `train_self` runs at 4 CPUs: more threads made it slower
- **Example**: `--semibin_coassembly_mode train_self`

#### `--semibin_coassembly_env_model`
- **Type**: String
- **Default**: `global`
- **Options**: as `--semibin_env_model`
- **Description**: SemiBin2 pre-trained model for the co-assembly with `--semibin_coassembly_mode pretrained`. Per-sample assemblies use `--semibin_env_model` (default `human_gut`). The benchmark used `global`
- **Example**: `--semibin_coassembly_env_model soil`

#### `--gtdbtk_pplacer_cpus`
- **Type**: Integer
- **Default**: `4`
- **Description**: Threads for GTDB-Tk's pplacer step (`--pplacer_cpus`), capped at the `GTDB_TK_BATCH` task's CPUs. pplacer places only the genomes the ANI screen does not classify; with 4 threads a class-level tree took 60 GB for one genome and up to 142 GB for about 50, and placement was 1.5-2x faster than with 1 thread for ~7 % more memory. `GTDB_TK_BATCH` requests 256 GB (`process_high_memory`); lower this before lowering `--max_memory` below that
- **Example**: `--gtdbtk_pplacer_cpus 1`

### Advanced MetaBAT2 Parameters

#### `--metabat_maxP`
- **Type**: Integer
- **Default**: `95`
- **Range**: 0-100
- **Description**: Percentage of "good" contigs considered for binning; higher is more sensitive
- **Example**: `--metabat_maxP 90`

#### `--metabat_minS`
- **Type**: Integer
- **Default**: `60`
- **Description**: Minimum score of an edge between two contigs (1-99); higher is more specific
- **Example**: `--metabat_minS 70`

#### `--metabat_maxEdges`
- **Type**: Integer
- **Default**: `200`
- **Description**: Maximum number of edges per contig (node) in the MetaBAT2 graph; higher is more sensitive
- **Example**: `--metabat_maxEdges 250`

#### `--metabat_pTNF`
- **Type**: Integer
- **Default**: `0`
- **Description**: Tetranucleotide-frequency (TNF) probability cutoff in % (1-100); 0 lets MetaBAT2 choose it
- **Example**: `--metabat_pTNF 1`

#### `--metabat_minCV`
- **Type**: Integer
- **Default**: `1`
- **Description**: Minimum mean coverage (depth) of a contig in each sample for MetaBAT2 to bin it (MetaBAT2 `--minCV`)
- **Example**: `--metabat_minCV 2`

#### `--metabat_minCVSum`
- **Type**: Integer
- **Default**: `1`
- **Description**: Minimum total mean coverage of a contig, summed over the samples where it reaches `--metabat_minCV` (MetaBAT2 `--minCVSum`)
- **Example**: `--metabat_minCVSum 2`

#### `--metabat_minClsSize`
- **Type**: Integer
- **Default**: `200000`
- **Description**: Minimum size (bp) of a bin for MetaBAT2 to write it
- **Example**: `--metabat_minClsSize 250000`

---

## Contig Taxonomy Parameters

The switches are under [Pipeline Execution Parameters](#pipeline-execution-parameters): `--contig_tax_and_arg`, `--genomad_prediction`, `--checkv_prediction`, `--integronfinder_prediction` and `--isescan_prediction`.

### `--metabuli_min_score`
- **Type**: Number
- **Default**: `0.2`
- **Range**: 0-1
- **Description**: Metabuli `--min-score`: minimum sequence similarity score for a contig to be classified. Chosen with `--metabuli_min_sp_score` in the [contig classifiers benchmark](benchmarks/contig_classifiers_2026.md): without cutoffs Metabuli classified ~97 % of contigs, but its low-score calls mostly disagreed with BLAST against nt
- **Example**: `--metabuli_min_score 0.3`

### `--metabuli_min_sp_score`
- **Type**: Number
- **Default**: `0.5`
- **Range**: 0-1
- **Description**: Metabuli `--min-sp-score`: minimum score for a species-level (or lower) call; below it the call moves to genus or higher (below 0.5, species calls agreed with BLAST 15-44 % of the time in the [contig classifiers benchmark](benchmarks/contig_classifiers_2026.md))
- **Example**: `--metabuli_min_sp_score 0.6`

---

## ARG Prediction Parameters

The switches are under [Pipeline Execution Parameters](#pipeline-execution-parameters): on reads `--args_oap_prediction`, `--rgi_prediction`, `--kmarvel_prediction` and `--metal_biocide_reads`; on contigs `--contig_tax_and_arg` (DeepARG), `--amrfinderplus_prediction`, `--rgi_contig_prediction` and `--metal_biocide_contigs`; on bins `--arg_bin_clustering` and `--metal_biocide_mags`. The metal and biocide cutoffs (`--metal_biocide_min_identity`, `--metal_biocide_min_coverage`) are there too.

### `--deeparg_min_prob`
- **Type**: Number
- **Default**: `0.8`
- **Range**: 0-1
- **Description**: Minimum probability threshold for DeepARG predictions
- **Example**: `--deeparg_min_prob 0.9`

### `--deeparg_arg_alignment_identity`
- **Type**: Integer
- **Default**: `50`
- **Range**: 0-100
- **Description**: Minimum alignment identity percentage for DeepARG
- **Example**: `--deeparg_arg_alignment_identity 60`

### `--deeparg_arg_alignment_evalue`
- **Type**: String
- **Default**: `1e-10`
- **Description**: Maximum E-value for DeepARG alignments
- **Example**: `--deeparg_arg_alignment_evalue 1e-15`

### `--deeparg_arg_alignment_overlap`
- **Type**: Number
- **Default**: `0.8`
- **Range**: 0-1
- **Description**: Minimum alignment overlap for DeepARG
- **Example**: `--deeparg_arg_alignment_overlap 0.9`

### `--deeparg_arg_num_alignments_per_entry`
- **Type**: Integer
- **Default**: `1000`
- **Description**: Number of alignments per entry for DeepARG
- **Example**: `--deeparg_arg_num_alignments_per_entry 1500`

### `--deeparg_model_version`
- **Type**: String
- **Default**: `v2`
- **Options**: `v1`, `v2`
- **Description**: DeepARG model version
- **Example**: `--deeparg_model_version v2`

### `--rgi_card_version`
- **Type**: String
- **Default**: `latest`
- **Description**: CARD database version for RGI. Use 'latest' or specify a version number. This pins `card.json` only: WildCARD (`--rgi_include_wildcard true`, the default) is always downloaded from CARD's latest release, whatever version is pinned here, so a pinned CARD is paired with the WildCARD of the download date. For a fixed pair, prepare both once and pass them with `--custom_rgi_card_db` (and `--custom_rgi_wildcard`). `latest` is resolved once per `--databases_dir`: later runs reuse the stored copy until its folder (`rgi/latest_wildcard_k61/`, or `rgi/latest/` without WildCARD) is deleted
- **Example**: `--rgi_card_version latest` or `--rgi_card_version 3.2.9`

### `--rgi_include_wildcard`
- **Type**: Boolean
- **Default**: `true`
- **Description**: Include WildCARD variants for extended allelic diversity (recommended for environmental samples). The k-mer database of the pathogen-of-origin step (`rgi kmer_query`) comes with WildCARD, so with the downloaded database and `false` that step is skipped (a warning says so)
- **Example**: `--rgi_include_wildcard true`

### `--rgi_aligner`
- **Type**: String
- **Default**: `kma`
- **Options**: `kma`, `bowtie2`, `bwa`
- **Description**: Read aligner for RGI bwt. KMA is recommended for optimal performance with CARD
- **Example**: `--rgi_aligner kma`

### `--rgi_kmer_size`
- **Type**: Integer
- **Default**: `61`
- **Description**: K-mer size for pathogen-of-origin prediction. It must be a size WildCARD provides (61 or 15); with any other the step is skipped with a warning
- **Example**: `--rgi_kmer_size 61`

### `--rgi_min_kmer_coverage`
- **Type**: Integer
- **Default**: `10`
- **Description**: Minimum number of k-mers in the called category for a pathogen-of-origin call (`rgi kmer_query -m`); a count, not a coverage
- **Example**: `--rgi_min_kmer_coverage 10`

### `--rgi_summary_min_coverage`
- **Type**: Number
- **Default**: `80`
- **Range**: 0-100
- **Description**: `rgi bwt` lists every gene with at least one mapped read; it has no detection rule. In the summaries an RGI gene counts when reads cover at least this % of its best-covered reference sequence (`Percent Coverage` in the allele table): the `*_cov<N>` columns and the plots of `RGI_REPORT`, and the RGI calls in `00_summary/`. The raw RGI tables and the existing `RGI_summary_report.csv` columns are not filtered
- **Example**: `--rgi_summary_min_coverage 60`

### `--kmarvel_min_coverage`
- **Type**: Integer
- **Default**: `90`
- **Range**: 1-100
- **Description**: K-MARVEL minimum coverage (%) of the CARD reference protein by an assembled ARG (`--coverage`)
- **Example**: `--kmarvel_min_coverage 80`

### `--kmarvel_min_identity`
- **Type**: Integer
- **Default**: `90`
- **Range**: 1-100
- **Description**: K-MARVEL minimum identity (%) of an assembled ARG to its CARD reference protein (`--identity`)
- **Example**: `--kmarvel_min_identity 95`

### `--kmarvel_min_read_length`
- **Type**: Integer
- **Default**: `100`
- **Range**: 1-199
- **Description**: K-MARVEL minimum read length in bp (`--min-length`); reads shorter than this after fastp trimming are ignored. K-MARVEL runs in short-read mode, which rejects values of 200 or more; its k-mer (6) and extension (9) sizes are fixed by that mode and not exposed
- **Example**: `--kmarvel_min_read_length 75`

---

## Functional Annotation Parameters

### `--featurecounts_multimap`
- **Type**: String
- **Default**: `primary`
- **Options**: `primary`, `all`, `none`
- **Description**: Multi-mapping policy for featureCounts gene quantification (`--contig_level_functional` branch, published to `07_functional_annotation/gene_abundance/`): `primary` counts primary alignments only, `all` counts every reported alignment (featureCounts `-M`), `none` excludes multi-mapping reads entirely. Counting is read-level (each mate counted separately), not fragment-level
- **Example**: `--featurecounts_multimap all`
- **Note**: Both aligners keep one record per read (bwa-mem3: secondary and supplementary records are dropped; bowtie2 reports one alignment per read by default), so the three settings coincide in practice; the parameter makes the counting policy explicit

### `--microbecensus`
- **Type**: Boolean
- **Default**: `true`
- **Description**: Run MicrobeCensus on the host-removed reads (when `--contig_level_functional` or `--read_level_functional` is enabled; published to `07_functional_annotation/microbecensus/`, once per sample even with both branches on) to estimate average genome size and genome equivalents, enabling copies-per-genome-equivalent (CPGE) normalization in the `07_functional_annotation/summary/` tables of both branches (the SUPER-FOCUS read backend has no CPGE — a SEED hit carries no gene length — so there its AGS/GE are only reported in `read_sample_summary.tsv`; the HUMAnN backend uses them for CPGE = RPK / GE)
- **Example**: `--microbecensus false`
- **Note**: Failure is non-fatal by design: a sample whose MicrobeCensus run fails (reads under 50 bp, too few marker-gene hits, or an estimate outside the 0.5–20 Mb plausibility window) falls back to TPM-only with empty `cpge` fields, recorded as `status = unavailable` in `summary/ags_and_ge.tsv`. Estimates need a few hundred thousand reads to be meaningful

### `--functional_cazy`
- **Type**: Boolean
- **Default**: `true`
- **Options**: `true`, `false`
- **Description**: Run run_dbcan v5 CAZy annotation on the predicted proteins (`--contig_level_functional` branch, published to `07_functional_annotation/dbcan/`): DIAMOND vs CAZy plus pyHMMER vs the dbCAN and dbCAN-sub HMM databases, consolidated into a per-gene `overview.tsv` with the per-tool calls retained, and dbCAN-sub substrate predictions in `dbCANsub_hmm_results.tsv`. The calls feed the summary tables as `db = dbcan` / `backend = run_dbcan` rows alongside the eggNOG-derived CAZy calls, plus dedicated `function_wide_cazy_dbcan_{tpm,cpge}.tsv` matrices (the two CAZy backends are never merged into one matrix — a gene called by both would double-count). Downloads the dbCAN database (~7.4 GB, `--dbcan_db`) on first use
- **Example**: `--functional_cazy false`
- **Note**: With `--functional_cazy false` the summary tables are eggNOG-only: the `cazy_dbcan` wide matrices are still written but header-only, and the `cazy_dbcan` rows in `annotated_fraction.tsv` read zero

### `--dbcan_consensus`
- **Type**: String
- **Default**: `recommended`
- **Options**: `recommended`, `any`
- **Description**: Which dbCAN calls feed the summary tables: `recommended` uses the tool's `Recommend Results` column (calls supported by at least 2 of DIAMOND / dbCAN HMM / dbCAN-sub — the dbCAN authors' guidance), `any` uses the union of the per-tool calls. The published `overview.tsv` always retains all per-tool columns regardless of this setting
- **Example**: `--dbcan_consensus any`

### `--woltka_uniq`
- **Type**: Boolean
- **Default**: `false`
- **Options**: `true`, `false`
- **Description**: Multi-mapping policy of the Woltka read-level backend. Reads are aligned to WoLr2 with the SHOGUN multi-hit Bowtie2 settings (`--very-sensitive -k 16 --np 1 --mp 1,1 --rdg 0,1 --rfg 0,1 --score-min L,0,-0.05`, the WoL/Qiita standard). By default Woltka divides a read whose reported alignments (up to 16 within the score threshold) overlap k ORFs 1/k to each, so the read totals stay equal to the number of reads assigned. With `true` such ambiguous reads are left unassigned instead (Woltka `--uniq`); how many is reported per sample in `read_sample_summary.tsv` (`reads_unassigned_ambiguous`)
- **Example**: `--woltka_uniq true`

### `--superfocus_aligner`
- **Type**: String
- **Default**: `diamond`
- **Options**: `diamond`, `mmseqs2`
- **Description**: Search backend of the SUPER-FOCUS read-level backend (`--read_level_functional superfocus`): `diamond` (DIAMOND 2.2.1 blastx) or `mmseqs2` (MMseqs2 18 easy-search). Selects which DB_90 archive is downloaded; a `--custom_superfocus_db` must contain that aligner's files. MMseqs2 builds its k-mer index for the database at every run (~13 GB RAM, ~45 s on 16 CPUs) and, in its fast mode, its result for borderline reads can vary slightly with the thread count; DIAMOND results are stable. In a single spot check MMseqs2's fast mode was also somewhat less sensitive (one 2,000-read test sample: DIAMOND 1,011 reads hit, MMseqs2 924). Identity / alignment-length / e-value thresholds are set in the `SUPERFOCUS` `ext.args` (`config/modules.config`), not as parameters
- **Example**: `--superfocus_aligner mmseqs2`

---

## Alignment Parameters

### `--read_aligner`
- **Type**: String
- **Default**: `bwamem3`
- **Options**: `bwamem3`, `bowtie2`
- **Description**: Short-read aligner for host/phiX removal and reads-to-contigs mapping (binning depth, contig coverage, gene counting; under co-assembly the same per-sample alignments also give bin depth). `bwamem3` uses [bwa-mem3](https://github.com/fg-labs/bwa-mem3) 0.15.0. It replaced `bowtie2` as the default after a benchmark on five real metagenomes ([docs/benchmarks](benchmarks/bwamem3_vs_bowtie2.md)): host removal 4.1× faster, reads→contigs mapping 3.9–6.2× faster with the alignment filter, and the same bins and GTDB species. `bowtie2` stays available as a fallback for CPUs without AVX2 and for nodes without ~75 GB RAM for the human index build. Woltka and HUMAnN always use bowtie2 with their own databases. Differences from `bowtie2`:
  - **Decontamination is strict.** A pair counts as clean only when both mates are unmapped. bowtie2 `--un-conc` kept every pair without a concordant alignment, so a pair with a single host mate survived. The `--bowtie_*` parameters do not apply; `--decontam_min_score` sets the threshold instead.
  - **Decontamination index.** It is built from the same genome FASTA files once per `--databases_dir` and stored in `<databases_dir>/bwamem3_index/phiX174_human/` (`_dense` appended with `--bwamem3_dense_sa`); later runs reuse it. Building it for a human host needs **~75 GB RAM** (a few minutes). The request is sized from the genome FASTA files (~24 bytes per base, a gzipped file counted at 4× its size; ~90 GB for the default gzipped human genome), doubles on retry and is capped by `--max_memory`. Mapping against it peaked at ~16 GB per task in the benchmark, against ~4 GB for bowtie2 (the task requests 72 GB, `process_high`, capped by `--max_memory`).
  - **Alignments to contigs.** Secondary and supplementary records are dropped, so every read keeps one record as with bowtie2. Short or divergent local hits are turned into unmapped reads (`--bwamem3_min_identity`, `--bwamem3_min_aligned_length`). The co-assembly contig index is built once and shared by the per-sample alignments (bowtie2 builds it in each one).
  - **CPU.** The bioconda bwa-mem3 build needs a CPU with AVX2 or newer (x86-64-v3, Haswell 2013+). On an older CPU the `BWAMEM3_*` tasks stop with "Illegal instruction" (exit status 132): use `--read_aligner bowtie2`.
- **Example**: `--read_aligner bowtie2`

### `--bwamem3_dense_sa`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Build the bwa-mem3 decontamination index with a denser suffix array (`-u 1`, one row in two instead of one in eight). Mapping is faster, at ~12 GB more RAM per decontamination task for a human host. Only for `--read_aligner bwamem3`.
- **Example**: `--bwamem3_dense_sa true`

### `--decontam_min_score`
- **Type**: Integer
- **Default**: `30`
- **Description**: bwa-mem3 minimum alignment score (`-T`) for a read to count as a contaminant hit. Only for `--read_aligner bwamem3`. With bwa's default scoring, 30 corresponds to ~30 matching bases. The threshold applies to each mate on its own: decontamination runs bwa-mem3 with pairing off (`-P`), because in paired mode bwa mem skips `-T` for a chosen pair and random ~20 bp host hits on overlapping mates would remove microbial reads.
- **Example**: `--decontam_min_score 40`

### `--bwamem3_min_identity`
- **Type**: Number (0–1)
- **Default**: `0.95`
- **Description**: Minimum identity, `1 - NM / (M + I + D)`, for a bwa-mem3 read-to-contig or read-to-bin alignment to count. A failing read is kept as an unmapped read. Only for `--read_aligner bwamem3`. It applies to contig depth, binning, featureCounts and co-assembly bin depth, not to decontamination. bwa mem aligns locally, so reads from genomes the assembly lacks still place short or divergent partial hits. A MAPQ cut does not remove them, because such a hit is often the read's only placement. In the bowtie2 vs bwa-mem3 benchmark ([docs/benchmarks](benchmarks/bwamem3_vs_bowtie2.md)), these hits inflated gene counts and bin depth in poorly covered samples. `0` turns the identity check off.
- **Example**: `--bwamem3_min_identity 0.97`

### `--bwamem3_min_aligned_length`
- **Type**: Integer
- **Default**: `50`
- **Description**: Minimum number of aligned bases (CIGAR `M`) for a bwa-mem3 read-to-contig or read-to-bin alignment to count; a failing read is kept as an unmapped read. Only for `--read_aligner bwamem3`; see `--bwamem3_min_identity`. Reads clipped at a contig end still count when 50 bases align. A read shorter than the threshold (a 2×50 library, or reads fastp trimmed below it) needs 80% of its length aligned instead, so short reads that align well still count while a short local hit on a long read does not. `0` turns the length check off.
- **Example**: `--bwamem3_min_aligned_length 40`

Bowtie2 parameters for read alignment during host filtering (`--read_aligner bowtie2`):

### `--bowtie_ma`
- **Type**: Integer
- **Default**: `2`
- **Description**: Match bonus for Bowtie2
- **Example**: `--bowtie_ma 3`

### `--bowtie_mp`
- **Type**: String
- **Default**: `6,2`
- **Description**: Mismatch penalty for Bowtie2 (max, min)
- **Example**: `--bowtie_mp "7,3"`

### `--bowtie_score_min`
- **Type**: String
- **Default**: `G,15,6`
- **Description**: Minimum alignment score function for Bowtie2
- **Example**: `--bowtie_score_min "G,20,8"`

### `--bowtie_k`
- **Type**: Integer
- **Default**: `1`
- **Description**: Number of alignments to report for Bowtie2
- **Example**: `--bowtie_k 2`

### `--bowtie_N`
- **Type**: Integer
- **Default**: `1`
- **Description**: Number of mismatches allowed in seed for Bowtie2
- **Example**: `--bowtie_N 0`

### `--bowtie_L`
- **Type**: Integer
- **Default**: `20`
- **Description**: Seed length for Bowtie2
- **Example**: `--bowtie_L 22`

### `--bowtie_R`
- **Type**: Integer
- **Default**: `2`
- **Description**: Number of re-seeding attempts for Bowtie2
- **Example**: `--bowtie_R 3`

### `--bowtie_i`
- **Type**: String
- **Default**: `S,1,0.75`
- **Description**: Interval function for Bowtie2 seeding
- **Example**: `--bowtie_i "S,1,0.5"`

---

## Resource Limit Parameters

Every task's request is capped at these values. With the local executor, `max_cpus` and
`max_memory` are also the run's machine-wide pool. Set them on the command line or in a
`-params-file` to change both. A `-c` config file that sets them in `params {}` changes the
per-task caps but not the pool, so it must also set
`executor { $local { cpus = ...; memory = ... } }`.
Otherwise a task asking for more than the pool fails with `Process requirement exceeds
available CPUs` (or `memory`); see manual §11.1. `-profile test` sets 2 CPUs / 6 GB / 6 h.

### `--max_cpus`
- **Type**: Integer
- **Default**: `16`
- **Description**: Maximum number of CPUs that can be requested for any single job; also the local executor's CPU pool (and queue size)
- **Example**: `--max_cpus 32`

### `--max_memory`
- **Type**: String
- **Default**: `128.GB`
- **Description**: Maximum amount of memory that can be requested for any single job; also the local executor's memory pool
- **Example**: `--max_memory 256.GB`

### `--max_time`
- **Type**: String
- **Default**: `240.h`
- **Description**: Maximum amount of time that can be requested for any single job
- **Example**: `--max_time 480.h`

---

## Advanced Parameters

### `--help`
- **Type**: Boolean
- **Default**: `false`
- **Description**: Display help text and exit
- **Example**: `--help`

### `--version`
- **Type**: Boolean
- **Default**: not set (off)
- **Description**: Display version and exit (`--version false` does not)
- **Example**: `--version`

> **Note**: Parameters are validated against `nextflow_schema.json` at startup. Any parameter not declared by the pipeline — including misspelled or removed ones — stops the run at launch, which names the parameter.

---

## Cloud & HPC Profile Parameters

These parameters are read by the execution profiles in `conf/` (`-profile aws`, `gcp`, `azure`, `slurm`) and are ignored elsewhere, except the two for Singularity and Apptainer, which apply wherever one of these engines runs. The chosen cloud profile needs a work directory in its cloud storage, given with its `--*_workdir` parameter (`--aws_workdir s3://my-bucket/work`, `--gcp_workdir gs://…`, `--azure_workdir az://…`) or with Nextflow's `-work-dir` (`-work-dir s3://my-bucket/work`); without either the pipeline exits at launch with an error.

### Singularity and Apptainer (every profile that runs them)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--singularity_cache` | — | Image cache directory of both engines. Unset: `~/.singularity/cache` with `-profile slurm`; elsewhere Nextflow's default (`NXF_SINGULARITY_CACHEDIR` / `NXF_APPTAINER_CACHEDIR`, or `singularity/` in the work directory) |
| `--singularity_run_options` | — | Extra options of the `exec` command; join with `=`: `--singularity_run_options='-B /data'` |

### AWS Batch (`-profile aws`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--aws_workdir` | *(required)* | S3 work directory, e.g. `s3://my-bucket/work` |
| `--aws_queue` | `default` | AWS Batch job queue |
| `--aws_region` | `us-east-1` | AWS region |
| `--aws_cli_path` | `/home/ec2-user/miniconda/bin/aws` | Path to the `aws` CLI on the Batch AMI |
| `--aws_job_role` | — | IAM job role ARN |
| `--aws_execution_role` | — | IAM execution role ARN |
| `--aws_volumes` | — | Container volumes for scratch space |

### Google Cloud Batch (`-profile gcp`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--gcp_workdir` | *(required)* | GCS work directory, e.g. `gs://my-bucket/work` |
| `--gcp_project` | — | GCP project id |
| `--gcp_region` | `us-central1` | GCP location |
| `--gcp_spot` | `false` | Use spot/preemptible instances |
| `--gcp_boot_disk_size` | `50.GB` | Boot disk size per VM |
| `--gcp_service_account` | — | Service account email |
| `--gcp_network` / `--gcp_subnetwork` | — | VPC network settings |
| `--gcp_private_address` | `false` | Use private IP addresses only |

### Azure Batch (`-profile azure`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--azure_workdir` | *(required)* | Blob work directory, e.g. `az://my-container/work` |
| `--azure_pool` | `auto` | Batch pool name |
| `--azure_region` | `eastus` | Azure location |
| `--azure_batch_account` / `--azure_batch_key` | — | Batch account credentials |
| `--azure_storage_account` / `--azure_storage_key` | — | Storage account credentials |
| `--azure_delete_pools` | `true` | Delete auto pools on completion |
| `--azure_vm_type` | `Standard_D4_v3` | VM type for auto pools |
| `--azure_vm_count` | `1` | Number of VMs in the auto pool, 1 or more. The pool keeps this size: it does not grow with the queue |
| `--azure_spot` | `false` | Use spot VMs instead of dedicated ones |

### SLURM (`-profile slurm`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--slurm_queue` | — | Default partition; unset, no partition is named and SLURM uses the cluster's own default |
| `--slurm_queue_short` / `--slurm_queue_long` | — | Partitions for the tasks that ask for up to 8 h and for more than 24 h (label time times the attempt); unset, `--slurm_queue` |
| `--slurm_queue_download` | — | Partition for the database downloads, for clusters where only some nodes reach the internet; unset, by time as above |
| `--slurm_account` | — | Account for job submission |
| `--slurm_cluster_options` | — | Other `sbatch` options for every job; join with `=`: `--slurm_cluster_options='--qos=long --constraint=avx2'` |
| `--slurm_queue_size` | `100` | Executor queue size (jobs queued or running at once) |

Step-by-step guide: [`deployment.md`, HPC Clusters (SLURM)](deployment.md#hpc-clusters-slurm).

---

## Parameter Usage Examples

### Minimal Run
```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker
```

### Full Pipeline with Custom Parameters
```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    --taxonomic_profiler kraken2 \
    --include_binning true \
    --binners semibin,metabat2 \
    --args_oap_prediction true \
    --contig_tax_and_arg true \
    --bin_min_completeness 70 \
    --bin_max_contamination 5 \
    --semibin_env_model human_gut \
    --max_cpus 32 \
    --max_memory 256.GB \
    -profile singularity
```

### Using Custom Databases
```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --taxonomic_profiler kraken2 \
    --custom_kraken_db /shared/db/kraken2 \
    --include_binning \
    --custom_checkm2_db /shared/db/checkm2.dmnd \
    --custom_gtdbtk_db /shared/db/gtdbtk/release232 \
    --databases_dir /shared/databases \
    -profile docker
```

---

*BugBuster v2.1.0dev - Complete Parameter Reference*
