# Changelog

All notable changes to BugBuster will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

Two tables of `00_summary/tables/` change: the KO names of `function_contig_ko` and `function_contig_long` are filled in. On `-resume` the steps that draw figures run again: `READS_REPORT`, `TAXONOMY_REPORT`, `TAXONOMY_PHYLOSEQ`, `BLOBPLOT`, `ARG_BLOBPLOT`, `BIN_QUALITY_REPORT`, `BIN_TAX_REPORT` and `RESULTS_SUMMARY`. The tables and the plotted values of the figures (`.csv`) do not change.

### Added

- **Results summary, how to interpret**: each section of the HTML report and the PDF has a "How to interpret" box (what the value means, what makes it high or low, what not to conclude), and the overview has a short key to the four ARG tiers. Sentences of the reports that the boxes now say were removed.
- **Results summary, takeaway**: a section starts with one sentence made by a fixed rule from the tables, such as the range of the samples' acquired ARG load or how many samples reach the report's depth limits. It makes no claim about health or cause, and is left out when the values are missing.
- **Results summary, KO names**: the KOs of the contig function tables (`description` of `function_contig_ko`, `term_description` of `function_contig_long`) have names, from KEGG's list as KofamKOALA gives it (2026-12-31), shipped as `assets/report/ko_names.tsv.gz` with its source and terms. A KO the list lacks stays blank. EC and Pfam terms, the read-level tables and `07_functional_annotation/` are unchanged.

### Changed

- **Figures, colours and type**: the run summary's figures, the stage figures and the report pages have new palettes in place of Okabe-Ito and viridis: seven category colours that stay apart under simulated colour blindness, with a marker shape each, and one colour scale per kind of data (blue for taxonomy and MAGs, brown for ARGs and metals, purple for functions). ARG tiers and MAG quality run from dark to light. Red marks only low depth, cutoffs and failed checks. A cell without a detection is white.
- **Results summary, figures**: heatmaps show values in their own unit on a log scale (not log10 numbers), draw at most 60 rows (the caption says so, the `.csv` holds all) and become bar charts when there is one sample. ARG tiers are a colour strip in place of `[T1]` in the gene names, MAGs are labelled by genus first, and the contigs without a host are left out of the host figure when they would squeeze the others (the caption gives their number). Sample names are shown up to 80 samples; above that the caption names the low-depth ones. No text is under 6 pt.
- **Results summary, language**: the sentences of the HTML report, the PDF, `README.md`, `LLM_GUIDE.md` and the data dictionary are written for a reader who did not build the pipeline. They no longer name command-line flags or column names (exact names stay in the data dictionary, the table descriptions and one list of settings, "Settings" in the report's Methods), earlier versions of the pipeline, or methods it does not use. Text about a tool is printed only when the tool ran; the stages without results are in one sentence, "Did not run: ...". The data dictionary lists the columns the run's tables have. Methods and caveats are shorter. Profiles are named in words ("sylph with database gtdb_r232").

### Fixed

- **Results summary, report text**: the PDF no longer starts with an almost blank page (its contents are on the title page); two semicolons missing from the PDF's SARG and Methods text are back; long names in PDF tables also wrap after ":", "/" and ";", so "aminoglycoside:aminocoumarin" is no longer printed over the next column; counts of one are written in the singular in the HTML and the PDF ("1 lies inside an integron").
- **Results summary, figures**: the method UpSet figure shows the number of genes per method (the counts were white on white) and its axis label is no longer cut; the depth labels of the read-fate figure do not overlap, and its interactive version draws the depth lines its caption describes; the method agreement figure writes categories without underscores ("T4 mutation dependent") and draws no outline for an empty part. The figures' source CSV files keep the codes of the tables.
- **Results summary, report tables**: the tier 2 table has one row per sample and gene (a gene with two alleles was listed twice; with RGI as the primary method the row has the gene's reads and RPKM summed over its ARO terms); the tables of reads on the assembly, MAG abundance, MAG clusters and SARG hits mapped to CARD show the sample metadata only as the `--group-by` and `--order-by` columns, as the other tables do; the PDF's sequencing depth table no longer loses ARGs-OAP's half-depth ratio when there are grouping columns (it leaves out the reads a gene needs, which the HTML shows). The files in `tables/` keep every row and column.
- **Results summary, co-assembly groups**: with thousands of samples in `--coassembly_group_by`, a group could read as not found, and its files were then laid out as a per-sample assembly's.

## [2.0.0] - 2026-12-30

### Upgrading from 1.1

What a run of 1.1 must change to run on this version, one line per breaking change; the
bold label names the full entry below (search for it).

- **Nextflow 25.10.0 or later** (was 24.04.0), with nf-schema 2.7.3. *Breaking (Nextflow version)*, Changed.
- **Default taxonomic profiler is sylph** (was sourmash): it downloads the 20 GB sylph database; add `--taxonomic_profiler sourmash` to continue a series of sourmash results. *Breaking (default taxonomic profiler)*, Changed.
- **Default aligner is bwa-mem3** (was Bowtie2): its human index needs ~75 GB RAM to build and a CPU with AVX2; use `--read_aligner bowtie2` otherwise, and add it to keep using a Bowtie2 `--custom_decontamination_index`. *Breaking (default aligner)*, Changed.
- **Sample names**: names that read as numbers or missing values (`001`, `NA`, `true`), names containing `__` or ending in `_`, and `coassembly` / `multisample` stop the run at launch; rename such samples (`S001`). *Breaking (samplesheet)*, Changed.
- **`-c` configs naming processes**: in `withName` selectors `FASTP` is now `NFCORE_FASTP`, `FASTP_SINGLETON` is `NFCORE_FASTP_SINGLETON`, and `PRODIGAL_CONTIGS` is replaced by `NFCORE_PYRODIGAL`. `METAWRAP` (now `BINETTE`), `NT_BLASTN` (now `METABULI_CLASSIFY`), `BEDTOOLS` (now `BIN_DEPTH`), `PRODIGAL_BINS` and `DEEPARG_BINS` no longer exist. *Breaking (`-c` configs naming nf-core processes)*, Changed.
- **GTDB-Tk takes only GTDB R232 data**: delete a cached R220 `databases/gtdbtk/` or pass an R232 directory with `--custom_gtdbtk_db`, and drop `gtdbtk_db: release_220` from params files (only `release_232` is accepted). *Breaking (GTDB-Tk databases)*, Changed.
- **Databases are stored under `<databases_dir>/<database>/<key>/`**: databases downloaded by 1.1 (no `<key>/` level) are not found; pass them with `--custom_*` or delete them and let the pipeline download again. *Databases are stored once and reused across runs*, Changed.
- **Bin refinement is Binette** (was MetaWRAP): refined bins are `refined_bins/<sample>_binette_bins/binette_binN.fa`; `--metawrap_completeness` / `--metawrap_contamination` still work, with a warning, as `--bin_min_completeness` / `--bin_max_contamination`. *Breaking (bin refinement)*, Changed.
- **SemiBin2 bins a co-assembly with a pre-trained model** (was trained on the co-assembly), so its bins change: add `--semibin_coassembly_mode train_self` to keep the 1.1 method. *SemiBin2 bins a co-assembly with a pre-trained model*, Changed.
- **Contig taxonomy is Metabuli** (was megablast against NCBI nt): `--blast_db`, `--custom_blast_db`, `--taxdump_files` and `--custom_taxdump_files` are removed (a run that passes one stops); use `--custom_metabuli_db` for a local database. *Breaking (contig taxonomy)*, Changed, and *Breaking* (megablast), Removed.
- **Bin-level ARGs** come from the assembly's DeepARG run split by bin: the per-bin files keep their paths, with other content. *Breaking (bin-level ARGs)*, Changed.
- **Gene calling output moved** from `05_arg_prediction/contig_level/prodigal/` to `07_functional_annotation/gene_calling/`. *Breaking (output layout)*, Changed.
- **Co-assembly CheckM2 and GTDB-Tk reports moved** to `04_binning/coassembly/quality/checkm2/` and `04_binning/coassembly/taxonomy/gtdbtk/`. *Breaking (output layout)*, Changed.
- **Other outputs that moved**: the reads report with the classified fraction is `02_taxonomy/tables/Reads_report_taxonomy.csv` (`01_quality_control/summary/Reads_report.csv` holds the QC counts only); ARGs-OAP's folder is `args_oap/<sample>_args_oap/` (was `<sample>_args_oap_s1_out/`); the blob plots are one per assembly, `<assembly>_Phylum_blob_plot.*` and `<assembly>_ARG_blob_plot.*`. *Two `Reads_report.csv` written to one path*, Fixed; *ARGs-OAP 3.2.4 → 4.0.0* and *Blob plots per assembly*, Changed.
- **MEGAHIT's unfiltered contigs, bins before Binette**: add `--publish_intermediates` if you use them. *Breaking* (published files), Changed.
- **`-c` files that size the local pool**: `executor { cpus; memory }` becomes `executor { $local { cpus; memory } }`. *Breaking* (local pool in `-c` files), Changed.
- **SLURM partition**: `--slurm_queue` has no default any more (was `normal`), so jobs go to the cluster's own default partition; add `--slurm_queue normal` to keep the old one. A task's partition now follows the time it asks for. *SLURM partitions*, Changed.
- **`--azure_max_vms` is removed**: drop it; `--azure_vm_count` is the size of the Azure pool. *Breaking* (Azure), Changed.
- **`-profile conda` is removed**: use `docker`, `singularity`, `apptainer` or `podman`. *Breaking* (conda), Removed.
- **KARGA and KARGVA are removed**: drop `--karga_db`, `--kargva_db`, `--custom_karga_db` and `--custom_kargva_db` from params files; `--read_arg_prediction` now runs ARGs-OAP only (use `--args_oap_prediction`). *Breaking* (KARGA and KARGVA), Removed.
- **MetaCerberus is removed**: drop `--contig_level_metacerberus` and the `--metacerberus_*` options; `--contig_level_functional` is the contig annotation branch. *Breaking* (MetaCerberus), Removed.

### Added

- **`--slurm_queue_download` and `--slurm_cluster_options`** (roadmap Phase 38f): a partition for the database
  downloads, for clusters where only some nodes reach the internet, and extra `sbatch` options for every job
  (`--slurm_cluster_options='--qos=long --constraint=avx2'`).
- **SLURM guide** in `docs/deployment.md` (roadmap Phase 38f): site settings, a job script for the run, partitions
  and time limits, image cache, clusters without internet access; new SLURM cases in `docs/troubleshooting.md`. CI
  runs `-profile slurm` on a one-node SLURM (`tests/bin/test_slurm_profile.sh`).
- **Metal and biocide resistance genes per MAG** (`--metal_biocide_mags`, off by default; needs `--include_binning`
  and `--metal_biocide_contigs`, checked at launch; roadmap Phase 36d). No search of its own: the new process
  `METAL_BIOCIDE_MAG_REPORT` takes the rows of `Contig_metal_biocide_genes.tsv` whose contig is in a refined bin
  and writes `05_arg_prediction/bin_level/metal_biocide/Mag_metal_biocide_genes.tsv` (one row per bin and gene) and
  `Mag_metal_biocide_counts.tsv` (genes per bin and class). The flag also labels the contigs with their bin, which
  until now needed `--contig_tax_and_arg` or `--arg_bin_clustering`, so the contig table has its `bin` column in a
  run with binning and the contig flag alone. The summary gains `metal_biocide_mags` (each gene with the MAG's
  quality tier, GTDB-Tk classification and, with `--dereplicate_mags`, its cluster) and the `mags` columns
  `n_metal_genes` and `n_biocide_genes`. Genes on unbinned contigs stay in the contig table only. Runs without the
  option keep every output as before.
- **Report section "Metal and biocide resistance"** (roadmap Phase 36d), in the HTML report and the PDF when any
  of `--metal_biocide_reads`, `--metal_biocide_contigs` or `--metal_biocide_mags` ran, each part only for a level
  that ran. Reads: the new figure `metal_biocide_read_heatmap` (copies per cell by compound and sample), the class
  totals per sample and the most abundant genes. Contigs: the new figure `metal_biocide_contig_heatmap` (genes by
  compound and assembly), the genes with the source that found them, their plasmid / virus call, integron and
  nearest IS element, the co-occurrence with ARGs and the identity bands; the text says when geNomad,
  IntegronFinder or ISEScan did not run, which is not the same as finding none. MAGs: the genes per MAG. In the
  figures a gene with several compounds counts in full under each (rows do not add up to the class totals), a
  metal is an element name or a compound of a metal-only gene and any other compound a biocide compound, the antimicrobial drug classes that
  multidrug pumps typed as biocide also carry are left out (the tables keep them), and the acid-resistance genes
  PanRes classes as biocide are shown under `Acid` with a sentence that says what they are. Each sample page gains
  the sample's class totals, status and genes. README.md and LLM_GUIDE.md describe the section and give recipes.
  No Attention item is raised.
- `samples_qc` gains `metal_biocide_read_status` with `--metal_biocide_reads` (`ok`, `no_hit`, `not_normalised`;
  blank where the stage did not run): the class totals are blank both for a sample the stage did not run on and
  for one ARGs-OAP could not normalise.
- **Metal and biocide resistance genes in the reads** (`--metal_biocide_reads`, off by default; needs no assembly
  and no other option; roadmap Phase 36c). ARGs-OAP 4.0.0 at its defaults with the 748 metal / biocide proteins of
  PanRes 3.0.0 as a custom database (`--panres_db`, `--custom_panres_db`), in copies per cell and per 16S copy per
  gene. With `--args_oap_prediction` each sample takes the SARG run's read, 16S and cell estimates and stage one
  runs with `--skip`; without it stage one makes them. Results in
  `05_arg_prediction/read_level/metal_biocide/<sample>_metal_biocide_args_oap/` and
  `05_arg_prediction/read_level/metal_biocide_summary/` (`metal_biocide_read_genes.tsv`,
  `metal_biocide_read_cells.tsv`). The summary gains `metal_biocide_read_long` and the `samples_qc` columns
  `metal_copies_per_cell`, `biocide_copies_per_cell`, `metal_copies_per_16S` and `biocide_copies_per_16S` (a gene
  of class metal+biocide counts in both). The subset was kept after a comparison with the whole of PanRes as the
  database on three samples: the whole database lowered the totals by 1-7 % (metal) and 5-26 % (biocide), nearly
  all of it to 296 MegaRes-derived PanRes entries with no resistance type (half or less under the name of the gene
  that lost the reads, the rest, up to 3 % and 10 % of a sample's copies, under another name); proteins typed as
  antimicrobial only took at most 0.6 % and 2.8 % of the copies. None of these genes enters an ARG table, tier or
  count; the SARG run's tasks and outputs are unchanged. Runs without the option keep every output as before.
- **Metal and biocide resistance genes on the contigs** (`--metal_biocide_contigs`, off by default; needs an
  assembly; roadmap Phases 36a/36b). Two sources, joined by Pyrodigal gene: AMRFinderPlus's stress genes of subtype
  METAL or BIOCIDE (the flag turns AMRFinderPlus on) and DIAMOND 2.1.13 `blastp --very-sensitive` against the 748
  metal / biocide proteins of PanRes 3.0.0 (new registry entry `--panres_db v3.0.0`, 19 MB from Zenodo, each file
  checked by md5; `--custom_panres_db` takes a directory of the PanRes files), the best hit kept at
  `--metal_biocide_min_identity` (90) and `--metal_biocide_min_coverage` (80). Results in
  `05_arg_prediction/contig_level/metal_biocide/<sample>/` and
  `05_arg_prediction/contig_level/summary/Contig_metal_biocide_genes.tsv`, which adds the bin, geNomad's call, the
  integron, the nearest IS element and the ARG genes on the same contig, each from the tool that ran; with
  `--isescan_prediction` ISEScan also reads the contigs of these genes (`<sample>.isescan_contigs.tsv`, written by
  the new `ISESCAN_CONTIG_SUBSET`, which takes `ARG_CONTIG_SUBSET`'s place in such a run), and
  `arg_contig_is_elements` keeps counting the ARG-bearing contigs. ISEScan's E-values depend on its input's size, so
  with both flags an IS element close to its cutoff can change on an ARG-bearing contig (127 of 129 elements
  unchanged on six assemblies); a run without the flag keeps its ISEScan input, tables and cached tasks. The summary gains `metal_biocide_contig`,
  `metal_biocide_cooccurrence` (a gene an ARG tool itself calls is marked and does not count) and
  `metal_biocide_contig_identity` (genes at 50-70, 70-90 and >= 90 % identity). Metals and biocides are two
  classes; none of these genes enters an ARG table, tier or count. Runs without the option keep every output as
  before.
- **One report page per sample** (roadmap Phase 34f). The HTML report gains `report/samples.html`, the list of
  samples, and `report/samples/<sample>.html`: the sample's read counts, sequencing depth with its ARG rarefaction
  curve, alpha diversity, most abundant taxa and watchlist taxa per profiler, read-level resistance genes
  (tier 1 first), SARG subtypes, and the Attention items that name it. Every value is a cell of a table the
  summary already writes; the two graphics are drawn inside the page, so `figures/` gains no file. A sample name
  in a table of the report links to its page. The PDF has no per-sample part, and no table changes.
- **Diversity and ARG sequencing depth in the results summary** (roadmap Phase 34e). Three new tables, computed by
  the summary from files it already reads (no new process, and the same values in a merge of batches):
  `diversity` (one row per sample and method: each profiler's species and each read-level ARG method's genes, with
  richness, Shannon, Gini-Simpson, Hill numbers of order 1 and 2 and Pielou's evenness), `sequencing_depth` (one
  row per sample: clean read pairs, Nonpareil's values and, per read-level ARG method, `arg_richness_<method>`,
  the half-depth ratio `arg_saturation_<method>` and the detection limit `arg_detection_reads_<method>`) and
  `arg_rarefaction` (the expected genes at 5 % to 100 % of the reads). ARGs-OAP's curve is a binomial thinning of
  each SARG subtype's read hits; K-MARVEL's and RGI's come from a coverage model at the sample's mean read length,
  which is less exact. Each method is counted after the summary's own cutoff (K-MARVEL's `--kmarvel_min_coverage`,
  `--rgi_summary_min_coverage`, `--summary_args_oap_min_hits`). New figure `arg_rarefaction_curves` (static and
  interactive) and a new report section, Sequencing depth, which also takes the Nonpareil curves from the
  overview. New parameter `--summary_min_arg_saturation` (0.8; 0 turns it off): samples whose ARGs-OAP
  ratio is below it are listed under Attention as "ARG sequencing depth". The K-MARVEL and RGI ratios are model
  estimates that read low against real subsamples: they are reported but raise no Attention item. `samples_qc` and every other existing table
  are unchanged.
- **mOTUs as a taxonomic profiler** (`--taxonomic_profiler motus`, alone or in a list such as `sylph,motus`;
  roadmap Phase 34d). `MOTUS_PROFILE` runs mOTUs 4.1.0 (`motus profile`, 8 CPUs, 20 GB) on R1 and R2 of the
  clean reads and publishes each sample's counts, relative abundance, marker gene cluster table and log under
  `02_taxonomy/motus/`; the alignment is not kept. The database is the mOTUs marker gene database 4.1
  (`--motus_db v4.1`: 5.6 GB download, size and md5 checked, 9.1 GB stored under `<databases_dir>/motus/v4.1/`) or
  a local copy (`--custom_motus_db`, the directory that holds `db_mOTU/`; the launch stops when `db_mOTU/` or its
  `db_mOTU.downloaded` file is missing). `--motus_min_marker_genes` (`-g`, 3) and `--motus_count_mode` (`-y`,
  `INSERT_SCALED`) are mOTUs' defaults; the count mode also changes mOTUs' relative abundances, so keep one
  mode within a study. Mates must carry the same read name (mOTUs' own check; a task with `<read>.1` /
  `<read>.2` names fails with what to do). What differs from the other profilers:
  - mOTUs counts read pairs on marker genes only, a small share of a sample (0.08 to 0.45 % of the reads when
    measured). Its `Classified` is the share of those marker-gene inserts assigned to a mOTU, not a share of
    reads, and is not comparable with another profiler's. Its plot in `02_taxonomy/figures/` is
    `motus_assigned_marker_inserts`.
  - `Reads_report_taxonomy*.csv` gains `Marker inserts` and the summary's `samples_qc` gains
    `motus_marker_inserts`: the number of inserts a sample's profile rests on. A profile on few inserts (about
    1,800 on a 2 M-pair sample, with 23 to 36 % unassigned) is low-confidence; there is no threshold and no flag.
  - Abundance in the OTU table and the summary is the share among the assigned mOTUs. Rows are mOTU ids: two
    mOTUs can carry one species name. `motus_<db>_read_counts.tsv` and the summary's `motus_count` column
    (in place of `est_read_pairs`) hold mOTUs' own counts.
  - The taxonomy is the GTDB release of the mOTUs database (R226 for `v4.1`), which can differ from the release
    of another profiler's database in the same run.
  - With mOTUs as the primary (first listed) profiler, the read-fate figure has no "classified" panel.
  - A sample with no read on a marker gene gets header-only tables (mOTUs itself stops with an error there).
  A run that does not list `motus` keeps every output; in its summary only the list of
  `--taxonomic_profiler` values in `LLM_GUIDE.md` names it.
- **Several taxonomic profilers in one run** (`--taxonomic_profiler sylph,kraken2`; roadmap Phase 34c). The
  option takes a comma-separated list of `sylph`, `kraken2`, `sourmash` and `motus`: every listed profiler runs on the
  same clean reads and keeps its own files under `02_taxonomy/`, its own summary tables and its own report
  section. Nothing is combined across profilers. The first listed is the primary one and keeps every name of a
  one-profiler run; each further profiler gets `02_taxonomy/tables/Reads_report_taxonomy_<profiler>.csv`, the
  summary tables `taxonomy_<profiler>_long`, `taxonomy_<profiler>_<rank>_wide`,
  `taxonomy_<profiler>_species_prevalence` and `watchlist_<profiler>`, the `samples_qc` columns
  `n_species_<profiler>`, `shannon_<profiler>`, `classified_fraction_<profiler>` and `taxonomy_db_<profiler>`,
  its figures (`taxonomy_<profiler>_*`, `watchlist_<profiler>`) and a report section and page
  "Taxonomy (<profiler>)". A list writes `pipeline_info/taxonomic_profilers.tsv` (profiler, database, primary).
  The read-fate figure, the overview's classified fraction and the candidate hosts use the primary profiler.
  Launch stops on a name listed twice, an unknown name, `none` in a list and, with `--create_phyloseq_rds`, two
  listed profilers with the same database label. Merging results directories into one summary still needs the
  same primary profiler and database in all of them; a further profiler run against different databases is
  left out of the merged summary with an Attention item. A run with one profiler publishes the same paths,
  tables and report pages as before.
- **RGI on the contig genes** (`--rgi_contig_prediction`, off by default; needs an assembly; roadmap Phases
  34a/34b). RGI 6.0.8 (`rgi main`, protein mode; new local module `RGI_MAIN`) runs on each assembly's Pyrodigal
  proteins against CARD with BLAST as the aligner: Perfect and Strict hits, no Loose hits and no nudge. Protein
  mode on the shared gene calling found the genes of RGI's contig mode (to within 0-3 per assembly in Phase 34a)
  for less time, and BLAST the 1-32 genes per assembly DIAMOND's sequence masking misses. Its table goes to
  `05_arg_prediction/contig_level/rgi/<sample>/<sample>.rgi_main.txt`. With `--contig_tax_and_arg` its hits join
  `Contig_tax_and_arg_prediction.tsv` by Pyrodigal gene (the `rgi_*` columns after AMRFinderPlus'; a gene only RGI
  calls adds a row), and the summary gains `arg_contig_rgi` (each hit with its CARD ARO, identity, and the gene
  and tier of the read-level calls); `arg_contig_method_overlap` then names the tools that call each gene joined
  by `+` (`deeparg+amrfinderplus+rgi`, `deeparg+rgi`, `rgi`, ...) with `rgi_drug_class`, and exists for DeepARG
  and RGI without AMRFinderPlus; `arg_contig_amrfinderplus` gains `found_by_rgi`. Results directories without RGI
  on the contigs keep `both` / `deeparg_only` / `amrfinderplus_only`. Most genes only RGI reports are Strict hits
  at low identity (median 40 % in Phase 34a, against 98 % for genes another tool also calls), so its hits do not
  select contigs for ISEScan, and the report says so. It reads the CARD database of `--rgi_prediction`
  (`--rgi_card_version`, `--custom_rgi_card_db`); about 0.016 CPU-hours per Mbp, under 2 GB. Runs without the
  option keep every output as before.
- **IS elements near the contig ARGs** (`--isescan_prediction`, off by default; needs an assembly and an ARG tool on
  the contigs, `--contig_tax_and_arg`, `--arg_bin_clustering` or `--amrfinderplus_prediction`; roadmap Phases 32a/32b,
  issue #84). ISEScan 1.7.3 (nf-core `isescan`) runs on the contigs of each assembly that carry a DeepARG hit or an
  AMRFinderPlus AMR row (new `ARG_CONTIG_SUBSET`), not on whole assemblies (about 26 h per Gbp at 8 CPUs in Phase
  32a; the ARG-bearing contigs were 7-8 % of the bases, with the same elements). Results in
  `06_contig_taxonomy/isescan/<sample>/`, and the summary gains `arg_contig_is_elements` (elements on those contigs
  per family). With `--contig_tax_and_arg`, each ARG gene gets the nearest IS element on its contig
  (`is_nearest_family`, `is_nearest_type`, `is_distance_bp`), and `arg_contig_mobile` counts the ARG genes within
  5 kb of one (`arg_genes_near_is`); `arg_contig_amrfinderplus` also carries the integron and IS columns. Runs
  without the option keep every output as before.
- **Integrons on the contigs** (`--integronfinder_prediction`, off by default; needs an assembly; roadmap Phases
  32a/32b, issue #83). IntegronFinder 2.0.5 (nf-core `integronfinder`, default mode, one CPU, 24 h × attempt) runs
  on each assembly's contigs; results in `06_contig_taxonomy/integronfinder/<sample>/`, and the summary gains
  `contig_integrons` (complete integrons, In0 and CALIN per assembly). With `--contig_tax_and_arg`, the ARG genes
  inside an integron get `integron_id` / `integron_type` in `Contig_tax_and_arg_prediction.tsv` and
  `arg_contig_mobile` counts them (`arg_genes_in_integron`; the table now holds every batch with geNomad or
  IntegronFinder, each tool's columns blank for a batch without it). `--local-max` is not used (only weak CALINs on
  the Phase 32a assemblies); the module's `MPLCONFIGDIR` container option is kept. A class 1 integron from NCBI
  (OQ116833.1) is the test fixture. Runs without the option keep every output as before.
- **AMRFinderPlus on the contigs** (`--amrfinderplus_prediction`, off by default; needs an assembly; roadmap
  Phases 32a/32b, issue #82). AMRFinderPlus 4.2.7 (nf-core `amrfinderplus/run`, patched for combined mode,
  `amrfinderplus-run.diff`) runs on each assembly's contigs together with their Pyrodigal proteins and GFF
  (`-n -p -g`, `--annotation_format prokka`), with `--plus` and no `--organism`, so allele names and exact
  matches of the nucleotide sequence are kept. Its table and argNorm's CARD mapping of it (`ARGNORM_AMRFINDERPLUS`;
  the ARGNORM module now takes `amrfinderplus`) go to `05_arg_prediction/contig_level/amrfinderplus/<sample>/`.
  With `--contig_tax_and_arg`, its AMR rows join `Contig_tax_and_arg_prediction.tsv` by Pyrodigal gene (the
  `amrfinderplus_*` columns; a gene only AMRFinderPlus calls adds a row with the DeepARG columns empty), and the
  summary gains `arg_contig_amrfinderplus` (each AMR gene with its CARD ARO, gene and tier) and
  `arg_contig_method_overlap` (the genes DeepARG, AMRFinderPlus or both call). The database is a new registry
  entry, `--amrfinderplus_db` (`2026-10-29.1`, default, or `2025-12-03.1`): `FORMAT_AMRFINDERPLUS_DB` downloads
  NCBI's folder of that version and indexes it in the AMRFinderPlus image (`amrfinder_update` would fetch the
  latest), into `<databases_dir>/amrfinderplus/<version>/`; `--custom_amrfinderplus_db` takes an indexed
  `<version>/` folder, a Bakta database's `amrfinderplus-db/<version>/` included. Runs without the option keep
  every output as before (the contig table's new `gene_id` column aside, see Changed).
- `pipeline_info/software_versions.yml` lists the tools that download and format each
  database (`FORMAT_*` / `DOWNLOAD_*`: wget, tar, gzip, xz, bzip2, unzip, DIAMOND,
  makeblastdb, amrfinder, as each process runs them; issue #24). The versions are stored
  with the database and re-emitted when a later run reuses it. A database stored by an
  earlier version is still reused (nothing downloads again); its process shows
  `versions: not recorded (database stored by an earlier run)`.
- `CITATIONS.md`: the references of every tool and database the pipeline can run, by
  pipeline step, linked from the README and the manual (issue #25). It is written by
  `tests/bin/make_citations.py` from the report's curated references
  (`assets/report/tool_references.tsv`, which gains a `section` column, and
  `references.yml`), and `tests/bin/test_tool_references.sh` fails when it differs.
- **argNorm: ARGs-OAP and DeepARG hits mapped to CARD** (roadmap Phase 27b).
  argNorm 1.1.0 (`quay.io/biocontainers/argnorm:1.1.0--pyhdfd78af_0`, local
  module `ARGNORM`) maps every ARGs-OAP stage two hit (`ARGNORM_SARG`, on
  `blastout.filtered.txt`; the ARGs-OAP 4.0.0 header row is dropped first) and
  every DeepARG contig hit (`ARGNORM_DEEPARG`, on `.mapping.ARG`) to a CARD ARO,
  with the RGI cut-off of the mapping and the drug classes. Its mapping tables
  ship in the package: no database. They run whenever ARGs-OAP or the contig
  DeepARG step runs; outputs in
  `05_arg_prediction/read_level/args_oap/argnorm/<sample>.args_oap.argnorm.tsv`
  and `05_arg_prediction/contig_level/deeparg/<assembly>/<assembly>.deeparg.argnorm.tsv`.
  The run summary gains `arg_sarg_card` (per sample, SARG subtype and CARD ARO:
  read hits, CARD gene and gene family, tier, drug classes, and whether the
  sample x gene counts as a detection) and `arg_deeparg_card` (every DeepARG hit
  with its CARD ARO, gene, tier, drug classes and bin), with a sentence each on
  the SARG and contig ARG pages. Loose mappings, which often name a homolog, are
  kept and flagged (`NA_loose_mapping`) and get no tier.
- **`--summary_args_oap_min_hits`** (default 3): the strong (Perfect, Strict or
  Manual) argNorm hits a sample x CARD gene needs to count as an ARGs-OAP
  detection in the method comparison.

- **Run-level MAG dereplication** (`--dereplicate_mags`, off by default; needs
  `--include_binning` and at least two `--binners`). galah 0.6.2 (skani
  0.4.0; `quay.io/biocontainers/galah:0.6.2--hfa8f182_0` and its depot sif)
  clusters the refined MAGs of every assembly of the run at
  `--dereplicate_ani` (95 % by default, 80-100) and picks each cluster's
  representative by completeness − 5 × contamination from Binette's CheckM2
  reports (the representatives dRep chooses; Phase 18a). CoverM 0.8.0
  (strobealign 0.17.0; `quay.io/biocontainers/coverm:0.8.0--h750ce8b_0` and its
  depot sif) then maps each sample's read pairs to the representatives (≥ 97 %
  identity) for their relative abundance, mean and trimmed mean depth and
  covered fraction. Outputs in `04_binning/dereplicated/`
  (`mag_clusters.tsv`, `representatives/`, `abundance/<sample>_coverm_genome.tsv`).
  The run summary gains `mag_clusters` (each MAG's cluster, representative,
  cluster size and ANI) and `mag_cluster_abundance` (each representative's
  share of every sample's reads, mean and trimmed mean depth, covered
  fraction), a "Run-level clusters" part of the MAGs page and the caveats in
  README / LLM guide; galah, skani, CoverM and strobealign join the methods'
  references. With or without `--multisample_binning`, in either assembly
  mode. The clusters cover the run's samples only: a study processed in
  several runs dereplicates downstream. Runs without the option keep every
  output as before.
- **Multi-sample binning** (`--multisample_binning`, off by default; per-sample
  assembly mode, needs `--include_binning`, `metabat2` in `--binners` and
  `--read_aligner bwamem3`). MetaBAT2 bins each assembly with one depth column
  per sample of its group: each sample is aligned once more (bwa-mem3, the
  per-sample alignment's filters) to the concatenation of its group's
  assemblies (contigs named `<sample>:<contig>`), and the concatenation's jgi
  depth table is split back per assembly. `--multisample_group_by <column>` of
  `--sample_metadata` forms the groups, with the rules of
  `--coassembly_group_by` (`pipeline_info/multisample_groups.tsv`); without it
  the run is one group, and a one-sample group is binned as before. A launch
  warning when a group has more than 20 samples (the concatenation's index
  memory, and reads of a genome assembled in several samples split between
  its copies). SemiBin2, COMEBin, the MAG depth (BIN_DEPTH) and featureCounts
  keep the sample's own alignment: the concatenation's depths are competitive
  and serve MetaBAT2 only. Nothing new is published apart from the group table;
  bins change where MetaBAT2's do. On 4 samples (Phase 18a benchmark,
  `docs/benchmarks/multisample_binning_2026.md`): CheckM2 high-quality refined
  bins 27 → 29, MIMAG high 3 → 4, the same 31 species, for one extra alignment
  per sample (~40 % more alignment-plus-binning CPU). Runs without the option
  keep every output as before.
- **Sequencing coverage with Nonpareil** (`--nonpareil`, on by default).
  Nonpareil 3.5.5 (k-mer mode; `quay.io/biocontainers/nonpareil:3.5.5--r44h077b44d_2`
  and its depot sif, with the Nonpareil R package 3.5.3) runs on R1 of each
  sample's clean reads, and the R package's `Nonpareil.curve` fit gives the
  estimated coverage at the sequenced depth, the diversity index Nd and the
  read pairs for 95 % coverage, in `01_quality_control/nonpareil/<sample>/`.
  The summary's `samples_qc` gains `nonpareil_coverage`,
  `nonpareil_diversity` and `nonpareil_depth_95pct`, the overview a coverage
  curve figure (static and interactive) and a note for samples below
  `--summary_min_nonpareil_coverage` (0.6). The values are per sample, so
  they hold in any batch; k-mer mode has no seed, so they change slightly
  from run to run. About 3 min, 5 CPU-minutes and 3 GB of transient disk per
  10 M read pairs (2 CPUs). On by default, so a default run gains these files
  and columns; `--nonpareil false` gives the outputs of before, apart from a
  "not run" row in the summary's stage list. Reads shorter than k (24 bp) are
  left out first, since Nonpareil's k-mer mode stops on them.
- **MAG chimerism check with GUNC** (`--gunc_prediction`, off by default; needs
  `--include_binning`). GUNC 1.1.1 (DIAMOND 2.1.24, Prodigal 2.6.3;
  `quay.io/biocontainers/gunc:1.1.1--pyhdfd78af_0` and its depot sif) checks
  each assembly's refined MAGs (Binette's, or the single binner's bins) for
  chimeras across lineages that CheckM2 can miss. Its maxCSS-level table goes
  to `04_binning/per_sample/<sample>/quality/gunc/<sample>_gunc_maxCSS_level.tsv`
  (co-assembly: `04_binning/coassembly[/<group>]/quality/gunc/`),
  and the summary's `mags` table gains `gunc_pass`, `clade_separation_score`,
  `contamination_portion` and `reference_representation_score` after
  `tier_basis`. A GUNC fail flags the MAG and does not change its MIMAG
  `quality_tier`. Reference: `--gunc_db progenomes_2.1` (default, 7.2 GB
  download, 13.5 GB unpacked; `gtdb_214` for GTDB release 214, 37.9 GB),
  md5-checked, stored in `<databases_dir>/gunc/<key>/`, or
  `--custom_gunc_db` (a `.dmnd` under GUNC's own file name). Runs without the
  option keep every output as before.
- **Virus quality with CheckV** (`--checkv_prediction`, off by default; needs
  `--genomad_prediction`). CheckV 1.1.1 (DIAMOND 2.1.8, HMMER 3.4;
  `quay.io/biocontainers/checkv:1.1.1--pyh106432d_1` and its depot sif) rates
  each assembly's geNomad virus contigs and proviruses: completeness, host
  contamination, closed genomes and the quality tier, in
  `06_contig_taxonomy/checkv/<sample>/<sample>_checkv/` (co-assembly:
  `checkv/coassembly/`, or `checkv/coassembly/<group>/` per group). With
  `--contig_tax_and_arg`, `Contig_tax_and_arg_prediction.tsv` gains
  `checkv_quality`, `checkv_completeness`, `checkv_contamination` and
  `checkv_provirus` after geNomad's columns, and the summary's
  `arg_contig_mobile` gains the ARG genes on virus contigs and in proviruses
  per CheckV tier (`arg_genes_viral_checkv_high`, `_medium`, `_low`,
  `_not_determined`). Database: `--checkv_db v1.5` (1.68 GB download, 6.4 GB
  unpacked with its DIAMOND index; size- and version-checked, stored in
  `<databases_dir>/checkv/v1.5/`), or `--custom_checkv_db`; CheckV only reads
  it. Runs without the option keep every output as before.
- **One co-assembly per sample group** (`--coassembly_group_by <column>`). With
  `--assembly_mode coassembly`, a column of `--sample_metadata` (the table the
  run summary reads) splits the samples into groups, and each group gets its
  own co-assembly: MEGAHIT (and BBNorm), the contig index, one alignment per
  sample against its own group's co-assembly, the pooled BAM, binning and MAG
  depth over the group's samples, contig taxonomy and ARGs, geNomad, bin-level
  ARG clustering, the contig functional branch (each sample's reads counted on
  its group's genes) and Bakta. A group's outputs go under
  `<stage>/coassembly/<label>/` (also in the folders named by the assembly,
  such as `05_arg_prediction/contig_level/deeparg/coassembly/<label>/`), the
  label being the value with characters outside `A-Za-z0-9._-` replaced by
  `_`; `pipeline_info/coassembly_groups.tsv` lists each sample's group, and the
  summary's `assembly` column holds the label. One-sample groups are allowed.
  Startup errors: the option without `--assembly_mode coassembly` or
  `--sample_metadata`, a missing column, samples with no row or no value (all
  listed), two values with the same label or labels that differ only in letter
  case, and a label equal to a sample id or
  `coassembly` or not starting with a letter or digit. Without the option
  nothing changes (one co-assembly called `coassembly`, same paths and
  files), except that every co-assembly task's input now carries the group
  fields, so `-resume` of a co-assembly work directory from an earlier release
  reruns those tasks. Keep each group's samples in one run: a group split
  across batches is co-assembled once per batch. Independent of
  `--summary_group_by`, which only groups the summary's figures.
- **Pipeline overview figure and up-to-date workflow diagrams** (docs only).
  `docs/images/bugbuster_overview.svg` (hand-written, Inter embedded, Okabe-Ito
  accents) and its PNG, rendered by `docs/images/render_overview.sh` in pinned
  containers, open README.md and docs/manual.md; they replace the README's old
  drawio diagram, which still showed KARGA/KARGVA, MetaWRAP and MetaCerberus.
  `docs/WORKFLOW_DIAGRAM.md` now has every stage with its `main.nf` gate, one
  diagram per stage (including PREPARE_DATABASES, the read-level ARG tools,
  the contig branches, SOFTWARE_VERSIONS and RESULTS_SUMMARY) and a gate
  table; `tests/bin/test_workflow_diagram.sh` (CI) fails when a process or
  subworkflow the code includes is not named there.
- **Run summary covers the assembly-based stages** (`00_summary/`): new
  tables for the six stages the summary did not read yet. Existing tables are
  unchanged; `samples_qc` gains columns at its end.
  - Assembly: `assembly_stats` (contigs, length, N50 / L50, GC, contigs kept
    by the length filter) and `assembly_read_use` (% of each sample's reads on
    the contigs and on predicted genes).
  - Binning and Bakta: `mags`, one row per refined MAG with CheckM2 quality, a
    MIMAG tier (rRNA and tRNA genes from Bakta; without Bakta at most medium),
    the GTDB-Tk lineage and Bakta's counts; `mag_abundance`, each MAG's depth
    and share of the sequenced bases per sample.
  - Contig ARGs: `arg_contig_long` (each DeepARG hit with its contig's
    Metabuli taxon, bin, MAG tier and geNomad class), `arg_contig_hosts` (ARG
    genes per host genus) and `arg_contig_abundance` (each ARG gene's reads,
    TPM and CPGE per sample, with `--contig_level_functional`).
  - Bin-level ARG clustering: `arg_mag_long` (the clusters of every MAG ARG
    gene at 90-100 % identity) and `arg_cluster_sharing` (90 % clusters in
    more than one MAG).
  - Contig-level functions: `function_contig_long` and
    `function_contig_<ontology>` (ko, cog, ec, pfam, cazy, cazy_dbcan; CPGE
    with MicrobeCensus, else TPM), named COG categories and eggNOG CAZy
    families; `samples_qc` `pct_reads_on_genes` and `func_contig_*`. Never
    merged with the read-level `function_read_*` tables.
  - `arg_gene_rpkg`, `arg_family_rpkg`, `arg_drug_class_rpkg`: the read-level
    ARG RPKM matrices per MicrobeCensus genome equivalent.
  - The README and LLM guide document every new column, the TPM / CPGE
    definitions and the caveats (MIMAG tiers, gene counts on contigs are not
    read abundance, pooled co-assembly depth, shared clusters are not evidence
    of transfer alone), and say what "relative abundance" means for each
    taxonomic profiler. The HTML report has a plain section per stage.
- **Plasmid / virus classification of contigs with geNomad
  (`--genomad_prediction`, off by default)**: nf-core `genomad/endtoend` with
  geNomad 1.13.0 (`quay.io/biocontainers/genomad:1.13.0--pyhdfd78af_0` and its
  depot sif) on each assembly, against database 1.9 (`--genomad_db`, a pinned
  Zenodo file, 0.84 GB; `--custom_genomad_db`). Outputs in
  `06_contig_taxonomy/genomad/<sample>/`. With `--contig_tax_and_arg`,
  `Contig_tax_and_arg_prediction.tsv` gains `mobile_class` (chromosome /
  plasmid / virus), `plasmid_score`, `virus_score`, `provirus` (provirus
  regions overlapping the ARG gene), `virus_taxonomy` and
  `plasmid_conjugation_genes`, and the results summary gains
  `arg_contig_mobile` (ARG genes per assembly and class on plasmid and virus
  contigs and in proviruses). geNomad's plasmid class also takes integrative
  conjugative elements and transposon cargo. 1.1-5.5 CPU-h and ~18 GB per
  assembly in the Phase 9c benchmark (`docs/benchmarks/contig_classifiers_2026.md`)
- **Bin columns on the contig table**: with `--include_binning`,
  `Contig_tax_and_arg_prediction.tsv` has `bin` and `bin_gtdb_classification`
  (the refined bin and its GTDB-Tk string, from the new `BIN_CONTIG_LABELS`),
  next to the NCBI ranks and never filling them
- **ARGs-OAP as a read-level ARG method (`--args_oap_prediction`)**: `ARGS_OAP`
  now runs stage two as well, which searches the ARG-like reads of stage one
  against SARG and normalises them by type, subtype and gene (copies per cell,
  per 16S copy, ppm). Until now only stage one ran, and its cell counts only
  served the KARGA/KARGVA normalisation. New `ARGS_OAP_REPORT`
  (`bin/args_oap_report.py`) writes `05_arg_prediction/read_level/args_oap_summary/`
  `args_oap_long.tsv` and `args_oap_cells.tsv`, adding each sample's singletons
  to its pairs (ARGs-OAP normalises them as a separate sample); the results
  summary has an ARGs-OAP section (`arg_sarg_long`, `arg_sarg_type_cpc`,
  `arg_sarg_subtype_cpc`, `samples_qc` `args_oap_n16S` / `args_oap_ncell` /
  `sarg_*`, figure `arg_sarg_type_heatmap`), reported apart from the CARD
  methods (SARG names differ) and without tiers. RGI, K-MARVEL and ARGs-OAP
  each have their own switch; `--read_arg_prediction` is a deprecated alias
  of `--args_oap_prediction` (with a launch warning)
- **Run-level results summary (`00_summary/`, `--results_summary`, on by default)**
  - `RESULTS_SUMMARY` (`bin/results_summary.py` and its `summary_*.py`
    modules) consolidates the QC, taxonomy and read-level ARG (K-MARVEL, RGI)
    results into tidy and wide TSV tables, an Excel workbook
    (README sheet with column definitions), PDF/PNG/SVG figures and a
    self-contained HTML report (inline SVG, sortable tables, no network)
  - Counts in read pairs (`Reads_report.csv` counts single reads); a
    low-depth flag (`--summary_min_clean_pairs`, default 1,000,000 clean
    pairs) turns "not detected" into `NA_low_depth` instead of absent
  - K-MARVEL abundance as RPM and RPKM of clean read pairs (the
    `kmarvel_summary/` matrices are raw counts); each gene is represented by
    its best-supported allele, as alleles of one gene share their reads
  - ARG reporting tiers from an editable rule table
    (`assets/arg_priority_tiers.tsv`, `--arg_priority_table`): 1 clinical
    priority, 2 other acquired, 3 intrinsic/efflux/regulator, 4 mutation
    dependent; tier 4 hits are checked against the K-MARVEL database's CARD
    `snps.txt` (`resistance_snp_status`), since K-MARVEL lists every
    difference from the reference, not resistance mutations
  - Taxonomy tables named by taxon per rank, a long table with sylph ANI,
    ANI interval and coverage (`species_call_uncertain`), species prevalence,
    and a watchlist of priority pathogens (`assets/summary_watchlist.tsv`,
    `--summary_watchlist`)
  - Optional `--sample_metadata` with `--summary_group_by` /
    `--summary_order_by`: grouped and ordered figures, per-group ARG
    detection patterns
  - RGI in the summary: `rgi bwt` genes count at `--rgi_summary_min_coverage`
    (default 80) % coverage of their best reference sequence (RGI lists
    every gene with a mapped read), with RGI's k-mer pathogen of origin
    (`rgi_kmer_hosts`) and whether the top host is a watchlist pathogen
    (`rgi_host_check`: WildCARD holds resistance-gene sequences of gut
    commensals, e.g. poxtA from *Blautia*); RGI is the primary ARG method
    when K-MARVEL did not run
  - K-MARVEL vs RGI comparison when both ran: gene-level overlap tables
    (`arg_method_comparison`, `arg_method_overlap`, with RGI calls below the
    cutoff marked), an UpSet plot and agreement by tier and category
  - QC figure marks 10M and 20M clean read pairs (`--summary_depth_marks`)
    next to the low-depth line, and writes the % classified on each bar; the
    report header counts the samples at each mark (`depth_class` column)
  - Taxonomy heatmaps show each sample's 5 most abundant taxa
    (`--summary_taxa_per_sample`, no row cap; `--summary_top_n` now caps the
    ARG heatmap only), grouped by phylum and alphabetical within each; group
    names sit in their own strip, so they no longer overlap the title or each
    other
  - An "Attention" list at the top of the HTML report (tier 1 genes found by
    every method, by one only or with a commensal RGI host, and low-depth
    samples), and a first "Reading this report" section explaining the units,
    the ARG tiers (from the tier rule file in use) and the ARG methods
  - The watchlist notes name each taxon's source (ESKAPE, WHO Bacterial
    Priority Pathogens List 2024, CDC AR Threats Report 2019), and the
    report's Methods section shows the list
  - Optional `--card_prevalence` (WildCARD): candidate ARG hosts among the
    species of the same sample (co-occurrence, not linkage) and CARD plasmid
    association
  - `batch` column: the output directory's name, or `--summary_batch_label`
    (script: `--batch-labels`) when batches share an output directory name
  - The script also runs on finished results directories, merging several
    batches without rerunning any tool (manual, Example 13); pinned Seqera
    image with pandas, matplotlib and openpyxl
  - `docs/REPORTING_ROADMAP.md`: reporting improvements planned for the
    modules without example results yet
  - KARGA / KARGVA in the summary (ARG_NORM_REPORT's tables): long tables,
    copies per cell per MEGARes group and class (each group's deepest allele,
    as alleles share k-mers), the KARGVA variants, a class heatmap, and the
    ARGs-OAP 16S and cell estimates in `samples_qc`; reported apart from the
    CARD methods (MEGARes names differ) and in their own unit
  - Read functional profile (Woltka, SUPER-FOCUS or HUMAnN) and MicrobeCensus
    in the summary: `function_read_long`, one wide table per ontology in CPGE
    (`NA_no_ags` without a MicrobeCensus estimate), a COG-category heatmap,
    and reads assigned, annotated fraction, average genome size and genome
    equivalents in `samples_qc`
  - `README.md` and `LLM_GUIDE.md` in `00_summary/` (a `README.docx` was
    added too and retired again with the HTML and PDF report, see Removed): the stages that ran per
    results directory (from `software_versions.yml`, read line by line as it
    is not always valid YAML), every table and figure, units, tiers, caveats,
    versions; the guide covers the stages that ran, methods, every table
    column and figure, pitfalls and recipes. Both describe the summary
    folder only (the part that is shared): paths are relative to it, batches
    appear by label and input files by name, never as local paths
  - One generic input (`stage_reports`) lays out other stages' run-level
    tables by file name, so a stage is added with one case in the module and
    one `mix()` in `main.nf`
  - Every emitted column is documented (`bin/summary_docs.py`); the test
    suite fails on an undocumented one, and the Excel README sheet lists only
    the tables written
  - Table audit on a real run: RbpA and the vanO cluster (chromosomal in
    Actinomycetota, 74-82% of acquired RPKM in one batch) move to tier 3;
    a gene gets one tier across ARG methods (RGI tiers also use CARD
    `snps.txt`); an allele name that collapses onto another CARD gene keeps
    its own name (CRP-1, a CRP beta-lactamase, is not CRP, an efflux
    regulator); `rgi_gene_read_pairs` is written, so RGI gene RPKM can be
    rebuilt from the tables; taxonomy wide and watchlist tables mark taxa
    not found in a low-depth sample `NA_low_depth`, and species prevalence
    counts the samples with taxonomy output and leaves low-depth absences
    out of its denominator; gene family and drug class
    lists use one separator; the report says where tier 1 genes found only
    by another method are; wide tables are filled in one step, not one
    column per sample (pandas PerformanceWarning on 100+ samples)

- **Sylph read-level taxonomic profiler (`--taxonomic_profiler sylph`)**
  - `SYLPH_PROFILE` (sylph 1.0.0) profiles the paired host-removed reads by
    containment ANI against a sylph database with `-u` (unknown-fraction
    estimation); `SYLPH_TAXPROF` (sylph-tax 1.9.2, `--no-config` with the
    staged metadata file) turns each genome profile into a lineage profile
    (`.sylphmpa`), writing a header-only profile for a sample without genomes
  - New `--sylph_db` registry (`gtdb_r232` default: GTDB r232 c200 two-stage
    `.syl2db`, 20 GB; `gtdb_r226`, `gtdb_r220`), each downloaded with its
    sylph-tax metadata by `FORMAT_SYLPH_DB` / `FORMAT_SYLPH_TAXONOMY`
    (`bin/sylph_db_reformat.sh`) into `<databases_dir>/sylph/`;
    `--custom_sylph_db` and `--custom_sylph_taxonomy` (required together,
    checked at launch, so a database is never paired with another release's
    taxonomy) skip both downloads; outputs are then labelled with the custom
    database's file name (e.g. `gtdb-r232-c200-dbv2`), not the `--sylph_db` key
  - `--sylph_read_seq_id` passes `--read-seq-id` to sylph: its automatic
    read-accuracy estimate, which drives the unknown fraction (Classified and
    the estimated read pairs), is skewed by reads from genomes absent from the
    database (simulated 1/3 unknown: 100% classified automatically, 66.1%
    with the identity set, truth 66.7%)
  - `SYLPH_PROFILE` requests 12 GB with a two-stage `.syl2db` (GTDB r232:
    ~4.3 GB peak measured, it loads only the sparse first-stage index) and
    36 GB with a single-stage `.syldb`, doubling on an OOM retry; the read-pair
    count runs concurrently with sylph
  - Outputs: per-sample profiles in `02_taxonomy/sylph/`; the phyloseq tables
    hold sylph's relative (taxonomic) abundance per genome, and a new
    `sylph_<db>_read_counts.tsv` holds the estimated read pairs per genome
    (`sequence_abundance` × the read pairs given to sylph); `Reads_report.csv`
    gains the `Sylph DB` / classified fraction columns. `TAXONOMY_PHYLOSEQ`
    gains an optional `read_counts` output
  - Tests: real-container nf-tests for both modules on a committed two-genome
    database and simulated reads (`tests/bin/make_sylph_fixtures.sh`), sylph
    cases in the report / phyloseq / DB reformat script harnesses and two
    pipeline stub runs (registry and custom databases)

- **Read-level ARG detection with K-MARVEL (`--kmarvel_prediction`)**
  - New optional read-level step, independent of assembly and of
    `--read_arg_prediction` / `--rgi_prediction`: `KMARVEL` runs
    [K-MARVEL](https://bitbucket.org/amr-avengers/k-marvel) 1.0.0 (commit
    7108d2d) on each sample's host-removed reads (R1, R2 and singletons
    pooled, short-read mode) against the CARD protein models: assembled ARGs
    are chimera-filtered, variant models need a CARD resistance SNP, and
    every ARG is confirmed with blastp
  - `KMARVEL_REPORT` (`bin/kmarvel_report.py`) merges the per-sample tables
    into a long table, ARG (CARD ARO) x sample and AMR gene family x sample
    matrices of supporting read pairs (both mates count once), and a drug
    class x sample ARG-count matrix. The gene-family matrix is the one to
    compare samples with: the allele K-MARVEL reports among close variants
    of one gene is not stable (`05_arg_prediction/read_level/kmarvel/`
    and `kmarvel_summary/`); samples without ARGs stay as zero columns
  - `FORMAT_KMARVEL_DB` (`bin/kmarvel_db_reformat.sh`) builds the database
    from the md5-verified CARD 4.0.1 data tarball (~4.6 MB, `--kmarvel_db
    card_v4.0.1`); `--custom_kmarvel_db` takes an existing one
  - New parameters `--kmarvel_min_coverage`, `--kmarvel_min_identity` (90 %
    each) and `--kmarvel_min_read_length` (100 bp)
  - K-MARVEL has no bioconda package: the pipeline builds its own image
    (`containers/kmarvel/Dockerfile`: K-MARVEL built with cargo 1.93.1 against
    a refreshed `Cargo.lock`, since upstream's is stale; BLAST+ 2.17.0),
    published to `ghcr.io/gene2dis/bugbuster-kmarvel` by the manual
    `.github/workflows/kmarvel-image.yml`
  - Works around three K-MARVEL 1.0.0 behaviours: it reads only the first
    member of a multi-member gzip (the reads, gzipped or plain, are
    streamed through a named pipe in a local temp dir instead of
    concatenating `.gz` files; no uncompressed copy on disk, and a task
    whose reads K-MARVEL never consumed fails instead of hanging), it exits 0 when its blastp step
    fails and writes a header-less table for zero ARGs
    (`bin/kmarvel_check_output.sh` fails the task, resp. writes the header),
    and it cuts output names at the first `.` (it runs on fixed file names)

- **bwa-mem3 short-read aligner (`--read_aligner`, now the default; see Changed)**
  - Covers the pipeline's own alignment steps: host/phiX decontamination (`BWAMEM3_BUILD_COMBINED`, `BWAMEM3_DECONTAMINATE`), reads-to-contigs mapping for binning, contig coverage and gene counting (`BWAMEM3_INDEX`, `BWAMEM3_SAMTOOLS`, `BWAMEM3_SAMTOOLS_PER_SAMPLE`), and co-assembly bin depth (`BINS_REFERENCE`, `BWAMEM3_BINS_INDEX`, `BWAMEM3_BIN_DEPTH`, `BEDTOOLS_BIN_DEPTH`). Woltka and HUMAnN/MetaPhlAn keep bowtie2 with their own databases; RGI keeps its own aligner (KMA by default, `--rgi_aligner`)
  - bwa-mem3 0.14.0 and samtools 1.22.1 run from one pinned Seqera Containers image. Output is independent of the thread count (`-K` fixed)
  - Decontamination is strict: a pair is clean only when both mates are unmapped. bowtie2 `--un-conc` kept pairs with a single host mate. Clean-read counts are therefore not directly comparable with bowtie2 runs, and the FASTQ comment field is not carried over. Output file names are set explicitly, so sample ids containing dots no longer break decontamination. Mates are aligned without pairing (`-P`) so that `-T` holds for each mate: in paired mode bwa mem skips it for a chosen pair, and random ~20 bp host hits on overlapping mates removed 17.5% of a bacterial mock community (0.1% with `-P`). New `--decontam_min_score` (bwa `-T`, default 30) and `--bwamem3_dense_sa` (denser suffix array: faster mapping for ~12 GB more RAM)
  - The decontamination index is published to `<databases_dir>/bwamem3_index/`. A human host needs ~75 GB RAM to build it (minutes rather than bowtie2-build's hours). The request is sized from the genome FASTA files (~24 bytes per base, a gzipped file counted at 4x its size; ~90 GB for the default human genome, 8 GB minimum), capped by `--max_memory`. On bwa-mem3's out-of-budget exit status 3 this build and the contig and bin index builds retry with more memory only while the request is below `--max_memory`; at the cap the task fails (the decontamination build with a message naming the three ways out). `--custom_decontamination_index` accepts a bwa-mem3 or bwa-mem2 index under `bwamem3` and rejects a Bowtie2 one at launch
  - Contig alignments drop secondary and supplementary records, keeping one record per read as with bowtie2. Short or divergent local hits become unmapped reads: an alignment needs >= 95% identity (`--bwamem3_min_identity`) and >= 50 aligned bases (`--bwamem3_min_aligned_length`), or 80% of a read shorter than that (2x50 libraries, reads trimmed below 50 bp). Without the filter, reads from genomes missing from the assembly inflated gene counts (Spearman vs bowtie2 0.74 in a poorly covered sample) and the depth of near-absent bins (~1.9x). Each library of a pooled co-assembly is mapped separately and the results merged. The co-assembly index is built once instead of once per alignment task
  - Co-assembly bin depth maps each sample once against all refined bins concatenated, instead of once per bin (bwa mem aligns locally, so per-bin mapping would let other bins' reads inflate coverage). It writes the same `*_bin_depth.tsv` table; a refined bin that adds no contig to the reference (no sequences, or only contigs of an earlier bin) still gets a 0-coverage row
  - The bioconda bwa-mem3 build needs an AVX2-capable CPU (x86-64-v3)
  - `--read_aligner` is listed in `--help`

- **Read-level functional profiling (`--read_level_functional woltka`)**
  - New optional `READ_FUNCTIONAL` subworkflow, independent of assembly (runs
    with `--assembly_mode none`) and of the contig/MAG branches; one backend
    per run, validated at launch
  - Woltka 0.1.7 backend: Bowtie2 alignment of the host-removed reads against
    the Web of Life release 2 genomes (WoLr2) with the SHOGUN multi-hit
    settings (`WOLTKA_ALIGN`, trimmed SAM), Woltka ORF classification
    (`WOLTKA_CLASSIFY`; mates counted separately, multi-hit reads divided 1/k,
    or left unassigned with `--woltka_uniq`), and per-ORF composition to KO,
    EC, COG-category, Pfam and MetaCyc pathway read counts — each ORF counted once per
    distinct term (Woltka's own `collapse` was found to inflate counts through
    duplicate map entries and chained maps, so it is not used)
  - Study-level `AGGREGATE_READ_FUNCTIONS` writes `read_function_abundance.tsv`
    (same schema as the contig branch, `source = reads`, native unit = reads,
    copies per genome equivalent from MicrobeCensus), wide
    `read_function_wide_<ontology>_{native,cpge}.tsv` matrices,
    `read_annotated_fraction.tsv` and `read_sample_summary.tsv` to
    `07_functional_annotation/summary/`; per-sample tables to
    `07_functional_annotation/reads/woltka/<sample>/`. Reported separately
    from, never merged with, the assembly-based tables. Inputs are collected
    in a fixed (sorted) order, so resumed runs are fully cached
  - Same `cog` / `pfam` vocabularies as the contig branch: WoLr2's COG ortholog
    ids are mapped to COG functional categories with NCBI's `cog-24.def.tab`
    (downloaded for `--read_level_functional woltka` too; letters counted once
    per ORF), and Pfam families are reported by name, with the versioned
    accession in `description`. Five malformed COG strings in the WoLr2
    `ko-to-cog` map (e.g. `COG:1140`) and four ids absent from COG 2024 are
    skipped with a warning; any other unmapped id fails loudly
  - WoLr2 subset (~94 GB: Bowtie2 index + ORF coordinates + KEGG / MetaCyc /
    Pfam maps) auto-downloaded from the official host with md5 verification
    (`--woltka_db wolr2`), or a local mirror via `--custom_woltka_db`; the
    alignment needs ≥ 68 GB RAM
  - MicrobeCensus now also runs for the read branch (once per sample when both
    branches are on)
- **SUPER-FOCUS read-level backend (`--read_level_functional superfocus`)**
  - SUPER-FOCUS 1.8 (`SUPERFOCUS`, pinned Seqera Containers image with
    DIAMOND 2.2.1 and MMseqs2 18.8cc5c; docker works) against the DB_90 SEED
    subsystem cluster database; search backend via `--superfocus_aligner
    diamond|mmseqs2` (default `diamond`); R1, R2 and singleton reads
    concatenated into one query (mates counted separately), each read with a
    hit contributing 1, divided 1/k across its best-hit SEED assignments
  - SEED subsystem levels 1-3 summed by the pipeline from the function-level
    counts (ontologies `seed_level1`, `seed_level2`, `seed_level3`;
    path-qualified accessions `L1` / `L1 | L2` / `L1 | L2 | L3`) — SUPER-FOCUS's
    own per-level files merge the level-2 `-` placeholder across level-1
    categories and are kept only as raw outputs. SEED is never mapped to KO/EC
  - No copies per genome equivalent for this backend (a SEED hit has no gene
    length): `abundance_cpge` blank, `cpge_status = not_applicable`, only the
    `read_function_wide_seed_level{1,2,3}_native.tsv` matrices; AGS/GE still
    reported. Per-sample tables to `07_functional_annotation/reads/superfocus/<sample>/`
  - DB_90 archive for the selected aligner only (~0.74 GB DIAMOND / ~0.9 GB
    MMseqs2, figshare CC0, md5-verified, plus `database_PKs.txt` from the
    SUPER-FOCUS v1.8 tag; `FORMAT_SUPERFOCUS_DB`, `--superfocus_db db90`), or
    a local database root via `--custom_superfocus_db`
  - `bin/aggregate_read_functions.py` generalized to per-backend settings
    (file suffixes, versions keys, verified versions, ontologies, CPGE
    applicability); Woltka outputs unchanged (byte-identical on the fixtures)
- **HUMAnN 4 read-level backend (`--read_level_functional humann`)**
  - HUMAnN 4.0.0a2 (an alpha, pinned exactly) with MetaPhlAn 4.1.2 and the
    MetaPhlAn database `mpa_vOct22_CHOCOPhlAnSGB_202403` — the only
    combination this HUMAnN build accepts — in a pinned Seqera Containers
    image (`HUMANN`; no HUMAnN 4 conda package or biocontainer exists; docker
    works). R1, R2 and singleton reads concatenated into one input; run with
    `--count-normalization RPKs`
  - Ontologies `metacyc` (pathway abundance), `ko` and `ec` (gene families
    regrouped by the pipeline with the HUMAnN 4 mapping files; UniClust90
    families reach EC but never KO; KO coverage is limited by HUMAnN 4.0.0a2's
    legacy KO map, ~17-18 % of gene-family abundance on the test data vs
    ~39-61 % for EC). `abundance_native` = RPK
    (`native_unit = rpk`), CPGE = RPK / genome equivalents; six wide
    matrices. Per-sample raw HUMAnN tables (MetaPhlAn profile, gene families,
    reactions, pathway abundance, log) to `07_functional_annotation/reads/humann/<sample>/`
  - Version-aware parsing (`bin/humann_function_profile.py`): the exact
    4.0.0a2 table layout is required, anything else fails with an explanatory
    error. Works around two 4.0.0a2 defects: its own regroup / renorm
    utilities mishandle the `READS_UNMAPPED` row (the pipeline regroups
    itself), and sample names containing `s__` or `t__` crash its
    MetaPhlAn-profile parsing (rejected at launch)
  - Databases (`FORMAT_HUMANN_DB`, `--humann_db v4_alpha-full` (default,
    ChocoPhlAn 44.8 GB) or `v4_alpha-ec_filtered` (6.9 GB), recorded in
    provenance): ChocoPhlAn, UniRef90 EC-filtered (0.94 GB), the v4 utility
    mapping (2.8 GB) and the MetaPhlAn database with its prebuilt Bowtie2
    index (~22.5 GB, md5-verified) — ~71 GB / ~33 GB in total; or a local
    database root via `--custom_humann_db`
  - `bin/aggregate_read_functions.py`: per-backend native unit and
    annotated-fraction mode; Woltka and SUPER-FOCUS outputs unchanged
    (byte-identical on the fixtures)
- **MAG-level functional annotation (`--mag_level_functional`)**
  - Bakta 1.12.1 annotation of every MetaWRAP-refined bin, one task per bin
    (nf-core `bakta/bakta` module, patched to emit `versions.yml`; per-bin
    fan-out of the refined-bins directory), published to
    `07_functional_annotation/mags/<sample>/` as `<sample>_<bin>.{gff3,gbff,faa,fna,tsv,txt,hypotheticals.tsv,hypotheticals.faa}`
  - Requires `--include_binning` and at least two `--binners` (validated at
    launch): the MetaWRAP completeness/contamination filter only runs with
    ≥2 binners, and only quality-filtered bins are annotated. Bins are
    expected to be bacterial; the pipeline does not exclude
    archaeal/eukaryotic/viral bins (documented)
  - Bakta database v6.0 (schema 6) auto-downloaded from the pinned Zenodo
    release: `--bakta_db v6.0-full` (default, 31.9 GB download) or
    `v6.0-light` (1.3 GB; explicit choice, recorded in provenance via the
    `bakta_db` versions entry) / `--custom_bakta_db`. Provisioning refreshes
    the bundled AMRFinderPlus database with `amrfinder_update` (~300 MB; the
    official tarball's copy is too old for the AMRFinderPlus in the pinned
    bakta container and would fail every annotation at the AMR expert step —
    custom databases need the same one-time refresh, see troubleshooting)
  - Independent of `--contig_level_functional`; runs on any container engine
- **Contig-level functional annotation (`--contig_level_functional`)**
  - Shared Pyrodigal gene calling on contigs (one pass feeds both DeepARG and
    functional annotation), published to `07_functional_annotation/gene_calling/`
  - Two-stage eggNOG-mapper v3 annotation (DIAMOND search + orthology-transfer
    annotation) against the eggNOG 7 database (~46 GB, auto-downloaded;
    `--eggnog_db` / `--custom_eggnog_db`), published to
    `07_functional_annotation/eggnog/`
  - Per-gene abundance quantification with featureCounts over the Pyrodigal
    gene coordinates, with gene ids matching the annotated protein ids;
    per-sample counts in both assembly modes (under co-assembly, dedicated
    per-sample alignments against the co-assembly are added since the pooled
    binning BAM cannot yield per-sample counts), published to
    `07_functional_annotation/gene_abundance/`; multi-mapping policy via
    `--featurecounts_multimap` (`primary`/`all`/`none`)
  - Study-level aggregation (`bin/aggregate_functions.py`) into canonical
    tables published to `07_functional_annotation/summary/`: per-gene
    abundance with TPM and copies per genome equivalent (CPGE), long-format
    gene annotations, per-ontology function abundance (KO, COG, EC, Pfam,
    CAZy; intentional double-counting of multi-term genes), wide TPM and
    CPGE matrices per ontology, a per-sample annotated-fraction report and
    an AGS summary (`ags_and_ge.tsv`); the eggNOG annotations parser is
    version-aware and fails loudly on layout drift. Inputs are collected in a
    fixed (sorted) order, so resumed runs are fully cached
  - COG and Pfam terms: eggNOG 7 writes a COG ortholog id (e.g. `COG1629`)
    into `COG_category` for most genes (75-80 % on real data); these are
    mapped to COG functional-category letters with NCBI's COG definitions
    table (`cog-24.def.tab`, ~410 KB, auto-downloaded with md5 verification;
    `--cog_db` / `--custom_cog_db`). eggNOG-mapper v3 writes `PFAMs` values as
    `<pfam_name>_<start>_<end>`; the domain coordinates are stripped, so each
    Pfam family is reported by name and counted once per gene (format
    verified on all 73.9 M Pfam values of the eggNOG 7 database). An unknown
    COG id or an unexpected `PFAMs` form fails loudly
  - eggNOG-mapper 3.0.0-beta6 truncates OG names whose family part contains
    `|` (upstream issue #620; ~2 % of eggNOG 7 OGs), which cost those genes
    their COG category or gave them another OG's (1-4 % of annotated genes
    on real data; KO, EC, Pfam and CAZy unaffected). The annotate step runs
    through `bin/emapper_ogs_fix.py`, which applies the fix proposed on the
    issue at run time and refuses to run on any eggNOG-mapper version other
    than the beta6 it targets
  - MicrobeCensus average genome size estimation on the host-removed reads
    (`--microbecensus`, on by default with the branch), published to
    `07_functional_annotation/microbecensus/`, enabling the CPGE
    normalization. Failure is non-fatal by design: affected samples fall
    back to TPM-only with empty `cpge` fields and `status = unavailable` in
    `ags_and_ge.tsv`. Both published biocontainers of the unmaintained
    upstream tool are broken (Python-3 build: unreleased upstream str/bytes
    fix; Python-2 build: missing libstdc++ for the bundled RAPsearch2); the
    pipeline pins the Python-3 image and routes the call through the
    `bin/run_microbe_census_py3fix.py` shim that patches the one broken
    function
  - run_dbcan v5 CAZy annotation of the predicted proteins
    (`--functional_cazy`, on by default with the branch): protein-mode
    `CAZyme_annotation` (DIAMOND vs CAZy + pyHMMER vs dbCAN/dbCAN-sub HMMs)
    against the pinned dbCAN database release (~7.4 GB, auto-downloaded;
    `--dbcan_db` / `--custom_dbcan_db`), published to
    `07_functional_annotation/dbcan/` with the per-tool overview columns and
    the dbCAN-sub substrate predictions retained. The calls feed the summary
    tables as `db = dbcan` / `backend = run_dbcan` rows alongside the
    eggNOG-derived CAZy calls — reported separately, never merged — plus
    dedicated `function_wide_cazy_dbcan_{tpm,cpge}.tsv` matrices and
    `cazy_dbcan` annotated-fraction rows; the consensus policy is a
    documented parameter (`--dbcan_consensus`: `recommended` = calls
    supported by >= 2 tools, `any` = per-tool union), and the overview
    parser is version-aware like the eggNOG one
  - Runs on every container engine. eggNOG-mapper 3.0.0-beta6 is published
    only as an Apptainer image, which singularity/apptainer use; docker/podman
    and the cloud profiles use `ghcr.io/gene2dis/bugbuster-eggnog-mapper`, an
    image of the same version built from the authors' recipe with the same
    tool versions (`containers/eggnog-mapper/Dockerfile`, published by the
    `eggnog-image` workflow; same annotations as the official image). It is
    replaced by the bioconda image once v3.0.0 final is released
  - `docs/WORKFLOW_DIAGRAM.md` refreshed to cover the functional annotation
    branch (shared Pyrodigal gene calling, eggNOG/dbCAN database preparation,
    per-sample co-assembly counting alignments, the FUNCTIONAL_ANNOTATION
    subworkflow and its parameters)

- **Optional read normalization before assembly (`--assembly_read_reduction`)**
  - `normalize` runs BBNorm (`BBNORM`, BBMap 40.05 image, `target=100 min=2
    prefilter=t`, heap from the task memory) on the reads MEGAHIT gets, and
    only those: BBMap's contig filter, the read alignments, coverage, binning
    and gene counting keep using the full clean reads. Under co-assembly the
    pooled reads of every sample are normalized in one call; singletons pass
    through unchanged. Default `none` (no change)
  - `*_read_reduction.tsv` (pairs in and kept) and BBNorm's log, in
    `03_assembly/per_sample/<sample>/` or `03_assembly/coassembly/`
  - Chosen from the co-assembly benchmark (`docs/benchmarks/assembly_2026.md`):
    on a 5-sample co-assembly of 19.4 M pairs it kept 84 % of the pairs and
    cost 11.7 CPU-hours to save 2.1 in MEGAHIT, with the same bins, so it is
    for deep co-assemblies; error correction gave the same assembly for 2.3
    more CPU-hours and is not offered

- **MEGAHIT settings as parameters (`--megahit_k_list`, `--megahit_min_count`)**
  - Passed to MEGAHIT only when they differ from its defaults (MEGAHIT's own
    k-mer list, `--min-count 2`), so the default command is unchanged
  - Documented for large co-assemblies: `--megahit_k_list
    21,41,61,81,101,121,141` (0.7 % less sequence and no fewer bins in the
    benchmark; 12 % less assembly CPU time on the subsampled co-assembly, not
    reproduced in one full-depth run on a loaded host) and `--megahit_min_count 3`
    for co-assemblies that run out of memory or time (17 % less graph-build
    memory and 11 % less CPU time, for 5 % less sequence)

### Changed

- **The disk usage monitor is `tools/monitor_disk_usage.sh`** (roadmap Phase 41c); it was in `bin/`, which holds the
  scripts that tasks run. Options and output files are the same.
- *Breaking* (published files): **MEGAHIT's contigs before the length filter and the bins before refinement are no longer
  published** (roadmap Phase 41b): `03_assembly/.../<assembly>_contigs.fa` and, with two or more binners,
  `04_binning/.../raw_bins/`. New option `--publish_intermediates` (default `false`) publishes them as before. The
  filtered contigs, Binette's bins, and the bins of a run with one binner are published as before; no table, report or
  merge used the removed files. The unfiltered
  contigs alone were 0.6 of 3.6 GB of results in a reference run. A binner that gave no bins (skipped, or COMEBin failed
  on every attempt) is named in a warning and in the new `pipeline_info/binners_without_bins.tsv`, written only then.
- *Breaking* (local pool in `-c` files): **the local executor's CPU and memory pool is set under `executor.$local`**
  (roadmap Phase 41b). A `-c` file that sets it with `executor { cpus = 32; memory = '256.GB' }` no longer changes it:
  write `executor { $local { cpus = 32; memory = '256.GB' } }`. Without the change a task larger than the pool stops
  the run with "requirement exceeds available CPUs". `--max_cpus` / `--max_memory` on the command line or in a
  `-params-file` set the pool as before, and `executor { queueSize = N }` and `-qs` work as before.
- *Breaking* (Azure): **`--azure_max_vms` is removed** (roadmap Phase 41b); a run that passes it stops at launch. It never
  had an effect: the profile's pool has a fixed size, `--azure_vm_count` VMs, and its scale formula was not used,
  because autoscaling was never turned on. The formula is deleted and the docs say that the pool does not grow.
  `--azure_vm_count` must be 1 or more: `0` gave a pool in which no task could run, and now stops the launch.
- **SLURM partitions** (`-profile slurm`, roadmap Phase 38f): `--slurm_queue` has no default any more (it was
  `normal`, which many clusters do not have): without it the jobs go to the cluster's own default partition. Pass
  `--slurm_queue normal` to keep the old one. A task's partition now follows the time it asks for (up to 8 h
  `--slurm_queue_short`, over 24 h `--slurm_queue_long`), not its resource label, so a retry that asks for more
  time leaves a partition too short for it; before, SLURM left such a job pending for ever.
- **`--taxonomic_profiler` is validated by a pattern** instead of a list of four values in
  `nextflow_schema.json`, so that it takes a list; a wrong value is still a launch error that lists
  the accepted values, and a repeated profiler is named. `TAXONOMY_REPORT`, `TAXONOMY_PHYLOSEQ` and `PHYLOSEQ_CONVERTER` take the
  profiler and database label with their files as one tuple (one task per profiler); their outputs and task
  names with one profiler are unchanged.
- **CARD database for RGI on the contigs alone**: with `--rgi_contig_prediction` and without `--rgi_prediction`,
  `RGI_LOAD` loads CARD without WildCARD (`rgi main` does not read it) and stores it under
  `<databases_dir>/rgi/<version>/`, whatever `--rgi_include_wildcard` says; with `--rgi_prediction` on, both stages
  share the read-level database (`<version>_wildcard_k<k>/` by default), as before.
- **The contig ARG table names each ARG gene** (roadmap Phase 32b, owner decision): `Contig_tax_and_arg_prediction.tsv`
  gains a `gene_id` column after `contig_name`, the Pyrodigal gene id `<contig>_<n>` of the ARG gene (DeepARG's
  `read_id`, which the table dropped until now; empty on the row of a contig without an ARG gene). Rows and every
  other column are unchanged; readers that select columns by name are unaffected, readers that count positions
  must shift by one.
- **HUMAnN counts every mate of a pair** (roadmap Phase 31, RF4): the module now gives
  R1 and R2 reads the IDs `<id>/1` and `<id>/2` before HUMAnN runs. HUMAnN keys reads by
  ID, and with the shared Illumina IDs it merged each pair into one read after the search,
  so `READS_UNMAPPED` counted pairs while the annotated fraction divided by mates:
  `func_fraction_annotated` was about 0.58 where HUMAnN's own figure was 0.16 (now 0.14,
  the share of mates mapped). The HUMAnN gene-family, reaction and pathway values, the
  read function abundance and CPGE rise by about 1.6 × on a real sample, with the same
  features and nearly the same relative profiles (pathways Pearson 0.999, gene families
  0.978). Rerun HUMAnN results before comparing them with earlier ones. Before / after:
  `docs/benchmarks/humann_mate_ids_2026.md`.
- `WOLTKA_ALIGN` requests 80 GB × attempt (capped by `--max_memory`) instead of 256 GB:
  its peak is the WoLr2 index, 64.8-65.0 GB on every sample measured. A 500 GB local pool
  now runs more than one Woltka alignment at a time. `docs/deployment.md` (Sizing the
  local pool) and `docs/troubleshooting.md` explain why, with the local executor, the
  assembly can start hours late behind the 16-CPU read-level steps (the executor has no
  priorities, and a 16-CPU task waits for 16 free CPUs): give such runs room for two
  16-CPU tasks (32-40 CPUs). The memory change does not shorten that wait in a pool with
  room for only one.
- The decontamination genome registries of `config/databases.config` are renamed
  `host_ref_db` (was `bowtie_ref_host_index`) and `phix_ref_db` (was
  `bowtie_ref_genomes_for_build`): both aligners build their index from them (issue
  #27). A `-c` config that sets an old name keeps working: its entries are used, with a
  launch warning to rename it.
- **ARG tiers are presented as pipeline-defined reporting tiers** (roadmap
  Phase 27b, AR1): tier 1 is now "High-concern acquired" (was "Clinical
  priority") in the tables' documentation, README, LLM guide, report and
  manual. `assets/arg_priority_tiers.tsv` gains an optional `basis` column:
  each tier 1 rule says whether it is consistent with a resistance of the WHO
  Bacterial Priority Pathogens List 2024 (carbapenemases, VRE van ligases,
  mecA/mecC) or rests on the pipeline's judgement (last-resort drugs: mcr,
  tet(X3+), optrA/poxtA, cfr, 16S rRNA methyltransferases). The report's Methods
  shows the basis per tier and cites the WHO list and Zhang et al. 2021 (an
  omics-based risk rank the tiers do not use). The manual now lists the van
  rule as vanA/B/D/E/L/M/N, as the table has it.
- **Tier rule changes** (`assets/arg_priority_tiers.tsv`): genes CARD files
  under a tier 1 family leave tier 1: the NmcA regulator NmcR and the MecC-type
  repressor MecI (tier 3, regulator), the self-resistance 16S rRNA
  methyltransferases kamB and sgm of aminoglycoside-producing actinomycetes
  (tier 3, intrinsic_producer), and OXA-1262 / OXA-1263, class D enzymes CARD
  4.0.1 files under the IMP / VIM families (tier 2, OXA_other). The gene key of
  CARD 4.0.1's lower-case allele mcr-10.1 is now MCR-10, as for MCR-10.2-10.5
  (was mcr). Calls of these genes change tier or gene in the ARG tables.

- **ARGs-OAP joins the read-level ARG method comparison** (roadmap Phase 27b),
  through argNorm's CARD mapping of its hits (detection only):
  `arg_method_comparison` gains `detected_args_oap` (`NA_not_run` where
  ARGs-OAP did not run) and `args_oap_read_hits`, and rows for genes only
  ARGs-OAP detected; `arg_method_overlap`, the UpSet and by-category figures
  gain the three-method combinations; `samples_qc` gains `n_genes_args_oap`.
  The compared samples are those the CARD methods ran on, and a K-MARVEL + ARGs-OAP
  or RGI + ARGs-OAP run now has a comparison. The existing comparison rows and
  every other table are unchanged; the Attention list, the tier 1 table and
  `n_genes_all_methods` still follow K-MARVEL and RGI only.
- **The K-MARVEL CARD database is prepared for the summary** whenever argNorm's
  output goes to it, even without `--kmarvel_prediction` (`FORMAT_KMARVEL_DB`,
  a 4.6 MB CARD download stored in `--databases_dir`, or `--custom_kmarvel_db`):
  its CARD metadata gives the ARGs-OAP and DeepARG hits their gene family and
  tier. K-MARVEL itself does not run. In an RGI run with ARGs-OAP or contig
  DeepARG, RGI's calls now get the same CARD input as in a run with K-MARVEL:
  allele names collapse against CARD's family list (an allele keeps its own
  name where the collapsed name is another CARD gene), and an ARO with CARD
  SNP definitions is tier 4. RGI-only tables of the Phase 27a fixture are
  unchanged by it. argNorm's hits of a gene K-MARVEL or RGI also called take
  that gene's tier, as the CARD methods do between themselves.

- **User documentation reorganised, one home per kind of content**: the README
  keeps what the pipeline is, the stages and their switches, installation, the
  test profile, one real run with what a default run does and costs, where the
  results are, and links; the manual follows the order a user works (install
  and test, samplesheet, choosing what runs with each stage's needs and costs,
  running, outputs and how to read them, databases, merging batches); the
  parameter tables live in `docs/parameters.md`, troubleshooting in
  `docs/troubleshooting.md`, and `docs/YAML_PARAMETERS_GUIDE.md` is the general
  `-params-file` guide. Recipes that failed or wasted a run were corrected (the
  Bakta database by hand needs its AMRFinderPlus refresh; the default human
  genome is not passed as `--custom_host_fasta`; no `nextflow clean -f` before
  `-resume`), quoted error messages are the pipeline's real ones, and
  `--min_read_sample` is documented in single reads (R1 + R2). The schema's
  descriptions of `--custom_rgi_wildcard`, `--mag_level_functional`,
  `--min_read_sample` and the results summary are current. The pipeline is
  released under the MIT licence (`LICENSE`).
- **Breaking (`-c` configs naming nf-core processes)**: the nf-core fastp,
  Pyrodigal and Bakta modules are imported under an `NFCORE_` name, as the
  other nf-core modules are (roadmap Phase 22): `NFCORE_FASTP`,
  `NFCORE_FASTP_SINGLETON`, `NFCORE_PYRODIGAL`, `NFCORE_BAKTA_BAKTA`. A `-c`
  file with `withName: '.*:FASTP'` (or `PYRODIGAL`, `BAKTA_BAKTA`) must use the
  new name, e.g. `withName: '.*:NFCORE_FASTP' { cpus = 10 }`. Their
  `software_versions.yml` blocks are named the same way, and `-resume` runs
  these tasks again once. The results summary recognises both names, so
  results directories of earlier releases still merge.
- `software_versions.yml` (and the report's Methods) now name the Kraken2,
  sourmash, CheckM2 and GTDB-Tk database releases (`kraken2_db`,
  `sourmash_db`, `checkm2_db`, `gtdbtk_db`): the registry's description of the
  release, or `custom (<file name>)` for a `--custom_*` database. Before, only
  the tools were recorded for these four (roadmap Phase 22).
- SemiBin2, COMEBin, GTDB-Tk, CheckM2, MMseqs2 (bin ARG clustering),
  `jgi_summarize_bam_contig_depths`, BlobTools and `rgi load` now take extra
  options from `ext.args` in a `-c` config (`withName: 'SEMIBIN' { ext.args =
  '...' }`), as every other tool does; none is set by default, so command lines
  are unchanged (roadmap Phase 22).
- `sourmash gather` takes extra options from SOURMASH's `ext.args` in a `-c`
  config (`withName: 'SOURMASH' { ext.args = '--threshold-bp 50000' }`).
  Before, the module read the value and ignored it. Nothing is set by default,
  so the command line is unchanged (roadmap Phase 28).
- `-profile slurm` no longer sets its own time limit per label (4 h ... 168 h):
  the labels' limits apply, and they grow with each retry. This is what was
  in force before on every Nextflow version; the `process_long`, `error_ignore`
  and `error_retry` labels, which no process used, are removed (roadmap
  Phase 22).
- The `ubuntu:24.04` image of QFILTER, COUNT_READS and CONTIG_FILTER_SUMMARY is
  pinned by digest (`docker.io/library/ubuntu:24.04@sha256:68ee2200...`, the
  2026-10-02 build: bash 5.2.21, gzip 1.12); the floating tag could change the
  tools between pulls, and an unqualified name fails under podman without
  search registries (roadmap Phase 22).

- **Breaking (samplesheet)**: sample names that the pipeline's tables cannot
  carry are rejected at launch, with every offending name and its reason in one
  error (roadmap Phase 20). Rejected: names that read as a number (digits only
  such as `001` or `12`, decimals, exponent forms such as `1e5`, `inf`,
  `infinity`), missing-value and true/false words in any case (`NA`, `N/A`,
  `NaN`, `null`, `None`, `true`, `false`), names containing `__` or ending
  in `_` (`S1_` is read back as `S1` from `S1___bin.1`), and the reserved names `coassembly` and `multisample`. Before, pandas read `001`
  back as `1` (the sample lost its profiler columns in `Reads_report.csv`, with
  no error) and an all-numeric samplesheet stopped READS_REPORT or
  TAXONOMY_REPORT; a name with `__` lost its GTDB-Tk rows or had them written
  into another sample's report; a sample called `coassembly` had its tables
  filed under the co-assembly folders in the summary. **To upgrade**: rename
  such samples in the samplesheet and in `--sample_metadata` (`S001` for `001`,
  `site_rep1` for `site__rep1`, `S1` for `S1_`). The HUMAnN-only rule on `s__` / `t__` is now
  part of the `__` rule for every run.
- **Breaking (group labels)**: a `--coassembly_group_by` or
  `--multisample_group_by` label is the id of its co-assembly or group, so it
  follows the same rules: a group value such as `1`, `NA` or `a__b` (also a
  value that becomes `__` or ends in `_` once spaces are replaced, `a_ b`,
  `site#`), and the label of
  the other mode's pooled group (`multisample` under `--coassembly_group_by`,
  `coassembly` under `--multisample_group_by`), stop the run at launch.
  **To upgrade**: give such values a letter (`site1` for `1`). The samplesheet
  is also read with the same rules everywhere: a `sample` header with spaces
  around it, or a byte order mark, no longer leaves the group helpers with no
  sample (which grouped nothing, silently); a samplesheet without a `sample`
  column stops a grouped run with a message.
- **The run summary's report covers the tools added in roadmap Phases 15-18**
  (Phase 19). The summary tables (`tables/*.tsv`, the Excel workbook) are
  unchanged; the HTML site, the PDF and the README / LLM guide methods lines
  change:
  - MAGs page: how many MAGs pass and fail GUNC (and how many have no GUNC
    result), `gunc_pass` in the PDF's `mags` table, and the GUNC fails circled
    on the `mag_quality` figure, with a legend entry, a caption line and
    `gunc_pass` in its CSV. The figure changes only when GUNC ran. A sentence
    when `--multisample_binning` gave MetaBAT2 the group's depth columns.
  - ARGs on contigs: the ARG genes geNomad places on plasmid and virus contigs
    and in proviruses, and with CheckV the quality of those viruses.
  - Assembly: when the co-assemblies are one per `--coassembly_group_by` group,
    and when BBNorm reduced the assembler input.
  - Methods lines for Nonpareil, GUNC, CheckV, multi-sample binning,
    co-assembly groups, BBNorm, the run-level MAG clusters (galah, CoverM) and
    the MAG ARG clusters (MMseqs2).

- **MAG depth has one definition in both assembly modes.** A MAG's depth in a
  sample (`04_binning/.../coverage/<sample>_bin_depth.tsv`, `Bin_summary.csv`'s
  `<sample>_avgcov` and the summary's `mag_abundance`) is now the mean of its
  contigs' depths weighted by contig length, from the depths MetaBAT2 bins on
  (`jgi_summarize_bam_contig_depths`: alignments at >= 97 % identity, 75 bp at
  each contig end left out). Before, the co-assembly depth (BEDTOOLS_BIN_DEPTH)
  counted every mapped read and weighted every contig equally, and per-sample
  assemblies had a depth in the summary only with `--contig_tax_and_arg`
  (from the contig table's coverage). A new `BIN_DEPTH` step replaces
  `BIN_CONTIG_TABLE` + `BEDTOOLS_BIN_DEPTH`; `CALCULATE_DEPTH` now runs
  whenever binning does, with or without MetaBAT2, and per-sample assemblies
  publish `04_binning/per_sample/<sample>/coverage/<sample>_bin_depth.tsv`.
  On the reference runs: per-sample assembly new/old median 0.998 (0.98-1.01,
  45 MAGs); co-assembly median 0.993 (Spearman 0.993, 180 MAG x sample rows),
  with the largest moves at depths below 0.1x (0.09-2.5x of the old value).
- **Launch warning for the default per-sample SemiBin2 model.** Per-sample
  SemiBin2 uses a model pre-trained on one environment, `human_gut` unless
  `--semibin_env_model` says otherwise. When binning runs per sample with
  SemiBin2 and the parameter is not set, the run now warns at launch and
  suggests `global` for samples that are not from a human gut. Its config
  default is now empty (null; `human_gut` is still applied), so an explicit
  `--semibin_env_model human_gut` gives no warning. Bins do not change.
- **COMEBin reads one BAM per sample under co-assembly.** It now gets the
  co-assembly's per-sample BAMs (one coverage column each, as MetaBAT2's
  depths) instead of their `samtools merge`; SemiBin2 and BlobTools keep the
  pooled BAM. On a three-sample co-assembly (42.8 Mbp) it cost the same (20.0
  vs 21.9 CPU-hours) and, with SemiBin2 and MetaBAT2, Binette kept 9 MAGs
  instead of 8, 4 of them high quality either way
  (`docs/benchmarks/coassembly_comebin_bams_2026.md`). COMEBin's bins under
  co-assembly change; per-sample assembly is unchanged.
- **Run summary report: a multi-page HTML site and a PDF** (`00_summary/`).
  The one-page `results_summary.html` is replaced by an offline HTML report in
  `report/` (`results_summary.html` now opens `report/index.html`): an
  overview (facts, the attention list, the stages, read fate and the
  per-sample table), one page per section whose stage ran (taxonomy, ARGs and
  the method comparison, ARGs-OAP, read and contig functional profiles,
  assembly, MAGs, contig ARGs, bin ARG clusters), a methods page (reading
  guide, tiers, caveats, inputs, every tool and database with its version and
  reference) and a data dictionary of every table. Heatmaps and the read fate
  figure are interactive Vega-Lite there (hover, a group menu, zoom on the
  quantitative axis; above about 1 MB of data the static figure is shown),
  tables sort and filter, and every figure links its PDF, SVG, PNG and CSV.
  The Vega libraries and the Inter font are bundled: nothing is loaded from the
  network and the site works from the file system. `results_summary.pdf` is
  the same report typeset by Typst (fonts embedded, long tables capped at 60
  rows with a pointer to the TSV, wide tables on landscape pages, references
  in Nature style). Both are built from one report model
  (`bin/summary_report.py`), so their numbers, captions and figure and table
  numbering agree; templates, styles and the curated tool references
  (`references.yml`, 50 papers checked on PubMed or Crossref) are in
  `assets/report/`. The batch mode builds them for merged results too. The
  module gets that folder with a hash of its files' contents, so an edited
  template reruns the summary on `-resume`. The summary tables are unchanged (byte-identical on the reference runs)
- **One figure style for every figure** (`bin/figure_style.py`): the summary
  figures and the stage figures (read counts, taxonomy classification and
  abundance bars, blob plots, bin quality, MAG taxonomy) are drawn 89 or
  183 mm wide at their exact size, in Inter (TrueType in the PDF; in the SVG
  the text stays text, with the faces it uses embedded), with the Okabe-Ito
  and viridis palettes, PNG at 600 dpi (was 200-300), no timestamps in the
  files, and a CSV of the plotted values beside each figure. Samples are in
  natural order inside their group (`--summary_group_by`, else the batch when
  several results directories are merged), low-depth samples are hatched and
  marked with a dagger, and above 60 samples heatmaps put samples on rows
  (sample labels drop above about 110 samples, where only the groups are
  labelled). Figure content changes by design: titles move into the captions,
  colours and sizes change, and the stage figures are also written as PDF
  and SVG
- **Blob plots per assembly** (`06_contig_taxonomy/figures/`,
  `05_arg_prediction/contig_level/figures/`): `Phylum_blob_plot.png` and
  `ARG_blob_plot.png`, which pooled every assembly in one panel, become
  `<assembly>_Phylum_blob_plot.*` and `<assembly>_ARG_blob_plot.*`. The ARG
  plot draws a contig once (it was drawn once per ARG hit; a contig with
  hits in several classes is 'multiple classes'), ranks the classes by
  contigs (was by summed length) and keeps DeepARG's spelling (`MLS`, was
  `Mls`); the phylum plot shows the 8 phyla with the most contig length plus
  'other', with `no-hit` grey instead of taking a colour, and its bars give
  each phylum's share of the contig length (was of the contigs)
- **New summary figures**: `mag_quality` (CheckM2 completeness against
  contamination by MIMAG tier), `mag_abundance_heatmap` (each MAG's share of
  each sample's bases), `arg_contig_hosts` (ARG genes on contigs per host
  genus by ARG class) and `function_contig_cog_heatmap` (COG categories of the
  contig functional profile)
- **MAG taxonomy plot counts unclassified bins**: a refined bin without a
  GTDB-Tk phylum was left out of `MAGs_tax_plot`; it is now counted as
  'unclassified' (`MAGs_tax_summary.csv` is unchanged)
- **Report image adds the document and figure tools**: the 18 report and
  aggregation processes move to
  `community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454`
  (its `oras://` build `2ce015cec686e756` under Singularity and Apptainer):
  the same Python 3.13 stack plus Typst 0.15.1, Jinja2 3.1.6, Altair 6.3.0,
  vl-convert-python 1.9.0.post1, the Inter 4.1 font and PyYAML 6.0.3, for the
  run summary's PDF, HTML site and figures. The image is 1.12 GB (sif
  428 MB), against 895 MB (338 MB)
- **eggNOG-mapper's search runs DIAMOND in `fast` mode**: `EGGNOG_MAPPER_SEARCH`
  passes `--dmnd_sensmode fast` (eggNOG-mapper's default is `sensitive`). This
  changes results slightly: on one test-data assembly (4,442 proteins) 67 of
  4,254 proteins (1.6 %) lose their seed ortholog and none gain one, and the
  proteins annotated with a KO go from 2,909 to 2,893, with a COG category from
  3,938 to 3,894 and with an EC number from 1,668 to 1,661 (CAZy 84, unchanged);
  no protein annotated both times changes its annotation. The search took
  11 min instead of 56 (3,241 instead of 37,762 CPU seconds). When
  `--max_memory` holds the search below 96 GB, the module now passes the
  largest DIAMOND block size and index chunks whose estimated peak fits the
  task's memory (eggNOG-mapper sized them from the machine's total RAM)
- **Functional step resources from measured use**: `EGGNOG_MAPPER_ANNOTATE`
  requests 48 GB (was 36), `RUN_DBCAN` 8 CPUs and 16 GB (was 16 CPUs, 72 GB;
  as fast on 8), `BAKTA_BAKTA` 4 CPUs and 16 GB per bin (was 8 and 36 GB),
  `FEATURECOUNTS_GENES` 4 CPUs and 4 GB (was 8 and 36 GB). Outputs are
  identical at the new thread counts
- **Read-level Kraken2 requests memory for its database and memory-maps it**:
  `KRAKEN2` now requests 1.1 × the size of the database's `hash.k2d` + 2 GB
  (at least the 72 GB it had): the 2026 standard database (`hash.k2d` 103 GB)
  failed the 72 GB first attempt and gets 116 GB, while `standard-8` stays at
  72 GB. It also runs with `--memory-mapping`, reading `hash.k2d` through the
  page cache instead of loading it first: on a 10 M read-pair sample with the
  standard database, 3 min instead of 10 (2 min instead of 7 when the
  database was cached), with the same report. Memory mapping does not lower
  the memory a task needs; `docs/troubleshooting.md` says what to do with a
  smaller `--max_memory` and how to drop the flag on a network filesystem
- **ARGs-OAP keeps 8 CPUs, now set by name**: timed on a 10 M read-pair
  sample, 8 CPUs took 46 min (stage one 31 min, stage two 15 min), 4 CPUs
  73 min and 2 CPUs 127 min, with identical outputs at every count, so
  `ARGS_OAP` gets `cpus = 8` in `config/modules.config` instead of inheriting
  it from `process_medium`. The 24 h limit stays (stage one scales with read
  count)
- **K-MARVEL's CARD BLAST index is built once**: FORMAT_KMARVEL_DB now builds
  it into the stored database (`<databases_dir>/kmarvel/<key>_blastdb/`; the
  new key means a store filled before the index is rebuilt, not reused) and
  each KMARVEL task links it instead of running `makeblastdb` on a copy of
  the FASTA. A `--custom_kmarvel_db` without an index (or with one whose
  sequence and residue counts do not match the FASTA) is indexed per task as
  before. Results are identical (the order of supporting read ids within a
  row varies between runs, as before)
- **BlobTools parses the taxdump once per run**: a new `BLOBTOOLS_NODESDB`
  task turns the Metabuli database's `nodes.dmp`/`names.dmp` into BlobTools'
  nodesDB (~1 min) and every sample's `BLOBTOOLS` task reads it instead of
  parsing the taxdump itself (one sample: 58 s → 24 s). Blob tables are
  identical
- **ARG_FASTA_FORMATTER on the report processes' image**: its helper,
  `extract_sequences.py`, existed only inside the custom
  `quay.io/ffuentessantander/biopython_utils:1.0` image (Python 3.8.10,
  biopython 1.78); it is now in `bin/` (unchanged) and the process runs on
  `community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:a1f6f67b03eef1d9`
  (biopython 1.88; its `oras://` build `cd89ac4e30745df7` under Singularity
  and Apptainer). The ARG FASTA files are identical
- **One Python image for every report process**: the 17 report and
  aggregation processes (READS_REPORT, TAXONOMY_REPORT, TAXONOMY_PHYLOSEQ,
  KMARVEL_REPORT, RGI_REPORT, ARGS_OAP_REPORT, ARG_CONTIG_LEVEL_REPORT,
  BLOBPLOT, ARG_BLOBPLOT, BIN_*, AGGREGATE_*, RESULTS_SUMMARY) ran on three
  images (pandas 1.4.2, 2.0.3 and 2.2.3) and now share one Seqera Containers
  image: Python 3.13, pandas 3.1.0, numpy 2.5.4, matplotlib 3.11.2, seaborn
  0.13.2, h5py 3.16.0, openpyxl 3.1.5 and biopython 1.88
  (`community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:a1f6f67b03eef1d9`,
  and its `oras://` build `cd89ac4e30745df7` under Singularity and
  Apptainer). pandas 3 reads floats from the stage tables exactly, where
  pandas 2 could be one unit off in the last place, so some values move in
  their 16th-17th significant digit (e.g. ARGs-OAP copies per cell). The
  scripts that ran on pandas 1.4.2 now also read a cell holding the text
  `None` as missing (pandas 2 and later); no column they use holds it. Tables
  are otherwise unchanged and figures look the same. The 14 processes that
  had no `conda` directive now declare the same packages
- **phyloseq 1.46.0 → 1.54.0** in PHYLOSEQ_CONVERTER
  (`quay.io/biocontainers/bioconductor-phyloseq:1.54.0--r45hdfd78af_0`, R
  4.5.2), the docker image for every engine since no 1.54 Singularity image
  is published; the `.RDS` holds the same object
- **Databases are stored once and reused across runs (`storeDir`)**: the
  database download and build tasks (`FORMAT_*`, `DOWNLOAD_DEEPARG_DB`,
  `DOWNLOAD_GTDBTK_DB`, `RGI_LOAD`, `SOURMASH_TAX_PREPARE` and the
  decontamination index builds) store their output in
  `<databases_dir>/<database>/<registry key>/` (e.g.
  `kraken/standard-8/k2_ref_db`, `bwamem3_index/phiX174_human/contaminants_index`)
  instead of copying it there with `publishDir`. A later run with the same
  `--databases_dir` skips them, with any work directory (`[skipping] Stored
  process` in the log); another version goes into its own folder; the files
  are moved out of the work directory, so each database is on disk once
  (eggNOG 7 ~46 GB, WoLr2 ~94 GB, Metabuli ~110 GB used to exist twice).
  Keys: the registry key of each database; DeepARG (unversioned upstream)
  `deeparg/1.0.4`; SUPER-FOCUS `superfocus/<db>/<aligner>`; RGI
  `rgi/<card version>[_wildcard_k<kmer size>]` (`latest` is stored too: the
  first run fixes which CARD release it means for that `--databases_dir`;
  delete the folder or pin `--rgi_card_version` to update); bwa-mem3 index
  `phiX174_human` plus `_dense` with `--bwamem3_dense_sa`. `-stub` runs store
  under `<databases_dir>/stub/`. Builds from the user's own files
  (`--custom_host_fasta` / `--custom_phiX_fasta`, `--custom_rgi_wildcard`, a
  `--custom_sourmash_db` lineages file) still run every time and are copied
  to the old locations for reuse through `--custom_*`. The stored
  `versions.yml` of DeepARG, RGI, sourmash and the index builds is reused, so
  `software_versions.yml` reports the versions that built the stored
  database. Databases published by earlier releases (no `<key>/` level) are
  not found: pass them with `--custom_*`, or delete them. GTDB-Tk's package
  is unpacked into `gtdbtk_db/` instead of its release directory name.
  A launch warning lists databases in the old layout. Not covered: the
  sourmash k-mer zip, which Nextflow stages from its URL into each work
  directory (pass it with `--custom_sourmash_db`) (roadmap M9)
- **Breaking (contig taxonomy)**: Metabuli 1.2.0
  (`quay.io/biocontainers/metabuli:1.2.0--pl5321h0bb26bb_0` and its depot
  sif; new `METABULI_CLASSIFY`, `classify --seq-mode 3 --lineage 1`,
  `process_medium` with `--max-ram` from the task's memory) replaces megablast
  against NCBI nt (`NT_BLASTN`) under `--contig_tax_and_arg`. Its database is
  `--metabuli_db refseq_standard` (the Kraken2 PlusPF genome set with NCBI
  taxonomy; 80 GB download, 110 GB unpacked; `gtdb232` listed, not
  benchmarked) or `--custom_metabuli_db`; the score cutoffs are
  `--metabuli_min_score` (0.2) and `--metabuli_min_sp_score` (0.5). In the
  Phase 9a/9c benchmarks BLAST took 201,739 CPU-s on one 36.6 Mbp assembly
  against Metabuli's 443-942 CPU-s per assembly (5-12 GB); on ARG-bearing
  contigs Metabuli's genus agreed with BLAST on 91.8 % and its species on
  77.7 % where both name one, and it gave a genus to 73.9 % of all contigs.
  `Contig_tax_and_arg_prediction.tsv` takes its ranks from Metabuli's lineage:
  `superkingdom` (NCBI `domain`, or Viruses), `phylum`, `class` (new),
  `order`, `family`, `genus`, `species`, plus `taxonomy_rank` and
  `taxonomy_score`; unclassified contigs have empty ranks (BlobTools wrote
  `no-hit`). BlobTools keeps the tables and the phylum blob plot, fed
  Metabuli's per-contig taxids and the database's own taxdump. Metabuli's
  calls are published to `06_contig_taxonomy/metabuli/<sample>/`
- **Breaking (bin-level ARGs)**: `--arg_bin_clustering` takes the bins' ARGs
  from `DEEPARG_CONTIGS` (one DeepARG run on the assembly's Pyrodigal
  proteins) split by bin (new `BIN_ARG_SPLIT`), instead of Prodigal and
  DeepARG per bin. DeepARG min-max scales its features over its input file,
  so a per-bin run scored a bin's few candidates against each other (in
  Phase 9a a class A beta-lactamase scored 0.227 alone and 0.994 with the
  sample's other proteins; 228 of 247 hits were on both routes). PYRODIGAL
  and DEEPARG_CONTIGS now also run for `--arg_bin_clustering`; the per-bin
  files keep their paths (`05_arg_prediction/bin_level/{deeparg,proteins}/`)
  but hold Pyrodigal's genes (meta mode on the assembly)
- **DeepARG and BlobTools from biocontainers**: `DEEPARG_CONTIGS` and
  `DOWNLOAD_DEEPARG_DB` use `quay.io/biocontainers/deeparg:1.0.4--pyhdfd78af_0`,
  `BLOBTOOLS` `quay.io/biocontainers/blobtools:1.1.1--py_1` (and their depot
  sifs), replacing the `quay.io/ffuentessantander` images, which had no
  Dockerfile; the same Python, DIAMOND and library versions inside. DeepARG's
  Theano compile cache is kept in the task directory (the biocontainer has no
  writable `/.theano`). `DEEPARG_CONTIGS` requests 4 CPUs and 8 GB × attempt
  (3.2 cores and 0.9 GB used at 8 CPUs)
- **DeepARG no longer hides a DIAMOND failure**: deeparg ignores DIAMOND's
  exit status, so a DIAMOND killed for memory gave an empty or partial ARG
  table in a successful task. `DEEPARG_CONTIGS` now fails with DIAMOND's
  status (137 is retried with more memory)
- **ARGs-OAP 3.2.4 → 4.0.0, biocontainer** (`quay.io/biocontainers/args_oap:4.0.0--pyhdfd78af_0`
  and its depot sif, replacing `quay.io/ffuentessantander/args_oap:3.2.4`, which
  had no Dockerfile). 4.0.0 changes no database or pipeline step (it adds an
  optional absolute quantification, not used here); on a 1.88 M-pair sample the
  4.0.0 and 3.2.4 biocontainers gave identical outputs in both stages. Against
  the old image (DIAMOND 2.1.8, now 2.1.13), stage one extracted 22 fewer of
  9,569 reads and stage two kept 319.2 instead of 321.2 SARG reads (one novA
  reference); read, 16S and cell counts were identical. The image indexes its
  bundled databases inside its own package on first use, which a read-only
  singularity/apptainer image refuses, so the task runs a copy of the package
  from its work directory (indexes built in ~12 s). The published directory
  is now `args_oap/<sample>_args_oap/` (was `<sample>_args_oap_s1_out/`),
  with `stage_two_status.txt` (`ok`, `no_sarg_hit` when no read is left after
  the SARG search, `not_normalised` when no 16S or cell estimate, so stage two
  is skipped); a sample whose input file stage one drops after an error now
  fails the task (ARGs-OAP only logs a warning; exit 137, so retried with
  more memory, when a stage one process was killed for memory); an empty
  singleton file is skipped
- **Breaking (bin refinement)**: Binette 1.2.1 replaces MetaWRAP 1.2 for bin
  refinement with two or more `--binners` (Phase 7a benchmark,
  `docs/benchmarks/binning_2026.md`). On four per-sample assemblies it kept 45
  bins, 26 of them MIMAG high quality, where MetaWRAP kept 44 (23), for 3.0
  instead of 23.0 CPU-hours and 11 instead of 35 GB, and it found every GTDB
  species MetaWRAP found. What changes for an existing setup:
  - refined bins are published as `refined_bins/<sample>_binette_bins/binette_binN.fa`
    (was `<sample>_metawrap_<completeness>_<contamination>_bins/bin.N.fa`),
    their CheckM2 report as `<sample>_binette_quality_report.tsv` (was
    `_metawrap_`), and the bin reports label them `Binette` (was `Metawrap`);
    Bakta and the ARG bin clustering name their outputs after the new bins
  - `--bin_min_completeness` / `--bin_max_contamination` (defaults 50 / 10)
    replace `--metawrap_completeness` / `--metawrap_contamination`, which still
    work with a warning; an old name and its new one with different values stop
    the run at launch. Binette applies the cutoffs with CheckM2 scores
    (MetaWRAP used CheckM 1)
  - `BINETTE` requests 8 CPUs and 36 GB (`process_medium`); `METAWRAP`
    requested 16 CPUs and 80 GB
  - a binner without bins is left out of the refinement, and a single bin set
    is refined like any other (MetaWRAP 1.2 could not refine one set)
- **CheckM2 taken from Binette when bins are refined** (performance review
  M7): with two or more binners, Binette's own CheckM2 run on the raw and the
  refined bins replaces `CHECKM2_BATCH`, which now runs only for a single
  binner. On four per-sample assemblies the separate run took 4.5 CPU-hours
  and 12 GB, and Binette's reports put every bin (176 raw, 45 refined) in the
  same MIMAG class as it. The reports keep their names and place
  (`quality/checkm2/<sample>_<binner>_quality_report.tsv`) and CheckM2 1.1.0's
  columns (`bin/binette_quality_reports.py`). Small output changes: values come
  from one CheckM2 run per sample, so completeness can differ from a separate
  run by up to ~2.6 points near the thresholds; `Total_Coding_Sequences` and
  `Average_Gene_Length` come from Binette's gene calls on the whole assembly
  (within ~2 % of CheckM2's per-bin counts on a real bin), and
  `Translation_Table_Used` and `Additional_Notes` are empty
- **SemiBin2 bins a co-assembly with a pre-trained model** (new
  `--semibin_coassembly_mode`, default `pretrained`, and
  `--semibin_coassembly_env_model`, default `global`): `single_easy_bin` on
  the pooled BAM instead of training a model on the co-assembly. On a
  five-sample co-assembly training took 24.8 CPU-hours (8.5 h), more than the
  MEGAHIT assembly, and the pre-trained model 0.65; after Binette both gave 36
  bins (25 and 23 MIMAG high quality). Co-assembly bins change;
  `--semibin_coassembly_mode train_self` keeps the previous method, now at 4
  CPUs (more threads made training slower). Per-sample assemblies keep
  `--semibin_env_model` (`human_gut`)
- **Co-assembly: one alignment per sample** (issue #28, performance review
  M1). Each sample is mapped once against the co-assembly, whenever binning,
  contig taxonomy or contig-level functional annotation needs a BAM. These
  per-sample BAMs count genes (as before) and now also give MetaBAT2 its
  depths and the bins their per-sample coverage; the pooled BAM that
  SemiBin2, COMEBin and BlobTools read is their `samtools merge`
  (`NFCORE_SAMTOOLS_MERGE`, nf-core `samtools/merge`, samtools 1.24), with
  the same records as the pooled alignment task wrote. A sample used to be
  mapped up to three times (pooled, per sample for gene counting, and again
  against the refined bins for bin depth). Output changes:
  - MetaBAT2 gets one depth column per sample instead of one pooled column
    (owner decision on `docs/benchmarks/binning_2026.md`). On a five-sample
    co-assembly its MIMAG high-quality bins went from 11 to 22-23 (55 bins
    instead of 65), and Binette from 36 bins with 23 high quality to 36 with
    25. SemiBin2's bins are unchanged
  - Bin coverage (`04_binning/coassembly/coverage/<sample>_bin_depth.tsv`)
    counts each sample's co-assembly alignment over each bin's contigs,
    instead of mapping the sample again against the bins only, where reads
    from contigs in no bin could land on a bin. On the same 36 bins values
    are equal or lower: median 0.97 of the old value, 0.23-1.00 per bin,
    rank correlation 0.998, contig counts unchanged. Under
    `--read_aligner bowtie2` bin depth no longer maps each sample once per
    bin
  - Removed processes: `BWAMEM3_SAMTOOLS_PER_SAMPLE`,
    `BOWTIE2_SAMTOOLS_PER_SAMPLE`, `BWAMEM3_BINS_INDEX`, `BWAMEM3_BIN_DEPTH`,
    `BOWTIE2_SAMTOOLS_DEPTH`, `BEDTOOLS` and `BINS_REFERENCE` (now
    `BIN_CONTIG_TABLE`, the contig -> bin table only). The empty-contig
    report of `CONTIG_FILTER_SUMMARY` lists the samples, no longer a
    `coassembly` row
- **GTDB-Tk places genomes with 4 pplacer threads** (performance review
  M10; new `--gtdbtk_pplacer_cpus`, default 4, was a fixed 1): on 119 genomes
  forced through pplacer the backbone tree took 17.9 instead of 36.2 min and a
  class-level tree 72.9 instead of 108.9 min, for 142.5 instead of 133.3 GB.
  Classifications identical. `GTDB_TK_BATCH` keeps its 256 GB request
- **Binning tool updates** (Phase 7a benchmark, `docs/benchmarks/binning_2026.md`)
  - SemiBin2 2.1.0 → 2.6.0 (`quay.io/biocontainers/semibin:2.6.0--pyhdfd78af_0`)
    for `SEMIBIN`, with a fixed `--random-seed` (new `--semibin_random_seed`,
    default 11): unseeded runs gave one bin more or less between reruns of a
    sample. Bins change: on four per-sample assemblies the raw MIMAG high
    quality bins went from 18 to 23, on a five-sample co-assembly from 17 to
    24. The co-assembly mode reads 2.6.0's `model.pt` (2.1.0: `model.h5`)
  - MetaBAT2 2.15 → 2.18 (`quay.io/biocontainers/metabat2:2.18--h38e344b_2`)
    for `METABAT2` and `CALCULATE_DEPTH`. 2.18 writes depth fields after the
    contig name in bin FASTA headers; `METABAT2` cuts them, as the refiner and
    the bin depth step match contigs by name. Bins change slightly with the
    same `--seed 3` (raw MIMAG high quality bins 11 → 14 on four per-sample
    assemblies, 11 → 11 on a co-assembly)
  - MMseqs2 15.6f452 → 18.8cc5c (`quay.io/biocontainers/mmseqs2:18.8cc5c--hd6d6fdc_0`,
    and its depot.galaxyproject.org image under singularity, which `CLUSTERING`
    did not have) for `CLUSTERING`: the ARG clusters of 456 proteins were
    identical at all four identity levels
  - COMEBin 1.0.4 → 1.1.0 (`quay.io/biocontainers/comebin:1.1.0--hdfd78af_2`)
    for `COMEBIN`, which stays opt-in. The image needs three fixes, all in the
    module: its `realpath` is BusyBox's, which lacks the `-e`/`-m`/`--` options
    `run_comebin.sh` uses (a Python `realpath` is written into the task
    directory), the default device is `cuda` on a CPU-only PyTorch (`-d cpu`),
    and bins keep the whole contig header (cut to the name). It now gets a fixed
    `-s` seed (new `--comebin_random_seed`, default 11). Same CPU time as
    1.0.4 (38 CPU-hours on a 37 Mbp assembly) with less memory. `COMEBIN` now
    requests 8 CPUs (was 16; it kept at most ~7 busy) and documents its cost.
    **Fix**: a failed attempt now fails the task, so Nextflow retries it with the
    smaller batch settings; before, the first failure (an out-of-memory kill
    included) wrote `FAILED.txt` and exited 0, so the retries never ran and the
    run went on with an empty COMEBin. `FAILED.txt` is now written only when the
    last attempt fails
  - GTDB-Tk 2.7.2 → 2.8.0 (`quay.io/biocontainers/gtdbtk:2.8.0--pyhdfd78af_0`
    and its depot.galaxyproject.org image, which has every command
    `GTDB_TK_BATCH` calls) for `GTDB_TK_BATCH`, with the same R232 reference
    data. It ships skani 0.4.0 (2.7.2: 0.3.2), which reads the R232 sketches;
    classifications were identical on 120 and 219 genomes
- **Breaking (default taxonomic profiler)**: `--taxonomic_profiler` defaults
  to `sylph` instead of `sourmash`: sylph profile + sylph-tax against GTDB
  r232. A run that keeps the default now downloads the sylph database (20 GB, plus 5.5 MB of
  sylph-tax metadata) unless `--custom_sylph_db` and
  `--custom_sylph_taxonomy` point at local copies; sourmash runs needed a
  3.0 GB GTDB r220 download. Results are not comparable with sourmash runs
  (different method, database and GTDB release): set
  `--taxonomic_profiler sourmash` to continue a series of sourmash results.
  On three real samples of 2 M read pairs, `SYLPH_PROFILE` took 15-22 s per
  sample at 4 CPUs where `SOURMASH` took 19-23 min on one CPU. What else
  changes for an existing setup:
  - singleton reads are no longer profiled: sylph reads R1/R2 only (it
    would treat a singleton file as a separate sample), where sourmash
    sketched R1, R2 and the singletons together
  - `SYLPH_PROFILE` requests 4 CPUs and 12 GB with the default two-stage
    database (36 GB for a single-stage `.syldb`), where `SOURMASH` requested
    1 CPU and 4 GB
  - `--custom_sourmash_db` alone no longer runs sourmash: pass
    `--taxonomic_profiler sourmash` with it (a custom Kraken2 database
    already needed `--taxonomic_profiler kraken2`). The pipeline warns at
    launch when the selected profiler has no custom database and another
    profiler's does

- **Co-assembly MEGAHIT memory from the input size**: the co-assembly task
  requests 6 GB per GB of gzipped pooled reads, at least 72 GB, times the
  attempt (was 72 GB × attempt for every MEGAHIT task); per-sample assembly
  keeps 72 GB. A 404 M-read co-assembly needed ~86 GB for MEGAHIT's graph
  build and failed its first attempt at 72 GB after 2 h 19 min; it now
  requests ~150 GB. Requests are capped by `--max_memory` (default 128 GB),
  which a large co-assembly needs raised (`docs/manual.md`)

- **Less I/O in three read-level steps, same outputs**
  - `BWAMEM3_DECONTAMINATE` and `BOWTIE2_DECONTAMINATE` take the clean read
    count from the aligner's own summary (samtools fastq's processed and
    singleton counts; bowtie2's "aligned concordantly 0 times") instead of
    decompressing the written reads again (`bin/clean_read_count.sh`, which
    stops the task if the summary line is missing)
  - `ARGS_OAP` links the reads into its input folder instead of copying
    them (a full extra copy of each sample's reads per task)
  - `MICROBECENSUS` counts the bases of its input files in parallel (one
    process per file, reading plain FASTQ in large blocks) instead of
    MicrobeCensus' single-threaded parser, which took about as long as the
    genome-size estimate at full depth; `total_bases` and the genome
    equivalents are unchanged (files that are not plain 4-line FASTQ are
    counted by the stock code). `bin/run_microbe_census_py3fix.py` now also
    stops when the installed MicrobeCensus is not the v1.1.1 code it patches.
    It now asks for 4 CPUs (was 2): its RAPsearch step took 40 min at 2
    threads, 21 at 4 and 14 at 8 on the 2 M sampled reads, so a full-depth
    sample should take ~30 min instead of ~50

- **One CheckM2 run for all binners** (`CHECKM2_BATCH`): every bin of every
  sample and binner goes into a single `checkm2 predict` (renamed
  `<sample>__<binner>__<bin>`), which is then split into the same
  per-sample, per-binner reports as before. On four test assemblies (228
  bins) the step took 31 min instead of 47 (one DIAMOND search and model
  load instead of one per binner), with peak memory 19 GB instead of 14.
  Values move slightly: CheckM2's numbers depend on which genomes are
  searched together (already the case before, when a binner's bins were
  pooled across the run's samples), and 6 of the 228 rows changed by at
  most 0.11 completeness and 0.02 contamination points; no bin changed
  MIMAG quality class, and every other column is unchanged. Report rows are
  now sorted by bin name. Bins are linked into the run instead of copied,
  and `.fasta`/`.fna` bins are now assessed too (before, they were
  collected but skipped by `-x .fa`). A missing CheckM2 report now stops
  the task with a message instead of a Python traceback

- **Tool updates with unchanged outputs**
  - bwa-mem3 0.14.0 → 0.15.0 and samtools 1.22.1 → 1.24
    (`community.wave.seqera.io/library/bwa-mem3_samtools:96d089551af9e9c3`,
    built by Seqera Containers like the previous image) for every bwa-mem3
    process. Existing bwa-mem3 indexes work unchanged; clean reads and index
    files are byte-identical. The image is pinned for every container engine:
    its singularity build lacks `find`, `zcat` and `gzip`
  - Bowtie2 2.5.3 → 2.5.5 (`quay.io/biocontainers/bowtie2:2.5.5--ha27dd3b_0`)
    for `BOWTIE2_DECONTAMINATE`, `BOWTIE2_BUILD_COMBINED` and `WOLTKA_ALIGN`,
    and one Seqera Containers image with Bowtie2 2.5.5 and samtools 1.24
    (`community.wave.seqera.io/library/bowtie2_samtools:6243cc3671a7ee48`)
    for `BOWTIE2_SAMTOOLS` (was Bowtie2 2.4.4 + samtools 1.16.1) and
    `BOWTIE2_SAMTOOLS_DEPTH` (was Bowtie2 2.5.1 + samtools 1.17), with the
    same parameters. Indexes are byte-identical, decontamination keeps the
    same reads. The bioconda 2.5.5 build checks for an AVX2 binary it does not
    ship, so it prints `Failed to launch x86-64-v3 version` on most CPUs and
    runs the default binary, as 2.5.3 did (no speed change); `WOLTKA_ALIGN`
    drops that line from its published log. The bowtie2+samtools image is
    pinned for every container engine: its singularity build lacks `gzip`,
    `zcat` and `find`
  - BBMap 39.06 → 40.05 (`BBMAP`, biocontainer and its depot singularity
    build): filtered contigs are byte-identical. The published
    `<sample>_contig.stats` keeps every number but labels sizes as `Mb` and
    `Kbp` where 39.06 wrote `MB` and `KB` (BBMap 40's `stats.sh`); nothing in
    the pipeline parses that file
  - BLAST+ 2.15.0 → 2.17.0 (`quay.io/biocontainers/blast:2.17.0--h66d330f_0`)
    for `NT_BLASTN`: on one assembly against the full nt database the hits
    are byte-identical
  - Bakta 1.12.1 → 1.12.2 (`quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0`)
    for `BAKTA_BAKTA` (the pipeline's override of the nf-core module) and
    `FORMAT_BAKTA_DB`; same AMRFinderPlus (4.2.7), so existing databases keep
    working. On one real bin every annotation is identical; only the version
    and date in the headers change. `BAKTA_BAKTA` now reads the version from
    `bakta --version`'s standard output only: 1.12.2 prints a Python
    `SyntaxWarning` on standard error, which ended up in `versions.yml`
  - Kraken2 2.1.6 → 2.17.2 for `KRAKEN2` (the nf-core module, pipeline
    override): a Seqera Containers image built from the module's recipe
    with kraken2 2.17.2, coreutils 9.5 and pigz 2.8
    (`community.wave.seqera.io/library/kraken2_coreutils_pigz:658cf70caab8666d`;
    the kraken2 biocontainer has no pigz, which the module calls). It is
    pinned for every container engine: its singularity build lacks `gzip`,
    and kraken2 then classifies 0 reads of a gzipped input and exits 0.
    Databases built with Kraken2 2.1.x load unchanged; on three real samples
    of 2 M read pairs the Kraken2 and Bracken reports are byte-identical.
    2.17.2 classifies faster and loads a database with 8 threads (2.1.6:
    one): alone, a sample took ~1 min instead of ~2.3 against a 67 GB
    database, and three samples at once against an 8 GB database 30-34 s
    instead of 39-47 s; but three samples loading the 67 GB database at the
    same time took 7-8 min instead of ~3
  - sourmash 4.8.11 → 4.9.4 (`quay.io/biocontainers/sourmash:4.9.4--hdfd78af_0`,
    and, under singularity and apptainer, the depot.galaxyproject.org
    singularity build of the same tag; before, the docker image for every
    engine) for `SOURMASH` and `SOURMASH_TAX_PREPARE`: the same taxonomy
    database, gather columns and matches on three real samples (GTDB RS226
    k31); same speed. Both processes ran under apptainer from the sif with
    docker's outputs
  - ubuntu 22.04 → 24.04 for `QFILTER`, `COUNT_READS` and
    `CONTIG_FILTER_SUMMARY` (read counts identical; `software_versions.yml`
    now shows bash 5.2.21 and gzip 1.12)

- **nf-core modules updated (issue #35)**: `fastp` 1.0.1 → 1.4.0
  (`community.wave.seqera.io/library/fastp:1.4.0--df415eab5e33cb11`),
  `samtools/index` 1.22.1 → 1.24 (the pipeline's override,
  `quay.io/biocontainers/samtools:1.24--h9dcdb79_1`), `kraken2/kraken2` and
  `bracken/bracken` (same tool versions). All four now report their versions
  on the `versions` topic; `software_versions.yml` keeps its format
  - fastp 1.4.0 output: on 10 M read pairs of a large sample the trimmed
    and clean reads were identical to 1.0.1. The fastp JSON gains an
    `adapter_dimer_reads` filter count: 5,496 of the 426,918 failed reads,
    which 1.0.1 counted as too short or low quality, so the failure reasons
    shift while the passed count stays the same; on other data the read
    counts may shift slightly
  - fastp gets `--thread` = CPUs − 2 for paired reads (fastp 1.3.6 no
    longer counts its two reader threads in `--thread`), so at the unchanged
    8 CPUs it runs 6 workers instead of 8. FASTP per task is therefore slower
    than before: 76 s vs 63 s per 10 M read pairs (72 s with the level 1
    output below), although fastp 1.4.0 itself uses ~22 % less CPU time than
    1.0.1 and is as fast at the same thread count. CPUs stay at 8: every CPU
    count reserves the same core-seconds per read; on a large host,
    `withName: '.*:FASTP' { cpus = 10 }` in a `-c` file restores the old speed
  - The duplicate `--detect_adapter_for_pe` is gone from FASTP's `ext.args`
    (the module passes it for paired reads)

- **RGI 6.0.3 → 6.0.8** (`quay.io/biocontainers/rgi:6.0.8--pyh05cac1d_0`, and
  the depot.galaxyproject.org singularity build of the same tag) for
  `RGI_BWT`, `RGI_KMER`, `RGI_LOAD` and `RGI_LOAD_WILDCARD`. Inside: KMA
  1.6.11 (was 1.4.9), samtools 1.22.1 (was 1.9), DIAMOND 2.2.1 (was 0.8.36).
  Existing `rgi load` databases (made with 6.0.3) work unchanged
  - `rgi bwt` no longer rescans its read table once per reference with
    reads: on 10 M read pairs `RGI_BWT` takes 12-15 min instead of 17 min
    and reads 23-28 GB instead of 40-81 GB, and its memory is 4.3 GB (6.0.3:
    13-18 GB, which the trace reported as ~57 GB). `RGI_KMER` takes ~4 min
    instead of ~5.5
  - Results change slightly because of KMA 1.6.11 (RGI 6.0.8 requires KMA
    >= 1.4.17): reads land on nearly the same references, but KMA reports
    more references with a consensus sequence, and `rgi bwt` reports only
    those. On three samples at 10 M read pairs the raw gene tables list
    53-61 % more genes (mostly under 10 reads) and 5-11 % more mapped reads;
    the `00_summary` RGI genes (80 % coverage) were the same 124, with read
    counts shifted for 59 of them. Results are not comparable read for read
    with runs made with RGI 6.0.3
  - `bin/rgi_bwt_kma_fix.py` now also filters `--rgi_aligner bowtie2` and
    `bwa`, which write every read to the SAM: 6.0.8 would hold each one in
    memory (~1 KB per read). It drops only the pairs with no mapped mate,
    which reach no RGI output (same tables as an unfiltered run on 500k read
    pairs), and stops when the aligner fails. A killed aligner or filter
    stops the task with 128 + signal, so an out-of-memory kill (137) is
    retried with more memory
  - `bin/rgi_bwt_kma_fix.py` now also groups the kept reads by name, because
    6.0.8 runs `samtools fixmate`, which pairs only mates on adjacent lines
    and KMA writes them in a thread-dependent order: the BAM is now the same
    between runs, and the Mate Pair Linkage columns are filled in.
    `bin/rgi_kmer_kma_fix.py` drops its KMA BAM fix (6.0.8 reads the BAM
    correctly, including the first alignment, which the old fix skipped)
  - `software_versions.yml` now records the RGI and KMA versions (both were
    empty or wrong: `rgi --version` and `kma --version` print usage)
  - `RGI_BWT` asks for 4 CPUs (was 8) and 8 GB times the attempt (was
    36 GB): it used 190-290 % CPU at either size and took 4-11 % longer at 4
    CPUs on 10 M read pairs, and its memory stays at ~4.3 GB from 1 M to 10 M
    read pairs (0.4 GB without WildCARD). `RGI_KMER` keeps 2 CPUs and 36 GB
    (20-22 GB measured; a few deep samples need the 72 GB retry)

- **fastp writes its trimmed reads at gzip level 1** (`--compression 1`,
  was level 4): the file is not published and is read once by
  decontamination. Against level 4 with fastp 1.4.0: 8-10 % faster and 7-9 %
  less CPU time for a 4 % larger intermediate file; reads unchanged

- **`--publish_dir_mode link` documented** (manual section 6.1, parameters,
  `DISK_OPTIMIZATION.md`): hard links take no extra space and survive
  deleting the work directory, but need the work directory and `--output` on
  one filesystem; across filesystems Nextflow 25.10.7 and 26.04.4 fail the
  run at the first publish (`Invalid cross-device link`) instead of copying,
  so the default stays `copy`

- **`software_versions.yml` also collects the `versions` topic**: current
  nf-core modules report `[process, tool, version]` tuples on the `versions`
  topic instead of a `versions.yml` file. A new `SOFTWARE_VERSIONS`
  subworkflow writes them in the same format as the local modules' files
  (one block per process), so the file and `RESULTS_SUMMARY` are unchanged.
  No module emits the topic yet; the nf-core module updates (issue #35)
  will be the first to use it

- **CPU requests sized to measured use** (`config/modules.config`):
  `SYLPH_PROFILE` 8 → 4, `MICROBECENSUS` 8 → 2 (4 since the parallel base count, above), `WOLTKA_CLASSIFY` 8 → 2,
  `TAXONOMY_PHYLOSEQ` 4 → 2 (each used well under its request in real runs),
  and `CHECKM2_BATCH` 8 → 16 (one task over every bin at the end of a binning
  run, 585-673 % CPU of 8). Outputs are unchanged; more tasks fit at once

- **The execution trace records requested resources**:
  `pipeline_info/execution_trace_*.txt` adds the `start`, `complete`, `%mem`,
  `cpus`, `memory`, `time`, `attempt` and `workdir` columns, so CPU and memory
  requests can be compared with what each task used

- **`SOURMASH` no longer caps itself at 24 parallel tasks** (`maxForks 24`
  removed): the local executor's CPU and memory pool already limits
  concurrency; on a cluster or cloud profile the executor's `queueSize`
  does (100; `--slurm_queue_size` on SLURM, or `executor { queueSize = N }`
  in a `-c` config)

- **`RGI_REPORT` adds coverage-filtered counts**: `rgi bwt` lists every gene
  with at least one mapped read (38-548 per sample in a 32-sample run), so
  `RGI_summary_report.csv` gains `AMR_Genes_cov<N>`, `Mapped_Reads_cov<N>`,
  `Unique_Drug_Classes_cov<N>` and `Unique_AMR_Families_cov<N>`, counting the
  genes whose best-covered reference sequence reads cover at least
  `--rgi_summary_min_coverage` % (default 80). The existing columns are
  unchanged; the four plots now use the filtered genes and say so in their
  titles

- **Breaking (default aligner)**: `--read_aligner` defaults to `bwamem3` instead of
  `bowtie2`, after a benchmark on five real metagenomes and a spiked mock community
  (`docs/benchmarks/bwamem3_vs_bowtie2.md`): host removal 4.1x faster, reads-to-contigs
  mapping 3.9-6.2x faster with the alignment filter, co-assembly bin depth ~34x faster,
  no human pairs leaked from the spike-in (bowtie2 0.157%) and 0.11% of the mock
  removed (bowtie2 3.0%), the same bins and GTDB species. `--read_aligner bowtie2`
  stays as the fallback, unchanged. What changes for an existing setup:
  - building the human decontamination index needs ~75 GB RAM (bowtie2: ~6 GB) and
    mapping peaked at ~16 GB per task (~4 GB). The pipeline warns at launch when
    `--max_memory` is lower (for the built-in `--host_db`; not for `--custom_host_fasta`)
  - the index is published to `<databases_dir>/bwamem3_index/`; a Bowtie2
    `--custom_decontamination_index` is rejected at launch, with a message naming
    `--read_aligner bowtie2`
  - clean-read counts are lower than in bowtie2 runs (a pair with one host mate is
    removed), and `-resume` of an earlier project re-runs from decontamination
  - the CPU needs AVX2 (x86-64-v3); without it the `BWAMEM3_*` tasks stop with
    "Illegal instruction" (exit 132)
  - the `--bowtie_*` options apply only under `--read_aligner bowtie2`

- **Breaking (Nextflow version)**: minimum Nextflow raised again, from
  24.04.0 (v1.1) to **25.10.0**, and nf-schema from 2.4.2 to 2.7.3. The code now
  follows Nextflow's strict syntax, whose parser needs nf-schema >= 2.7.2,
  which in turn needs Nextflow >= 25.10. nf-schema 2.8.0 needs Nextflow >= 26.04,
  so the plugin stays pinned at 2.7.3
- **Breaking (GTDB-Tk databases)**: GTDB-Tk re-pinned 2.5.2 → 2.7.2 and the
  reference-data registry moved from GTDB R220 to **R232** (~61 GB download,
  pinned release URL; default `--gtdbtk_db release_232`). GTDB-Tk 2.7.x
  accepts only R232 data, so a `databases/gtdbtk/` directory cached by earlier
  pipeline versions (R220) no longer works — delete it to re-download, or pass
  an R232 directory with `--custom_gtdbtk_db`. The upstream-removed
  `--skip_ani_screen` flag was dropped from the `classify_wf` invocation (the
  ANI pre-screen now always runs, against the skani DB bundled in the R232
  package), and the module's synthetic empty-report headers were updated to
  the 2.7 column schema (`fastani_*` → `closest_genome_*`;
  `bin_tax_report.py` already handled both namings)
- **Breaking (output layout)**: contig gene calling switched from the nf-core
  Prodigal module to a shared Pyrodigal step; its outputs moved from
  `05_arg_prediction/contig_level/prodigal/` to
  `07_functional_annotation/gene_calling/` (same predictions, gzipped, now
  produced once for both DeepARG and functional annotation)
- **Breaking (output layout)**: under `--assembly_mode coassembly`, the CheckM2
  and GTDB-Tk reports moved from `04_binning/per_sample/coassembly/quality/`
  and `.../taxonomy/` to `04_binning/coassembly/quality/checkm2/` and
  `04_binning/coassembly/taxonomy/gtdbtk/`, next to the co-assembly bins; a
  co-assembly run no longer creates `04_binning/per_sample/`. Per-sample mode
  is unchanged
- **K-MARVEL database provenance**: a `--custom_kmarvel_db` without a
  `DB_VERSION` file was recorded as `card: "custom"` in
  `software_versions.yml`; it is now recorded as
  `custom (CARD_protein_all.fasta md5 <md5>)`, so the CARD reference used can be
  traced (`bin/kmarvel_db_version.sh`, tested by
  `tests/bin/test_kmarvel_db_version.sh`). A `DB_VERSION` file, as written by
  `FORMAT_KMARVEL_DB`, is still recorded as is (first line)

### Removed

- *Breaking* (conda): **`-profile conda` is removed** (roadmap Phase 41b). Most of the pipeline's modules have no
  conda package, so under that profile their tasks ran whatever the host had installed. Use a container engine:
  `docker`, `singularity`, `apptainer` or `podman`.
- `assets/schema_input.json`, the samplesheet schema no parameter referenced (issue #33):
  nothing validated against it, and its sample-name rule was looser than the checks
  that run. `subworkflows/local/input_check.nf` is the samplesheet check, and the
  manual (section 4) and `docs/parameters.md` describe its rules.
- `bin/r_scripts_temp/`: the legacy R report scripts (and the Dockerfile of
  the old `r_reports` image), kept as the reference for the R→Python port.
  Where their inputs still exist, they were run against their Python
  replacements on the same inputs: the tables match except for known
  pipeline changes (Binette bins are labelled refined where R expected
  MetaWRAP; contig ranks come from Metabuli, not BlobTools' `-undef` fills),
  and every figure difference is a deliberate redesign or an R defect.
  `Tax_unify_report.R`'s per-sample kraken2 summary is no longer written, so
  it was checked through an input rebuilt from the raw kraken2 reports. Five
  had no input left (KARGA/KARGVA, kraken-biom, per-bin mmseqs searches, the
  old co-assembly naming, and the per-sample MetaWRAP/COMEBin quality plot,
  which had no Python port) and were retired without comparison. Nothing
  called them; outputs do not change. The ports' docstrings name their R
  original, which stays in git history at
  `4bbde470298d487f92fcff85bda5a8154957f654:bin/r_scripts_temp/`.
  `bin/tables_to_phyloseq_simple.R` (`--create_phyloseq_rds`) stays
- `00_summary/README.docx`: the run summary's README is `README.md`, and the
  report itself is the HTML site and `results_summary.pdf`
- The pickled figures of BLOBPLOT and ARG_BLOBPLOT (`*_final_blobplot.pkl`,
  never published)
- **Breaking**: megablast against NCBI nt for contig taxonomy (`NT_BLASTN`,
  `FORMAT_NT_BLAST_DB`, `FORMAT_TAXDUMP_FILES`, `bin/blast_nt_reformat.sh`,
  `bin/tax_files_reformat.sh`) and its parameters `--blast_db`,
  `--custom_blast_db`, `--taxdump_files` and `--custom_taxdump_files`: passing
  one aborts the run at startup. The ~434 GB nt database is no longer needed;
  BlobTools reads the taxdump of the Metabuli database
- `PRODIGAL_BINS` and `DEEPARG_BINS` (bin-level ARGs now come from
  `DEEPARG_CONTIGS`, see Changed)
- **Breaking**: KARGA and KARGVA (read-level MEGARes genes and variants) are
  removed, with `ARG_NORM_REPORT` (`bin/arg_norm_report.py`) and its
  `05_arg_prediction/read_level/summary/KARGA_norm.csv` / `KARGVA_norm.csv`,
  the `karga/` and `kargva/` outputs, and the summary's `arg_karga_*` /
  `arg_kargva_long` tables, `karga_*` / `kargva_*` columns and
  `arg_karga_class_heatmap`. Each took ~4 h of single-threaded Java per
  full-depth sample, KARGA's coverage was not reproducible run to run, and
  CARD is covered by K-MARVEL and RGI. `--karga_db`, `--kargva_db`,
  `--custom_karga_db` and `--custom_kargva_db` are gone: passing one aborts
  the run at startup, so remove them from params files. The summary no longer
  reads `KARGA_norm.csv` from older results directories
- **Breaking**: the MetaCerberus contig annotation path —
  `--contig_level_metacerberus`, `--metacerberus_hmm`,
  `--metacerberus_minscore`, `--metacerberus_evalue` and its
  `07_functional_annotation/contigs/` output. Superseded by the contig
  functional branch (`--contig_level_functional`: eggNOG-mapper v3 +
  run_dbcan, TPM / copies-per-genome-equivalent tables), which also runs under
  `--assembly_mode coassembly`; one contig annotation backend is kept so the
  results have a single threshold model and ontology mapping. Passing any of
  these params aborts the run at startup

### Fixed

- **The results summary no longer says that read QC ran when it did not**: with `--quality_control false` the README,
  LLM guide and report listed "Read QC and host/contaminant removal" as `ran`, because the reads report is written in
  both modes. The stage now reads `not run`, the Methods say that the input reads were taken as the clean reads, and
  0 % removed in `samples_qc` is documented as not checked. With QC on, the Methods describe fastp and the host
  removal, which they did not name before. No table changes.
- **Documentation checked against the code and a full set of runs before the release**: the MetaBAT2 options
  `--metabat_minCV` / `--metabat_minCVSum` are mean coverages, not coefficients of variation;
  `--rgi_min_kmer_coverage` is a number of k-mers; the EC numbers of the contig tables carry an `ec:` prefix the read
  tables do not have; database sizes, functional annotation costs and quoted error messages are current; the
  troubleshooting page starts with a table of symptoms.
- **RGI database guide** (`docs/RGI_WILDCARD_USAGE.md`, roadmap Phase 41c): the commands that build the KMA index once in
  the database made an empty folder with the index's own name beside the four index files.
- **Quality control runs under Singularity and Apptainer again** (roadmap Phase 41b): `QFILTER` named its ubuntu image
  with a tag and a digest, which Apptainer cannot pull, so every run with `--quality_control` stopped there.
  It, `COUNT_READS` and `CONTIG_FILTER_SUMMARY` now use the same image by digest alone, under every engine.
- **Retries follow the profile** (roadmap Phase 41b): `NONPAREIL`, `COMEBIN`, `MICROBECENSUS` and `RGI_BWT` kept 2 retries
  under `-profile aws`, `gcp` and `azure`, which give 3 because a spot node can be taken away.
- **`ext.singularity_pull_docker_container` works for every local module with an image of its own for Singularity and
  Apptainer** (roadmap Phase 41b; 13 more modules), so a site that cannot reach depot.galaxyproject.org can take the
  docker images. Not for the two eggNOG-mapper tasks, whose docker image is a different build.
- **Gene calling compresses its own four outputs only** (roadmap Phase 41b): `NFCORE_PYRODIGAL` also compressed a copy of
  the contigs, left an uncompressed one in the work directory and used every core of the machine for it. The outputs
  are the same.
- **SemiBin2's bins are no longer writable by everybody** in the work directory (`chmod 777`; roadmap Phase 41b).
- **The GTDB-Tk and Kraken2 database downloads get 48 hours instead of 4** (roadmap Phase 41b): `--kraken2_db gtdb_220`
  is a 415 GB download, GTDB-Tk's package 61 GB. Without `--slurm_queue_download` these two now go to the partition for
  jobs over 24 h. The docs state the download sizes.
- **Tasks ask for the CPUs they use** (roadmap Phase 41b, from the measured use of a reference run): the large database
  downloads 1 instead of 4, `BRACKEN` 1 instead of 4, `AGGREGATE_FUNCTIONS`, `AGGREGATE_READ_FUNCTIONS` and
  `RGI_REPORT` 2 instead of 4. Results are the same and `-resume` reuses the finished tasks.
- **SLURM runs on Nextflow 26.10 or later are no longer limited to `--max_cpus` CPUs and `--max_memory` in total**
  (roadmap Phase 41b): from that version Nextflow applies `executor.cpus` / `executor.memory` to the grid executors
  too, and the pipeline set them for the local executor under every profile. With the defaults (16 CPUs, 128 GB)
  one 16-CPU job ran at a time, whatever `--slurm_queue_size` said.
- **`--singularity_cache` and `--singularity_run_options` work without `-profile slurm`** (roadmap Phase 41b): with
  `-profile singularity` or `apptainer` alone they were accepted and ignored.
- **A run without bins, or with one binner that found none, no longer stops the summary** (roadmap Phase 41a):
  `CHECKM2_BATCH`'s empty and stub reports had the 12 columns of an older CheckM2; they have the 14 of 1.1.0.
- **Samples whose name contains `Singleton` pass the QC filter, and read counts above 2,147,483,647 work**
  (roadmap Phase 41a): `QFILTER` took fastp's paired and singleton reports by a text match on the name, and the count
  was read as a 32-bit integer; both stopped the run.
- **`--bracken_tax_level` above species works** (roadmap Phase 41a): the taxonomy tables kept only species rows, so
  the run stopped with "No species-level rows found". They now hold the taxa of the chosen level. The summary has no
  species values for such a profile: `n_species` and `shannon` are blank, the species tables, figure and `diversity`
  rows are left out, the watchlist's species read `NA_not_evaluated`, and the report names the level.
- **`--sourmash_tax_rank genus` or `strain` with a built-in database stops at launch** (roadmap Phase 41a) and names
  `--custom_sourmash_db`: the built-in databases have k-mers of 31 only, and every `SOURMASH` task failed. The docs
  give the built-in database's real size, 3.0 GB.
- **Reads or genomes with the same file name in different folders** (roadmap Phase 41a): `--assembly_mode coassembly
  --quality_control false` and `--custom_host_fasta` lists stopped with a file name collision. Co-assembly also takes
  hyphenated read names (`sample-R1.fastq.gz`, `sample-R1_001.fastq.gz`); names that already worked keep their role.
- **Quality class `Mid` of the bin report** (roadmap Phase 41a, owner decision): completeness >= 50 % and
  contamination < 10 %, the limits of the summary's medium tier; it was contamination <= 5 %, so bins of 5-10 % were
  `Low` in `Bin_quality_report.csv` / `Mag_quality_summary.csv` and medium in `mags`. Bin names are read as text.
- **A sample dropped by `--min_read_sample` is marked as dropped** (roadmap Phase 41a): `Reads_report.csv` and
  `Reads_report_taxonomy.csv` gave it 0 clean reads. Its clean reads are blank now, and a new last column `Status`,
  written only when a sample was dropped, says `dropped (--min_read_sample)` or `kept`. The summary lists the sample
  under Attention. With `--quality_control false` the option has no effect, and a launch warning says so.
- **Bin-level ARG proteins** (`--arg_bin_clustering`, roadmap Phase 41a): a DeepARG field with a space no longer shifts
  the columns read after it, a blank line in the table no longer stops the split, and the formatter does not write into
  its input files. A protein with several hits keeps the first one's name in its FASTA header, as before.
- **`RGI_REPORT`** (roadmap Phase 41a): `; ` between drug classes or mechanisms gave a second bar for the same
  category in the drug-class and mechanism plots (42 bars for 27 classes in one run); names are trimmed now. An RGI
  table that cannot be read stops the task with the file's name; it was left out with exit status 0.
  `RGI_summary_report.csv` is unchanged. The code is now `bin/rgi_report.py`.
- **Smaller fixes** (roadmap Phase 41a):
  - The CARD download retries, and a damaged WildCARD file stops `RGI_LOAD`; it was skipped and the index built without it.
  - `Contig_tax_and_arg_prediction.tsv` keeps an ARG or class name that reads as a number or as `NA`.
  - `--create_phyloseq_rds` stops with a message on an empty table, a blank count, or tables that hold different taxa or
    samples; `phyloseq()` dropped what did not match without one.
  - A run that stops on a samplesheet row leaves the `pipeline_info/` files of the earlier run in `--output`.
- **The Kraken2 and sourmash taxonomy tables have the same order in every run** (roadmap Phase 41a): the Kraken2 sample
  columns (and so the rows of its `*_sample_metadata.tsv`) and the taxa's rows of its tables and of sourmash's
  `*_tax_table.tsv` followed the tasks' work directories and differed between two fresh runs. They follow the sample
  names now; the values are unchanged.
- **One-time effect of Phase 41a on `-resume`:** the first `-resume` with this release repeats every task whose script
  changed, and what depends on it. `QFILTER` passes the reads on, so with `--quality_control true` that is everything
  after fastp, assembly and binning included. With `--quality_control false`: `MEGAHIT`, `BBNORM`, `BBMAP` and everything
  after the assembly (among them `CHECKM2_BATCH`, `BIN_QUALITY_REPORT`, `BIN_TAX_REPORT`, `BIN_ARG_SPLIT`,
  `ARG_FASTA_FORMATTER`, `ARG_CONTIG_LEVEL_REPORT`, `METAL_BIOCIDE_GENES`, `METAL_BIOCIDE_CONTIG_REPORT`), and the report
  tasks `READS_REPORT`, `TAXONOMY_REPORT`, `TAXONOMY_PHYLOSEQ`, `PHYLOSEQ_CONVERTER`, `RGI_REPORT` and
  `RESULTS_SUMMARY`. An index built from `--custom_host_fasta` is built again; databases already in `--databases_dir` are
  not downloaded or built again.
- **`-profile slurm`** (roadmap Phase 38f):
  - a job SLURM ended without an exit status (over its memory, a node failure, a preemption) stopped the run; it is
    now retried with more memory and time, as the other killed tasks are.
  - on a cluster that gives jobs their own `TMPDIR`, the directory was not mounted in the container and tools that
    make temporary files failed (K-MARVEL's `mktemp`); it is mounted now.
  - `-profile slurm,apptainer` ran the singularity engine on Nextflow 25.10.
- **An updated script module reruns the reports that use it on `-resume`** (roadmap Phase 38b): 13 report
  processes import other modules of `bin/`, which Nextflow does not follow, so after an update that changed only
  such a module `-resume` kept the old tables and report. Each script now names the modules it imports, and the
  summary also reruns when the pipeline version changes. **One-time effect:** the first `-resume` with this release
  repeats those report tasks (short ones; no assembly or binning), with `--isescan_prediction` and
  `--metal_biocide_contigs` together also ISEScan, and with `--read_level_functional superfocus` also SUPER-FOCUS
  (its exit status fix, below).
- **Launch checks and files of an earlier run** (roadmap Phase 38b):
  - `--isescan_prediction` with `--metal_biocide_contigs` as the only gene tool was accepted but the messages and
    docs said it needs an ARG tool; they now name every tool that counts.
  - `--host_db` and `--phiX_index` accept a genome that a `-c` file adds to the registry.
  - `--metabat_minContig` below 1500 is refused at launch; MetaBAT2 stopped on it after the assembly.
  - `--custom_panres_db` must hold `version.txt`, without which the release and its protein count went unchecked.
  - A run into an existing `--output` removes `pipeline_info/coassembly_groups.tsv` and `multisample_groups.tsv`
    of an earlier run when it has no groups itself (the summary read the old groups), and removes nothing when it
    stops on the samplesheet.
  - `--multisample_binning`: a group that QC or the contig length filter leaves with one sample is binned as
    without the option, not on a concatenation of one assembly.
- **Smaller fixes** (roadmap Phase 38b): CARD loading (`--rgi_prediction`) asks for 36 GB and 24 h instead of 2 GB
  and 4 h; the AMRFinderPlus database download checks every file's size; a SUPER-FOCUS failure keeps its exit
  status, so an out-of-memory stop is retried with more memory.
- **Names, labels and paths made of digits are accepted** (roadmap Phase 38b): `--output 2024`,
  `--summary_group_by 1`, `--slurm_account 12345`, `--summary_depth_marks 5000000` or `--bowtie_mp 6` stopped at
  launch with "Value is [integer] but should be [string]". 79 text and path parameters now take a number too, and a
  grouping parameter finds a column named `1`. The number `0` stops with a message instead of counting as not set.
  Leading zeros (`01`) are kept on Nextflow 26.04 or in a quoted `-params-file` value, not on the 25.10 command
  line (docs/parameters.md).
- **`-profile azure` launches on Nextflow 25.10**: it stopped with "Unknown config attribute
  `azure.activeDirectory`", because `conf/azure.config` had that block with only comments in it. Nextflow 26.10 was not
  affected.
- **Cloud profiles submit up to 100 tasks at once** (roadmap Phase 38b): `aws`, `gcp` and `azure` inherited the
  local executor's `queueSize`, which is `--max_cpus`, so a cloud run had at most 16 tasks submitted at a time by
  default. Each now sets its own `queueSize = 100`, as `slurm` does; change it with
  `executor { queueSize = N }` in a `-c` file.
- **Tool options set in a `-c` file reach their tool** (roadmap Phase 38b): the options of fastp, Kraken2, Bracken,
  both decontamination aligners, the assembly alignment filter, MetaBAT2, DeepARG, Metabuli and K-MARVEL were read
  before a `-c` file, so the tool ran with the default while the run's parameter record showed the new value. The
  same held for `store_clean_reads` and for the copy of an index or taxonomy built from `custom_host_fasta`,
  `custom_phiX_fasta` or `custom_sourmash_db`: set in a `-c` file, the index was built in every run and kept
  nowhere. Values from the command line, a `-params-file` or a profile always worked, and remain the documented
  place for parameters (manual, section 11.1); `publish_dir_mode` still has no effect from a `-c` file. A
  `--summary_group_by` / `--summary_order_by` column name may now contain a single quote.
- **IntegronFinder on SLURM goes to `--slurm_queue`**, not to `--slurm_queue_short`: it asks for 24 hours, which a
  short partition refuses (roadmap Phase 38b).
- `READS_REPORT` (`report_unify.py`) fails on a per-sample fastp or decontamination report it cannot read,
  or one without its sample row, naming the file. It left the sample out of `Reads_report.csv` (or wrote
  0 reads for the step) with a warning and exit status 0. `ARGS_OAP_REPORT` and
  `METAL_BIOCIDE_READ_REPORT` read a zero-byte `blastout.filtered.txt` as no hits instead of stopping with
  a traceback.
- Summary and report text: the "counts are read pairs, except ..." sentences (README and LLM guide units
  and pitfalls, the report's methods and caveats) are built from one list and name every column that is
  not read pairs, including `read_hits`, `args_oap_read_hits`, the metal / biocide `hits`, `motus_count`
  and the RGI / ARGs-OAP detection limits; the depth section's ARG load pointer names only the columns
  and tables the run has; the report and dictionary no longer quote error bounds measured on unnamed
  samples; K-MARVEL's detection limit is given in supporting read pairs and RGI's in mapped reads (both
  were "reads"); LLM_GUIDE.md says that in a merged summary a blank metal / biocide context column can
  mean the tool did not run for that batch; `results_summary.py --help` lists the inputs added since
  argNorm, and the usage texts of `taxonomy_report.py` and `taxonomy_phyloseq.py` name mOTUs.
- Summary `samples_qc`: count columns (`raw_pairs`, `qc_pass_pairs`, `clean_pairs`, `n_species*`,
  `n_arg_calls_tier*`, `acquired_genes`, `n_genes_*`, `sarg_n_subtypes`) and `sequencing_depth`
  `clean_pairs` are written as integers when a sample has no value (they were `3.0`); `low_depth` is blank,
  not `False`, for a sample without a read count.
- Metal / biocide genes on the contigs: a gene with a METAL and a BIOCIDE row from AMRFinderPlus keeps
  both (class `metal+biocide`, both compounds, the `amrfinderplus_*` values joined with `;`); it kept one.
  The `identity` column has one format, a number with one decimal (AMRFinderPlus's own value was copied:
  `97.00`, or `NA` for an HMM-only call, now blank).
- ARG blob plots (`--contig_tax_and_arg`): a contig with an AMRFinderPlus AMR call and no DeepARG hit is
  drawn, as the group "AMRFinderPlus call only" (an assembly with only such contigs got the placeholder
  "no ARG-carrying contigs"); a contig only RGI calls stays out, as from the ARG-bearing contig set.
- Metal / biocide identity bands (`--metal_biocide_contigs`): the texts no longer tie the fixed bands
  (50-70, 70-90, >= 90 %) to `--metal_biocide_min_identity`. The bands count every hit at the coverage
  cutoff whatever the identity cutoff; the bands tables (`<sample>.metal_biocide_identity_bands.tsv`,
  `Contig_metal_biocide_identity_bands.tsv`, the summary's `metal_biocide_contig_identity`) gain a
  `min_identity` column with the run's cutoff, and the report states it (per results directory in a
  merge; "not recorded" for results made before). With a cutoff other than 90 the parameter reference,
  the data dictionary and the report said that the band >= 90 held the reported genes.
- Summary: a sample ARGs-OAP ran on is no longer shown as "not run" when argNorm gave it no gene count.
  `sequencing_depth` has the ARGs-OAP columns whenever ARGs-OAP ran (blank, never 0, for a sample
  without a count; they were missing when no results directory had an argNorm table); the sample page
  says "ran; not normalised" or "ran; no argNorm table" instead of "not run"; LLM_GUIDE.md no longer says
  ARGs-OAP did not run when it ran without an argNorm count. A `no_sarg_hit` sample beside argNorm tables
  keeps its 0. Results directories made before argNorm carry no CARD mapping (manual).
- `docs/parameters.md` and `docs/WORKFLOW_DIAGRAM.md` give `--motus_db`'s default and only
  option as `v4.1`, the registry key; they said `4.1`, which the launch rejects.
  `tests/bin/test_schema_db_enums.sh` now checks the keys these two files give for every
  database parameter.
- `pipeline_info/software_versions.yml` is valid YAML when a version holds YAML syntax:
  with HUMAnN, the `humann_db` line (the database's `DB_VERSION`, `<key>: <provenance>` for
  every pipeline-built HUMAnN database) made the whole file unreadable to a YAML parser.
  A value with `: `, ` #`, a tab or another control character, a trailing `:` or a
  leading YAML indicator (`*`, `[`, ...) is now double-quoted. Tool lines are indented by
  four spaces, blank lines are dropped, and any other line (a module's stray output, a
  version's second line) is kept as a `# ...` comment under its process. The summary reads
  the same versions as before, quoted values as the same text, and files of earlier runs
  unchanged; it now also reads a tool key written in quotes.
- `RGI_KMER`'s time limit (`ext.time_limit`) is a number of seconds, `7200` (2 h, as
  before), instead of the duration `2.h`, which Nextflow cannot hash: `.nextflow.log` no
  longer has the debug line "Unknown hashing type: class nextflow.util.Duration" for
  every run with `--rgi_prediction`. A `-c` file that sets a duration still works: `8.h`
  with that log line, a string such as `'8h'` without it; give seconds
  (`ext.time_limit = 28800`) instead (`docs/troubleshooting.md`).
- A launch with a `--databases_dir` (the default) no longer prints "The `file()` function
  was called with a glob pattern ... use `files()` instead" on Nextflow 26.04: the check for
  databases in an earlier release's layout looks up its glob patterns (`gtdbtk/release*`,
  `sylph/*.syl*db`, `checkm2/*.dmnd`, `cog/*.def.tab`) with `files()`. The check itself is
  unchanged.
- An assembly whose contigs pass `--bbmap_length` but give Pyrodigal no gene no longer
  stops the run: EGGNOG_MAPPER_SEARCH, EGGNOG_MAPPER_ANNOTATE and DEEPARG_CONTIGS write
  the header-only tables of a run without hits instead of running their tool on an empty
  protein file, as RUN_DBCAN and FEATURECOUNTS_GENES already did, and the functional
  aggregation, argNorm, the contig ARG report, the bin ARG split and the summary take
  them (design doc Q24).
- SEMIBIN no longer stops the run on an assembly where SemiBin2 2.6.0 finds no bins
  for want of long contigs: every contig of 1,000-2,500 bp ("all are shorter than 2500
  basepairs"), and, for a co-assembly with `--semibin_coassembly_mode train_self`, no
  contig of 4,000 bp (its first step stopped before the no-bins check). Both now give an
  empty bin set with `SKIPPED.txt`, as the other no-bins cases did. The check is one
  script for both modes, `bin/semibin_collect_bins.sh` (issue #30).
- **Databases** (roadmap Phase 22):
  - A downloaded database was also copied into the results directory: the
    first run that downloaded one wrote it to `--databases_dir` and a second
    full copy to `<output>/format/`, `<output>/download/` or `<output>/rgi/`
    (the default publish rule still applied to the 19 database processes after
    they moved to `storeDir`). Those folders are no longer written; databases
    live in `--databases_dir` only. Results folders from earlier runs may still
    hold them and can be deleted.
  - The copies of builds from your own files (the decontamination index from
    `--custom_host_fasta` / `--custom_phiX_fasta`, RGI with
    `--custom_rgi_wildcard`, a `--custom_sourmash_db` lineages database) made
    by a `-stub` run now go under `<databases_dir>/stub/`, as the stored
    databases of a stub run already did, instead of where a real run's copy is
    taken from.
  - The sylph, CheckM2, COG and sourmash taxonomy databases are declared by
    their file names instead of a pattern, so no other file left in a store
    folder can be taken for the database. File names are unchanged and
    existing stores are reused.

- **Profiles** (roadmap Phase 22):
  - On Nextflow >= 26.04 the slurm, AWS, GCP and Azure profiles' settings were
    replaced by the defaults that `nextflow.config` set after them: under
    `-profile slurm` the run used the local executor's queue size (16 jobs,
    `--max_cpus`) instead of 100 (`--slurm_queue_size` had no effect), and the
    cloud profiles retried twice instead of three times and did not retry a
    preempted spot VM (exit 14 on Google Batch, 50001 on Azure Batch). The
    defaults now come before the profiles. The preemption codes are retried by
    every error rule, including the per-process ones (downloads, eggNOG-mapper,
    RGI, ...), which no profile setting could reach.
  - `-profile slurm_singularity` set only the executor; it now has the
    settings of `-profile slurm,singularity` (queues, account, queue size, image
    cache). `-profile local_docker` now switches the other container engines
    off, as `-profile docker` does.
  - The default `--databases_dir` (`<output>/../databases`) now follows an
    `output` set by a profile: the `test` profile without `--output` stored no
    database; it now stores them in `./databases`. An `output` set only in a
    `-c` config file still cannot set the default (that file is read later): a
    launch warning says to set `databases_dir` there too.
  - GTDB_TK_BATCH and WOLTKA_ALIGN (256 GB per attempt, clamped to
    `--max_memory`) no longer retry an out-of-memory exit once their request is
    at the cap, where a retry got the same memory and repeated the whole job.

- **Alignment steps** (roadmap Phase 22):
  - BOWTIE2_DECONTAMINATE (`--read_aligner bowtie2`) wrote bowtie2's full SAM
    output (every read, ~1.2 times the uncompressed FASTQ) to the work
    directory and deleted it at the end; it now goes to `/dev/null`.
  - BOWTIE2_SAMTOOLS left a large-genome Bowtie2 index (`.bt2l`, assemblies
    over ~4 Gbp) in every sample's work directory.
  - The aligner and samtools in the same pipe (BWAMEM3_DECONTAMINATE,
    BWAMEM3_SAMTOOLS, BOWTIE2_SAMTOOLS) each used all of the task's CPUs, up to
    twice the CPUs reserved; samtools now gets a quarter (at most 4) and the
    aligner the rest. Alignments are unchanged (bwa-mem3 runs with a fixed
    batch size; bowtie2 aligns each read on its own).

- **Database downloads** (roadmap Phase 22): the eggNOG, dbCAN, sylph and
  WoLr2 (Bowtie2 index and plain maps) files, which are served uncompressed
  and have no published checksum, are checked against the byte counts of the
  release after the download, so a cut or replaced download stops there instead
  of being stored and failing in a later task. A mismatch exits with code 65,
  which the download labels do not retry (wget has already retried the
  transfer; a retry would download the whole database again); the CheckV
  download's byte check does the same. The Kraken2, CheckM2 and GTDB-Tk
  downloads no longer write a progress bar into the task log. The
  eggNOG-mapper image's Dockerfile fetches HMMER over HTTPS and checks its
  sha256 (applies to the next image build; the pinned image is unchanged).

- **Parameter checks** (roadmap Phase 22):
  - `--custom_sourmash_db` given on the command line as the documentation
    showed (`'["kmers.zip","lineages.csv"]'`) failed validation ("Value is
    [string] but should be [array]"). The command line now takes that quoted
    list or a comma-separated pair (`'kmers.zip,lineages.csv'`); a params file
    still takes a list. A value without exactly two files stops at launch.
  - Eleven database-key parameters (`--bakta_db`, `--checkm2_db`,
    `--gtdbtk_db`, `--eggnog_db`, `--dbcan_db`, `--cog_db`, `--woltka_db`,
    `--superfocus_db`, `--sourmash_db`, `--host_db`, `--phiX_index`) accepted
    any value, and a typo stopped the run with "Cannot get property 'url' on
    null object". Each now has the registry's keys as its allowed values, so
    `--bakta_db v6.0-lite` is rejected at launch with "Expected any of
    [v6.0-full, v6.0-light]".
  - Launch warnings for two options that are ignored: `--custom_rgi_wildcard`
    without `--custom_rgi_card_db` (the pipeline downloads CARD and WildCARD
    itself), and `--custom_host_fasta` / `--custom_phiX_fasta` together with
    `--custom_decontamination_index` (the pre-built index is used as it is).
  - `docs/parameters.md` now says that `--rgi_card_version` pins CARD only:
    WildCARD is always the latest release.

- **Results summary** (roadmap Phase 21):
  - A `--sample_metadata` column named `cluster`, `relative_abundance_pct`,
    `trimmed_mean_x` or `covered_fraction` stopped RESULTS_SUMMARY with a
    pandas `KeyError` when `--dereplicate_mags` ran: those
    `mag_cluster_abundance` columns are now renamed `meta_<name>` like every
    other summary column, and a test checks that every column of every
    metadata-joined table is reserved.
  - Merged results directories where the ARG methods ran on different
    samples: the tier 1 genes another method found where the primary method
    did not run were missing from Attention (when no sample ran every method),
    the overview cards and the ARG page's tier 1 table. They are now listed in
    all three ("found by RGI (not every method ran)"), with a card of their own.
    A single pipeline run, where every sample gets every enabled method, is
    unchanged.
- **Results summary tables and report text** (roadmap Phase 24):
  - `samples_qc.taxonomy_db` was filled with the other directory's profiler
    for samples of a merged results directory without a taxonomic profile;
    it is now blank for them, as `n_species` already was.
  - `taxonomy_species_prevalence` listed the pooled "unassigned species" row
    (taxa without a species name) as a species; it is left out, as it is from
    `n_species`, so the table has one row fewer when such taxa exist.
  - `arg_drug_class_rpkm` / `arg_drug_class_rpkg` with no counted call that
    has a drug class were written as a single `""` line; they now keep their
    header (`tier_group`, `drug_class`, one column per sample).
  - Rows of `assembly_stats`, `arg_contig_mobile`, `arg_contig_long`,
    `arg_contig_hosts` and `arg_mag_long` are in natural order of the
    assembly and bin (`sample2` before `sample10`, `binette_bin2` before
    `binette_bin10`), as `mags` already was. Rows reorder; contents do not
    change.
  - Report sentences no longer keep an empty reference when a figure is not
    drawn: the read functional page of SUPER-FOCUS and HUMAnN (no COG figure)
    read "(, Table N)", and the MAG page without bin depth ended with a
    sentence that had no subject.
  - Statements about methods that did not run are gone: the RGI coverage
    sentence and caveats, the sylph classified-fraction caveat, the hollow
    "species call uncertain" dots of the watchlist figure (only sylph reports
    an ANI interval), the ARG caveats when no CARD method ran, the README's
    tier section when only ARGs-OAP ran, and `rgi_min_coverage_percent` in the
    LLM guide when RGI did not run.
  - Table cells from 999.5 to below 1000 were written as `1e+03`; they are
    written as `1,000`.
  - The `arg_vs_depth` caption says that total RPKM is plotted as RPKM +
    0.001 (so samples without an acquired gene sit at 0.001), and the
    `arg_contig_hosts` caption counts the hosts without the "unclassified" row
    and mentions that row only when it is drawn.
  - README.md wrote names such as `taxonomy_<rank>_wide` bare, so a Markdown
    viewer hid `<rank>`; they are in backticks.
  - Vermillion now marks only low-depth samples and thresholds: the watchlist
    dots are dark grey and ARG tier 1 is reddish purple (`#CC79A7`) in the
    UpSet and category figures.
  - `function_read_<ontology>` / `function_contig_<ontology>`: in a low-depth
    sample without a MicrobeCensus estimate, a term found there was written as
    `NA_low_depth` ("not detected in a low-depth sample"); it is now
    `NA_no_ags`, and a term not found stays `NA_low_depth`, as in the ARG RPKG
    tables.
  - **CPGE is described as what it is**: reads (mates counted separately) per
    kb of gene per genome equivalent (the genome equivalents estimated with
    MicrobeCensus), proportional to copies per genome. The README, LLM guide, report, manual and parameter text called it
    "approximate average copies of that gene per community member"; measured on
    real samples, a single-copy gene is about 1000 / read length (0.5-0.7 ×
    1000 / read length where most reads reached a gene), not 1. Values and the
    `cpge` column names are unchanged. The ARG RPKG is described the same way,
    with read pairs (about 500 / read length).
  - Report text: the "counts are read pairs" sentences list the columns that
    count single reads; the generated documents name the pipeline's parameters
    (`--summary_min_clean_pairs`, `--summary_group_by`, ...) and the script's
    flags only where the standalone script is described; no reference to an
    internal design document; `pct_reads_on_genes` worded the same way in both
    tables; the `mags` description points to `mag_clusters` when
    `--dereplicate_mags` ran and says a MAG is a refined bin (column `bin`);
    the Nonpareil caveat states its rule without an internal measurement, and
    counts of a billion or more are written `1.2B`, not `1.2G`; Methods lists
    the stage methods under their own heading instead of under Caveats, and
    the K-MARVEL, RGI and ARGs-OAP methods once; the multi-sample catalog entry
    reads as a sentence and the bin ARG stage is called MAG-level ARG
    clustering; `results_summary.py --help` lists every input it reads.
- **Launch checks and messages** (roadmap Phase 26):
  - `-profile aws`, `gcp` or `azure` with Nextflow's `-work-dir s3://…` /
    `gs://…` / `az://…` and no `--*_workdir` stopped at launch with "requires
    an object-storage work directory", although the message offered
    `-work-dir`: the check read the work directory without its scheme. Either
    way of setting it is now accepted.
  - `--custom_rgi_wildcard` must be a directory: a file (such as the
    downloaded variants archive) stops at parameter validation, instead of
    later in RGI_LOAD_WILDCARD.
  - A samplesheet whose header lacks `sample`, `r1` or `r2` (for example
    `sample_id,r1,r2,s`, or single-end `sample,r1,s`) stops with a message that
    names the missing column and the expected header `sample,r1,r2,s`, instead
    of "'sample' column is empty" for each row. An empty `r2` cell says that
    paired-end reads are required.
  - The bwa-mem3 memory warning (index build needs ~75 GB) is no longer shown
    when the index is already stored in `--databases_dir`. With a stored index
    and a `--max_memory` below 17 GB, a warning says that mapping against it
    needs up to ~17 GB per task.
  - `--coassembly_group_by` / `--multisample_group_by` naming the sample id
    column of `--sample_metadata` says so ("every sample would be its own
    group") instead of "has no such column".
  - The "database is empty" errors name the `--custom_*` path and what it must
    be (directory or file) and the registry option used without it; they no
    longer ask to enable the option that is already on.
  - `--version false` no longer prints the version and exits on Nextflow
    26.04 or later (it was read as the String "false").
  - The contig ARG report writes a warning when an ARG gene on a provirus
    contig has no row in the Pyrodigal GFF (its provirus overlap is left
    empty). It does not happen with the current gene caller; results are
    unchanged. It also reads a Prodigal-style GFF ID (`<seqnum>_<n>`) as
    `<contig>_<n>`, like the featureCounts and aggregation steps.
  - `tests/bin/clean_test_artifacts.sh` removes `databases/stub/`, and no
    longer removes, nor does `.gitignore` hide, a `null/` directory: earlier
    releases could leave one in the launch directory when no `--output` was
    given; delete it by hand.
- **Small failures** (roadmap Phase 21):
  - The launch warning about databases "in the layout of an earlier release"
    matched the current GTDB-Tk store `gtdbtk/release_232/`, so every run after
    the first GTDB-Tk download suggested deleting a database it reuses. It now
    matches the old folder name (`gtdbtk/release232`) only.
  - GUNC_RUN's and CHECKM2_BATCH's `versions.yml` were not valid YAML: a
    script line at column 0 (GUNC's unescaped `\n`) or a tab-only Python
    heredoc (CheckM2) left the heredoc terminator indented, so an
    `END_VERSIONS` line was written into the file and into
    `pipeline_info/software_versions.yml`.
  - `bin/monitor_disk_usage.sh` stopped at its first iteration whenever `du`
    reported an error (a file removed during the scan, as in a live work
    directory, or an unreadable folder).
  - ARGS_OAP with uncompressed FASTQ (`--quality_control false`): every read
    file was linked as `.fastq.gz`, and a plain singleton file stopped the task.
    Links are now named by content and stage one runs with `-f fastq`, which
    takes `.fastq` and `.fastq.gz` together; gzipped reads give the same input
    list as before.
  - The combined decontamination FASTA (`--custom_host_fasta` /
    `--custom_phiX_fasta`) gets a newline between files: a file whose last line
    had none glued the next file's first header onto its last sequence line,
    and the Bowtie2 index lost that sequence (bwa-mem3's reader happened to
    split it).
  - K-MARVEL waits for its read stream in the foreground. The background
    watchdog left a `sleep 30` running after the task, which could hold the task
    open for 30 s where no container ends it (conda, or a local run without a
    container); under docker the container's end killed it.
  - `Reads_report.csv`, `Contig_tax_and_arg_prediction.tsv`,
    `All_Mag_quality_table.csv` and `MAGs_tax_summary.csv` read their
    per-sample files in file-name order instead of directory-listing order, so
    their rows no longer change between runs or file systems. Row order
    changes once; contents do not.
  - TAXONOMY_REPORT stops on a per-sample sourmash or sylph report it cannot
    parse, naming the file, instead of skipping it with exit 0 and leaving that
    sample's classification blank.
- **An assembly with no contig after the length filter no longer stops the
  run** (roadmap Phase 21). When every contig of a sample (or a co-assembly)
  was below `--bbmap_length`, its empty FASTA went on to every contig stage,
  and MetaBAT2, BlobTools, DeepARG and eggNOG-mapper stop on an empty input
  (checked in their pinned images), so one such sample ended the run after
  every other assembly. ASSEMBLY now drops it after BBMAP with a warning. It
  gets no alignment, binning, contig taxonomy, contig ARG or contig functional
  annotation, and is listed in the new `pipeline_info/empty_assemblies.tsv`
  (written only when there is one). Its samples keep their QC, taxonomy and
  read-level results, and the summary names it under Attention and on the
  assembly page (its `assembly_stats` row already had `contigs_kept` 0).
  Also: METABAT2 on an assembly whose contigs are all below
  `--metabat_minContig` (2500 by default) writes its bin folder with a
  `SKIPPED.txt`, as SemiBin2 and COMEBin do. MetaBAT2 exits 1 there ("There
  were no large target contigs"), which stopped the run for a sample that only
  had no bins.
- **GTDB_TK_BATCH writes its tables for archaea-only bins** (roadmap Phase 21).
  GTDB-Tk writes no `gtdbtk.bac120.summary.tsv` when no bin is bacterial, and
  the per-sample split ran only when that file existed, so a run whose refined
  bins were all archaeal stopped with "Missing output file(s)" after the whole
  GTDB-Tk job. The split now runs when either summary exists, with a
  header-only table for the missing domain; with neither, the task stops with
  that message and the end of GTDB-Tk's log.
- **`--custom_rgi_card_db` + `--custom_rgi_wildcard` builds the database**
  (roadmap Phase 21). RGI_LOAD_WILDCARD looked for an existing WildCARD FASTA
  with `ls ... | head -1`, which under the task shell's `pipefail` ended the
  task with an empty error log whenever the CARD directory had not been
  annotated with WildCARD before, the documented use. The same pattern made
  the "annotation file not found" messages of RGI_LOAD and RGI_LOAD_WILDCARD
  unreachable; they now appear, with the annotation log. A failing `rgi bwt`
  (RGI_BWT) now shows the end of its log in the error report instead of an
  empty "Command error". `tests/modules/rgi_load_wildcard.nf.test` runs the
  process on a synthetic CARD + WildCARD fixture (`tests/data/rgi/wildcard_mini/`,
  no CARD data).
- **`--bbmap_length 0` keeps every contig** (roadmap Phase 21). BBMAP read the
  value with Groovy's `?:`, which takes an Integer 0 for false, so a `0` from
  a params file, a `-c` config or the command line on Nextflow 25.10 filtered
  at 1000 bp without a message. On Nextflow >= 26.04, where a command-line
  value arrives as a String, any `--bbmap_length` other than 0 stopped every
  BBMAP task ("Cannot compare java.lang.String with java.lang.Integer"). The
  value is now read with `!= null` and converted. The same holds for
  `--rgi_min_kmer_coverage 0` (RGI_KMER used 10).
- **Sample ids, bin names and database labels are read back as text**
  (roadmap Phase 20). pandas inferred their type when the report scripts read
  a table back: READS_REPORT reads one file per sample, so a sample `001` was
  published as `1` in `Reads_report.csv` and lost its profiler columns in
  TAXONOMY_REPORT, `NA` became `0`, and an all-numeric samplesheet stopped
  READS_REPORT, TAXONOMY_REPORT or BIN_SUMMARY. The run summary took a
  digit-only database label (a custom database named `2024`) for the clean
  read count. `bin/report_unify.py`, `taxonomy_report.py`, `bin_summary.py`,
  `results_summary.py` and the summary's taxonomy, SARG, contig and functional
  readers now keep these columns as written (`bin/id_columns.py`); the rest of
  each table is parsed as before. This also covers results directories merged
  outside the pipeline, which no launch check sees. Also: READS_REPORT takes
  decontamination reports by their exact suffix (a sample named
  `contaminants_ctrl` had its fastp report read twice and its row duplicated),
  and a sourmash genome without a lineage stops TAXONOMY_PHYLOSEQ with the
  file and genome named (before: `'float' object has no attribute 'split'`).
- **GTDB_TK_BATCH** splits the pooled GTDB-Tk summaries with
  `bin/gtdbtk_split.py`, which stops on a bin whose `<sample>__` prefix is not
  a sample of the batch instead of dropping its row silently, and classifies
  `.fasta` / `.fna` bins (copied as `.fa`; they were counted but GTDB-Tk,
  run with `--extension .fa`, skipped them).
- **`--binners` names are counted once** (one parser, `parseBinners()`, for
  the launch checks and BINNING): `metabat2,metabat2` turned Binette on with
  one bin set, so no bin was refined or quality-checked, and passed the
  ">= 2 binners" checks of `--dereplicate_mags` and `--mag_level_functional`.
- **COMEBin bins on executors that copy inputs**: BINETTE, CHECKM2_BATCH and
  GTDB_TK_BATCH pass each bin directory's sample id to
  `bin/identify_bin_dir.sh`, which no longer recovers COMEBin's from the
  resolved work path. Where inputs are copied (cloud batch executors) the
  three processes failed with "cannot derive sample id" whenever `comebin` was
  among `--binners`, and a work path holding `_comebin` gave the wrong sample.
- **Taxon names in the phyloseq object** (`--create_phyloseq_rds`):
  `bin/tables_to_phyloseq_simple.R` reads double quotes as pandas writes
  them and no comment or missing-value characters, so apostrophes, `#` and
  `NA` stay text; a Kraken2 species name with one apostrophe
  merged the rows after it and a `#` cut the name, with no error. The script
  now stops if the taxonomy and OTU tables differ in rows.
- **Kraken2 `Kingdom` column**: an NCBI lineage holds a domain (`D`) and,
  below it, a kingdom (`K`: Metazoa, Fungi, and since NCBI's 2025 taxonomy
  Pseudomonadati, Bacillati); the kingdom overwrote the domain. `Kingdom` now
  holds the domain (Bacteria, Archaea, Eukaryota, Viruses), as on the sylph
  and sourmash paths; `K` fills it only in a database without `D` rows.

- **Methods cite GUNC, CheckV, HMMER, Prodigal and BWA**: the report's
  software table listed GUNC's and CheckV's version keys (`gunc`, `checkv`,
  `gunc_db`, `checkv_db`, `hmmer`, `prodigal`) and RGI's `bwa` aligner as raw
  names, as tools (the two databases too), with no reference. They now have
  their names, kinds and references (`assets/report/tool_references.tsv`,
  `references.yml`), and a CI check (`tests/bin/test_tool_references.sh`) fails
  when a module writes a version key with no row there.

- **Run summary metadata read trimmed (`bin/results_summary.py`)**: the
  `--sample_metadata` table's column names and values are read without
  surrounding spaces or a byte-order mark, as `--coassembly_group_by` reads
  it, so `--summary_group_by site` finds a `site ` column and ` sampleA`
  matches the sample `sampleA`.

- **Taxonomy bar plots (`02_taxonomy/figures/`, `bin/taxonomy_phyloseq.py`)**: the
  plots no longer add an "Other" legend entry at 0% when every taxon at the
  rank is already shown. A sample with no classified taxa at a rank (e.g. a
  sourmash match whose lineage stops above genus) now gets an empty bar with
  0% values in the plot's CSV, and a warning, instead of NaN from dividing by
  a zero total. The OTU and taxonomy tables are unchanged.
- **Summary genus bars (`00_summary/figures/taxonomy_genus_bars`)**: the
  figure no longer adds an "Other" legend entry at 0% when the named genera
  already make up every sample (a run with few genera). Below 0.01 percentage
  points the remainder is treated as the profiler's rounding. The caption then
  says the genera make up every sample, and the figure's CSV has no Other rows.
- **`-profile apptainer` now uses the same images as `-profile singularity`**:
  18 modules (BBMap, BBNorm, Binette, MetaBAT2 and its depth step, CheckM2,
  MMseqs2 clustering, COMEBin, the two ubuntu helpers, the Bakta database
  format step, GTDB-Tk, MEGAHIT, the four RGI processes, SemiBin2) chose their
  depot.galaxyproject.org image only when the engine was `singularity`, so
  under apptainer they pulled and converted the docker image instead; the
  default `-B /tmp:/tmp` bind had the same test. Tool versions are unchanged.
- **Bakta could hang forever under singularity/apptainer**: tRNAscan-SE, which
  Bakta runs, names its temp files `/tmp/tscan<PID>`. Every container task has
  its own process numbering but shares the host `/tmp`, so two Bakta tasks
  running side by side can get the same PID; the second then finds the first
  one's files and waits on an overwrite prompt that never gets an answer. Bakta
  now runs with `TMPDIR` in its task directory (passed with `--env`, so
  Singularity needs version 3.6 or later; any Apptainer works).
- **`-profile slurm,apptainer` ignored the SLURM image settings**: `conf/slurm.config`
  and `conf/institutional.config` set the cache directory
  (`--singularity_cache`), the 60 min pull timeout and `--singularity_run_options`
  for singularity only; apptainer now gets the same (`-profile slurm,apptainer`,
  slurm first).
- **A custom Kraken2 or sourmash database was labelled as the registry
  default**: with `--custom_kraken_db` or `--custom_sourmash_db`, file names,
  the `Kraken DB` / `Sourmash DB` columns of `Reads_report_taxonomy.csv`, the
  plot titles and the summary's `taxonomy_db` still named the `--kraken2_db`
  (`standard-8`) or `--sourmash_db` (`gtdb_220_k31`) key. They now carry the
  custom database's name, as sylph's do: the Kraken2 directory's name, the
  sourmash k-mer file's name without its extension. Runs on registry databases
  are unchanged. A results directory made with a custom database before this
  change no longer merges with one made after it in a batch summary (the
  labels differ)
- **Co-assembly bin depth tables padded with spaces**: BEDTOOLS_BIN_DEPTH
  wrote `<sample>_bin_depth.tsv` rows as `sample<TAB>bin<TAB> 59 <TAB> 0.138756`
  (awk `print` with commas). The fields are now tab-separated only; values are
  unchanged (`Bin_summary.csv` read them correctly before and after)
- **Bin quality plot legend**: `Total_bins_quality_plot.png` described the
  Low class as "Completeness < 50%, Contamination > 5%"; the classification
  marks a bin Low when either holds, and the legend now says "or". The classes
  themselves are unchanged (the summary's `mags` table gives MIMAG tiers)
- **Bin-level ARG FASTAs published in a stray top-level `arg/` folder**:
  ARG_FASTA_FORMATTER had no publish rule of its own, so the default rule put
  its `<sample>_<bin>_ARGs.faa` files (the clustering input) in
  `<output>/arg/`. They are now published to
  `05_arg_prediction/bin_level/arg_fasta/<sample>/`
- **Order of tied rows in report tables and figures**: single-key sorts used
  pandas' default quicksort, which does not keep the input order of equal
  values, and numpy 2 orders such ties differently from numpy 1. The summary's
  `taxonomy_*_wide.tsv` and `taxonomy_species_prevalence.tsv`, the summary
  heatmaps, the blob and bin-taxonomy plots, READS_REPORT's column order and
  the phyloseq plot taxa now sort stably (the phyloseq peak ranking also
  followed Python set order). Tied rows may appear in a different order than
  before; values are unchanged
- **Whole-number matrices written as integers**: pandas < 3 `pivot_table`
  turns all-integral floats into integers, so a TPM matrix whose values were
  all whole numbers lost its `%.4f` format and the sourmash OTU table, sylph
  abundances and bin depths could print as integers. They are now always
  floats (only matrices of whole numbers change)
- **BlobTools `undef` superkingdoms**: with an NCBI taxdump from 2025 on
  (the default `--taxdump_files ncbi` downloaded the current one), BlobTools
  1.1.1 wrote `undef` as every contig's superkingdom, because NCBI renamed the
  rank `domain` and made Viruses an `acellular root`. `BLOBTOOLS` now gets a
  task copy of `nodes.dmp` with both renamed `superkingdom`
  (`bin/blobtools_nodes_fix.sh`), and the contig table's ranks come from
  Metabuli
- **sourmash failures reported as unclassified samples**: `SOURMASH` ran
  `sourmash gather ... || true`, so a failed gather (e.g.
  `--sourmash_tax_rank genus` or `strain`, which pick k=21 or k=51, against
  the k31-only GTDB database) gave a header-only table and 100 %
  unclassified with exit 0; sourmash 4.9.4 exits 0 with no table when
  nothing matches, which the module still handles, and an error now fails
  the task. Uncompressed reads (`--quality_control false`) were streamed
  through `zcat`, which failed inside the process substitution and left an
  empty sketch; sourmash now reads the files itself (`--merge`, the same
  signature as before on gzipped reads)

- **DeepARG used every core on the host**: `deeparg predict` runs DIAMOND
  with no thread count, so DIAMOND started one thread per host core (81 on
  an 80-core server) in an 8-CPU task, and the image's OpenBLAS did the same
  in the classifier; DEEPARG_BINS, which runs up to `task.cpus` predictions
  at once, reached 641 threads as its eight classifiers started (80 OpenBLAS
  threads each) and ~370 while DIAMOND ran. A `diamond` wrapper in the task directory
  now adds `--threads`: `task.cpus` for DEEPARG_CONTIGS, and the task's CPUs
  divided among the concurrent bins for DEEPARG_BINS; OpenBLAS gets the same
  limit. On one assembly and one 8-chunk bin set, at most 31 and 16 threads;
  ARG tables identical apart from the 16th significant digit of
  `probability`
- **DEEPARG_BINS could not run**: the image's `cp` is BusyBox, which copies
  the staged proteins directory as a symlink, so `../<database>` inside it
  did not resolve and DIAMOND and the classifier failed (and the per-bin
  outputs went into the upstream task's directory). It now copies with
  `cp -rL`

- **RGI_BWT no longer writes into the shared RGI database**: the task linked
  each top-level entry of the database's `localDB/`, so `localDB/bwt` was the
  shared directory and an aligner index that `rgi bwt` builds at run time
  (`--rgi_include_wildcard false`, or `--rgi_aligner bowtie2|bwa`, with a
  database that has no such index yet) went into the database. `RGI_BWT` and
  `RGI_KMER` now build the task's `localDB/` with `cp -rsL` (real
  directories, also for a symlinked `localDB/`, and one symlink per file).
  When an index there is incomplete, `bin/rgi_bwt_kma_fix.py` removes the
  task's symlinks to it before RGI rebuilds it, so the aligner writes new
  files in the task instead of through the links

- **ARGS_OAP time limit**: stage one ran with `process_low` (4 CPUs, 8 h) and
  took 6-8 h on 55-70 M read pairs; one sample hit the limit, and on the
  local executor the kill surfaced as `process hasn't exited`, which stops
  the run instead of retrying. ARGS_OAP now uses `process_medium` (8 CPUs,
  36 GB, 24 h); `docs/troubleshooting.md` explains the message
- **Two `Reads_report.csv` written to one path**: with a taxonomic profiler,
  READS_REPORT and TAXONOMY_REPORT both published `Reads_report.csv` to
  `01_quality_control/summary/`, and the one published last was kept, so a
  run could keep the copy without the profiler's DB, Unclassified and
  Classified columns. TAXONOMY_REPORT's copy is now
  `02_taxonomy/tables/Reads_report_taxonomy.csv`; the QC path always holds
  READS_REPORT's, also when the taxonomy step fails. The summary reads the
  taxonomy copy first and falls back to the QC path (older results)
- **Results summary review fixes**:
  - a gene called without an RPKM (no `Reads_report.csv`, or no reference
    length) is blank in `arg_gene_rpkm`, `arg_family_rpkm`,
    `arg_drug_class_rpkm` and `arg_priority_panel`, and 1 in
    `arg_presence`, instead of 0 (not detected)
  - a tier rule outside 1-4 stops with a clear error instead of failing
    while the report is written; the tier table keeps its categories when
    the rule file has no `note` column
  - `n_species` and `shannon` leave out the pooled `unassigned species`
    row (taxa without a species name); Shannon is renormalised over the
    named species
  - the default batch label is the output directory's name, or its
    parent's when it is called `results` (as `bin/results_summary.py`
    labels a directory), reduced to the `--summary_batch_label` pattern so
    it is safe on the command line
  - the `--summary_group_by` / `--summary_order_by` check runs only with
    `--results_summary true`
  - a `--custom_rgi_card_db` is checked at launch for both k-mer files
    RGI_KMER needs (`<k>mer_database.json` and `amr_<k>mer.txt`)
  - tiers are assigned once per distinct ARO annotation, not once per row;
    the status and metadata-merge code is shared; the unused
    `rgi_gene_detected` column is gone
  - the summary no longer fails when KARGA or KARGVA has no passing hit:
    ARG_NORM_REPORT now always writes `CPM_ARGs` and `copies_per_cell`
    (they were left out of a file without hits), and the summary reads a
    file without hits, with or without those columns, as no MEGARes gene
  - `--summary_min_clean_pairs 0` no longer crashes the QC figure (the
    threshold line at 0 on a log axis)
  - when merged batches ran different ARG methods, the report header's
    tier 1 list also covers the samples outside the method comparison
  - a K-MARVEL row raised to tier 4 to match the reference method gets
    its CARD SNP check (`resistance_snp_status`) instead of a blank
  - a 0 setting (e.g. `--rgi-min-coverage 0`) is listed in the README's
    inputs instead of being dropped as unset
  - the RGI placeholder table of a sample without hits is recognised from
    one column or row, not by stripping the whole table
  - the `--results_summary` help and schema text list every result the
    summary covers

- **MEGAHIT out of memory on a large host**: MEGAHIT was run without `-m`, so
  it sized its graph build to 90% of the host's RAM instead of the task's
  memory, and the container killed it at the task limit (a 404M-read
  co-assembly needed ~86 GB at k=21 against the 72 GB first attempt). Its
  exit status, 247, was not in the retry list, so the run stopped instead of
  retrying with more memory. MEGAHIT now runs through `bin/megahit_run.sh`:
  `-m` is 90% of the task memory (a `-m` in `ext.args` still wins), and
  running out of memory exits 137, so the task is retried with twice the
  memory

- **kraken2 classified-reads plot at low classification**: `taxonomy_report.py`
  guessed percent vs fraction from the values, so a kraken2 run where every
  sample was at most 1% classified was drawn as up to 100%; it now goes by
  the profiler (kraken2 reports percent)

- **Report plots readable on large runs**
  - `Box_plot_reads.png`: the y axis had a tick every 5M reads (57
    overlapping labels at 285M); ticks are now chosen automatically
  - Taxonomy bar plots: `--taxonomy_top_n_taxa` taxa are chosen so that each
    sample's most abundant taxa are shown (the global top-N by mean abundance
    put whole samples in "Other"); samples in natural order (`V2` before
    `V10`), figure height and label size follow the sample count
  - Classified-reads plot: samples sorted, legend outside the bars

- **RGI summary counted a zero-hit sample as one gene**: when `rgi bwt` maps too
  few reads, `RGI_BWT` writes placeholder tables with one all-NA row, and
  `RGI_REPORT` counted that row (`Total_AMR_Genes` 1). The row is now dropped:
  the sample is reported with 0 genes and 0 reads, and shown as 0 in
  `RGI_sample_amr_counts.png`. `Total_Mapped_Reads` is written as an integer
  (a mixed run turned it into `17.0`), and samples are sorted

- **ARG blob plot showed every contig without an ARG as "Other"**
  (`ARG_blob_plot.png`): their class is empty, and the top-nine relabel turned
  it into "Other" (82.5% of the contigs in the test data). The plot now shows
  the ARG-carrying contigs only, as the original R script did, so "Other"
  holds only the ARG classes beyond the top nine; the bar panel gives
  percentages of the ARG-carrying contigs

- **`Contig_tax_and_arg_prediction.tsv` is tab-separated**: it was written
  comma-separated despite its name. Scripts that read it as CSV must switch
  to tab-separated

- **RGI pathogen of origin was always empty**: neither database step
  (`RGI_LOAD`, `RGI_LOAD_WILDCARD`) loaded the WildCARD k-mer database, and
  `rgi kmer_query` exits 0 without output when it is missing, so `RGI_KMER`
  wrote `{}` for every sample. Both steps now load it
  (`bin/rgi_load_kmers.sh`, for `--rgi_kmer_size`). A missing k-mer database
  is never fatal, so `rgi bwt` and its reports always run: the load step warns
  when the WildCARD files lack it, `RGI_KMER` warns and writes an empty result
  when the database has none, and the step is skipped with a warning at launch
  for a `--custom_rgi_card_db` without it and for the downloaded CARD-only
  database (`--rgi_include_wildcard false`). Databases prepared by earlier
  runs lack the k-mers: load them as in `docs/RGI_WILDCARD_USAGE.md` (Step 4)
  or prepare again
- **RGI CARD version read as empty on the download path**: `RGI_LOAD` looked for
  `"version"` in `card.json`, which stores it as `"_version"`, so
  `rgi wildcard_annotation` got no version and `software_versions.yml` a blank
  `card:`
- **`RGI_BWT` took hours per sample and kept tens of GB of temporary files**:
  RGI 6.0.3 writes every read KMA reports, unplaced ones included (over 99%
  of a metagenome), to the SAM, two BAM copies and a read table, and then
  scans that table once per reference sequence with reads (81M rows times
  7,859 references for an 81M-read sample). It also removes its temporary
  files only with `--clean`, which the pipeline did not pass: a task kept
  about 390 bytes per clean read (1.2 TB for a 32-sample batch). `RGI_BWT` now
  runs rgi through `bin/rgi_bwt_kma_fix.py`, which runs RGI's own KMA command
  but keeps only the SAM records placed on a reference, and stops when KMA
  fails (RGI ignored it, so a failed alignment looked like a sample without
  hits), and passes `--clean`. The placed reads, and so the gene and allele
  tables, are unchanged; `overall_mapping_stats.txt` and
  `artifacts_mapping_stats.txt` now count the placed reads only. The log no
  longer holds one samtools warning per unplaced KMA read (3.5 GB for an
  81M-read sample). Tests: `tests/bin/test_rgi_bwt_kma_fix.sh`

- **Co-assembly read pairing for sample ids such as `S_1.2`**: MEGAHIT, BOWTIE2_SAMTOOLS
  and BWAMEM3_SAMTOOLS sorted the pooled reads into R1/R2 lists by a substring match on
  `_R1_` or `_1.`, so `S_1.2_R2_clean.fastq.gz` went to R1 and the R1/R2 lists no longer
  matched. The role now comes from the last explicit R1/R2/singleton token of the file
  name, falling back to a bare 1/2 only when there is none, so a chunk number
  (`S1_R1_2.fastq.gz`) does not override it. A file whose name has no role (with
  `--quality_control false`, e.g. `sample.fastq.gz`) was silently left out of the
  co-assembly; it is now an error, and `singletons` counts as a singleton token. All
  three modules use `bin/read_role.sh`, tested by `tests/bin/test_read_role.sh`
- **Bin reports can no longer be skipped silently**: a CheckM2 or GTDB-Tk report whose
  file name matched no sample was dropped with a warning; if that happened for every
  sample, BIN_QUALITY_REPORT, BIN_TAX_REPORT and BIN_SUMMARY never ran. It is now an error
- **Index / aligner mismatch under `--read_aligner bowtie2`** is caught at launch (a
  bwa-mem3 index, e.g. the one the pipeline publishes by default, was failing inside
  BOWTIE2_DECONTAMINATE with an unclear bowtie2 error), and BOWTIE2_DECONTAMINATE itself
  stops with a clear message when its index has no `*.bt2` files. Both index checks now run
  with the other launch checks, before any channel starts: raised later, the error could
  be reported as "Cannot find samplesheet file" instead
- `nextflow_schema.json`: the `deeparg_arg_alignment_evalue` default is the string
  `"1e-10"`, matching its type and `nextflow.config`
- **A run in which no sample yields a bin now finishes**: BIN_TAX_REPORT, BIN_QUALITY_REPORT
  and BIN_SUMMARY warn when every input report is empty and write header-only tables (and
  placeholder plots), instead of failing (audit #13 made them fail; with SemiBin and MetaWRAP
  now finishing on binless samples, that case is a valid outcome). A missing input file
  still fails, and so does BIN_SUMMARY when CheckM2 or GTDB-Tk reports bins the other does
  not. In co-assembly mode the bin depth step is skipped for an empty refined bin set (both
  aligners failed on an empty reference)
- **SemiBin and MetaWRAP stopped the run for a sample without usable bins**:
  - SemiBin2 fails when it finds no bins (its reclustering gets an empty ORF file). SEMIBIN now writes an empty bin directory with a note; any other failure still fails.
  - MetaWRAP stopped on any empty bin set: a binner with no bins, a hybrid set when two binners' bins share too little sequence, or a final set when no bin passes the thresholds. It also counted notes such as `SKIPPED.txt` as bins.
  - METAWRAP now passes only binners with FASTA bins. When an empty hybrid set stops refinement, it refines the binners' own sets (`--skip-refinement`). When no bin reaches `--metawrap_completeness` / `--metawrap_contamination`, it writes an empty refined set with a note.
  - MetaWRAP 1.2 cannot refine a single bin set. When only one binner found bins, METAWRAP keeps the ones that pass MetaWRAP's own CheckM thresholds.
  - MetaWRAP exits 0 when it stops on an error, so the outcome is now read from its output directories.
- **eggNOG-mapper search failed on real-size samples instead of retrying with more
  memory**: diamond peaks at ~80 GB against the eggNOG 7 database, above `process_high`'s
  72 GB, and emapper reports the out-of-memory kill as exit 1, which the memory retry
  (exit 130-145) skips. EGGNOG_MAPPER_SEARCH now exits 137 when diamond was killed or ran
  out of memory, and asks for 96 GB on the first attempt (192 GB on the retry, clamped by
  `--max_memory`). Once `--max_memory` caps the request, an out-of-memory failure is not
  retried: the retry would repeat a multi-hour search with the same memory
- **`software_versions.yml` was invalid YAML for every assembly run**: Nextflow strips a
  script's common indentation, and heredoc bodies at column 0 (BBMAP, CONTIG_FILTER_SUMMARY
  and ten module stubs), `\n` in `printf` strings that Groovy turned into real newlines
  (BOWTIE2_SAMTOOLS*) and a three-tab python heredoc (GTDB_TK_BATCH) left `END_VERSIONS`
  indented. `<<-` strips only tabs, so the terminator was written into `versions.yml`
  and the aggregate failed to parse. Heredoc bodies now sit at the script's base
  indentation. BBMAP's and METAWRAP's versions were also empty, and CALCULATE_DEPTH wrote the
  usage text of `jgi_summarize_bam_contig_depths` (it has no `--version`).
  The stub pipeline tests now parse `software_versions.yml`
- **bowtie2 decontamination failed for sample ids containing a dot** (#21): without a
  `%` in the `--un-conc-gz` path, bowtie2 inserts the mate number before the last
  extension, which for `S1.2` lands inside the id, so the clean reads were not found
  (exit 1). The path now carries `%`. New nf-test `tests/modules/bowtie2_decontaminate.nf.test`
- **Documentation checked against the code**:
  - databases published to `--databases_dir` are not read back by later runs (only through
    the `--custom_*` options or `-resume`), so the index is rebuilt on a fresh run;
  - the launch memory warning covers only the built-in `--host_db`;
  - Bracken and RGI output names, the `kargva/` output, the DeepARG download trigger
    (`arg_bin_clustering` too), the Kraken2/CheckM2 manual-download commands;
  - examples that failed or did nothing: a Bowtie2 index under the default aligner, a
    128 GB limit for a three-genome bwa-mem3 index, an end-to-end `--bowtie_score_min`
    under `--local`, MetaWRAP thresholds with a single binner;
  - the WildCARD files given with `--custom_rgi_wildcard` must be decompressed, and
    `--rgi_include_wildcard` also applies to `rgi bwt`;
  - the workflow diagram's default mode and edges, the cloud retry note, and
    CONTRIBUTING's module and lint rules
- **`--custom_host_fasta` lists**: the docs and examples (including
  `examples/params_multiple_genomes.yaml`) give several host genomes as a
  comma-separated list, but the pipeline read the whole string as one path, which did
  not exist. The list is now split on commas (spaces around them are ignored) and all
  the FASTAs go into the one combined index. New pipeline nf-test with a two-file list
- **bowtie2 decontamination failed with a large (`.bt2l`) index**: BOWTIE2_DECONTAMINATE
  read the basename of `contaminants.1.bt2l` as `contaminantsl`, although the launch check
  accepts `.bt2l`. bowtie2-build writes a large index on its own for references over
  ~4 Gbp, such as several host genomes. BOWTIE2_BUILD_COMBINED now also passes `ext.args`
  (the new test builds with `--large-index`)
- **`low_disk` was described as freeing disk during the run**: the `--help` text, the
  profile description, the launch warning, the README, the manual and
  `docs/DISK_OPTIMIZATION.md` called its work-dir cleanup "progressive" and promised a
  60-70 % lower peak. Nextflow's `cleanup = true` deletes the work directory only once the
  run succeeds, and the in-task cleanup of temporary files runs in every profile, so peak
  disk use is the same with or without `low_disk`. Behaviour is unchanged; the text now
  says what happens: work dir deleted after a successful run (that run cannot be
  resumed; an interrupted one can), task directories reused from the cache or left by
  the interrupted run survive a resumed run's cleanup (delete `work/` once resuming is no
  longer needed), and running out of disk mid-run calls for a
  larger `-work-dir` filesystem or fewer concurrent tasks
- **`max_*` set in a `-c` config file were ignored**: `process.resourceLimits` copied
  `max_cpus`/`max_memory`/`max_time` while `nextflow.config` was parsed, so values from a
  later `-c` file (the documented way in manual §10.1, and `-c conf/my_institution.config`)
  never reached it. After `-profile test`, tasks stayed at 2 CPUs / 6 GB / 6 h. The limits are
  now read at task time, so `-c`, `-params-file` and the command line all work. The local
  executor's pool still follows only the command line and `-params-file` (executor settings
  are fixed at parse time): a `-c` file that raises the limits must also set
  `executor { $local { cpus; memory } }`. Otherwise the run fails with "Process requirement exceeds
  available CPUs" and stops: a local task that never gets an exit status because it can
  never be scheduled now ends the run (`terminate`) instead of the default `finish`, which waited forever for
  queued tasks that could not run either (the same applies to the download labels, `RGI_BWT` and
  `MICROBECENSUS`). Documented in the manual, parameters and troubleshooting; regression test
  `tests/bin/test_resource_limits.sh`
- **SUPER-FOCUS, HUMAnN and every database download under singularity/apptainer**: the
  separately built singularity images of the SUPER-FOCUS and HUMAnN containers have no
  `gzip`, so `SUPERFOCUS`/`HUMANN` failed at once (exit 127) under apptainer and singularity.
  Under `-profile singularity`, the singularity image of the shared download container has
  no `tar`, so the kraken, GTDB-Tk, CheckM2, BLAST nt, taxdump and HUMAnN downloads would
  have failed. These processes now use the docker image for every engine (singularity and
  apptainer convert it at pull time). Found by the end-to-end apptainer runs; CI is
  docker-only
- **`BLOBTOOLS` failed under singularity/apptainer**: `blobtools create` wrote its parsed
  taxonomy into its own install directory, which is read-only in a singularity image. It
  now writes `nodesDB.txt` in the task directory (`--db`); regression test
  `tests/bin/test_blobtools_readonly.sh`
- **`BLOBPLOT` / `ARG_BLOBPLOT` always failed**: saving the figure object (`.pkl`) failed on
  its lambda tick formatters after the PNG had been written, so `--contig_tax_and_arg` runs
  stopped there. The formatters are now named functions. PNGs are unchanged
- **Steps that combine many samples re-ran on `-resume`**: the co-assembly (`MEGAHIT` and
  the co-assembly read alignment), `METAWRAP`, `CHECKM2_BATCH`, `GTDB_TK_BATCH`,
  `BIN_SUMMARY` and the report steps (reads, contig filtering, taxonomy, ARG, RGI, BlobTools,
  ARG clustering, bin quality/taxonomy) received their inputs in task-completion order, so
  their cache key could change between otherwise identical runs (observed: 2 of 8 resumes of
  one configuration re-ran the CheckM2 or GTDB-Tk batch). Inputs are now ordered by sample
  (pooled co-assembly reads keep each sample's R1/R2 together). An existing run may re-run
  each of these steps once on its next `-resume`. MEGAHIT multi-threaded output is not
  byte-reproducible regardless of input order, so a re-run co-assembly can differ slightly
- **`--<option> false` turned options on with Nextflow 26.04**: Nextflow 26.04 (verified
  26.04.4 and 26.04.6) passes every command-line parameter as text, so `--include_binning
  false` was the truthy string `"false"`: the branch ran, or a launch check rejected a valid
  run (e.g. `--assembly_mode none --include_binning false`), and a numeric
  `--min_read_sample` crashed QC with `Cannot compare java.lang.Integer ... with
  java.lang.String`. Every on/off option is now read through one helper
  (`subworkflows/local/utils_params.nf`), and `min_read_sample` is converted before the
  comparison. Nextflow 25.10 converted these values itself and was not affected. Also fixed
  on every version: `--azure_delete_pools false` was turned back on by a `?: true` default
- **Co-assembly bin coverage counted one contig too many**: `BEDTOOLS` treated the
  whole-genome summary rows of `genomeCoverageBed` (chrom `genome`) as one more contig, so
  `Total_contigs` in `04_binning/coassembly/coverage/*_bin_depth.tsv` and
  `04_binning/coassembly/summary/Bin_summary.csv` was one too high for every bin, and the
  genome-wide mean depth was averaged in with the per-contig means in `average_cov`. On a
  real co-assembly the averages moved by up to 1.6 % (e.g. 39.04 → 39.67). Regression case
  in `tests/modules/bedtools.nf.test`
- **`RGI_REPORT` never found the k-mer results**: it is given `RGI_KMER`'s
  `*_<k>mer_analysis.json` files but looked for `*mer_analysis.txt`, so its log always
  said "Found 0 k-mer files". It now counts the JSON files. The k-mer results are still
  not part of the summary or plots (they never were); the report output is unchanged.
  New test `tests/modules/rgi_report.nf.test`
- **`RGI_KMER` failed with `--rgi_aligner bowtie2` or `bwa`**: the module required a
  `*_<k>mer_analysis.txt` output that `rgi kmer_query --bwt` (RGI 6.0.3) never writes. It
  writes `_<k>mer_analysis.json`, `.allele.txt` and `.gene.txt`. The required output is
  removed (nothing used it), and the manual's output tree lists the real files. Stub runs
  never showed this, because the stub created the missing file. (With the default `kma`
  the task hung before reaching this check, a separate bug)
- **`RGI_KMER` hung forever with the default `--rgi_aligner kma`, or when a worker ran
  out of memory**: RGI 6.0.3's `kmer_query` read KMA BAMs from the wrong SAM columns (the
  reference name as the flag, base qualities as the sequence), so every worker stopped
  with "failed to parse BAM file". Separately, a worker killed for exceeding the task
  memory (the default 8 workers needed more than 32 GB on the test data) never reported
  back. In both cases the parent process waited forever: the task sat idle until its 24 h
  limit, then was retried at 48 h and 72 h. `RGI_KMER` now runs `kmer_query` through
  `bin/rgi_kmer_kma_fix.py`, which reads every BAM with the standard columns, fails as soon
  as a worker dies (exit 137 for an out-of-memory kill, so Nextflow retries with more
  memory), and stops a run that takes longer than 2 h (`ext.time_limit`, exit 124). The
  patch is version-guarded to RGI 6.0.3. `RGI_KMER` now uses 2 CPUs (2 workers): on the
  test data it used 21 GB, within its 36 GB. Tests: `tests/bin/test_rgi_kmer_kma_fix.sh`
- **`RGI_BWT` / `RGI_KMER` could not run `bin/` scripts**: the RGI image's
  `/usr/local/env-execute`, which both modules source, resets `PATH`, dropping the
  pipeline's `bin/`. `RGI_BWT`'s low-coverage fallback (`rgi_bwt_lowcov_fallback.sh`)
  would have failed with "command not found" exactly when it was needed. The pipeline's
  `PATH` entries are now kept
- Test harness: the blast bad-md5 fixture could leave the checksum unchanged
  (1-in-16 CI flake); it now always corrupts it

## [1.1] - 2026-08-25

### Added

- **Provenance tracking (audit #27)**
  - `versions.yml` emitted by every live module (previously ~20 in-use modules
    emitted none) and, for the first time, aggregated: each run now writes a
    deduplicated `pipeline_info/software_versions.yml` covering every executed
    process plus the pipeline and Nextflow versions
  - DeepARG database downloads record the tool version and download date; the
    CARD version captured by RGI_LOAD now actually reaches the aggregate report

- **RGI AMR Prediction**
  - New `--rgi_prediction` parameter to enable AMR gene prediction with pathogen-of-origin analysis
  - RGI_LOAD module for automatic CARD database download and preparation
  - RGI_LOAD_WILDCARD module for combining separate CARD and WildCARD databases
  - RGI_BWT module for read-level AMR gene alignment using KMA aligner
  - RGI_KMER module for k-mer based pathogen-of-origin prediction
  - RGI_REPORT module for aggregated results and visualizations
  - Support for WildCARD variants for extended allelic diversity
  - Custom database support via `--custom_rgi_card_db` and `--custom_rgi_wildcard` parameters
  - Flexible database options: automatic download, pre-prepared complete database, or separate CARD + WildCARD
  - Comprehensive documentation in `docs/RGI_WILDCARD_USAGE.md` (originally also `docs/RGI_IMPLEMENTATION_{PLAN,SUMMARY}.md`, since consolidated)
  - RGI-specific parameters: `rgi_card_version`, `rgi_include_wildcard`, `rgi_aligner`, `rgi_kmer_size`, `rgi_min_kmer_coverage`
  - Integration with PREPARE_DATABASES subworkflow for automatic database management
  - Output includes per-sample results, pathogen predictions, and multi-sample summary reports with plots

### Changed

- Updated README.md with RGI feature description and usage examples
- Updated docs/manual.md with RGI parameters, output structure, and usage examples
- Updated docs/parameters.md with complete RGI parameter reference
- Enhanced ARG prediction capabilities with complementary tool (RGI alongside KARGA/KARGVA)
- Documentation corrected to match real behavior (audit #26): sample read-count
  filter default, database storage location, output trees, profile lists;
  MultiQC removed from docs, dead wiring, and vendored modules (audit #28;
  re-enabling requires re-vendoring via `nf-core modules install multiqc`)
- Minimum Nextflow version raised from 23.04.0 to **24.04.0** with parameter
  validation now enforced by the nf-schema 2.4.2 plugin (audit #25): unknown
  `--params` are a hard startup error
- Dead documented knobs fixed (audit #14): `fastp_qualified_quality_phred`
  wired, METABAT2 selectors collapsed (pTNF/minCV/minCVSum now delivered),
  `bbmap_lenght` doc typo corrected, unused `mmseqs_*` params removed

### Removed

**Breaking**: parameter validation is now strict (nf-schema
`failUnrecognisedParams`), so passing any removed parameter aborts the run at
startup instead of being silently ignored. Update existing command lines and
`-params-file` YAMLs accordingly.

- `--custom_phiX_index` and `--custom_bowtie_host_index` — replaced by
  `--custom_decontamination_index` (pre-built combined index),
  `--custom_phiX_fasta`, and `--custom_host_fasta` (the pipeline builds the
  combined Bowtie2 index from FASTAs); the old params had been silent no-ops
- `--enable_work_cleanup` — was never consumed; work-dir cleanup is Nextflow's
  `cleanup = true`, enabled by `-profile low_disk`
- `--kraken_db_used`, `--sourmash_db_name` — report database names are derived
  from the selected database
- `--store_filtered_contigs`, `--store_refined_bins` — were no-ops; filtered
  contigs and refined bins are always published
- `--tracedir` — trace/report/timeline/DAG always go to
  `<output>/pipeline_info/`
- `--validationShowHiddenParams`, `--validationSchemaIgnoreParams` —
  nf-validation 1.x options superseded by the nf-schema `validation {}` scope
- All eleven `--mmseqs_*` parameters — unused; clustering settings are fixed
  tiers in `modules/local/clustering`
- Renamed: `--bbmap_lenght` → `--bbmap_length`

### Fixed

- Extensive audit-fix series on branch `fix-pending-issues` (2026-08): host
  decontamination DB and `--local` scoring, database download containers and
  script hardening, kraken2/bracken report parsers, contig tax/ARG arm wiring,
  singleton read handling through QC, storeDir misuse, report failure masking,
  silent no-op feature combos, edge-data crashes, publishing gaps (the
  itemized 30-point list and fixing commits are recorded in the per-item
  `fix:`/`feat:` commit messages on that branch)

## [1.0.0] - 2024-01-10

### Added

- **Pipeline Infrastructure**
  - Manifest block with pipeline metadata and Nextflow version requirement (>=23.04.0)
  - Parameter validation schema (`nextflow_schema.json`)
  - Samplesheet validation schema (`assets/schema_input.json`)
  - Input validation subworkflow with file existence checks
  - Dynamic resource allocation with `check_max()` function
  - Execution reports: timeline, trace, and DAG

- **Modular Architecture**
  - Subworkflows for logical pipeline components:
    - `INPUT_CHECK` - Samplesheet validation
    - `PREPARE_DATABASES` - Database download and formatting
    - `QC` - Quality control and host filtering
    - `TAXONOMY` - Taxonomic profiling
    - `ASSEMBLY` - Genome assembly
    - `BINNING` - Metagenomic binning and refinement

- **Cloud Support**
  - AWS Batch configuration with S3 and Fusion filesystem
  - Google Cloud Batch/Life Sciences configuration
  - Azure Batch configuration with auto-scaling pools
  - SLURM HPC configuration with Singularity

- **Container Profiles**
  - Docker profile
  - Singularity profile
  - Podman profile
  - Apptainer profile

- **Module Improvements**
  - Fixed bash null checks using Groovy conditionals
  - Added `versions.yml` output to some modules (full coverage and aggregation
    landed later, in [1.1])
  - Added `stub` blocks for some modules (full coverage landed later)
  - Added `meta.yml` descriptors for key modules

- **Documentation**
  - Comprehensive deployment guide (`docs/deployment.md`)
  - Updated README with profiles and cloud examples
  - Contributing guidelines (`CONTRIBUTING.md`)
  - Example samplesheet

### Changed

- Refactored main.nf with improved help/version handling
- Consolidated params block in nextflow.config
- Updated process labels with memory and time definitions
- Improved error handling and retry strategies

### Fixed

- Bash null string comparison issues in FASTP, MEGAHIT, BOWTIE2 modules
- Resource allocation respects max limits on retries

## [0.1.0] - Initial Release

### Added

- Initial pipeline implementation
- Basic QC, assembly, binning workflow
- Kraken2 and Sourmash taxonomic profiling
- ARG prediction with DeepARG, KARGA, KARGVA
- Binning with MetaBAT2, SemiBin, COMEBin
- Bin refinement with MetaWRAP
- Quality assessment with CheckM2
- Taxonomic classification with GTDB-TK

[Unreleased]: https://github.com/gene2dis/BugBuster/compare/v2.0.0...HEAD
[2.0.0]: https://github.com/gene2dis/BugBuster/releases/tag/v2.0.0
[1.1]: https://github.com/gene2dis/BugBuster/releases/tag/v1.1
[1.0.0]: https://github.com/gene2dis/BugBuster/releases/tag/v1.0.0
[0.1.0]: https://github.com/gene2dis/BugBuster/tree/v0.1.0
