"""The pipeline's stages, for the README and LLM_GUIDE.md of bin/results_summary.py.

Each stage lists the params that turn it on, the processes whose software_versions.yml entries show it ran,
and what the summary takes from it. Keep it in step with main.nf when a stage or process is added. List only
processes that run for this stage alone: one that other options also run (NFCORE_PYRODIGAL, DEEPARG_CONTIGS) would
mark the stage as run, and its table as missing, when only another option ran it. An nf-core module renamed with an
NFCORE_ alias keeps its old name here too (FASTP, BAKTA_BAKTA before roadmap Phase 22), so results directories of
earlier releases still count the stage when merged.
"""

from summary_common import IS_NEAR_KB

STAGES = [
    {
        "key": "qc", "title": "Read QC and host/contaminant removal",
        "params": "--quality_control, --read_aligner (bwamem3 | bowtie2)",
        "processes": ["NFCORE_FASTP", "FASTP", "QFILTER", "BWAMEM3_DECONTAMINATE", "BOWTIE2_DECONTAMINATE"],
        # not READS_REPORT: with --quality_control false it runs too, on the counts of the input reads
        "summary": "samples_qc (read pairs per step, depth class, low-depth flag), figure qc_read_fate; without "
                   "read QC these only count the input reads",
    },
    {
        "key": "nonpareil", "title": "Sequencing coverage and diversity (Nonpareil)",
        "params": "--nonpareil, --summary_min_nonpareil_coverage",
        "processes": ["NONPAREIL"],
        "summary": "samples_qc nonpareil_coverage, nonpareil_diversity, nonpareil_depth_95pct (also in "
                   "sequencing_depth); figure nonpareil_curves; Attention item for samples below the coverage cutoff",
    },
    {
        "key": "taxonomy", "title": "Taxonomic profiling",
        "params": "--taxonomic_profiler (sylph | kraken2 | sourmash | motus, one or a comma-separated list; none)",
        "processes": ["SYLPH_PROFILE", "SYLPH_TAXPROF", "KRAKEN2", "BRACKEN", "SOURMASH", "MOTUS_PROFILE",
                      "TAXONOMY_PHYLOSEQ"],
        "summary": "taxonomy_long, taxonomy_<rank>_wide, taxonomy_species_prevalence, watchlist; taxonomy heatmaps; "
                   "diversity (alpha diversity of the species per sample)",
    },
    {
        "key": "kmarvel", "title": "Read-level ARGs: K-MARVEL (CARD)", "params": "--kmarvel_prediction (--kmarvel_min_coverage)",
        "processes": ["KMARVEL"],
        "summary": "arg_long (method kmarvel), arg_gene_rpkm and the other ARG matrices when K-MARVEL is the primary "
                   "method, arg_method_comparison; diversity, sequencing_depth and arg_rarefaction (gene "
                   "richness against depth; a model estimate, no Attention item)",
    },
    {
        "key": "rgi", "title": "Read-level ARGs: RGI bwt + k-mer pathogen of origin (CARD + WildCARD)",
        "params": "--rgi_prediction (--rgi_include_wildcard, --rgi_summary_min_coverage)",
        "processes": ["RGI_BWT", "RGI_KMER", "RGI_REPORT"],
        "summary": "arg_long (method rgi, genes at >= --rgi_summary_min_coverage), arg_method_comparison, "
                   "rgi_kmer_hosts / rgi_host_check; diversity, sequencing_depth and arg_rarefaction (gene richness "
                   "against depth; a model estimate, no Attention item)",
    },
    {
        "key": "args_oap", "title": "Read-level ARGs: ARGs-OAP (SARG)",
        "params": "--args_oap_prediction (deprecated alias --read_arg_prediction)",
        "processes": ["ARGS_OAP", "ARGS_OAP_REPORT", "ARGNORM_SARG"],
        "summary": "arg_sarg_long, arg_sarg_type_cpc, arg_sarg_subtype_cpc; samples_qc args_oap_n16S / "
                   "args_oap_ncell / sarg_*; figure arg_sarg_type_heatmap; argNorm's CARD mapping of the hits "
                   "(ARGNORM_SARG): arg_sarg_card, and ARGs-OAP in arg_method_comparison (with a CARD method; "
                   "--summary_args_oap_min_hits) and samples_qc n_genes_args_oap; from the same per-hit table: "
                   "diversity, sequencing_depth and arg_rarefaction (subtype richness against depth, "
                   "Attention item below --summary_min_arg_saturation)",
    },
    {
        "key": "read_functional", "title": "Read-level functional profile",
        "params": "--read_level_functional (woltka | superfocus | humann | none)",
        "processes": ["WOLTKA_CLASSIFY", "SUPERFOCUS", "HUMANN", "AGGREGATE_READ_FUNCTIONS"],
        "summary": "function_read_long, function_read_<ontology>; samples_qc func_*; figure function_cog_heatmap "
                   "(Woltka only)",
    },
    {
        "key": "microbecensus", "title": "Average genome size (MicrobeCensus)",
        "params": "--microbecensus (runs with a contig or read functional branch)",
        "processes": ["MICROBECENSUS"],
        "summary": "samples_qc mc_avg_genome_size_bp, mc_genome_equivalents; arg_*_rpkg (ARGs per genome "
                   "equivalent)",
    },
    {
        "key": "assembly", "title": "Assembly (MEGAHIT)",
        "params": "--assembly_mode (assembly | coassembly | none), --coassembly_group_by (one co-assembly per "
                  "--sample_metadata group), --assembly_read_reduction (none | normalize), --megahit_k_list, "
                  "--megahit_min_count",
        "processes": ["BBNORM", "MEGAHIT", "BBMAP", "CONTIG_FILTER_SUMMARY"],
        "summary": "assembly_stats (contigs, length, N50, contigs kept by the length filter); assembly_read_use (% "
                   "of reads on contigs and genes, with --contig_level_functional)",
    },
    {
        "key": "binning", "title": "Binning and MAGs (SemiBin2 / MetaBAT2 / COMEBin, Binette, CheckM2, GTDB-Tk)",
        "params": "--include_binning, --binners (Binette refinement with >= 2 binners)",
        "processes": ["SEMIBIN", "METABAT2", "COMEBIN", "BINETTE", "CHECKM2_BATCH", "GTDB_TK_BATCH",
                      "CALCULATE_DEPTH", "BIN_DEPTH"],
        "summary": "mags (CheckM2, MIMAG quality_tier, GTDB-Tk lineage); mag_abundance (depth per sample)",
    },
    {
        "key": "multisample", "title": "Multi-sample binning (MetaBAT2 depth columns from every sample of the group)",
        "params": "--multisample_binning (per-sample assembly, MetaBAT2 among the binners), --multisample_group_by",
        "processes": ["MULTISAMPLE_CONCAT", "MULTISAMPLE_BWAMEM3_SAMTOOLS", "MULTISAMPLE_CALCULATE_DEPTH",
                      "MULTISAMPLE_SPLIT_DEPTH"],
        "summary": "no table of its own: it changes MetaBAT2's bins, which are in the mags table; the MAG depth "
                   "(mag_abundance) is computed as without it",
    },
    {
        "key": "dereplication", "title": "Run-level MAG dereplication and abundance (galah, CoverM)",
        "params": "--dereplicate_mags (needs binning with >= 2 binners), --dereplicate_ani",
        "processes": ["GALAH_CLUSTER", "COVERM_GENOME"],
        "summary": "mag_clusters (clusters of the run's MAGs and their representatives); mag_cluster_abundance "
                   "(each representative's share of every sample's reads); this run's samples only",
    },
    {
        "key": "gunc", "title": "MAG chimerism (GUNC)",
        "params": "--gunc_prediction (needs binning), --gunc_db",
        "processes": ["GUNC_RUN"],
        "summary": "mags columns gunc_pass, clade_separation_score, contamination_portion, "
                   "reference_representation_score",
        # its columns are added to the binning stage's table
        "needs": "binning",
    },
    {
        "key": "contig_arg", "title": "Contig taxonomy and ARGs (Metabuli, BlobTools, DeepARG)",
        "params": "--contig_tax_and_arg (needs an assembly), --metabuli_min_score, --metabuli_min_sp_score",
        # not DEEPARG_CONTIGS or ARGNORM_DEEPARG: they also run for the bin ARGs alone
        "processes": ["METABULI_CLASSIFY", "BLOBTOOLS", "ARG_CONTIG_LEVEL_REPORT"],
        "summary": "arg_contig_long (each contig ARG with its taxon, bin and geNomad class), arg_contig_hosts; "
                   "arg_contig_abundance (with --contig_level_functional); arg_deeparg_card (every DeepARG hit "
                   "with argNorm's CARD ARO, gene and tier, ARGNORM_DEEPARG; also with --arg_bin_clustering alone)",
    },
    {
        "key": "genomad", "title": "Plasmid / virus classification of contigs (geNomad)",
        "params": "--genomad_prediction (needs an assembly; ARG columns with --contig_tax_and_arg)",
        "processes": ["NFCORE_GENOMAD_ENDTOEND"],
        "summary": "arg_contig_mobile (ARG genes on plasmid / virus contigs and in proviruses; needs "
                   "--contig_tax_and_arg)",
        # its table comes from the contig stage's table: without that table, geNomad ran with nothing to summarise
        "needs": "contig_arg",
    },
    {
        "key": "checkv", "title": "Virus quality (CheckV)",
        "params": "--checkv_prediction (needs --genomad_prediction; ARG columns with --contig_tax_and_arg), --checkv_db",
        "processes": ["CHECKV_ENDTOEND"],
        "summary": "arg_contig_mobile columns arg_genes_viral_checkv_* (ARG genes on virus contigs and in proviruses "
                   "by CheckV tier; needs --contig_tax_and_arg)",
        # its columns come with the contig stage's table, as geNomad's do
        "needs": "contig_arg",
    },
    {
        "key": "amrfinderplus", "title": "Contig ARGs with AMRFinderPlus",
        "params": "--amrfinderplus_prediction (needs an assembly; ARG columns with --contig_tax_and_arg), "
                  "--amrfinderplus_db",
        "processes": ["NFCORE_AMRFINDERPLUS_RUN", "ARGNORM_AMRFINDERPLUS"],
        "summary": "arg_contig_amrfinderplus (each AMRFinderPlus AMR gene with argNorm's CARD ARO, gene and tier), "
                   "arg_contig_method_overlap (genes by the contig ARG tools that found them; needs "
                   "--contig_tax_and_arg)",
        # its tables come from the contig stage's table, as geNomad's do
        "needs": "contig_arg",
    },
    {
        "key": "rgi_contig", "title": "Contig ARGs with RGI",
        "params": "--rgi_contig_prediction (needs an assembly; ARG columns with --contig_tax_and_arg), "
                  "--rgi_card_version",
        "processes": ["RGI_MAIN"],
        "summary": "arg_contig_rgi (each gene RGI calls on the contigs, Perfect or Strict, with its CARD ARO, gene "
                   "and tier), arg_contig_method_overlap (genes by the contig ARG tools that find them; needs "
                   "--contig_tax_and_arg)",
        # its tables come from the contig stage's table, as geNomad's do
        "needs": "contig_arg",
    },
    {
        "key": "integronfinder", "title": "Integrons on the contigs (IntegronFinder)",
        "params": "--integronfinder_prediction (needs an assembly; ARG columns with --contig_tax_and_arg)",
        "processes": ["NFCORE_INTEGRONFINDER"],
        "summary": "contig_integrons (complete integrons, In0 and CALIN per assembly); arg_contig_mobile column "
                   "arg_genes_in_integron (ARG genes inside an integron; needs --contig_tax_and_arg)",
    },
    {
        "key": "isescan", "title": "IS elements on the ARG-bearing contigs (ISEScan)",
        "params": "--isescan_prediction (needs an assembly and an ARG tool on the contigs; ARG columns with "
                  "--contig_tax_and_arg)",
        "processes": ["ARG_CONTIG_SUBSET", "ISESCAN_CONTIG_SUBSET", "NFCORE_ISESCAN"],
        "summary": "arg_contig_is_elements (IS elements on the ARG-bearing contigs per family); arg_contig_mobile "
                   f"column arg_genes_near_is (ARG genes within {IS_NEAR_KB} of an IS element; needs "
                   "--contig_tax_and_arg)",
    },
    {
        "key": "metal_biocide_contigs", "title": "Metal and biocide resistance genes on the contigs",
        "params": "--metal_biocide_contigs (needs an assembly; turns AMRFinderPlus on), --panres_db, "
                  "--metal_biocide_min_identity, --metal_biocide_min_coverage",
        # PANRES_METAL_BIOCIDE also runs for --metal_biocide_reads alone, so it is in neither list. A run with
        # the contig flag in which no assembly has a contig therefore reads 'not run' here (its empty
        # assemblies have their own Attention item)
        "processes": ["DIAMOND_PANRES", "METAL_BIOCIDE_GENES", "METAL_BIOCIDE_CONTIG_REPORT"],
        "summary": "metal_biocide_contig (each gene with its class, compound, the source that found it and the "
                   "contig's bin, plasmid / virus call, integron and nearest IS element when those tools ran), "
                   "metal_biocide_cooccurrence (the genes on a contig with an ARG gene), "
                   "metal_biocide_contig_identity (genes per identity band of the best PanRes hit)",
    },
    {
        "key": "metal_biocide_mags", "title": "Metal and biocide resistance genes per MAG",
        "params": "--metal_biocide_mags (needs --include_binning and --metal_biocide_contigs)",
        "processes": ["METAL_BIOCIDE_MAG_REPORT"],
        "summary": "metal_biocide_mags (the contig-level genes whose contig is in a refined bin, with the MAG's "
                   "quality tier, GTDB-Tk classification and cluster) and the mags columns n_metal_genes and "
                   "n_biocide_genes",
        "needs": "binning",
    },
    {
        "key": "metal_biocide_reads", "title": "Metal and biocide resistance genes in the reads",
        "params": "--metal_biocide_reads (needs no assembly; with --args_oap_prediction it reuses the SARG run's "
                  "cell estimate), --panres_db",
        "processes": ["METAL_BIOCIDE_READ_DB", "METAL_BIOCIDE_READS", "METAL_BIOCIDE_READ_REPORT"],
        "summary": "metal_biocide_read_long (each gene with reads per sample: class, compound, read hits, copies "
                   "per cell and per 16S), and the class totals in samples_qc (metal_copies_per_cell, "
                   "biocide_copies_per_cell, metal_copies_per_16S, biocide_copies_per_16S) with "
                   "metal_biocide_read_status",
    },
    {
        "key": "bin_arg", "title": "MAG-level ARG clustering (assembly DeepARG hits split by MAG, MMseqs2)",
        "params": "--arg_bin_clustering (needs binning)",
        "processes": ["BIN_ARG_SPLIT", "ARG_FASTA_FORMATTER", "CLUSTERING"],
        "summary": "arg_mag_long (ARG genes of MAGs and their clusters at 90-100 % identity), arg_cluster_sharing; "
                   "the CARD tier of each MAG ARG gene in arg_deeparg_card (bin set)",
    },
    {
        "key": "contig_functional", "title": "Contig-level functional (Pyrodigal, eggNOG-mapper, dbCAN, featureCounts)",
        "params": "--contig_level_functional (needs an assembly), --functional_cazy",
        # not NFCORE_PYRODIGAL: the shared gene calling also runs for the contig and bin ARGs alone
        "processes": ["EGGNOG_MAPPER_SEARCH", "EGGNOG_MAPPER_ANNOTATE", "RUN_DBCAN",
                      "FEATURECOUNTS_GENES", "AGGREGATE_FUNCTIONS"],
        "summary": "function_contig_long, function_contig_<ontology> (CPGE or TPM); samples_qc func_contig_*, "
                   "pct_reads_on_genes",
    },
    {
        "key": "mag_functional", "title": "MAG annotation (Bakta)",
        "params": "--mag_level_functional (needs binning with >= 2 binners)",
        "processes": ["NFCORE_BAKTA_BAKTA", "BAKTA_BAKTA"],
        "summary": "mags columns rrna_16s / rrna_23s / rrna_5s, trna_aa_types (the MIMAG high tier), cds, "
                   "pct_hypothetical, crispr_arrays",
    },
]


def stage_status(processes_ran, tables_found):
    """[(stage, status)]: 'ran', 'not run', or 'ran, no table found' (a stage whose processes ran but whose
    summarised table is missing from the results directory). A stage whose table is built from another stage's
    table ("needs") is not flagged when that table is missing too: it ran with nothing to summarise."""
    out = []
    for st in STAGES:
        ran = any(p in processes_ran for p in st["processes"])
        needed_found = "needs" not in st or st["needs"] in tables_found
        if st["key"] in tables_found:
            status = "ran"
        elif ran and st["summary"] != "not summarised yet" and needed_found:
            status = "ran, no table found"
        elif ran:
            status = "ran"
        else:
            status = "not run"
        out.append((st, status))
    return out
