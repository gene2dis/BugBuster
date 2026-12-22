/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    TAXONOMY PROFILING SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Read-level taxonomic profile with every profiler listed in
    --taxonomic_profiler (a comma-separated list; nothing is combined
    across profilers, and the first listed is the summary's primary one):
        kraken2:  KRAKEN2 (nf-core kraken2/kraken2) -> BRACKEN (nf-core bracken/bracken)
        sourmash: SOURMASH (sketch, gather, tax annotate)
        sylph:    SYLPH_PROFILE -> SYLPH_TAXPROF (sylph-tax)
        motus:    MOTUS_PROFILE (mOTUs 4, marker genes)
    then, once per profiler, TAXONOMY_REPORT (Python: Reads_report.csv with
    the classified fraction, composition plots) and TAXONOMY_PHYLOSEQ
    (Python: phyloseq-compatible OTU / taxonomy / read-count tables), and
    with --create_phyloseq_rds PHYLOSEQ_CONVERTER (R: phyloseq RDS objects).
    Each of the three is called once and gets one item per profiler: DSL2
    allows one call of a process, and the process names stay as they are.

    OUTPUTS (all read by main.nf):
        reads_report:   the primary profiler's Reads_report.csv
        other_reports:  the further profilers' Reads_report.csv
        tables:         <label>_{otu_table,tax_table,read_counts}.tsv
        sylph_profiles: <sample>_sylph_<db>.tsv (sylph only)
        profilers_tsv:  pipeline_info/taxonomic_profilers.tsv (two or more
                        profilers only)
        versions:       Tool version information
----------------------------------------------------------------------------------------
*/

include { KRAKEN2_KRAKEN2 as KRAKEN2 } from '../../modules/nf-core/kraken2/kraken2/main'
include { BRACKEN_BRACKEN as BRACKEN } from '../../modules/nf-core/bracken/bracken/main'
include { SOURMASH             } from '../../modules/local/sourmash/main'
include { SYLPH_PROFILE        } from '../../modules/local/sylph_profile/main'
include { SYLPH_TAXPROF        } from '../../modules/local/sylph_taxprof/main'
include { MOTUS_PROFILE        } from '../../modules/local/motus/main'
include { TAXONOMY_REPORT      } from '../../modules/local/taxonomy_report/main'
include { TAXONOMY_PHYLOSEQ    } from '../../modules/local/taxonomy_phyloseq/main'
include { PHYLOSEQ_CONVERTER   } from '../../modules/local/phyloseq_converter/main'
include { flagOn; textOf; taxonomicProfilers; taxonomyDbLabels } from './utils_params'

workflow TAXONOMY {
    take:
    reads           // channel: [ val(meta), [ reads ] ]
    reads_report    // channel: path(report)
    kraken_db       // channel: path(kraken_db)
    sourmash_db     // channel: path(sourmash_db)
    sylph_db        // channel: path(sylph_db)
    sylph_taxonomy  // channel: path(sylph-tax metadata)
    motus_db        // channel: path(mOTUs database: the parent of db_mOTU/)

    main:
    ch_versions = channel.empty()
    // For the results summary
    ch_tax_reads_report = channel.empty()
    ch_tax_tables       = channel.empty()
    ch_sylph_profiles   = channel.empty()
    ch_other_reports    = channel.empty()
    ch_profilers_tsv    = channel.empty()
    // one [profiler, database label, files] item per listed profiler
    ch_report_in        = channel.empty()
    ch_phyloseq_in      = channel.empty()
    def profilers = taxonomicProfilers(params.taxonomic_profiler)
    def db_labels = taxonomyDbLabels(profilers)

    //
    // Kraken2 taxonomic profiling
    //
    if ( 'kraken2' in profilers ) {
        // Run Kraken2 classification on the paired reads only: the nf-core
        // module passes the whole read list after --paired, which requires an
        // even number of files (a staged singleton would abort kraken2)
        KRAKEN2(
            reads.map { meta, reads_files ->
                [ meta, reads_files.size() > 2 ? reads_files[0..1] : reads_files ]
            },
            kraken_db.first(),
            false,  // save_output_fastqs
            false   // save_reads_assignment
        )
        // KRAKEN2 and BRACKEN report their versions on the versions topic
        // (collected in main.nf), not through ch_versions

        // Run Bracken abundance estimation
        BRACKEN(
            KRAKEN2.out.report,
            kraken_db.first()
        )
        
        ch_report_in = ch_report_in.mix(
            KRAKEN2.out.report.map { _meta, report -> report }.collect(sort: true)
                .map { reports -> [ 'kraken2', db_labels.kraken2, reports ] })
        ch_phyloseq_in = ch_phyloseq_in.mix(
            BRACKEN.out.txt.map { _meta, report -> report }.collect(sort: true)
                .map { reports -> [ 'kraken2', db_labels.kraken2, reports ] })
    }

    //
    // Sourmash taxonomic profiling
    //
    if ( 'sourmash' in profilers ) {
        // Run Sourmash classification
        ch_sm_taxonomy = SOURMASH(
            reads.combine(sourmash_db),
            db_labels.sourmash,
            params.sourmash_tax_rank
        )
        ch_versions = ch_versions.mix(ch_sm_taxonomy.versions.first())

        ch_report_in = ch_report_in.mix(
            ch_sm_taxonomy.report.collect(sort: true)
                .map { reports -> [ 'sourmash', db_labels.sourmash, reports ] })
        ch_phyloseq_in = ch_phyloseq_in.mix(
            ch_sm_taxonomy.sourmash_gather.collect(sort: true)
                .map { reports -> [ 'sourmash', db_labels.sourmash, reports ] })
    }

    //
    // Sylph taxonomic profiling
    //
    if ( 'sylph' in profilers ) {
        // Database label for file names, the Sylph DB column and plots
        def sylph_db_name = db_labels.sylph

        // Paired reads only, as for kraken2: sylph profiles every -r file as
        // a separate sample, so a singleton cannot join its pair
        SYLPH_PROFILE(
            reads.map { meta, reads_files ->
                [ meta, reads_files.size() > 2 ? reads_files[0..1] : reads_files ]
            },
            sylph_db.first(),
            sylph_db_name
        )
        ch_versions = ch_versions.mix(SYLPH_PROFILE.out.versions.first())

        // Genome-level profile -> MetaPhlAn-style lineage profile
        SYLPH_TAXPROF(
            SYLPH_PROFILE.out.profile,
            sylph_taxonomy.first(),
            sylph_db_name
        )
        ch_versions = ch_versions.mix(SYLPH_TAXPROF.out.versions.first())

        ch_report_in = ch_report_in.mix(
            SYLPH_PROFILE.out.report.collect(sort: true)
                .map { reports -> [ 'sylph', sylph_db_name, reports ] })
        // Phyloseq-compatible tables and plots: relative abundance in the OTU
        // table, plus estimated read pairs per genome, which need each
        // sample's read-pair count from its SYLPH_PROFILE report
        ch_phyloseq_in = ch_phyloseq_in.mix(
            SYLPH_TAXPROF.out.sylphmpa.map { _meta, profile -> profile }
                .mix(SYLPH_PROFILE.out.report)
                .collect(sort: true)
                .map { files -> [ 'sylph', sylph_db_name, files ] })
        ch_sylph_profiles = SYLPH_PROFILE.out.profile.map { _meta, profile -> profile }
    }

    //
    // mOTUs taxonomic profiling (marker genes)
    //
    if ( 'motus' in profilers ) {
        // Paired reads only, as for kraken2 and sylph: mOTUs' -s (unpaired
        // reads) was not measured (roadmap Phase 34a)
        MOTUS_PROFILE(
            reads.map { meta, reads_files ->
                [ meta, reads_files.size() > 2 ? reads_files[0..1] : reads_files ]
            },
            motus_db.first(),
            db_labels.motus
        )
        ch_versions = ch_versions.mix(MOTUS_PROFILE.out.versions.first())

        // the report reads each sample's relative abundances (the unassigned
        // share) and marker gene cluster table (the marker inserts)
        ch_report_in = ch_report_in.mix(
            MOTUS_PROFILE.out.relab.map { _meta, relab -> relab }
                .mix(MOTUS_PROFILE.out.mgc.map { _meta, mgc -> mgc })
                .collect(sort: true)
                .map { files -> [ 'motus', db_labels.motus, files ] })
        // Phyloseq-compatible tables and plots: relative abundance among the
        // assigned mOTUs in the OTU table, mOTUs' own counts beside it
        ch_phyloseq_in = ch_phyloseq_in.mix(
            MOTUS_PROFILE.out.counts.map { _meta, counts -> counts }
                .mix(MOTUS_PROFILE.out.relab.map { _meta, relab -> relab })
                .collect(sort: true)
                .map { files -> [ 'motus', db_labels.motus, files ] })
    }

    if ( profilers ) {
        // Unified taxonomy report: one task per profiler, each on READS_REPORT's table
        TAXONOMY_REPORT(
            ch_report_in,
            reads_report.flatten().filter { file -> file.name.endsWith('.csv') }.first()
        )
        ch_versions = ch_versions.mix(TAXONOMY_REPORT.out.versions.first())

        // Phyloseq-compatible tables and plots, one task per profiler
        TAXONOMY_PHYLOSEQ(
            ch_phyloseq_in,
            textOf(params.taxonomy_plot_levels) ?: 'Phylum,Family,Genus,Species',
            params.taxonomy_top_n_taxa ?: 10
        )
        ch_versions = ch_versions.mix(TAXONOMY_PHYLOSEQ.out.versions.first())

        // Optional: Convert to R phyloseq objects
        if (flagOn(params.create_phyloseq_rds)) {
            PHYLOSEQ_CONVERTER(TAXONOMY_PHYLOSEQ.out.phyloseq_tables)
            ch_versions = ch_versions.mix(PHYLOSEQ_CONVERTER.out.versions.first())
        }

        // The first listed profiler is the primary one: its report is the
        // summary's reads report (a value channel); the others go in beside it
        def primary = profilers[0]
        ch_tax_reads_report = TAXONOMY_REPORT.out.report
            .filter { profiler, _report -> profiler == primary }
            .map { _profiler, report -> report }
            .first()
        ch_other_reports = TAXONOMY_REPORT.out.report
            .filter { profiler, _report -> profiler != primary }
            .map { _profiler, report -> report }
        ch_tax_tables = TAXONOMY_PHYLOSEQ.out.otu_table
            .mix(TAXONOMY_PHYLOSEQ.out.tax_table, TAXONOMY_PHYLOSEQ.out.read_counts)

        // pipeline_info/taxonomic_profilers.tsv: the list and the primary, only
        // with two or more profilers (a one-profiler run publishes what it did
        // before the option took a list; main.nf removes a file left by an
        // earlier run, removeStaleProfilersFile())
        if ( profilers.size() > 1 ) {
            ch_profilers_tsv = channel
                .of("profiler\tdatabase\tprimary\n" + profilers.collect { p -> "${p}\t${db_labels[p]}\t${p == primary}\n" }.join(''))
                .collectFile(name: 'taxonomic_profilers.tsv', storeDir: "${params.output}/pipeline_info")
        }
    }

    emit:
    reads_report   = ch_tax_reads_report // channel: path(Reads_report.csv) of the primary profiler, with the classified fraction
    other_reports  = ch_other_reports    // channel: path(Reads_report.csv) of each further profiler
    profilers_tsv  = ch_profilers_tsv    // channel: path(taxonomic_profilers.tsv), two or more profilers only
    tables         = ch_tax_tables       // channel: path(<label>_{otu_table,tax_table,read_counts}.tsv)
    sylph_profiles = ch_sylph_profiles   // channel: path(<sample>_sylph_<db>.tsv)
    versions       = ch_versions         // channel: path(versions.yml)
}
