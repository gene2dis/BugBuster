/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CONTIG AMR AND MOBILE ELEMENTS SUBWORKFLOW (roadmap Phase 32b, CT1-CT3; 34b, CT4; 36b, MR3)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    AMRFinderPlus (--amrfinderplus_prediction), RGI (--rgi_contig_prediction),
    IntegronFinder (--integronfinder_prediction) and ISEScan
    (--isescan_prediction) on each assembly's contigs or their genes; each
    runs only when its flag is on. A subworkflow so
    that main.nf's entry workflow stays under the 65,535-character source
    string Nextflow 25.10 compiles it into.

    DESCRIPTION:
        - AMRFinderPlus: nf-core amrfinderplus/run, patched for combined mode
          (-n contigs -p proteins -g GFF of the shared Pyrodigal calls),
          --plus. Its table is published; argNorm maps it to CARD for the
          summary, and with --contig_tax_and_arg its AMR rows join the contig
          table.
        - RGI: rgi main in protein mode on the shared Pyrodigal proteins
          (BLAST; Perfect and Strict hits). Its table is published and, with
          --contig_tax_and_arg, joins the contig table. Its hits do not select
          contigs for ISEScan (most RGI-only hits are low-identity Strict
          hits, Phase 34a).
        - IntegronFinder: nf-core integronfinder, default mode (--local-max
          found only weak CALINs in Phase 32a). Its .summary files go to the
          summary (contig_integrons); its .integrons tables give the contig
          table's integron columns.
        - ISEScan: on the contigs that carry an ARG gene only (on whole
          assemblies it costs about 26 h per Gbp at 8 CPUs, Phase 32a, and the
          reports use only the distance from an ARG gene to an IS element on
          the same contig). ARG_CONTIG_SUBSET takes the contigs with a DeepARG
          hit or an AMRFinderPlus AMR row; an assembly without any is skipped.
        - Metal / biocide resistance genes (--metal_biocide_contigs, which
          also turns AMRFinderPlus on): DIAMOND blastp of the Pyrodigal
          proteins on PanRes's metal / biocide proteins, joined by gene id
          with AMRFinderPlus's STRESS rows of subtype METAL or BIOCIDE
          (METAL_BIOCIDE_GENES, one table per assembly). Their contigs join
          ISEScan's set: ISESCAN_CONTIG_SUBSET then takes ARG_CONTIG_SUBSET's
          place, which a run without the flag keeps untouched (its tasks and
          ISEScan's stay cached on -resume). METAL_BIOCIDE_CONTIG_REPORT then writes one table
          with each gene's bin, plasmid / virus call, integron, nearest IS
          element and the ARG genes of its contig, from the tools that ran;
          it needs no contig taxonomy. The metal / biocide genes enter no ARG
          table; AMRFinderPlus, which the flag turns on, adds its AMR rows to
          the contig table as with --amrfinderplus_prediction.
        Assemblies without contigs are skipped. The nf-core modules report
        their versions on the topic channel.

    INPUTS:
        contigs:          [meta, contigs] - each assembly's filtered contigs
        proteins:         [meta, faa.gz] - the shared Pyrodigal proteins
        gff:              [meta, gff.gz] - the shared Pyrodigal genes
        deeparg:          [meta, DeepARG outputs] - empty when DeepARG is off
        amrfinderplus_db: the indexed AMRFinderPlus database (PREPARE_DATABASES)
        rgi_card_db:      the loaded CARD database (PREPARE_DATABASES)
        run_deeparg:      whether DeepARG runs on the contigs (ISEScan waits
                          for its table)
        panres_mb:        [PanRes metal / biocide proteins, labels]
                          (PREPARE_DATABASES; empty without the flag)
        genomad_tables:   geNomad's summaries, for the metal / biocide report
        contig_bins:      [meta, <id>_contig_bins.tsv], for the same report

    OUTPUTS:
        amrfinderplus:   [meta, AMRFinderPlus table]
        rgi:             rgi main tables
        integrons:       IntegronFinder .integrons tables
        is_tables:       ISEScan .tsv tables
        summary_reports: the tables RESULTS_SUMMARY reads (argNorm's, with
                         --contig_tax_and_arg; IntegronFinder's .summary,
                         ISEScan's .tsv; the metal / biocide report's two
                         tables and ISEScan's contig list)
        versions:        Tool version information
----------------------------------------------------------------------------------------
*/

include { AMRFINDERPLUS_RUN as NFCORE_AMRFINDERPLUS_RUN } from '../../modules/nf-core/amrfinderplus/run/main'
include { ARGNORM as ARGNORM_AMRFINDERPLUS             } from '../../modules/local/argnorm/main'
include { RGI_MAIN                                      } from '../../modules/local/rgi_main/main'
include { INTEGRONFINDER as NFCORE_INTEGRONFINDER       } from '../../modules/nf-core/integronfinder/main'
include { ARG_CONTIG_SUBSET                             } from '../../modules/local/arg_contig_subset/main'
include { ISESCAN_CONTIG_SUBSET                         } from '../../modules/local/isescan_contig_subset/main'
include { ISESCAN as NFCORE_ISESCAN                     } from '../../modules/nf-core/isescan/main'
include { DIAMOND_PANRES                                } from '../../modules/local/diamond_panres/main'
include { METAL_BIOCIDE_GENES                           } from '../../modules/local/metal_biocide_genes/main'
include { METAL_BIOCIDE_CONTIG_REPORT                   } from '../../modules/local/metal_biocide_contig_report/main'
include { METAL_BIOCIDE_MAG_REPORT                      } from '../../modules/local/metal_biocide_mag_report/main'
include { contigAmrfinderplusOn; flagOn; hasFastaRecord } from './utils_params'

// [meta, contigs] with at least one record; logs the assemblies left out (a
// warning, or an info line for a subset that is empty by design)
def withContigs(ch, String message, boolean warn) {
    return ch.filter { meta, contigs ->
        def has_contigs = hasFastaRecord(contigs)
        if ( !has_contigs ) {
            def text = message.replace('<id>', meta.id.toString())
            if ( warn ) {
                log.warn text
            } else {
                log.info text
            }
        }
        has_contigs
    }
}

workflow CONTIG_AMR_MOBILE {
    take:
    contigs          // channel: [ val(meta), path(contigs) ]
    proteins         // channel: [ val(meta), path(faa) ]
    gff              // channel: [ val(meta), path(gff) ]
    deeparg          // channel: [ val(meta), [ DeepARG outputs ] ]
    amrfinderplus_db // channel: path(database)
    rgi_card_db      // channel: path(database)
    run_deeparg      // boolean
    panres_mb        // channel: [ path(faa), path(labels) ]
    genomad_tables   // channel: path(table)
    contig_bins      // channel: [ val(meta), path(labels) ]

    main:
    ch_versions      = channel.empty()
    ch_reports       = channel.empty()
    ch_amrfinderplus = channel.empty()   // [meta, AMRFinderPlus table]
    ch_rgi           = channel.empty()   // rgi main tables, for the contig report
    ch_integrons     = channel.empty()   // .integrons tables, for the contig report
    ch_is            = channel.empty()   // ISEScan .tsv tables, for the contig report
    ch_metal_biocide = channel.empty()   // [meta, metal / biocide genes table]
    // --metal_biocide_contigs turns AMRFinderPlus on: its stress rows are one of the two sources
    def run_amrfinderplus = contigAmrfinderplusOn()
    def run_metal_biocide = flagOn(params.metal_biocide_contigs)

    if ( run_amrfinderplus ) {
        NFCORE_AMRFINDERPLUS_RUN(
            withContigs(contigs, "No contigs for <id>: skipping AMRFinderPlus", true)
                .join(proteins)
                .join(gff)
                // no organism (a metagenome), nucleotide FASTA + proteins + GFF
                .map { meta, fasta, faa, genes -> [meta, fasta, '', false, faa, genes] },
            amrfinderplus_db
                .ifEmpty { error "ERROR: no AMRFinderPlus database. --custom_amrfinderplus_db must be an indexed AMRFinderPlus database directory (AMRProt.fa and its BLAST files, AMR.LIB, version.txt, ...); without it the --amrfinderplus_db version is downloaded." }
                .first()
        )
        ch_amrfinderplus = NFCORE_AMRFINDERPLUS_RUN.out.report
        ARGNORM_AMRFINDERPLUS(ch_amrfinderplus, 'amrfinderplus')
        ch_versions = ch_versions.mix(ARGNORM_AMRFINDERPLUS.out.versions.first())
        // argNorm's table is published either way; the summary reads it only for arg_contig_amrfinderplus,
        // built from the contig table's AMRFinderPlus columns (--contig_tax_and_arg)
        if ( flagOn(params.contig_tax_and_arg) ) {
            ch_reports = ch_reports.mix(ARGNORM_AMRFINDERPLUS.out.tsv.map { _meta, tsv -> tsv })
        }
    }

    if ( run_metal_biocide ) {
        ch_panres = panres_mb
            .ifEmpty { error "ERROR: no PanRes database. --custom_panres_db must be a directory of the PanRes files (panres_proteins.faa, PanGenes.tsv, PanProteins.tsv, version.txt); without it the --panres_db release is downloaded." }
            .first()
        DIAMOND_PANRES(
            withContigs(contigs, "No contigs for <id>: skipping the metal / biocide gene search", true)
                .join(proteins)
                .map { meta, _fasta, faa -> [meta, faa] },
            ch_panres
        )
        METAL_BIOCIDE_GENES(DIAMOND_PANRES.out.tsv.join(ch_amrfinderplus).join(gff), ch_panres)
        ch_metal_biocide = METAL_BIOCIDE_GENES.out.genes
        ch_versions = ch_versions.mix(DIAMOND_PANRES.out.versions.first(), METAL_BIOCIDE_GENES.out.versions.first())
    }

    if ( flagOn(params.rgi_contig_prediction) ) {
        RGI_MAIN(
            withContigs(contigs, "No contigs for <id>: skipping RGI on the contigs", true)
                .join(proteins)
                .map { meta, _fasta, faa -> [meta, faa] },
            rgi_card_db
                .ifEmpty { error "ERROR: no RGI CARD database. --custom_rgi_card_db must be an RGI database directory (the one rgi load wrote, with localDB/); without it RGI_LOAD loads CARD (--rgi_card_version)." }
                .first()
        )
        ch_rgi = RGI_MAIN.out.txt.map { _meta, table -> table }
        ch_versions = ch_versions.mix(RGI_MAIN.out.versions.first())
    }

    if ( flagOn(params.integronfinder_prediction) ) {
        NFCORE_INTEGRONFINDER(withContigs(contigs, "No contigs for <id>: skipping IntegronFinder", true))
        ch_integrons = NFCORE_INTEGRONFINDER.out.integrons.map { _meta, table -> table }
        ch_reports = ch_reports.mix(NFCORE_INTEGRONFINDER.out.summary.map { _meta, table -> table })
    }

    if ( flagOn(params.isescan_prediction) ) {
        // one table per contig ARG tool that selects contigs (DeepARG, AMRFinderPlus; not RGI, owner 2026-12-09): an assembly is emitted once it has them all (not when every
        // ARG task of the run is done), in file-name order, so -resume finds ARG_CONTIG_SUBSET and ISEScan cached
        // with --metal_biocide_contigs the contigs with a metal / biocide gene join the set (one more table per
        // assembly) through ISESCAN_CONTIG_SUBSET; without it the channel, the process and its script are as
        // before (a task's hash covers the script block's source and the bin/ script it calls)
        def n_arg_tables = (run_deeparg ? 1 : 0) + (run_amrfinderplus ? 1 : 0) + (run_metal_biocide ? 1 : 0)
        ch_arg_tables = deeparg
            .map { meta, files -> [meta, [files].flatten().find { f -> f.name.endsWith('.out.mapping.ARG') }] }
            .mix(ch_amrfinderplus, ch_metal_biocide)
            .groupTuple(size: n_arg_tables, remainder: true, sort: { a, b -> a.name <=> b.name })
        def ch_is_contigs = channel.empty()
        if ( run_metal_biocide ) {
            ISESCAN_CONTIG_SUBSET(contigs.join(ch_arg_tables))
            ch_is_contigs = ISESCAN_CONTIG_SUBSET.out.contigs
            ch_reports = ch_reports.mix(ISESCAN_CONTIG_SUBSET.out.reasons.map { _meta, table -> table })
            ch_versions = ch_versions.mix(ISESCAN_CONTIG_SUBSET.out.versions.first())
        } else {
            ARG_CONTIG_SUBSET(contigs.join(ch_arg_tables))
            ch_is_contigs = ARG_CONTIG_SUBSET.out.contigs
            ch_versions = ch_versions.mix(ARG_CONTIG_SUBSET.out.versions.first())
        }
        NFCORE_ISESCAN(withContigs(ch_is_contigs, "No ARG-bearing contig in <id>: ISEScan skipped", false))
        ch_is = NFCORE_ISESCAN.out.tsv.map { _meta, table -> table }
        ch_reports = ch_reports.mix(ch_is)
    }

    if ( run_metal_biocide ) {
        // one table for the run, as the ARG contig report: every assembly's genes with the tables of the tools
        // that ran (all found by file name)
        METAL_BIOCIDE_CONTIG_REPORT(
            ch_metal_biocide.map { _meta, table -> table }
                .mix(
                    METAL_BIOCIDE_GENES.out.bands,
                    ch_amrfinderplus.map { _meta, table -> table },
                    deeparg.map { _meta, files -> [files].flatten().find { f -> f.name.endsWith('.out.mapping.ARG') } },
                    ch_rgi,
                    ch_integrons,
                    ch_is,
                    genomad_tables,
                    contig_bins.map { _meta, labels -> labels },
                    gff.map { _meta, genes -> genes }
                )
                .collect(sort: true)
        )
        ch_reports = ch_reports.mix(METAL_BIOCIDE_CONTIG_REPORT.out.genes, METAL_BIOCIDE_CONTIG_REPORT.out.bands)
        ch_versions = ch_versions.mix(METAL_BIOCIDE_CONTIG_REPORT.out.versions)

        // --metal_biocide_mags (needs binning and this flag, checked at launch): the genes of that table whose
        // contig is in a refined bin, by its bin column. No search (roadmap Phase 36d, MR4)
        if ( flagOn(params.metal_biocide_mags) ) {
            METAL_BIOCIDE_MAG_REPORT(METAL_BIOCIDE_CONTIG_REPORT.out.genes)
            ch_reports = ch_reports.mix(METAL_BIOCIDE_MAG_REPORT.out.genes, METAL_BIOCIDE_MAG_REPORT.out.counts)
            ch_versions = ch_versions.mix(METAL_BIOCIDE_MAG_REPORT.out.versions)
        }
    }

    emit:
    amrfinderplus   = ch_amrfinderplus // channel: [ val(meta), path(table) ]
    rgi             = ch_rgi           // channel: path(.rgi_main.txt)
    integrons       = ch_integrons     // channel: path(.integrons)
    is_tables       = ch_is            // channel: path(.tsv)
    summary_reports = ch_reports       // channel: path(table)
    versions        = ch_versions      // channel: path(versions.yml)
}
