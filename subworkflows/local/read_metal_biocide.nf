/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    READ-LEVEL METAL AND BIOCIDE RESISTANCE SUBWORKFLOW (roadmap Phase 36c, MR2)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    --metal_biocide_reads: ARGs-OAP 4.0.0 on the clean reads with PanRes's
    metal / biocide proteins as custom database, copies per cell and per 16S
    per gene. A subworkflow so that main.nf's entry workflow stays under the
    65,535-character source string Nextflow 25.10 compiles it into.

    DESCRIPTION:
        - METAL_BIOCIDE_READ_DB: args_oap make_db on the proteins and the
          structure file, once per run.
        - METAL_BIOCIDE_READS: stage one and stage two per sample, ARGs-OAP's
          defaults (prefilter identity 60 %; then e 1e-7, identity 80 %,
          25 aa, 75 % of the read). The cell and 16S estimate does not depend
          on the database: when the SARG run exists (--args_oap_prediction)
          its metadata.txt is taken and stage one runs with --skip.
        - METAL_BIOCIDE_READ_REPORT: the run's genes and cells tables, which
          the summary reads. Never merged with the SARG tables or with the
          contig-level metal / biocide tables.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { METAL_BIOCIDE_READ_DB     } from '../../modules/local/metal_biocide_read_db/main'
include { METAL_BIOCIDE_READS       } from '../../modules/local/metal_biocide_reads/main'
include { METAL_BIOCIDE_READ_REPORT } from '../../modules/local/metal_biocide_read_report/main'

workflow READ_METAL_BIOCIDE {

    take:
    reads     // channel: [ val(meta), [ reads ] ]
    sarg      // channel: [ val(meta), path(<id>_args_oap) ], ARGS_OAP's folders (empty without the SARG run)
    panres_mb // channel: [ path(faa), path(labels) ]
    use_sarg  // boolean: the SARG run exists, so every sample has a folder in sarg

    main:
    ch_panres_mb = panres_mb
        .ifEmpty { error("--metal_biocide_reads: PREPARE_DATABASES gave no PanRes metal / biocide subset") }
        .first()
    METAL_BIOCIDE_READ_DB(ch_panres_mb)

    // [meta, reads, the SARG run's metadata.txt or []]
    ch_input = use_sarg
        ? reads.join(sarg.map { meta, dir -> [meta, dir.resolve('metadata.txt')] }, failOnMismatch: true, failOnDuplicate: true)
        : reads.map { meta, files -> [meta, files, []] }
    METAL_BIOCIDE_READS(ch_input, METAL_BIOCIDE_READ_DB.out.db.first())

    METAL_BIOCIDE_READ_REPORT(
        METAL_BIOCIDE_READS.out.args_oap.map { _meta, dir -> dir }.collect(sort: true),
        ch_panres_mb.map { _faa, labels -> labels }
    )

    emit:
    summary_reports = METAL_BIOCIDE_READ_REPORT.out.reports.flatten() // channel: path(table)
    versions        = METAL_BIOCIDE_READ_DB.out.versions.mix(
        METAL_BIOCIDE_READS.out.versions.first(),
        METAL_BIOCIDE_READ_REPORT.out.versions)                       // channel: path(versions.yml)
}
