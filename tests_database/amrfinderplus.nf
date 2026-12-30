// NFCORE_AMRFINDERPLUS_RUN under the name the pipeline gives it, so the
// arguments, CPUs and output name of config/modules.config apply
// (tests_database/amrfinderplus.nf.test)
include { AMRFINDERPLUS_RUN as NFCORE_AMRFINDERPLUS_RUN } from '../modules/nf-core/amrfinderplus/run/main'

workflow AMRFINDERPLUS_REAL {
    take:
    ch_contigs // [meta, contigs, organism, is_proteins, proteins, gff]
    ch_db      // indexed AMRFinderPlus database directory

    main:
    NFCORE_AMRFINDERPLUS_RUN(ch_contigs, ch_db)

    emit:
    report = NFCORE_AMRFINDERPLUS_RUN.out.report
}
