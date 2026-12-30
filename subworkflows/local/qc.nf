/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    QUALITY CONTROL SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Read quality filtering and host decontamination
----------------------------------------------------------------------------------------
*/

include { FASTP as NFCORE_FASTP           } from '../../modules/nf-core/fastp/main'
include { FASTP as NFCORE_FASTP_SINGLETON } from '../../modules/nf-core/fastp/main'
include { QFILTER                    } from '../../modules/local/qfilter/main'
include { COUNT_READS                } from '../../modules/local/count_reads/main'
include { BOWTIE2_DECONTAMINATE      } from '../../modules/local/bowtie2_decontaminate/main'
include { BWAMEM3_DECONTAMINATE      } from '../../modules/local/bwamem3_decontaminate/main'
include { READS_REPORT               } from '../../modules/local/reads_report/main'
include { NONPAREIL                  } from '../../modules/local/nonpareil/main'
include { enoughReads; flagOn        } from './utils_params'

workflow QC {
    take:
    reads                   // channel: [ val(meta), [ reads ] ]
    decontamination_index   // channel: path(decontamination_index) - combined phiX + host index

    main:
    ch_versions = channel.empty()
    ch_fastp_json = channel.empty()

    if ( flagOn(params.quality_control) ) {
        //
        // Read quality filtering with nf-core Fastp
        // nf-core FASTP signature: tuple val(meta), path(reads), path(adapter_fasta)
        //                          val discard_trimmed_pass, val save_trimmed_fail, val save_merged
        //
        // Paired reads and optional singletons are trimmed separately: the
        // nf-core FASTP paired branch only uses reads[0..1], so singletons get
        // their own single-end invocation and are rejoined afterwards.
        //
        ch_fastp_input = reads.map { meta, reads_files ->
            [ meta, reads_files[0..1], [] ]  // Empty adapter_fasta
        }

        ch_singleton_input = reads
            .filter { _meta, reads_files -> reads_files.size() > 2 }
            .map { meta, reads_files ->
                [ meta + [single_end: true], [ reads_files[2] ], [] ]
            }

        NFCORE_FASTP(
            ch_fastp_input,
            false,  // discard_trimmed_pass
            false,  // save_trimmed_fail
            false   // save_merged
        )

        NFCORE_FASTP_SINGLETON(
            ch_singleton_input,
            false,  // discard_trimmed_pass
            false,  // save_trimmed_fail
            false   // save_merged
        )

        // Paired-read fastp reports for the results summary (read length)
        ch_fastp_json = NFCORE_FASTP.out.json.map { _meta, json_file -> json_file }

        // NFCORE_FASTP and NFCORE_FASTP_SINGLETON report their versions on the versions topic
        // (collected in main.nf), not through ch_versions

        //
        // Rejoin trimmed singletons with their paired reads, then combine with
        // the fastp jsons for QFILTER.
        // QFILTER expects: tuple val(meta), path(reads), path(json)
        //
        // The singleton side is packed into a single element so that
        // join(remainder: true) pads samples without singletons with exactly
        // one null.
        //
        ch_singleton_trimmed = NFCORE_FASTP_SINGLETON.out.reads
            .join(NFCORE_FASTP_SINGLETON.out.json)
            .map { meta, s_reads, s_json ->
                def s_read = s_reads instanceof List ? s_reads[0] : s_reads
                [ meta.id, [ s_read, s_json ] ]
            }

        ch_fastp_combined = NFCORE_FASTP.out.reads
            .join(NFCORE_FASTP.out.json)
            .map { meta, reads_files, json_file ->
                [ meta.id, meta, reads_files, json_file ]
            }
            .join(ch_singleton_trimmed, remainder: true)
            .map { _id, meta, reads_files, json_file, singleton ->
                singleton
                    ? [ meta, reads_files + [singleton[0]], [json_file, singleton[1]] ]
                    : [ meta, reads_files, json_file ]
            }

        //
        // Extract and format QC reports
        //
        ch_fastp_reads_report = QFILTER(ch_fastp_combined)
        ch_versions = ch_versions.mix(ch_fastp_reads_report.versions.first())

        //
        // Filter samples by minimum read count
        // (paired reads only: singletons do not count toward min_read_sample)
        //
        ch_fastp_reads_filtered = ch_fastp_reads_report.qfilter
            .map { meta, reads_out, read_count_file ->
                def after_reads = read_count_file.text.trim()
                if ( enoughReads(after_reads) ) {
                    return [meta, reads_out]
                } else {
                    log.warn "Sample ${meta.id} has ${after_reads} reads after filtering, below threshold ${params.min_read_sample}. Skipping."
                    return null
                }
            }
            .filter { item -> item != null }

        //
        // Single-pass decontamination (removes phiX + host in one step)
        //
        // (bowtie2 or bwa-mem3 per --read_aligner; same outputs)
        def ch_decontaminated
        if ( params.read_aligner == 'bwamem3' ) {
            ch_decontaminated = BWAMEM3_DECONTAMINATE(ch_fastp_reads_filtered.combine(decontamination_index), "contaminants")
        } else {
            ch_decontaminated = BOWTIE2_DECONTAMINATE(ch_fastp_reads_filtered.combine(decontamination_index), "contaminants")
        }
        ch_versions = ch_versions.mix(ch_decontaminated.versions.first())

        //
        // Collect read reports
        //
        ch_reads_report = READS_REPORT(
            ch_decontaminated.report
                .concat(ch_fastp_reads_report.reads_report)
                .collect(sort: true),
            "contaminants"
        ).report
        ch_versions = ch_versions.mix(READS_REPORT.out.versions)

        ch_clean_reads = ch_decontaminated.reads
        ch_report = ch_reads_report

    } else {
        //
        // Skip QC - just count reads
        //
        // --min_read_sample is compared with the reads left after fastp, which does not run here (roadmap Phase 41a, RX7)
        if ( (params.min_read_sample as Long) > 0 ) {
            log.warn "--min_read_sample ${params.min_read_sample} has no effect with --quality_control false: it applies to the reads left after fastp. No sample is dropped"
        }
        ch_count = COUNT_READS(reads)
        ch_versions = ch_versions.mix(ch_count.versions.first())

        ch_clean_reads = ch_count.reads
        ch_report = READS_REPORT(
            ch_count.reads_report.collect(sort: true),
            "none"
        ).report
        ch_versions = ch_versions.mix(READS_REPORT.out.versions)
    }

    //
    // Sequencing coverage and diversity per sample (Nonpareil, R1 of the clean reads)
    //
    ch_nonpareil = channel.empty()
    if ( flagOn(params.nonpareil) ) {
        NONPAREIL(ch_clean_reads)
        ch_versions = ch_versions.mix(NONPAREIL.out.versions.first())
        ch_nonpareil = NONPAREIL.out.values.mix(NONPAREIL.out.curve).map { _meta, table -> table }
    }

    emit:
    reads              = ch_clean_reads            // channel: [ val(meta), [ reads ] ]
    report             = ch_report                 // channel: path(report)
    fastp_json         = ch_fastp_json             // channel: path(<sample>.fastp.json); empty without QC
    nonpareil          = ch_nonpareil              // channel: path(<sample>_nonpareil{,_curve}.tsv); empty without --nonpareil
    versions           = ch_versions               // channel: path(versions.yml)
}
