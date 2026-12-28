/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    BINNER_NOTES SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    A binner that gives no bins for an assembly (nothing to bin, or COMEBin failed on
    every attempt) ends well, with only SKIPPED.txt or FAILED.txt in its bin folder.
    With two or more binners these folders are published only with
    --publish_intermediates, so a run says it here: a warning, and a line of
    pipeline_info/binners_without_bins.tsv, written only when there is one.

    INPUT: binner_bins: [ val(meta), val(binner), path(bin folder) ]
    FILE:  pipeline_info/binners_without_bins.tsv (assembly, binner, status, reason)
----------------------------------------------------------------------------------------
*/

workflow BINNER_NOTES {
    take:
    binner_bins // channel: [ val(meta), val(binner), path(bins) ]

    main:
    binner_bins
        .flatMap { meta, binner, bins ->
            ['SKIPPED', 'FAILED'].findAll { status -> bins.resolve("${status}.txt").exists() }.collect { status ->
                def reason = bins.resolve("${status}.txt").text.trim().replaceAll(/\s+/, ' ')
                log.warn "${binner} gave no bins for ${meta.id}: ${reason} (pipeline_info/binners_without_bins.tsv)"
                "${meta.id}\t${binner}\t${status.toLowerCase()}\t${reason}\n"
            }
        }
        .collectFile(name: 'binners_without_bins.tsv', storeDir: "${params.output}/pipeline_info", sort: true,
                     seed: "assembly\tbinner\tstatus\treason\n")
}
