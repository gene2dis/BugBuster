// DIAMOND_PANRES: DIAMOND blastp of an assembly's Pyrodigal proteins on
// PanRes's metal / biocide resistance proteins (--metal_biocide_contigs;
// roadmap Phase 36b, MR3). Every hit at e <= 1e-5 is written, up to five
// targets per protein; the best hit and the identity / coverage cutoffs are
// applied by METAL_BIOCIDE_GENES, which also counts the hits below them.
// Phase 36a: 16 s and 0.6 GB at 8 CPUs for a 166 Mbp assembly (171,276 genes).
process DIAMOND_PANRES {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::diamond=2.1.13"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/diamond:2.1.13--h13889ed_0' :
        'quay.io/biocontainers/diamond:2.1.13--h13889ed_0' }"

    input:
    tuple val(meta), path(proteins)
    tuple path(panres_faa), path(panres_labels)

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: tsv
    path "versions.yml"                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.panres.blastp"
    def columns = 'qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'
    """
    printf '%s\\n' '${columns}' | tr ' ' '\\t' > ${prefix}.tsv
    # an assembly without a predicted protein keeps the header-only table
    # (DIAMOND stops on an empty query; design doc Q24)
    if [ "\$(gzip -cdf ${proteins} | grep -c '>')" -gt 0 ]; then
        diamond makedb --in ${panres_faa} --db panres_metal_biocide --threads ${task.cpus} --quiet
        diamond blastp \\
            --db panres_metal_biocide.dmnd \\
            --query ${proteins} \\
            --out hits.tsv \\
            --outfmt 6 ${columns} \\
            --threads ${task.cpus} \\
            ${args}
        cat hits.tsv >> ${prefix}.tsv
        rm -f hits.tsv panres_metal_biocide.dmnd
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: \$(diamond version 2>&1 | sed 's/^diamond version //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.panres.blastp"
    """
    printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\n' > ${prefix}.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: 2.1.13
    END_VERSIONS
    """
}
