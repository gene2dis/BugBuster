// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process AMRFINDERPLUS_RUN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/00/00cad0bb4c7cb85b0906f357e5197bcabb32569f9b48ff049f081b5bafd04aca/data'
        : 'community.wave.seqera.io/library/ncbi-amrfinderplus:4.2.7--01f7d2a8fad0d3aa'}"

    input:
    tuple val(meta), path(fasta), val(organism), val(is_proteins), path(proteins), path(gff)
    path db, stageAs: 'db_in/*'   // BugBuster patch: a database folder named amrfinderdb is moved, not onto itself

    output:
    tuple val(meta), path("${prefix}.tsv")          , emit: report
    tuple val(meta), path("${prefix}-mutations.tsv"), emit: mutation_report, optional: true
    env 'VER'                                       , emit: tool_version
    env 'DBVER'                                     , emit: db_version
    tuple val("${task.process}"), val("amrfinderplus"), eval("amrfinder --version"), emit: versions_amrfinderplus, topic: versions
    tuple val("${task.process}"), val("amrfinderplus_database"), eval("amrfinder --database amrfinderdb --database_version 2>&1 | grep -oE '[0-9]{4}-[0-9]{2}-[0-9]{2}\\.[0-9]+' | tail -1"), emit: versions_amrfinderplus_database, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args   ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def is_compressed_fasta = fasta.getName().endsWith(".gz") ? true : false
    def is_compressed_db = db.getName().endsWith(".gz") ? true : false

    def organism_param = organism ? "--organism ${organism} --mutation_all ${prefix}-mutations.tsv" : ""
    def fasta_name = fasta.getName().replace(".gz", "")
    def fasta_param = is_proteins ? "-p" : "-n"
    // BugBuster patch: combined mode (-n contigs -p proteins -g GFF) when proteins and gff are given ([] otherwise)
    def combined = proteins && gff
    def proteins_name = combined ? proteins.getName().replace(".gz", "") : ""
    def gff_name = combined ? gff.getName().replace(".gz", "") : ""
    def input_param = combined ? "-n ${fasta_name} -p ${proteins_name} -g ${gff_name}" : "${fasta_param} ${fasta_name}"
    """
    if [ "${is_compressed_fasta}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    if [ "${combined}" == "true" ]; then
        gzip -cdf ${proteins} > ${proteins_name}.tmp && mv ${proteins_name}.tmp ${proteins_name}
        gzip -cdf ${gff} > ${gff_name}.tmp && mv ${gff_name}.tmp ${gff_name}
    fi

    if [ "${is_compressed_db}" == "true" ]; then
        mkdir amrfinderdb
        tar xzvf ${db} -C amrfinderdb
    else
        mv ${db} amrfinderdb
    fi

    amrfinder \\
        ${input_param} \\
        ${organism_param} \\
        ${args} \\
        --database amrfinderdb \\
        --threads ${task.cpus} > ${prefix}.tsv

    VER=\$(amrfinder --version)
    DBVER=\$(amrfinder --database amrfinderdb --database_version 2>&1 | grep -oE '[0-9]{4}-[0-9]{2}-[0-9]{2}\\.[0-9]+' | tail -1)
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // WARN: DB version information will not be provided for the database in the stub run, since it is not actually downloaded through the update module
    """
    echo ${args}

    touch ${prefix}.tsv
    ${organism ? "touch ${prefix}-mutations.tsv" : ""}

    VER=\$(amrfinder --version)
    DBVER="2026-01-01.1"
    """
}
