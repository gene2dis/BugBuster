// METAL_BIOCIDE_READ_DB: PanRes's metal / biocide proteins as an ARGs-OAP
// custom database (--metal_biocide_reads; roadmap Phase 36c, MR2).
// args_oap make_db indexes the FASTA beside it (DIAMOND and BLAST); the
// structure file stage two needs (gene, subtype, type: one row per protein) is
// written from PANRES_METAL_BIOCIDE's labels table. One task per run (seconds
// for the 748 proteins), not stored: the subset itself is rebuilt in each run.
process METAL_BIOCIDE_READ_DB {
    tag "${panres_faa.name}"
    label 'process_single'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/args_oap:4.0.0--pyhdfd78af_0' :
        'quay.io/biocontainers/args_oap:4.0.0--pyhdfd78af_0' }"

    input:
    tuple path(panres_faa), path(panres_labels)

    output:
    path "metal_biocide_read_db", emit: db
    path "versions.yml"         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir metal_biocide_read_db
    cp -L ${panres_faa} metal_biocide_read_db/metal_biocide.faa
    # gene = the PanRes protein id (the FASTA header), subtype = class__gene,
    # type = class (metal, biocide or metal+biocide); the columns are found by
    # name in the labels table
    awk -F'\\t' -v OFS='\\t' '
        NR == 1 { for (i = 1; i <= NF; i++) col[\$i] = i
                  if (!("id" in col) || !("gene" in col) || !("class" in col)) { print "ERROR: ${panres_labels} lacks id, gene or class" > "/dev/stderr"; exit 1 }
                  print "gene", "subtype", "type"; next }
        { print \$col["id"], \$col["class"] "__" \$col["gene"], \$col["class"] }
    ' ${panres_labels} > metal_biocide_read_db/structure.txt
    n_faa=\$(grep -c '^>' metal_biocide_read_db/metal_biocide.faa || true)
    n_rows=\$((\$(wc -l < metal_biocide_read_db/structure.txt) - 1))
    if [ "\$n_faa" -eq 0 ] || [ "\$n_faa" -ne "\$n_rows" ]; then
        echo "ERROR: \$n_faa proteins in ${panres_faa}, \$n_rows rows in ${panres_labels}" >&2
        exit 1
    fi
    args_oap make_db -i metal_biocide_read_db/metal_biocide.faa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        args_oap: \$(args_oap --version 2>&1)
        diamond: \$(diamond --version 2>&1 | sed 's/diamond version //')
    END_VERSIONS
    """

    stub:
    """
    mkdir metal_biocide_read_db
    touch metal_biocide_read_db/metal_biocide.faa metal_biocide_read_db/metal_biocide.faa.dmnd
    printf 'gene\\tsubtype\\ttype\\n' > metal_biocide_read_db/structure.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        args_oap: 4.0.0
        diamond: 2.1.13
    END_VERSIONS
    """
}
