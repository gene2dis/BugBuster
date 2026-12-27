/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    BBMAP Contig Filtering Module
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Filter assembled contigs by minimum length using BBMap reformat.sh
    
    Supports both per-sample and co-assembly modes
    
    Input:
        tuple val(meta), path(reads), path(contigs)
    
    Output:
        contigs_with_reads: tuple val(meta), path(reads), path(filtered_contigs)
        contigs_only: tuple val(meta), path(filtered_contigs)
        stats: path(contig.stats)
        versions: path(versions.yml)
----------------------------------------------------------------------------------------
*/

process BBMAP {
    tag "${meta.id}"
    label 'process_single'
    
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bbmap:40.05--h09cc210_0' :
        'quay.io/biocontainers/bbmap:40.05--h09cc210_0' }"

    // Publishing is configured in config/modules.config (withName: 'BBMAP')

    input:
    // reads1/, reads2/, ...: a co-assembly pools samples whose files can have the
    // same name (--quality_control false; roadmap Phase 41a, RX5)
    tuple val(meta), path(reads, stageAs: 'reads?/*'), path(contigs)

    output:
    tuple val(meta), path(reads), path("${meta.id}_filtered_contigs.fa"), emit: contigs_with_reads
    tuple val(meta), path("${meta.id}_filtered_contigs.fa")            , emit: contigs_only
    path "${meta.id}_contig.stats"                                     , emit: stats
    path "${meta.id}_filter_report.txt"                                , emit: filter_report
    path "versions.yml"                                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = meta.id
    def args = task.ext.args ?: ''
    // != null, not ?: (Groovy reads 0 as false, and 0 means no length filter);
    // as Integer: numeric CLI params arrive as Strings on Nextflow >= 26.04
    def min_length = (task.ext.min_length != null ? task.ext.min_length
                      : params.bbmap_length != null ? params.bbmap_length : 1000) as Integer
    
    // Input validation
    if (!meta || !meta.id) {
        error "BBMAP: meta.id is required"
    }
    if (!contigs) {
        error "BBMAP: No contig file provided for sample ${meta.id}"
    }
    if (min_length < 0) {
        error "BBMAP: Minimum length must be non-negative (got: ${min_length})"
    }

    """
    set -euo pipefail
    
    # Validate contig file exists
    if [ ! -f "${contigs}" ]; then
        echo "ERROR: Contig file not found: ${contigs}" >&2
        exit 1
    fi
    
    # Count contigs before filtering (awk always exits 0, unlike 'grep -c'
    # whose zero-match exit 1 turned the count into "0\\n0" under pipefail)
    contigs_before=\$(${contigs.name.endsWith('.gz') ? "gzip -cd" : "cat"} "${contigs}" | awk '/^>/{n++} END{print n+0}')
    
    # BBMap reformat.sh handles both gzipped and uncompressed contigs
    reformat.sh \\
        in=${contigs} \\
        out=${prefix}_filtered_contigs.fa \\
        minlength=${min_length} \\
        ${args}
    
    # Count contigs after filtering
    contigs_after=\$(awk '/^>/{n++} END{print n+0}' ${prefix}_filtered_contigs.fa)
    
    # Generate filter report
    cat > ${prefix}_filter_report.txt <<-REPORT
    sample_id\t${prefix}
    contigs_before_filter\t\${contigs_before}
    contigs_after_filter\t\${contigs_after}
    min_length_threshold\t${min_length}
    all_contigs_filtered\t\$([ \${contigs_after} -eq 0 ] && echo "TRUE" || echo "FALSE")
    REPORT
    
    # Log warning if all contigs were filtered
    if [ \${contigs_after} -eq 0 ]; then
        echo "WARNING: All \${contigs_before} contigs filtered out for sample ${prefix} (min_length=${min_length})" >&2
    fi
    
    stats.sh \\
        in=${contigs} \\
        out=${prefix}_contig.stats
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bbmap: \$(bbversion.sh 2>&1 | head -n 1)
    END_VERSIONS
    """

    stub:
    prefix = meta.id
    // stub-only test hook: ext.stub_empty_ids lists assemblies whose stub
    // contigs are written empty, as BBMAP writes them when every contig is
    // below the length filter (tests/empty_assembly.nf.test with
    // tests/empty_assembly.config; roadmap Phase 21, RV10)
    if ((task.ext.stub_empty_ids ?: []).contains(meta.id)) {
        """
        # BBMap stats.sh's layout (run on the unfiltered contigs), so a consumer
        # sees the same shape as from a real run (review R4-13)
        stats_txt() {
            printf 'A\\tC\\tG\\tT\\tN\\tIUPAC\\tOther\\tGC\\tGC_stdev\\n0.2500\\t0.2500\\t0.2500\\t0.2500\\t0.0000\\t0.0000\\t0.0000\\t0.5000\\t0.0100\\n\\n'
            for k in scaffold contig; do printf 'Main genome %s total:           \\t%s\\n' "\$k" "\$1"; done
            printf 'Main genome scaffold sequence total:\\t%s Mb\\nMain genome contig sequence total:  \\t%s Mb  \\t0.000%% gap\\n' "\$2" "\$2"
            printf 'Main genome scaffold N/L50:         \\t%s\\nMain genome contig N/L50:           \\t%s\\n' "\$3" "\$3"
            printf 'Max scaffold length:                \\t%s Kbp\\nMax contig length:                  \\t%s Kbp\\n' "\$4" "\$4"
        }
        : > ${prefix}_filtered_contigs.fa
        stats_txt 3 0.002 2/700 0.800 > ${prefix}_contig.stats
        printf 'sample_id\\t%s\\ncontigs_before_filter\\t3\\ncontigs_after_filter\\t0\\nmin_length_threshold\\t1000\\nall_contigs_filtered\\tTRUE\\n' ${prefix} > ${prefix}_filter_report.txt
        printf '"%s":\\n    bbmap: 40.05\\n' "${task.process}" > versions.yml
        """
    } else {
    """
    # Create a minimal filtered contig file
    cat > ${prefix}_filtered_contigs.fa << 'EOF'
    >filtered_contig_1 length=2000
    ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
    >filtered_contig_2 length=3500
    TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA
    EOF
    
    # BBMap stats.sh's layout (run on the unfiltered contigs), so a consumer
    # sees the same shape as from a real run (review R4-13)
    stats_txt() {
        printf 'A\\tC\\tG\\tT\\tN\\tIUPAC\\tOther\\tGC\\tGC_stdev\\n0.2500\\t0.2500\\t0.2500\\t0.2500\\t0.0000\\t0.0000\\t0.0000\\t0.5000\\t0.0100\\n\\n'
        for k in scaffold contig; do printf 'Main genome %s total:           \\t%s\\n' "\$k" "\$1"; done
        printf 'Main genome scaffold sequence total:\\t%s Mb\\nMain genome contig sequence total:  \\t%s Mb  \\t0.000%% gap\\n' "\$2" "\$2"
        printf 'Main genome scaffold N/L50:         \\t%s\\nMain genome contig N/L50:           \\t%s\\n' "\$3" "\$3"
        printf 'Max scaffold length:                \\t%s Kbp\\nMax contig length:                  \\t%s Kbp\\n' "\$4" "\$4"
    }
    stats_txt 10 0.012 3/2000 3.500 > ${prefix}_contig.stats
    
    # Create filter report
    cat > ${prefix}_filter_report.txt << 'EOF'
    sample_id	${prefix}
    contigs_before_filter	10
    contigs_after_filter	2
    min_length_threshold	1000
    all_contigs_filtered	FALSE
    EOF
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bbmap: 40.05
    END_VERSIONS
    """
    }
}
