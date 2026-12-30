// METAL_BIOCIDE_READS: ARGs-OAP 4.0.0 on the clean reads of one sample with
// PanRes's metal / biocide proteins as custom database (--metal_biocide_reads;
// roadmap Phase 36c, MR2; method measured in Phase 36a). A module of its own:
// modules/local/args_oap/ is not edited, so the SARG run's task hash and
// outputs stay as they are.
//
// The cell and 16S estimate does not depend on the database. When the SARG
// run of the sample exists (--args_oap_prediction), its metadata.txt is staged
// and stage one runs with --skip (Phase 36a: identical tables, a third of the
// stage-one time); without it stage one makes the estimate itself.
process METAL_BIOCIDE_READS {
    tag "${meta.id}"
    // process_medium (36 GB, 24 h) and 8 CPUs by name in config/modules.config,
    // as ARGS_OAP. Phase 36a at 8 CPUs: 28.6 M reads 36 min of stage one, 12 min
    // with --skip; peak memory grows with the read count (55 M reads: 10 GB)
    label 'process_medium'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/args_oap:4.0.0--pyhdfd78af_0' :
        'quay.io/biocontainers/args_oap:4.0.0--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(reads), path(sarg_metadata, stageAs: 'sarg/*')
    path db

    output:
    tuple val(meta), path("${meta.id}_metal_biocide_args_oap"), emit: args_oap
    path "versions.yml"                                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def args2   = task.ext.args2 ?: ''
    def prefix  = "${meta.id}"
    def out     = "${prefix}_metal_biocide_args_oap"
    def skip    = sarg_metadata ? '--skip' : ''
    def take_metadata = sarg_metadata ? "cp -L ${sarg_metadata} ${out}/metadata.txt" : ''
    def singles = reads instanceof List && reads.size() > 2 ? reads[2] : null
    def link_singles = !singles ? '' : """\
    if is_gz ${singles}; then
            has_reads=\$(gzip -cd ${singles} 2>/dev/null | head -c1 || true)
        else
            has_reads=\$(head -c1 ${singles})
        fi
        if [ -n "\$has_reads" ]; then
            link_reads ${singles} ${prefix}_tmp_reads_S
        else
            if is_gz ${singles}; then gzip -t ${singles}; fi
            echo "ARGs-OAP: the singleton file of ${prefix} has no reads, skipped" >&2
        fi"""
    """
    # The reads are linked exactly as ARGS_OAP links them (a folder of their
    # own, <id>_tmp_reads_R1 / _R2 and the singletons as the ARGs-OAP sample
    # <id>_tmp_reads_S, each named by its content, an empty singleton file
    # skipped), so the sample names are those of the SARG run's metadata.txt
    is_gz() { [ "\$(head -c 2 "\$1" | od -An -tx1 | tr -d ' \\n')" = "1f8b" ]; }
    link_reads() {
        if is_gz "\$1"; then ln -s "../\$1" "tmp_reads/\$2.fastq.gz"; else ln -s "../\$1" "tmp_reads/\$2.fastq"; fi
    }
    mkdir tmp_reads
    link_reads ${reads[0]} ${prefix}_tmp_reads_R1
    link_reads ${reads[1]} ${prefix}_tmp_reads_R2
    ${link_singles}

    # Stage one indexes its bundled databases inside its own package directory
    # even with --skip and a custom database, which a read-only image refuses
    # (design doc Q21; measured in Phase 36a): a copy of the package in the
    # task directory is run instead, as in ARGS_OAP
    pkg=\$(python -c 'import args_oap, os; print(os.path.dirname(args_oap.__file__))')
    mkdir pylib
    cp -rL "\$pkg" pylib/
    export PYTHONPATH="\$PWD/pylib\${PYTHONPATH:+:\$PYTHONPATH}"
    case \$(python -c 'import args_oap; print(args_oap.__file__)') in
        "\$PWD"/pylib/*) ;;
        *) echo "ERROR: args_oap is not imported from the task directory's copy" >&2; exit 1 ;;
    esac

    # cgroup v2 OOM-kill counter (empty where there is none)
    oom_kills() { awk '\$1 == "oom_kill" { print \$2 }' /sys/fs/cgroup/memory.events 2>/dev/null || true; }
    oom_before=\$(oom_kills)
    status=0
    args_oap stage_one \\
        -i tmp_reads \\
        -o ${out} \\
        -f fastq \\
        -t ${task.cpus} \\
        --database ${db}/metal_biocide.faa \\
        ${skip} \\
        ${args} > stage_one.log 2>&1 || status=\$?
    cat stage_one.log >&2
    [ "\$status" -eq 0 ] || exit "\$status"
    # a dropped input file is a warning for stage one; a child killed for
    # memory ends up there too and exits 137, so the task is retried
    if grep -q 'Something is wrong with' stage_one.log; then
        echo "ERROR: ARGs-OAP stage one dropped an input file of ${prefix} (see the log above)" >&2
        if [ -n "\$oom_before" ] && [ "\$(oom_kills)" != "\$oom_before" ]; then
            echo "ERROR: a stage one process was killed for memory" >&2
            exit 137
        fi
        exit 1
    fi
    # with --skip stage one leaves a header-only metadata.txt: the SARG run's
    # estimate of the same reads takes its place
    ${take_metadata}

    # As in ARGS_OAP: stage two needs a metadata row with reads, 16S and cells
    # above 0. The outcome goes to stage_two_status.txt for the report: ok,
    # no_hit (no read left after the search: stage two exits 2) or
    # not_normalised
    if awk -F'\t' 'NR > 1 && \$2 > 0 && \$3 > 0 && \$4 > 0 { found = 1 } END { exit !found }' ${out}/metadata.txt; then
        status=0
        args_oap stage_two \\
            -i ${out} \\
            -t ${task.cpus} \\
            --database ${db}/metal_biocide.faa \\
            --structure1 ${db}/structure.txt \\
            ${args2} > stage_two.log 2>&1 || status=\$?
        cat stage_two.log >&2
        if [ "\$status" -eq 0 ]; then
            echo ok > ${out}/stage_two_status.txt
        elif [ "\$status" -eq 2 ] && grep -qE 'No target sequence (detected|remained)' stage_two.log; then
            echo no_hit > ${out}/stage_two_status.txt
        else
            exit "\$status"
        fi
    else
        echo "ARGs-OAP: no 16S or cell estimate for ${prefix}, stage two skipped" >&2
        echo not_normalised > ${out}/stage_two_status.txt
    fi

    rm -rf tmp_reads pylib

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        args_oap: \$(args_oap --version 2>&1)
        diamond: \$(diamond --version 2>&1 | sed 's/diamond version //')
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.id}"
    def out    = "${prefix}_metal_biocide_args_oap"
    """
    mkdir ${out}
    printf 'sample\\tnRead\\tn16S\\tnCell\\n${prefix}_tmp_reads\\t2000\\t2.0\\t1.0\\n' > ${out}/metadata.txt
    touch ${out}/extracted.fa
    echo no_hit > ${out}/stage_two_status.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        args_oap: 4.0.0
        diamond: 2.1.13
    END_VERSIONS
    """
}
