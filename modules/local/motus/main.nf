process MOTUS_PROFILE {
    tag "${meta.id}"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/motus:4.1.0--pyhdfd78af_0' :
        'quay.io/biocontainers/motus:4.1.0--pyhdfd78af_0' }"

    label 'process_medium'

    input:
        tuple val(meta), path(reads)
        path(db)
        val(db_name)

    output:
        tuple val(meta), path("*_motus_${db_name}.motus")     , emit: counts
        tuple val(meta), path("*_motus_${db_name}.motus.relab"), emit: relab
        tuple val(meta), path("*_motus_${db_name}.motus.mgc")  , emit: mgc
        path("*_motus_${db_name}.motus.log")                   , emit: log
        path "versions.yml"                                    , emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args = task.ext.args ?: ''
        def prefix = "${meta.id}"
        def out = "${prefix}_motus_${db_name}.motus"
        // Paired reads only: -s (a singleton file) was not measured (roadmap
        // Phase 34a), so a staged singleton is not passed, as for kraken2 and
        // sylph
        """
        # -db is the parent of db_mOTU/, read only: mOTUs writes nothing into it
        # or into its own install directory. A failing run must not stop the
        # script before its log is read (set -e)
        # mOTUs' own pair check stays on (no --skip-pair-check): it pairs mates
        # by read name, so with names that differ by more than /1 and /2 or the
        # Illumina comment (the ".1" / ".2" suffixes of some SRA exports) it
        # would count each mate as an insert of its own (1,644 inserts against
        # 998 for the fixture reads) instead of stopping
        status=0
        motus profile \\
            -f ${reads[0]} \\
            -r ${reads[1]} \\
            -n ${prefix} \\
            -db ${db} \\
            -t ${task.cpus} \\
            ${args} \\
            -o ${out} > ${out}.log 2>&1 || status=\$?

        if [ "\${status}" -ne 0 ]; then
            # A sample with no read on a marker gene: mOTUs stops with exit 1
            # and writes no table ("... has no valid alignments. Quitting").
            # That is a result, not a failure: header-only tables, as mOTUs
            # itself writes when reads align but no mOTU is called
            if grep -q 'has no valid alignments' ${out}.log; then
                printf '# no read aligned to the mOTUs marker genes: motus profile wrote no table\\n' | tee ${out} ${out}.relab ${out}.mgc > /dev/null
                printf 'mOTU\\tTaxonomy\\t%s\\n' "${prefix}" | tee -a ${out} ${out}.relab > /dev/null
                printf 'MGC\\tINSERT_RAW\\tINSERT_NORM\\tINSERT_SCALED\\tBASE_RAW\\tBASE_NORM\\n' >> ${out}.mgc
            else
                cat ${out}.log >&2
                if grep -q 'Read headers do not match' ${out}.log; then
                    echo "ERROR: mOTUs pairs the mates by read name, and the names of ${reads[0]} and ${reads[1]} differ by more than a /1 and /2 ending or the Illumina comment (for example <read>.1 and <read>.2). Give both mates of a pair the same name, or leave motus out of --taxonomic_profiler" >&2
                fi
                exit "\${status}"
            fi
        fi

        # The alignment and the per-insert table are not kept (44-77 MB and
        # 0.3-1.4 MB per sample when measured): the counts, relative abundance
        # and marker gene cluster tables are the results
        rm -f ${out}.bam ${out}.inserts.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            motus: \$(motus --version 2>&1 | sed -n 's/^ *Version: *//p' | head -n 1)
            bwa: \$(bwa 2>&1 | sed -n 's/^Version: *//p' | head -n 1)
            motus_db: \$(sed -n 's/^database_version: *//p' ${db}/db_mOTU/mOTUsv*.db | head -n 1)
        END_VERSIONS
        """

    stub:
        def prefix = "${meta.id}"
        def out = "${prefix}_motus_${db_name}.motus"
        """
        printf '#tool_version=4.1.0\\tdatabase_version=stub\\tmin_alignment_length=75\\tmin_mgcs=3\\tcount_mode=INSERT_SCALED\\tvalue_type=counts\\n' | tee ${out} ${out}.relab > /dev/null
        printf 'mOTU\\tTaxonomy\\t%s\\n' "${prefix}" | tee -a ${out} ${out}.relab > /dev/null
        printf '#tool_version=4.1.0\\tdatabase_version=stub\\tmin_alignment_length=75\\n' > ${out}.mgc
        printf 'MGC\\tINSERT_RAW\\tINSERT_NORM\\tINSERT_SCALED\\tBASE_RAW\\tBASE_NORM\\n' >> ${out}.mgc
        touch ${out}.log

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            motus: 4.1.0
            bwa: 0.7.19-r1273
            motus_db: stub
        END_VERSIONS
        """
}
