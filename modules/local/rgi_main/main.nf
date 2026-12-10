process RGI_MAIN {
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/rgi:6.0.8--pyh05cac1d_0' :
        'quay.io/biocontainers/rgi:6.0.8--pyh05cac1d_0' }"

    tag "${meta.id}"
    label 'process_medium'

    input:
        tuple val(meta), path(proteins)
        path(card_db)

    output:
        tuple val(meta), path("${prefix}.txt"), emit: txt
        path("versions.yml"), emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args = task.ext.args ?: ''
        prefix = task.ext.prefix ?: "${meta.id}.rgi_main"

        """
        set +u
        if [ -f /usr/local/env-execute ]; then
            # env-execute resets PATH; keep the pipeline's bin/ on it
            pipeline_path="\$PATH"
            source /usr/local/env-execute
            export PATH="\$PATH:\$pipeline_path"
        fi
        set -u

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            rgi: \$(rgi main --version 2>/dev/null || echo "unknown")
        END_VERSIONS

        # Pyrodigal's proteins are gzipped and end in '*', which rgi main
        # rejects in protein mode. gzip -cdf also passes plain FASTA through
        gzip -cdf ${proteins} | sed '/^>/! s/\\*\$//' > rgi_main_input.faa

        # An assembly whose contigs give Pyrodigal no gene (design doc Q24):
        # the table a run without hits writes, RGI 6.0.8's header row alone
        if ! grep -q '^>' rgi_main_input.faa; then
            echo "WARNING: ${meta.id} has no predicted protein: rgi main skipped, header-only table written" >&2
            printf 'ORF_ID\\tContig\\tStart\\tStop\\tOrientation\\tCut_Off\\tPass_Bitscore\\tBest_Hit_Bitscore\\tBest_Hit_ARO\\tBest_Identities\\tARO\\tModel_type\\tSNPs_in_Best_Hit_ARO\\tOther_SNPs\\tDrug Class\\tResistance Mechanism\\tAMR Gene Family\\tPredicted_DNA\\tPredicted_Protein\\tCARD_Protein_Sequence\\tPercentage Length of Reference Sequence\\tID\\tModel_ID\\tNudged\\tNote\\tHit_Start\\tHit_End\\tAntibiotic\\tAST_Source\\n' > ${prefix}.txt
            rm rgi_main_input.faa
            exit 0
        fi

        # RGI --local looks for localDB/ in the current directory: real
        # directories and one symlink per file, as RGI_BWT does, so the
        # BLAST / DIAMOND database rgi main builds lands in this task's
        # localDB/, not in the shared database
        if [ ! -d ${card_db}/localDB ]; then
            echo "ERROR: ${card_db} does not contain a localDB directory (expected an 'rgi load --local' database)" >&2
            exit 1
        fi
        cp -rsL "\$(readlink -f ${card_db}/localDB)" localDB
        # A database that already holds rgi main's protein FASTA or its
        # index (one rgi main was run on): drop those links, so this task
        # builds its own and never rewrites a file of the shared database
        find localDB -maxdepth 1 -type l \\( -name 'proteindb.fsa' -o -name 'protein.db.*' -o -name 'rnadb.fsa' \\) -delete

        # Protein mode on the shared Pyrodigal genes (roadmap Phase 34a: the
        # same genes as contig mode, at a fraction of its cost). Perfect and
        # Strict hits only: no --include_loose, no --include_nudge. --clean
        # removes the temporary files; the JSON is not kept
        # matplotlib (imported by rgi) wants a writable config directory
        export MPLCONFIGDIR="\$PWD/mplconfig"
        # rgi main rejects a thread count above the cores it sees (a task
        # given more CPUs than the node has, as a small CI runner does)
        threads=${task.cpus}
        cores=\$(nproc 2>/dev/null || echo ${task.cpus})
        if [ "\$cores" -ge 1 ] && [ "\$cores" -lt "\$threads" ]; then
            threads=\$cores
        fi
        rgi main \\
            -i rgi_main_input.faa \\
            -o ${prefix} \\
            -t protein \\
            -n \$threads \\
            --local --clean \\
            ${args} \\
            > ${prefix}.log 2>&1 || {
                rc=\$?
                echo "ERROR: rgi main exited with status \$rc; the end of its log:" >&2
                tail -n 50 ${prefix}.log >&2
                exit \$rc
            }

        if [ ! -s ${prefix}.txt ]; then
            echo "ERROR: rgi main wrote no ${prefix}.txt; the end of its log:" >&2
            tail -n 50 ${prefix}.log >&2
            exit 1
        fi
        # rgi main ignores the aligner's exit status and only logs the
        # exception of a model worker that could not read its output (a
        # killed or truncated BLAST): it then exits 0 with a table that
        # lacks those hits. A clean run logs no such line
        if grep -q -E 'Filter\\.py::worker.*Exception|Traceback \\(most recent call last\\)' ${prefix}.log; then
            echo "ERROR: rgi main logged an exception while reading the alignments; its table may lack hits. The end of its log:" >&2
            tail -n 50 ${prefix}.log >&2
            exit 1
        fi
        rm -rf ${prefix}.json rgi_main_input.faa mplconfig
        """

    stub:
        prefix = task.ext.prefix ?: "${meta.id}.rgi_main"
        """
        printf 'ORF_ID\\tContig\\tStart\\tStop\\tOrientation\\tCut_Off\\tPass_Bitscore\\tBest_Hit_Bitscore\\tBest_Hit_ARO\\tBest_Identities\\tARO\\tModel_type\\tSNPs_in_Best_Hit_ARO\\tOther_SNPs\\tDrug Class\\tResistance Mechanism\\tAMR Gene Family\\tPredicted_DNA\\tPredicted_Protein\\tCARD_Protein_Sequence\\tPercentage Length of Reference Sequence\\tID\\tModel_ID\\tNudged\\tNote\\tHit_Start\\tHit_End\\tAntibiotic\\tAST_Source\\n' > ${prefix}.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            rgi: 6.0.8
        END_VERSIONS
        """
}
