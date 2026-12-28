process QFILTER {

    tag "${meta.id}"
    label 'process_single'

    // ubuntu 24.04, for every engine. By digest alone: apptainer refuses a tag with a digest
    container 'docker.io/library/ubuntu@sha256:68ee22004a9109b44973313b02ff7b1de250f1de0f5ecb628d73f579aaff33ac'

    input:
        tuple val(meta), path(reads), path(json)

    // Output channels for this process

    output:
        tuple val(meta), path(reads), path("after_reads_fr.txt"), emit: qfilter
	path("*_fastp_report.tsv"), emit: reads_report
        path "versions.yml", emit: versions

    script:
        def prefix = "${meta.id}"
        // The paired run's report, then the singleton run's when the sample has
        // singletons (qc.nf). Taken by position: a pattern on the names also
        // matches a sample id that holds "Singleton" (roadmap Phase 41a, RX3)
        def jsons = json instanceof List ? json : [json]
        def singleton_json = jsons.size() > 1 ? jsons[1] : ''

        """
        json_file="${jsons[0]}"

        cat \$json_file | grep -zoP '.+_filtering.+\\n.+'| sed 's/"//g' | awk '{print \$1}' | grep -Pa 'total_reads:[0-9].+' | sed -e 's/,//g' -e '1s/total/before/' -e '2s/total/after/g'| tr '\\0' '\\n' | grep -Poa "after_reads.+" | cut -d':' -f2 | tr -d '\\n' > after_reads_fr.txt
        cat \$json_file | grep -zoP '.+_filtering.+\\n.+'| sed 's/"//g' | awk '{print \$1}' | grep -Pa 'total_reads:[0-9].+' | sed -e 's/,//g' -e '1s/total/before/' -e '2s/total/after/g'| tr '\\0' '\\n' | grep -Poa "before.+" | cut -d':' -f2 | tr -d '\\n' > before_reads_fr.txt
        after_reads_fr=\$(cat after_reads_fr.txt)
        before_reads_fr=\$(cat before_reads_fr.txt)

        # Empty for a sample without singletons
        singleton_json="${singleton_json}"

        if [[ -n "\$singleton_json" && -s "\$singleton_json" ]]; then
            cat \$singleton_json | grep -zoP '.+_filtering.+\\n.+'| sed 's/"//g' | awk '{print \$1}' | grep -Pa 'total_reads:[0-9].+' | sed -e 's/,//g' -e '1s/total/before/' -e '2s/total/after/g'| tr '\\0' '\\n' | grep -Poa "after_reads.+" | cut -d':' -f2 | tr -d '\\n' > after_reads_Singleton
            cat \$singleton_json | grep -zoP '.+_filtering.+\\n.+'| sed 's/"//g' | awk '{print \$1}' | grep -Pa 'total_reads:[0-9].+' | sed -e 's/,//g' -e '1s/total/before/' -e '2s/total/after/g'| tr '\\0' '\\n' | grep -Poa "before_reads.+" | cut -d':' -f2 | tr -d '\\n' > before_reads_Singleton
            after_reads_singleton=\$(cat after_reads_Singleton)
            before_reads_singleton=\$(cat before_reads_Singleton)
            
            echo -e "Id\\tRaw reads\\tFastp\\tRaw singletons\\tFastp singletons" > ${prefix}_fastp_report.tsv
            echo -e "${prefix}\\t\${before_reads_fr}\\t\${after_reads_fr}\\t\${before_reads_singleton}\\t\${after_reads_singleton}" >> ${prefix}_fastp_report.tsv 
        else
            echo -e "Id\\tRaw reads\\tFastp" > ${prefix}_fastp_report.tsv
            echo -e "${prefix}\\t\${before_reads_fr}\\t\${after_reads_fr}" >> ${prefix}_fastp_report.tsv
        fi

        # Shell-only module: record the interpreter version
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bash: \$(bash --version | head -n 1 | awk '{print \$4}')
        END_VERSIONS
        """

    stub:
        def prefix = "${meta.id}"

        """
        # Must hold an integer: the QC subworkflow reads this file as a number
        echo 1000 > after_reads_fr.txt
        echo -e "Id\\tRaw reads\\tFastp" > ${prefix}_fastp_report.tsv
        echo -e "${prefix}\\t1000\\t1000" >> ${prefix}_fastp_report.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bash: 5.2.21(1)-release
        END_VERSIONS
        """
}
