process RGI_LOAD {
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/rgi:6.0.8--pyh05cac1d_0' :
        'quay.io/biocontainers/rgi:6.0.8--pyh05cac1d_0' }"
    
    tag "card_${card_version}"
    label 'process_download'

    input:
        val(card_version)
        val(include_wildcard)

    output:
        path("card_db"), emit: card_db
        path("versions.yml"), emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
    // Extra options for every rgi load call from a -c config (withName ...
    // ext.args), as in every other tool module (review R2-14); none by default
    def args = task.ext.args ?: ''
        def kmer_size = params.rgi_kmer_size ?: 61
        """
        set +u
        if [ -f /usr/local/env-execute ]; then
            # env-execute resets PATH; keep the pipeline's bin/ on it
            pipeline_path="\$PATH"
            source /usr/local/env-execute
            export PATH="\$PATH:\$pipeline_path"
        fi
        set -u

        mkdir -p card_db
        cd card_db

        # Download CARD database
        echo "Downloading CARD database version: ${card_version}"
        if [ "${card_version}" = "latest" ]; then
            wget --tries=5 --waitretry=10 --no-verbose -O data.tar.bz2 https://card.mcmaster.ca/latest/data
        else
            wget --tries=5 --waitretry=10 --no-verbose -O data.tar.bz2 https://card.mcmaster.ca/download/0/broadstreet-v${card_version}.tar.bz2
        fi
        
        tar -xjf data.tar.bz2
        rm data.tar.bz2

        # Clean any previous RGI data
        rgi clean --local

        # Load CARD JSON
        rgi load ${args} --card_json card.json --local

        # Create annotated reference sequences
        rgi card_annotation -i card.json > card_annotation.log 2>&1 \\
            || { status=\$?; cat card_annotation.log >&2; exit \$status; }

        # Get the actual filename created (compgen -G: no match prints nothing,
        # where 'ls | head -1' ended the task under pipefail before this check;
        # roadmap Phase 21, RV8)
        CARD_FASTA=\$(compgen -G 'card_database_v*.fasta' | head -1 || true)
        
        if [ -z "\$CARD_FASTA" ]; then
            echo "ERROR: CARD annotation file not created; rgi card_annotation's log:" >&2
            cat card_annotation.log >&2
            exit 1
        fi

        # Load annotated sequences
        rgi load ${args} -i card.json \\
            --card_annotation \$CARD_FASTA \\
            --local

        # Download and prepare WildCARD if requested
        if [ "${include_wildcard}" = "true" ]; then
            echo "Downloading WildCARD variants..."
            wget --tries=5 --waitretry=10 --no-verbose -O wildcard_data.tar.bz2 https://card.mcmaster.ca/latest/variants
            
            mkdir -p wildcard
            tar -xjf wildcard_data.tar.bz2 -C wildcard
            rm wildcard_data.tar.bz2
            
            # Decompress all files; a damaged one stops the task (it was
            # skipped, and the index built without it)
            for gz in wildcard/*.gz; do
                if [ -e "\$gz" ]; then gunzip "\$gz"; fi
            done
            
            # Get CARD version from JSON
            # card.json keeps its version under "_version" (one-line JSON)
            CARD_VERSION=\$(python3 -c "import json; print(json.load(open('card.json'))['_version'])")
            
            # Run wildcard annotation
            echo "Processing WildCARD annotations (this may take 30-60 minutes)..."
            rgi wildcard_annotation \\
                -i wildcard \\
                --card_json card.json \\
                -v \$CARD_VERSION \\
                > wildcard_annotation.log 2>&1 \\
                || { status=\$?; cat wildcard_annotation.log >&2; exit \$status; }
            
            # Get wildcard FASTA filename
            WILDCARD_FASTA=\$(compgen -G 'wildcard_database_v*.fasta' | head -1 || true)
            
            if [ -z "\$WILDCARD_FASTA" ]; then
                echo "ERROR: WildCARD annotation file not created; rgi wildcard_annotation's log:" >&2
                cat wildcard_annotation.log >&2
                exit 1
            fi
            
            # Load WildCARD data
            rgi load ${args} \\
                --card_json card.json \\
                --wildcard_annotation \$WILDCARD_FASTA \\
                --wildcard_index wildcard/index-for-model-sequences.txt \\
                --card_annotation \$CARD_FASTA \\
                --local

            # Load the k-mer database shipped with WildCARD: RGI_KMER (rgi
            # kmer_query, pathogen of origin) reads it from localDB/
            rgi_load_kmers.sh card.json wildcard ${kmer_size}
        fi

        # Verify database is loaded
        rgi database --version --local > database_version.txt

        # Create versions file
        cat <<-END_VERSIONS > ../versions.yml
        "${task.process}":
            rgi: \$(rgi main --version 2>/dev/null || echo "unknown")
            card: \$(python3 -c "import json; print(json.load(open('card.json')).get('_version', 'unknown'))" 2>/dev/null || echo "unknown")
        END_VERSIONS

        cd ..
        """

    stub:
        """
        mkdir -p card_db
        touch card_db/card.json
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            rgi: 6.0.8
            card: stub
        END_VERSIONS
        """
}
