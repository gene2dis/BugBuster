// The FORMAT_* / DOWNLOAD_* processes that use the shared wget image pin its
// docker URI for every engine: the image's oras:// singularity variant has
// no tar or gzip, which the reformat scripts need (design doc Q20);
// singularity/apptainer convert the docker image at pull time.

process FORMAT_KRAKEN_DB {
    tag "format_kraken_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    // gtdb_220 is a 415 GB download: 4 hours are not enough
    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("k2_ref_db"), emit: kraken_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${params.kraken_ref_db[params.kraken2_db]["fmtscript"]} $db
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        mkdir k2_ref_db
        touch k2_ref_db/hash.k2d k2_ref_db/opts.k2d k2_ref_db/taxo.k2d
        """
}

process FORMAT_SYLPH_DB {
    tag "format_sylph_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download_extensive'

    input:
        val(db)

    output:
        // Fixed name (the URL's file name, as the script saves it): storeDir
        // checks only that declared outputs exist (CONTRIBUTING, Databases)
        path("sylph_db/${db.tokenize('/')[-1]}"), emit: db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions_sylph_db.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions_sylph_db.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
        END_VERSIONS

        ${params.sylph_ref_db[params.sylph_db]["fmtscript"]} db $db '${params.sylph_ref_db[params.sylph_db]["bytes"] ?: ''}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions_sylph_db.yml
        "${task.process}":
            wget: 1.21.4
        END_VERSIONS

        mkdir sylph_db
        touch sylph_db/${db.tokenize('/')[-1]}
        """
}

process FORMAT_SYLPH_TAXONOMY {
    tag "format_sylph_taxonomy"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download'

    input:
        val(taxonomy)

    output:
        path("sylph_db/${taxonomy.tokenize('/')[-1]}"), emit: taxonomy
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions_sylph_taxonomy.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions_sylph_taxonomy.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            gzip: \$(db_tool_version.sh gzip)
        END_VERSIONS

        ${params.sylph_ref_db[params.sylph_db]["fmtscript"]} taxonomy $taxonomy
        """

    stub:
        """
        cat <<-END_VERSIONS > versions_sylph_taxonomy.yml
        "${task.process}":
            wget: 1.21.4
            gzip: 1.12
        END_VERSIONS

        mkdir sylph_db
        printf 'GCF_000000001.1\\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G species\\n' | gzip > sylph_db/${taxonomy.tokenize('/')[-1]}
        """
}

process FORMAT_MOTUS_DB {
    tag "format_motus_db"
    // the shared wget image (GNU wget, tar, gzip, md5sum); its docker URI for
    // every engine, as its siblings: the sif variant has no gzip / tar
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download_extensive'

    input:
        val(key)

    output:
        // -db of motus profile: the parent of db_mOTU/
        path("motus_db"), emit: motus_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.motus_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${entry["fmtscript"]} \\
            '${entry["url"]}' \\
            '${entry["bytes"]}' \\
            '${entry["md5"]}' \\
            '${entry["version"]}'
        """

    stub:
        def entry = params.motus_ref_db[key]
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        mkdir -p motus_db/db_mOTU
        echo 'database_version: ${entry["version"]}' > motus_db/db_mOTU/mOTUsv${entry["version"]}.db
        touch motus_db/db_mOTU/db_mOTU.downloaded
        """
}

process FORMAT_METABULI_DB {
    tag "format_metabuli_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    // refseq_standard: an 80 GB download that unpacks to 110 GB
    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("metabuli_db"), emit: metabuli_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${params.metabuli_ref_db[params.metabuli_db]["fmtscript"]} $db
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        mkdir -p metabuli_db/ncbi-taxdump
        touch metabuli_db/db.parameters metabuli_db/diffIdx metabuli_db/info metabuli_db/taxonomyDB \
            metabuli_db/ncbi-taxdump/nodes.dmp metabuli_db/ncbi-taxdump/names.dmp
        """
}

process FORMAT_GENOMAD_DB {
    tag "format_genomad_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download'

    input:
        val(key)

    output:
        path("genomad_db"), emit: genomad_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.genomad_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${entry["fmtscript"]} \
            '${entry["url"]}' \
            '${entry["md5"]}' \
            '${entry["version"]}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        mkdir genomad_db
        touch genomad_db/genomad_db genomad_db/genomad_db.dbtype genomad_db/genomad_marker_metadata.tsv
        echo 1.9 > genomad_db/version.txt
        """
}

process FORMAT_CHECKV_DB {
    tag "format_checkv_db"
    // the CheckV image: wget for the download, DIAMOND for the index CheckV
    // searches (built as checkv download_database builds it)
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/checkv:1.1.1--pyh106432d_1' :
        'quay.io/biocontainers/checkv:1.1.1--pyh106432d_1' }"

    label 'process_download'

    input:
        val(key)

    output:
        path("checkv_db"), emit: checkv_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.checkv_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
            diamond: \$(db_tool_version.sh diamond)
        END_VERSIONS

        ${entry["fmtscript"]} \\
            '${entry["url"]}' \\
            '${entry["bytes"]}' \\
            '${entry["version"]}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: busybox 1.36.1
            diamond: 2.1.8
        END_VERSIONS

        mkdir -p checkv_db/genome_db checkv_db/hmm_db/checkv_hmms
        touch checkv_db/genome_db/checkv_reps.dmnd checkv_db/genome_db/checkv_reps.tsv checkv_db/genome_db/checkv_error.tsv checkv_db/hmm_db/checkv_hmms.tsv
        echo '## Verion 1.5 (stub)' > checkv_db/README.txt
        """
}

process FORMAT_AMRFINDERPLUS_DB {
    tag "format_amrfinderplus_db"
    // the AMRFinderPlus 4.2.7 image the nf-core amrfinderplus/run module pins:
    // wget for the download, amrfinder_index for indexes that match the binary
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/00/00cad0bb4c7cb85b0906f357e5197bcabb32569f9b48ff049f081b5bafd04aca/data' :
        'community.wave.seqera.io/library/ncbi-amrfinderplus:4.2.7--01f7d2a8fad0d3aa' }"

    label 'process_download'

    input:
        val(key)

    output:
        path("amrfinderplus_db"), emit: amrfinderplus_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.amrfinderplus_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            amrfinder: \$(db_tool_version.sh amrfinder)
        END_VERSIONS

        ${entry["fmtscript"]} \\
            '${entry["url"]}' \\
            '${entry["version"]}' \\
            '${entry["bytes"] ?: ''}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.25.0
            amrfinder: 4.2.7
        END_VERSIONS

        mkdir amrfinderplus_db
        touch amrfinderplus_db/AMRProt.fa amrfinderplus_db/AMR.LIB amrfinderplus_db/AMR_CDS.fa
        echo '${key}' > amrfinderplus_db/version.txt
        """
}

process FORMAT_PANRES_DB {
    tag "format_panres_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download'

    input:
        val(key)

    output:
        path("panres_db"), emit: panres_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused (roadmap Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.panres_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
        END_VERSIONS

        ${entry["fmtscript"]} \\
            '${entry["url"]}' \\
            '${entry["files"]}' \\
            '${entry["version"]}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
        END_VERSIONS

        mkdir panres_db
        touch panres_db/panres_proteins.faa panres_db/panres_genes.fa panres_db/PanGenes.tsv panres_db/PanProteins.tsv
        echo '# PanRes – version ${params.panres_ref_db[key]["version"]}' > panres_db/version.txt
        """
}

process DOWNLOAD_DEEPARG_DB {

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/deeparg:1.0.4--pyhdfd78af_0' :
        'quay.io/biocontainers/deeparg:1.0.4--pyhdfd78af_0' }"

    tag "download_deeparg_db"
    label 'process_download'

    output:
        path("deeparg_db"), emit: deeparg_db
        path "versions.yml", emit: versions

    script:
        """
        # Theano (imported by every deeparg command) creates its compile cache
        # under \$HOME/.theano: '/' in a docker task without HOME (not
        # writable). Keep it in the task directory (design doc Q21)
        export THEANO_FLAGS="base_compiledir=\$PWD/theano_compiledir"

        deeparg \\
            download_data \\
            -o ./deeparg_db

        # The DeepARG data download is unversioned server-side; record the tool
        # version and the download date as the only available provenance.
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            deeparg: \$(pip show deeparg 2>/dev/null | sed -n 's/Version: //p' || echo 1.0.4)
            deeparg_db: unversioned, downloaded \$(date -u +%Y-%m-%d)
        END_VERSIONS
        """

    stub:
        """
        mkdir deeparg_db

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            deeparg: 1.0.4
            deeparg_db: stub
        END_VERSIONS
        """
}

process FORMAT_CHECKM2_DB {
    tag "format_checkm2_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download'

    input:
        val(db)

    output:
        path("${params.checkm2_ref_db[params.checkm2_db]["file"]}"), emit: checkm2_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${params.checkm2_ref_db[params.checkm2_db]["fmtscript"]} $db
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        touch ${params.checkm2_ref_db[params.checkm2_db]["file"]}
        """
}

process FORMAT_GUNC_DB {
    tag "format_gunc_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    // gtdb_214 is a 37.9 GB download, then a single-threaded gunzip and two md5 passes
    label 'process_download_extensive'

    input:
        val(key)

    output:
        path("${params.gunc_ref_db[key]["file"]}"), emit: gunc_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.gunc_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            gzip: \$(db_tool_version.sh gzip)
        END_VERSIONS

        ${entry["fmtscript"]} \
            '${entry["url"]}' \
            '${entry["gz_md5"]}' \
            '${entry["file"]}' \
            '${entry["md5"]}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            gzip: 1.12
        END_VERSIONS

        touch ${params.gunc_ref_db[key]["file"]}
        """
}

process DOWNLOAD_GTDBTK_DB {
    tag "download_gtdbtk_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    // 61 GB to download, and as much again to unpack
    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("gtdbtk_db"), emit: gtdbtk_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${params.gtdbtk_ref_db[params.gtdbtk_db]["fmtscript"]} $db
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        mkdir gtdbtk_db
        touch gtdbtk_db/metadata.txt
        """
}

process FORMAT_EGGNOG_DB {
    tag "format_eggnog_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("eggnog_db"), emit: eggnog_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
        END_VERSIONS

        ${params.eggnog_ref_db[params.eggnog_db]["fmtscript"]} $db '${params.eggnog_ref_db[params.eggnog_db]["bytes"] ?: ''}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
        END_VERSIONS

        mkdir eggnog_db
        touch eggnog_db/eggnog.db eggnog_db/eggnog.db.fieldpresence.bin \\
            eggnog_db/eggnog.db.taxids.bin eggnog_db/eggnog.taxa.db \\
            eggnog_db/eggnog.taxa.db.traverse.pkl eggnog_db/eggnog_proteins.dmnd \\
            eggnog_db/go-basic.obo
        """
}

process FORMAT_DBCAN_DB {
    tag "format_dbcan_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("dbcan_db"), emit: dbcan_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
        END_VERSIONS

        ${params.dbcan_ref_db[params.dbcan_db]["fmtscript"]} $db '${params.dbcan_ref_db[params.dbcan_db]["bytes"] ?: ''}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
        END_VERSIONS

        mkdir dbcan_db
        touch dbcan_db/CAZy.dmnd dbcan_db/dbCAN.hmm dbcan_db/dbCAN-sub.hmm \\
            dbcan_db/fam-substrate-mapping.tsv dbcan_db/DB_VERSION
        """
}

process FORMAT_BAKTA_DB {
    tag "format_bakta_db"
    // Runs in the same Bakta 1.12.2 biocontainers build the NFCORE_BAKTA_BAKTA module
    // uses (quay image; under singularity/apptainer its depot sif, while
    // NFCORE_BAKTA_BAKTA's override keeps the quay URI for every engine), not the
    // shared wget image: provisioning must run amrfinder_update —
    // the official DB tarball bundles an AMRFinderPlus DB too old for the
    // container's AMRFinderPlus binary (T7 acceptance finding, 2026-10-06) —
    // and using the same build guarantees the refreshed DB matches the
    // binary that will consume it. wget/tar/xz verified present in the image
    // (busybox tar; -xJf --strip-components extraction verified live).
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bakta:1.12.2--pyhdfd78af_0' :
        'quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0' }"

    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("bakta_db"), emit: bakta_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
            xz: \$(db_tool_version.sh xz)
            amrfinder: \$(db_tool_version.sh amrfinder)
        END_VERSIONS

        ${params.bakta_ref_db[params.bakta_db]["fmtscript"]} $db
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.25.0
            tar: busybox 1.36.1
            xz: busybox 1.36.1
            amrfinder: 4.2.7
        END_VERSIONS

        mkdir -p bakta_db/amrfinderplus-db
        touch bakta_db/version.json bakta_db/DB_VERSION
        """
}

process FORMAT_COG_DB {
    tag "format_cog_db"
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download'

    input:
        val(db)

    output:
        path("${db.tokenize('/')[-1]}"), emit: cog_def
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
        END_VERSIONS

        ${params.cog_ref_db[params.cog_db]["fmtscript"]} $db
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
        END_VERSIONS

        touch ${db.tokenize('/')[-1]}
        """
}

process FORMAT_WOLTKA_DB {
    tag "format_woltka_db"
    // Runs in the pinned woltka container the WOLTKA_CLASSIFY module uses
    // (not the shared wget image): the md5 files published with WoLr2 cover
    // the UNCOMPRESSED content, so verification needs xz, which the wget
    // image lacks (T7 finding). wget here is busybox (no --tries), hence the
    // retry loop inside bin/woltka_db_reformat.sh
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/woltka:0.1.7--pyhdfd78af_0' :
        'quay.io/biocontainers/woltka:0.1.7--pyhdfd78af_0' }"

    label 'process_download_extensive'

    input:
        val(db)

    output:
        path("woltka_db"), emit: woltka_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            xz: \$(db_tool_version.sh xz)
        END_VERSIONS

        ${params.woltka_ref_db[params.woltka_db]["fmtscript"]} $db '${params.woltka_ref_db[params.woltka_db]["bytes"] ?: ''}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: busybox 1.36.1
            xz: 5.2.6
        END_VERSIONS

        mkdir -p woltka_db/databases/bowtie2 woltka_db/proteins \
            woltka_db/function/kegg woltka_db/function/metacyc woltka_db/function/pfam
        touch woltka_db/databases/bowtie2/WoLr2.rev.1.bt2l woltka_db/proteins/coords.txt.xz \
            woltka_db/DB_VERSION
        """
}

process FORMAT_HUMANN_DB {
    tag "format_humann_db"
    // Shared wget image: wget, GNU tar (gzip auto-detected) and md5sum are all
    // the script needs (verified 2026-10-08; the MetaPhlAn tars are plain .tar
    // and only their .pkl / .bt2l members are used, so no bzip2 is required).
    // Downloads ~71 GB with the full ChocoPhlAn (design doc Q2, T8c).
    container 'community.wave.seqera.io/library/wget:1.21.4--c8b4f4320c34b13d'

    label 'process_download_extensive'

    input:
        val(key)

    output:
        path("humann_db"), emit: humann_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.humann_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
        END_VERSIONS

        ${entry["fmtscript"]} \
            '${key}' \
            '${entry["chocophlan_url"]}' \
            '${entry["uniref_url"]}' \
            '${entry["utility_url"]}' \
            '${entry["metaphlan_index"]}' \
            '${entry["metaphlan_url"]}' \
            '${entry["metaphlan_md5_url"]}' \
            '${entry["metaphlan_bt2_url"]}' \
            '${entry["metaphlan_bt2_md5_url"]}' \
            '${entry["dbversion"]}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            tar: 1.35
        END_VERSIONS

        mkdir -p humann_db/chocophlan humann_db/uniref humann_db/utility_mapping humann_db/metaphlan
        touch humann_db/DB_VERSION
        """
}

process FORMAT_SUPERFOCUS_DB {
    tag "format_superfocus_db"
    // Runs in the pinned SUPER-FOCUS image the SUPERFOCUS module uses: it
    // carries GNU wget and unzip (the shared wget image has no unzip), and
    // the archives are prebuilt for the aligners in that same image (design
    // doc Q17). Downloads only the --superfocus_aligner archive.
    // Docker image for every engine: the image's oras:// singularity variant
    // has no gzip (design doc Q20); singularity/apptainer convert the docker
    // image at pull time
    container 'community.wave.seqera.io/library/super-focus_diamond_mmseqs2_unzip_wget:72a2f2b49608ab17'

    label 'process_download'

    input:
        val(aligner)

    output:
        path("superfocus_db"), emit: superfocus_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.superfocus_ref_db[params.superfocus_db]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            unzip: \$(db_tool_version.sh unzip)
        END_VERSIONS

        ${entry["fmtscript"]} \
            ${aligner} \
            '${entry[aligner]["url"]}' \
            '${entry[aligner]["md5"]}' \
            '${entry["pks_url"]}' \
            '${entry["pks_md5"]}' \
            '${entry["dbversion"]}'
        """

    stub:
        def static_file = aligner == 'diamond' ? 'diamond/90_clusters.db.dmnd' : 'mmseqs2/90_clusters.db'
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.4
            unzip: 6.00
        END_VERSIONS

        mkdir -p superfocus_db/db/static/${aligner}
        touch superfocus_db/db/database_PKs.txt superfocus_db/db/static/${static_file} \
            superfocus_db/DB_VERSION
        """
}

process FORMAT_KMARVEL_DB {
    tag "format_kmarvel_db"
    // Runs in the pipeline-built K-MARVEL image the KMARVEL module uses: the
    // CARD data is a .tar.bz2 and the shared wget image has no bzip2 (the
    // K-MARVEL image carries GNU wget and bzip2 for this). ~4.6 MB download.
    // 1.0.0-0fd49c9 (containers/kmarvel); re-pin after a rebuild
    container 'ghcr.io/gene2dis/bugbuster-kmarvel@sha256:0fd49c9a1665d63541913f090ebc8cbaa75d4e60753addaf6ff34f5e2747b5a5'

    label 'process_download'

    input:
        val(key)

    output:
        path("kmarvel_db"), emit: kmarvel_db
        // Tool versions, stored with the database and re-emitted when the store
        // is reused; optional, so a store built before it is reused too (roadmap
        // Phase 29, CL1)
        path("versions.yml"), emit: versions, optional: true

    script:
        def entry = params.kmarvel_ref_db[key]
        """
        # The versions first, so a version line can never fail a finished
        # download (bin/db_tool_version.sh prints 'unknown' instead)
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: \$(db_tool_version.sh wget)
            tar: \$(db_tool_version.sh tar)
            bzip2: \$(db_tool_version.sh bzip2)
            blast: \$(db_tool_version.sh makeblastdb)
        END_VERSIONS

        ${entry["fmtscript"]} \
            '${entry["url"]}' \
            '${entry["md5"]}' \
            '${entry["dbversion"]}'
        """

    stub:
        """
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            wget: 1.21.3
            tar: 1.34
            bzip2: 1.0.8
            blast: 2.17.0+
        END_VERSIONS

        mkdir kmarvel_db
        touch kmarvel_db/CARD_protein_all.fasta kmarvel_db/metadata.tsv kmarvel_db/snps.txt \
            kmarvel_db/DB_VERSION
        for ext in pdb phr pin pjs pot psq ptf pto; do touch kmarvel_db/CARD_protein_all.fasta.\$ext; done
        """
}

process SOURMASH_TAX_PREPARE {

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/sourmash:4.9.4--hdfd78af_0' :
        'quay.io/biocontainers/sourmash:4.9.4--hdfd78af_0' }"

    tag "sourmash_tax_prepare"
    label 'process_single'

    input:
        path(tax_file)

    output:
        path("taxonomy.sqldb"), emit: tax_db
        path "versions.yml", emit: versions

    script:
        """
        sourmash tax prepare -t ${tax_file} -o taxonomy.sqldb -F sql

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sourmash: \$(sourmash --version 2>&1 | sed 's/sourmash //')
        END_VERSIONS
        """

    stub:
        """
        touch taxonomy.sqldb

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sourmash: 4.9.4
        END_VERSIONS
        """
}
