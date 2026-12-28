process ARG_FASTA_FORMATTER {
    tag "${meta.id}"
    label 'process_single'

    // The report processes' image (biopython is in it for this module); the
    // helper, extract_sequences.py, is in bin/
    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
        tuple val(meta), path(proteins), path(deeparg)

    output:
        path("*_ARGs.faa"), emit: arg_reports
        path "versions.yml", emit: versions

    script:

    """
    # The per-bin files are read where they are staged (nothing is copied or
    # deleted); a bin without a hit writes no file
    shopt -s nullglob
    tables=(${deeparg}/*_deep_arg.out.mapping.ARG)
    if [ \${#tables[@]} -eq 0 ]; then
        echo "ERROR: no *_deep_arg.out.mapping.ARG file in ${deeparg}" >&2
        exit 1
    fi
    for table in "\${tables[@]}"; do
        bin_id=\$(basename "\$table" _deep_arg.out.mapping.ARG)
        extract_sequences.py "${proteins}/\${bin_id}_proteins.faa" "\$table"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
        biopython: \$(python3 -c "import Bio; print(Bio.__version__)")
    END_VERSIONS
    """

    stub:
    // Per-sample name: a fixed name collides when CLUSTERING collects the
    // outputs of every sample into one task
    """
    touch ${meta.id}_stub_ARGs.faa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
        biopython: 1.88
    END_VERSIONS
    """
}
