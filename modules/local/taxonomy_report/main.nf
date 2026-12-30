process TAXONOMY_REPORT {
    tag "$profiler-$db_name"
    label 'process_low'
    
    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"
    
    input:
    // one item per profiler of --taxonomic_profiler: the process is called
    // once and runs one task per profiler (roadmap Phase 34c)
    tuple val(profiler), val(db_name), path(reports)
    // staged under a distinct name: the script's output is Reads_report.csv,
    // and writing through a same-named input symlink would corrupt the
    // upstream READS_REPORT work directory
    path(reads_report, stageAs: 'input_reads_report.csv')
    
    output:
    tuple val(profiler), path("Reads_report.csv"), emit: report
    path("{Kraken_plot,sourmash_tax_classified_reads,sylph_tax_classified_reads,motus_assigned_marker_inserts}.{pdf,svg,png,csv}"), emit: plots, optional: true
    path("versions.yml"), emit: versions
    
    when:
    task.ext.when == null || task.ext.when
    
    script:
    def args = task.ext.args ?: ''
    """
    # bin/ modules imported (resume guard): figure_style.py id_columns.py motus_tables.py summary_common.py
    export MPLCONFIGDIR="\$PWD/.mplconfig" XDG_CACHE_HOME="\$PWD/.cache"
    taxonomy_report.py \\
        --profiler ${profiler} \\
        --reports ${reports} \\
        --reads-report ${reads_report} \\
        --db-name ${db_name} \\
        --output-dir . \\
        ${args}
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
    END_VERSIONS
    """

    stub:
    """
    touch Reads_report.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
        pandas: 3.1.0
        matplotlib: 3.11.2
    END_VERSIONS
    """
}
