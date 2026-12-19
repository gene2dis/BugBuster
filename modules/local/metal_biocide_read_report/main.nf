// METAL_BIOCIDE_READ_REPORT: the run's read-level metal / biocide tables
// (--metal_biocide_reads; roadmap Phase 36c, MR2), from every sample's
// METAL_BIOCIDE_READS folder and PANRES_METAL_BIOCIDE's labels
process METAL_BIOCIDE_READ_REPORT {
    tag "metal_biocide_read_report"
    label 'process_single'

    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
    path(args_oap_dirs)
    path(panres_labels)

    output:
    path("metal_biocide_read_*.tsv"), emit: reports
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    metal_biocide_read_report.py --labels ${panres_labels} ${args_oap_dirs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tpanres_id\\tgene\\tclass\\talso_drug\\tcompound\\thits\\tcopies\\tcopies_per_cell\\tcopies_per_16S\\n' > metal_biocide_read_genes.tsv
    printf 'sample\\tnRead\\tn16S\\tnCell\\thits\\tstatus\\n' > metal_biocide_read_cells.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
        pandas: 3.1.0
    END_VERSIONS
    """
}
