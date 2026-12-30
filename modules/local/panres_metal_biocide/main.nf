// PANRES_METAL_BIOCIDE: the metal / biocide resistance proteins of a PanRes
// directory (the stored registry download or --custom_panres_db) with their
// labels, the database of --metal_biocide_contigs (roadmap Phase 36b, MR1).
// Rebuilt in each run (seconds), so both paths go through the same script.
// Python standard library only, in the report image.
process PANRES_METAL_BIOCIDE {
    tag "${panres_db.name}"
    label 'process_single'

    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
    path panres_db

    output:
    tuple path("panres_metal_biocide.faa"), path("panres_metal_biocide_labels.tsv"), emit: subset
    path "versions.yml"                                                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    panres_metal_biocide.py ${panres_db} panres_metal_biocide

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf '>PAN1\\nMK\\n' > panres_metal_biocide.faa
    printf 'id\\tgene\\tclass\\talso_drug\\tcompound\\tpangene\\tsource\\tecoli_homolog\\tlength_aa\\n' > panres_metal_biocide_labels.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
    END_VERSIONS
    """
}
