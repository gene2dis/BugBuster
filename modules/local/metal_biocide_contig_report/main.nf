// METAL_BIOCIDE_CONTIG_REPORT: one table of the metal / biocide resistance
// genes of every assembly with their context (--metal_biocide_contigs; roadmap
// Phase 36b, MR3): bin, geNomad's plasmid / virus call, integron, nearest IS
// element, and the ARG genes on the same contig. Each from the tool's table
// when the tool ran, found by file name (bin/metal_biocide_contig_report.py).
// It needs no contig taxonomy, so it runs without --contig_tax_and_arg.
process METAL_BIOCIDE_CONTIG_REPORT {
    tag "metal_biocide_contig"
    label 'process_single'

    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
    path(metal_biocide_data)

    output:
    path "Contig_metal_biocide_genes.tsv"          , emit: genes
    path "Contig_metal_biocide_identity_bands.tsv" , emit: bands
    path "versions.yml"                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # bin/ modules imported (resume guard): arg_contig_level_report.py id_columns.py
    metal_biocide_contig_report.py

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'Sample\\tcontig_name\\tgene_id\\tstart\\tstop\\tgene\\tclass\\talso_drug\\tcompound\\tfound_by\\tidentity\\tpanres_id\\tpanres_gene\\tpanres_identity\\tpanres_coverage\\tpanres_ecoli_homolog\\tpanres_source\\tamrfinderplus_symbol\\tamrfinderplus_name\\tamrfinderplus_subtype\\tamrfinderplus_class\\tamrfinderplus_subclass\\tamrfinderplus_method\\tamrfinderplus_identity\\tamrfinderplus_coverage\\n' > Contig_metal_biocide_genes.tsv
    printf 'Sample\\tclass\\tidentity_band\\tgenes\\tmin_coverage\\tmin_identity\\n' > Contig_metal_biocide_identity_bands.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
        pandas: 3.1.0
    END_VERSIONS
    """
}
