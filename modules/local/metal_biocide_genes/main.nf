// METAL_BIOCIDE_GENES: the metal / biocide resistance genes of one assembly
// (--metal_biocide_contigs; roadmap Phase 36b, MR3): the best PanRes hit of
// each Pyrodigal gene at the identity / coverage cutoffs, and AMRFinderPlus's
// STRESS rows of subtype METAL or BIOCIDE, joined by gene id
// (bin/metal_biocide_genes.py). In the report image.
process METAL_BIOCIDE_GENES {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
    tuple val(meta), path(diamond), path(amrfinderplus), path(gff)
    tuple path(panres_faa), path(panres_labels)

    output:
    tuple val(meta), path("${meta.id}.metal_biocide_genes.tsv"), emit: genes
    path "${meta.id}.metal_biocide_identity_bands.tsv"        , emit: bands
    path "versions.yml"                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // the script finds the AMRFinderPlus table and the GFF by their names
    def staged = amrfinderplus.name == "${meta.id}.amrfinderplus.tsv" && gff.name == "${meta.id}.gff.gz"
    if ( !staged ) {
        error "METAL_BIOCIDE_GENES expects ${meta.id}.amrfinderplus.tsv and ${meta.id}.gff.gz, got ${amrfinderplus.name} and ${gff.name}"
    }
    """
    # bin/ modules imported (resume guard): arg_contig_level_report.py id_columns.py
    metal_biocide_genes.py '${meta.id}' ${diamond} ${panres_labels} ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'Sample\\tcontig_name\\tgene_id\\tstart\\tstop\\tgene\\tclass\\talso_drug\\tcompound\\tfound_by\\tidentity\\tpanres_id\\tpanres_gene\\tpanres_identity\\tpanres_coverage\\tpanres_ecoli_homolog\\tpanres_source\\tamrfinderplus_symbol\\tamrfinderplus_name\\tamrfinderplus_subtype\\tamrfinderplus_class\\tamrfinderplus_subclass\\tamrfinderplus_method\\tamrfinderplus_identity\\tamrfinderplus_coverage\\n' > ${meta.id}.metal_biocide_genes.tsv
    printf 'Sample\\tclass\\tidentity_band\\tgenes\\tmin_coverage\\tmin_identity\\n' > ${meta.id}.metal_biocide_identity_bands.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
        pandas: 3.1.0
    END_VERSIONS
    """
}
