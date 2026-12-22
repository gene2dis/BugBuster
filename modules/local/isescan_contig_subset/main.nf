// ISESCAN_CONTIG_SUBSET: with --metal_biocide_contigs, the contigs of an
// assembly that carry an ARG gene (a DeepARG hit or an AMRFinderPlus AMR row)
// or a metal / biocide resistance gene, as the input of ISEScan, and the list
// of why each was chosen (roadmap Phase 36b, MR3). It takes ARG_CONTIG_SUBSET's
// place in such a run; a run without the flag keeps that process and its
// script untouched, so -resume finds its tasks and ISEScan's cached. Python
// standard library only, in the report image.
process ISESCAN_CONTIG_SUBSET {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
    tuple val(meta), path(contigs), path(arg_tables)

    output:
    tuple val(meta), path("${prefix}_arg_contigs.fa"), emit: contigs
    // the chosen contigs and why (contig, arg, metal_biocide): the summary
    // keeps its IS counts to the ARG-bearing contigs
    tuple val(meta), path("${prefix}.isescan_contigs.tsv"), emit: reasons
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    // the ARG tables by their file names: DeepARG's mapping and AMRFinderPlus' table
    def tables = [arg_tables].flatten()
    def deeparg = tables.findAll { f -> f.name.endsWith('.mapping.ARG') && !f.name.endsWith('.potential.ARG') }
    def amrfinderplus = tables.findAll { f -> f.name.endsWith('.amrfinderplus.tsv') }
    def metal_biocide = tables.findAll { f -> f.name.endsWith('.metal_biocide_genes.tsv') }
    def table_args = (deeparg.collect { f -> "--deeparg ${f}" } + amrfinderplus.collect { f -> "--amrfinderplus ${f}" } + metal_biocide.collect { f -> "--metal-biocide ${f}" }).join(' ')
    """
    # bin/ modules imported (resume guard): arg_contig_subset.py
    isescan_contig_subset.py ${contigs} ${prefix}_arg_contigs.fa ${table_args} --reasons ${prefix}.isescan_contigs.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'contig\\targ\\tmetal_biocide\\n' > ${prefix}.isescan_contigs.tsv
    printf '>stub_contig\\nACGT\\n' > ${prefix}_arg_contigs.fa
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
    END_VERSIONS
    """
}
