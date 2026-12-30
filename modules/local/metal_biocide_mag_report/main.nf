// METAL_BIOCIDE_MAG_REPORT: the metal / biocide resistance genes of the
// refined bins (--metal_biocide_mags; roadmap Phase 36d, MR4). No search: the
// rows of METAL_BIOCIDE_CONTIG_REPORT's table whose contig is in a bin, and
// the genes per bin and class (bin/metal_biocide_mag_report.py). The stage's
// own published output, which is how the summary knows it ran.
process METAL_BIOCIDE_MAG_REPORT {
    tag "metal_biocide_mags"
    label 'process_single'

    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"

    input:
    path(contig_genes)

    output:
    path "Mag_metal_biocide_genes.tsv"  , emit: genes
    path "Mag_metal_biocide_counts.tsv" , emit: counts
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    metal_biocide_mag_report.py ${contig_genes}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'Sample\\tbin\\tcontig_name\\tgene_id\\tstart\\tstop\\tgene\\tclass\\talso_drug\\tcompound\\tfound_by\\tidentity\\tpanres_id\\tpanres_gene\\tpanres_identity\\tpanres_coverage\\tpanres_ecoli_homolog\\tpanres_source\\tamrfinderplus_symbol\\tamrfinderplus_name\\tamrfinderplus_subtype\\tamrfinderplus_class\\tamrfinderplus_subclass\\tamrfinderplus_method\\tamrfinderplus_identity\\tamrfinderplus_coverage\\n' > Mag_metal_biocide_genes.tsv
    printf 'Sample\\tbin\\tgenes\\tmetal_genes\\tbiocide_genes\\n' > Mag_metal_biocide_counts.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.13.18
        pandas: 3.1.0
    END_VERSIONS
    """
}
