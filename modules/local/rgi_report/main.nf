process RGI_REPORT {
    conda "conda-forge::python=3.13 conda-forge::pandas=3.1.0 conda-forge::numpy=2.5.4 conda-forge::matplotlib-base=3.11.2 conda-forge::seaborn-base=0.13.2 conda-forge::h5py=3.16.0 conda-forge::openpyxl=3.1.5 conda-forge::biopython=1.88 conda-forge::typst=0.15.1 conda-forge::jinja2=3.1.6 conda-forge::altair=6.3.0 conda-forge::vl-convert-python=1.9.0.post1 conda-forge::font-inter=4.1 conda-forge::pyyaml=6.0.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756' :
        'community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454' }"
    
    tag "rgi_report"
    label 'process_low'

    input:
        path(allele_files)
        path(gene_files)
        path(kmer_files)

    output:
        path("RGI_summary_report.csv"), emit: summary
        path("RGI_*.png"), emit: plots, optional: true
        path("versions.yml"), emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        // --rgi_summary_min_coverage: a gene counts in the *_cov<N> columns and the
        // plots when reads cover at least N% of its best-covered reference sequence
        // (rgi bwt itself lists every gene with a mapped read); the raw RGI tables
        // and the unfiltered columns are unchanged
        // != null, not ?: (Groovy reads 0 as false, and 0 is a valid cutoff)
        def min_cov = params.rgi_summary_min_coverage != null ? params.rgi_summary_min_coverage : 80
        """
        # Writable cache folders: the image's home may be read-only
        export MPLCONFIGDIR="\$PWD/.mplconfig" XDG_CACHE_HOME="\$PWD/.cache"

        rgi_report.py ${min_cov}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version 2>&1 | sed 's/Python //')
            pandas: \$(python -c "import pandas; print(pandas.__version__)")
            matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
        END_VERSIONS
        """

    stub:
        """
        touch RGI_summary_report.csv
        touch RGI_amr_gene_family_distribution.png
        touch RGI_drug_class_profile.png
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: 3.13.18
            pandas: 3.1.0
        END_VERSIONS
        """
}
