#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    gene2dis/BugBuster
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/gene2dis/BugBuster
----------------------------------------------------------------------------------------
*/

include { validateParameters } from 'plugin/nf-schema'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PIPELINE LOGO AND INFO
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def pipelineLogo() {
    return '''
\u001B[0m
     \u001B[31m╔███████████╗       \u001B[36m██████╗ ██╗   ██╗ ██████╗
   \u001B[31m╔██╝   \u001B[32m▄ ▄   \u001B[31m╚▀█╗\u001B[36m     ██╔══██╗██║   ██║██╔════╝
 \u001B[31m╔█▀▀╚▀█╗\u001B[32m▄▄█▄▄    \u001B[31m▀▀█╗\u001B[36m   ██████╔╝██║   ██║██║  ███╗
\u001B[31m██╝ \u001B[32m▄  ▄\u001B[31m█╗\u001B[33mo  o\u001B[32m▀▄  ▄ \u001B[31m╚██\u001B[36m  ██╔══██╗██║   ██║██║   ██║
\u001B[31m██   \u001B[32m▀▀█\u001B[31m╚▀█╗\u001B[33mo  \u001B[32m█▀▀   \u001B[31m██\u001B[36m  ██████╔╝╚██████╔╝╚██████╔╝
\u001B[31m██  \u001B[32m▄  █  \u001B[31m╚█▄╗ \u001B[32m█  ▄  \u001B[31m██\u001B[36m  ╚═════╝  ╚═════╝  ╚═════╝
\u001B[31m██  \u001B[32m▄▀▀█\u001B[33m o  \u001B[31m╚█▄\u001B[32m█▀▀▄\u001B[31m  ██\u001B[36m  ██████╗ ██╗   ██╗███████╗████████╗███████╗██████╗
\u001B[31m██     \u001B[32m█\u001B[33m   o  \u001B[31m╚█╗    ██\u001B[36m  ██╔══██╗██║   ██║██╔════╝╚══██╔══╝██╔════╝██╔══██╗
\u001B[31m██╗  \u001B[32m▄▀▀▄\u001B[33m o  o\u001B[32m▄▀\u001B[31m▀█╗ ╔██\u001B[36m  ██████╔╝██║   ██║███████╗   ██║   █████╗  ██████╔╝
 \u001B[31m╚█▄▄    \u001B[32m▀▀█▀▀\u001B[0m   \u001B[31m╚█▄█╝\u001B[36m   ██╔══██╗██║   ██║╚════██║   ██║   ██╔══╝  ██╔══██╗
   \u001B[31m╚█▄    \u001B[32m▀ ▀\u001B[0m    \u001B[31m▄█╝\u001B[36m     ██████╔╝╚██████╔╝███████║   ██║   ███████╗██║  ██║
     \u001B[31m╚███████████╝\u001B[36m       ╚═════╝  ╚═════╝ ╚══════╝   ╚═╝   ╚══════╝╚═╝  ╚═╝
\u001B[0m
'''
}

def printVersion() {
    log.info ""
    log.info "  ${workflow.manifest.name} v${workflow.manifest.version}"
    log.info "  ${workflow.manifest.description}"
    log.info ""
}

def printHelp() {
    log.info pipelineLogo()
    log.info """
    \u001B[1;33mUsage:\u001B[0m

    The typical command for running the pipeline is as follows:

      nextflow run main.nf --input samplesheet.csv --output ./results -profile docker

    \u001B[1;33mMandatory arguments:\u001B[0m
      --input                       Path to CSV samplesheet with columns: sample,r1,r2,s
      --output                      Path to output directory

    \u001B[1;33mPipeline options:\u001B[0m
      --quality_control             Enable QC and host filtering (default: ${params.quality_control})
      --nonpareil                   Nonpareil sequencing coverage, diversity and depth for 95 % coverage per sample (R1 of the clean reads) (default: ${params.nonpareil})
      --read_aligner                Aligner for host removal, reads->contigs and bin depth: 'bwamem3' (needs AVX2), 'bowtie2' (default: ${params.read_aligner})
      --assembly_mode               Assembly mode: 'assembly', 'coassembly', 'none' (default: ${params.assembly_mode})
      --coassembly_group_by         Column of --sample_metadata: one co-assembly per value (with --assembly_mode coassembly)
      --assembly_read_reduction     Reduce the assembler input only: 'none', 'normalize' (BBNorm) (default: ${params.assembly_read_reduction})
      --megahit_k_list              MEGAHIT --k-list, e.g. 21,41,61,81,101,121,141 (default: MEGAHIT's own list)
      --megahit_min_count           MEGAHIT --min-count (default: ${params.megahit_min_count})
      --taxonomic_profiler          Profiler: 'kraken2', 'sourmash', 'sylph', 'none' (default: ${params.taxonomic_profiler})
      --include_binning             Enable binning and refinement (default: ${params.include_binning})
      --binners                     Comma-separated binners: comebin, semibin, metabat2 (default: ${params.binners})
      --multisample_binning         MetaBAT2 depth columns from every sample of the group (per-sample assembly; needs metabat2, bwamem3) (default: ${params.multisample_binning})
      --multisample_group_by        Column of --sample_metadata: multi-sample binning within each group (default: the whole run)
      --dereplicate_mags            galah + CoverM on the run's refined MAGs; needs --include_binning and >= 2 --binners (default: ${params.dereplicate_mags})
      --dereplicate_ani             ANI (%) for --dereplicate_mags: 95 species, 99 strain (default: ${params.dereplicate_ani})
      --gunc_prediction             GUNC chimerism check of the refined MAGs; needs --include_binning (default: ${params.gunc_prediction})
      --args_oap_prediction         Enable ARGs-OAP read-level ARG prediction (SARG) (default: ${params.args_oap_prediction})
      --rgi_prediction              Enable RGI AMR prediction with pathogen-of-origin (default: ${params.rgi_prediction})
      --kmarvel_prediction          Enable K-MARVEL read-level ARG assembly against CARD (default: ${params.kmarvel_prediction})
      --contig_tax_and_arg          Enable contig-level taxonomy (Metabuli) and ARG (DeepARG) (default: ${params.contig_tax_and_arg})
      --arg_bin_clustering          Bin-level ARGs (DeepARG contig hits split by refined bin) clustered with MMseqs2; needs --include_binning (default: ${params.arg_bin_clustering})
      --genomad_prediction          Classify contigs as chromosome / plasmid / virus with geNomad (default: ${params.genomad_prediction})
      --checkv_prediction           CheckV quality of geNomad's viruses and proviruses; needs --genomad_prediction (default: ${params.checkv_prediction})
      --amrfinderplus_prediction    AMRFinderPlus (combined mode, --plus) on the contigs and their genes (default: ${params.amrfinderplus_prediction})
      --integronfinder_prediction   Integrons on the contigs with IntegronFinder (default: ${params.integronfinder_prediction})
      --isescan_prediction          IS elements on the ARG-bearing contigs with ISEScan; needs an ARG tool on the contigs (default: ${params.isescan_prediction})
      --contig_level_functional     Enable contig-level functional annotation (eggNOG-mapper v3 + run_dbcan) (default: ${params.contig_level_functional})
      --microbecensus               Estimate average genome size for CPGE normalization (contig/read functional branches; default: ${params.microbecensus})
      --functional_cazy             Run run_dbcan CAZy annotation on predicted proteins (functional branch; default: ${params.functional_cazy})
      --dbcan_consensus             dbCAN calls feeding the summary tables: recommended | any (default: ${params.dbcan_consensus})
      --mag_level_functional        Bakta annotation of refined bins; needs --include_binning and >= 2 --binners (default: ${params.mag_level_functional})
      --read_level_functional       Read-level functional profiling backend: 'woltka', 'superfocus', 'humann', 'none' (default: ${params.read_level_functional})
      --woltka_uniq                 Woltka: leave multi-hit reads unassigned instead of dividing them 1/k (default: ${params.woltka_uniq})
      --superfocus_aligner          SUPER-FOCUS search backend: 'diamond', 'mmseqs2' (default: ${params.superfocus_aligner})
      --databases_dir               Where databases are downloaded and reused across runs (default: <output>/../databases)

    \u001B[1;33mResults summary (00_summary/):\u001B[0m
      --results_summary             Tables, Excel workbook, figures, HTML and PDF reports, README and LLM guide of every stage that ran (default: ${params.results_summary})
      --sample_metadata             TSV/CSV with a 'sample' column and any metadata columns (default: none)
      --summary_group_by            Metadata column that groups samples, e.g. subject (default: none)
      --summary_order_by            Metadata column that orders samples within a group, e.g. visit (default: none)
      --summary_batch_label         Label in the summary's 'batch' column (default: the output directory's name)
      --summary_min_clean_pairs     Flag samples below this many clean read pairs as low depth (default: ${params.summary_min_clean_pairs})
      --summary_min_nonpareil_coverage  Note samples whose Nonpareil coverage is below this, 0-1 (with --nonpareil; default: ${params.summary_min_nonpareil_coverage})
      --card_prevalence             WildCARD card_prevalence.txt, adds candidate ARG hosts (default: none)

    \u001B[1;33mResource options:\u001B[0m
      --max_cpus                    Maximum CPUs per process (default: ${params.max_cpus})
      --max_memory                  Maximum memory per process (default: ${params.max_memory})
      --max_time                    Maximum time per process (default: ${params.max_time})

    \u001B[1;33mProfile options:\u001B[0m
      -profile docker               Run with Docker containers
      -profile singularity          Run with Singularity containers
      -profile podman               Run with Podman containers
      -profile apptainer            Run with Apptainer containers
      -profile conda                Run with Conda environments (containers recommended)
      -profile slurm                Run on a SLURM HPC cluster (combine: slurm,singularity)
      -profile aws                  Run on AWS Batch (combine: aws,docker)
      -profile gcp                  Run on Google Cloud Batch (combine: gcp,docker)
      -profile azure                Run on Azure Batch (combine: azure,docker)
      -profile low_disk             Delete the work dir after a successful run (completed runs not resumable)
      -profile test                 Run with minimal test dataset

    \u001B[1;33mOther options:\u001B[0m
      --help                        Show this help message
      --version                     Show pipeline version

    For more information, visit: ${workflow.manifest.homePage}
    """
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES AND SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Subworkflows
include { INPUT_CHECK        } from './subworkflows/local/input_check'
include { PREPARE_DATABASES  } from './subworkflows/local/prepare_databases'
include { QC                 } from './subworkflows/local/qc'
include { TAXONOMY           } from './subworkflows/local/taxonomy'
include { ASSEMBLY           } from './subworkflows/local/assembly'
include { BINNING            } from './subworkflows/local/binning'
include { MULTISAMPLE_COVERAGE } from './subworkflows/local/multisample_coverage'
include { FUNCTIONAL_ANNOTATION } from './subworkflows/local/functional_annotation'
include { READ_FUNCTIONAL    } from './subworkflows/local/read_functional'
include { SOFTWARE_VERSIONS  } from './subworkflows/local/software_versions'

// Modules for functionality not covered by subworkflows

	// FUNCTIONAL ANNOTATION
include { MICROBECENSUS } from './modules/local/microbecensus/main'

	// TAXONOMIC PREDICTION IN CONTIGS
include { METABULI_CLASSIFY } from './modules/local/metabuli_classify/main'
include { GENOMAD_ENDTOEND as NFCORE_GENOMAD_ENDTOEND } from './modules/nf-core/genomad/endtoend/main'
include { BLOBTOOLS_NODESDB } from './modules/local/blobtools_nodesdb/main'
include { BLOBTOOLS        } from './modules/local/blobtools/main'
include { SAMTOOLS_INDEX as NFCORE_SAMTOOLS_INDEX } from './modules/nf-core/samtools/index/main'
include { BLOBPLOT         } from './modules/local/blobplot/main'

	// ORF PREDICTION IN CONTIGS (bins get no gene calling of their own: BIN_ARG_SPLIT splits the contig calls)
	// NFCORE_PYRODIGAL (nf-core pyrodigal) is the shared contig gene-calling step (design doc Q9): one
	// pass feeds both DeepARG (contig_tax_and_arg) and functional annotation
	// (contig_level_functional)
include { PYRODIGAL as NFCORE_PYRODIGAL } from './modules/nf-core/pyrodigal/main'

	// ARG PREDICTION IN READS
include { ARGS_OAP         } from './modules/local/args_oap/main'
include { ARGS_OAP_REPORT  } from './modules/local/args_oap_report/main'
include { ARGNORM as ARGNORM_SARG    } from './modules/local/argnorm/main'
include { ARGNORM as ARGNORM_DEEPARG } from './modules/local/argnorm/main'
include { ARGNORM as ARGNORM_AMRFINDERPLUS } from './modules/local/argnorm/main'
include { AMRFINDERPLUS_RUN as NFCORE_AMRFINDERPLUS_RUN } from './modules/nf-core/amrfinderplus/run/main'
include { INTEGRONFINDER as NFCORE_INTEGRONFINDER } from './modules/nf-core/integronfinder/main'
include { ISESCAN as NFCORE_ISESCAN } from './modules/nf-core/isescan/main'
include { ARG_CONTIG_SUBSET        } from './modules/local/arg_contig_subset/main'

	// RGI AMR PREDICTION
include { RGI_BWT          } from './modules/local/rgi_bwt/main'
include { RGI_KMER         } from './modules/local/rgi_kmer/main'
include { RGI_REPORT       } from './modules/local/rgi_report/main'

	// K-MARVEL AMR PREDICTION
include { KMARVEL          } from './modules/local/kmarvel/main'
include { KMARVEL_REPORT   } from './modules/local/kmarvel_report/main'

	// RUN-LEVEL SUMMARY (00_summary/)
include { RESULTS_SUMMARY  } from './modules/local/results_summary/main'

	// ARG PREDICTION IN CONTIGS AND BINS
include { DEEPARG_CONTIGS          } from './modules/local/deeparg/main'
include { ARG_CONTIG_LEVEL_REPORT  } from './modules/local/arg_contig_level_report/main'
include { ARG_FASTA_FORMATTER      } from './modules/local/arg_fasta_formatter/main'
include { BIN_CONTIG_LABELS        } from './modules/local/bin_contig_labels/main'
include { GUNC_RUN                 } from './modules/local/gunc_run/main'
include { GALAH_CLUSTER            } from './modules/local/galah_cluster/main'
include { COVERM_GENOME            } from './modules/local/coverm_genome/main'
include { CHECKV_ENDTOEND          } from './modules/local/checkv_endtoend/main'
include { BIN_ARG_SPLIT            } from './modules/local/bin_arg_split/main'
include { CLUSTERING               } from './modules/local/clustering/main'
include { flagOn; sylphDbLabel; parseBinners; hasFastaRecord; sourmashCustomFiles; cloudWorkdirError; argNormCardNeeded; decontaminationIndexError } from './subworkflows/local/utils_params'
include { coassemblyGroups; multisampleGroups } from './subworkflows/local/utils_coassembly'
include { ARG_BLOBPLOT             } from './modules/local/arg_blobplot/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    //
    // Help / version, parameter validation, and startup banner. Strict syntax
    // does not allow top-level statements, so this runs first in the workflow.
    //

    // Show help message
    if (flagOn(params.help)) {
        printHelp()
        System.exit(0)
    }

    // Show version. --version is not declared in params (it is in
    // defaultIgnoreParams, audit #25), hence containsKey: reading an
    // undeclared param logs a warning on every launch. flagOn: on Nextflow
    // >= 26.04 '--version false' is the truthy String "false" (review R3-10)
    if (params.containsKey('version') && flagOn(params.version)) {
        printVersion()
        System.exit(0)
    }

    // Validate all parameters against nextflow_schema.json (nf-schema plugin):
    // required params (--input/--output), types, enums (assembly_mode,
    // taxonomic_profiler, ...). Cross-parameter rules the schema cannot express
    // are checked by hand below.
    validateParameters()

    // Print logo
    log.info pipelineLogo()
    log.info ""
    log.info "  ${workflow.manifest.name} v${workflow.manifest.version}"
    log.info "  ================================================"
    log.info ""

    // Cloud profiles need an object-storage work directory; there is no sane
    // default, so fail fast instead of falling back to a local ./work that the
    // cloud executor cannot use (audit #24). --*_workdir or -work-dir
    def cloud_workdir_error = cloudWorkdirError(workflow.profile, workflow.workDir)
    if (cloud_workdir_error) {
        error(cloud_workdir_error)
    }

    // Parse and validate binners parameter
    def binners_list = parseBinners()
    def valid_binners = ['comebin', 'semibin', 'metabat2']
    def invalid_binners = binners_list.findAll { b -> !(b in valid_binners) }
    if (binners_list.isEmpty()) {
        error("--binners must specify at least one binner. Valid options: ${valid_binners.join(', ')}")
    }
    if (invalid_binners) {
        error("Invalid binner(s): ${invalid_binners.join(', ')}. Valid options: ${valid_binners.join(', ')}")
    }

    // Per-sample SemiBin2 uses a model pre-trained on one environment; the
    // default (human_gut) suits few other samples. --semibin_env_model is null
    // unless the user sets it, so an explicit human_gut gives no warning
    if (flagOn(params.include_binning) && params.assembly_mode == 'assembly' && 'semibin' in binners_list && !params.semibin_env_model) {
        log.warn "SemiBin2 bins each per-sample assembly with its pre-trained human_gut model (--semibin_env_model not set). For samples that are not from a human gut, pass --semibin_env_model global, or the model of their environment (dog_gut, ocean, soil, cat_gut, human_oral, mouse_gut, pig_gut, built_environment, wastewater, chicken_caecum)"
    }

    // --metawrap_completeness / --metawrap_contamination name MetaWRAP's
    // cutoffs, which Binette took over: still accepted, with a warning (BINETTE
    // reads them when the new param is not given). Both given with different
    // values is a contradiction
    [
        [params.metawrap_completeness, 'metawrap_completeness', params.bin_min_completeness, 'bin_min_completeness'],
        [params.metawrap_contamination, 'metawrap_contamination', params.bin_max_contamination, 'bin_max_contamination'],
    ].each { old_value, old_name, new_value, new_name ->
        if (old_value != null) {
            if (new_value != null && (new_value as Integer) != (old_value as Integer)) {
                error("--${old_name} ${old_value} and --${new_name} ${new_value} disagree: --${old_name} is a deprecated alias of --${new_name}; pass only --${new_name}")
            }
            log.warn "--${old_name} is deprecated (MetaWRAP was replaced by Binette): using ${old_value} as --${new_name}. Pass --${new_name} instead"
        }
    }

    // The decontamination genome registries were renamed (roadmap Phase 29,
    // CL2): an old name set in a -c file is still read (hostRefDb() / phixRefDb())
    [
        [params.bowtie_ref_host_index, 'bowtie_ref_host_index', 'host_ref_db'],
        [params.bowtie_ref_genomes_for_build, 'bowtie_ref_genomes_for_build', 'phix_ref_db'],
    ].each { old_value, old_name, new_name ->
        if (old_value != null) {
            log.warn "params.${old_name} is deprecated (it serves both aligners): its entries are used as params.${new_name}. Rename it to ${new_name} in your config"
        }
    }

    // --read_arg_prediction switched on KARGA, KARGVA and ARGs-OAP together; KARGA
    // and KARGVA were removed, so it is now a deprecated alias of
    // --args_oap_prediction (a false boolean default cannot be told apart from an
    // explicit false, so the two are OR-ed instead of checked for a conflict)
    def run_args_oap = flagOn(params.args_oap_prediction) || flagOn(params.read_arg_prediction)
    if (flagOn(params.read_arg_prediction)) {
        log.warn "--read_arg_prediction is deprecated (KARGA and KARGVA were removed): it now runs ARGs-OAP only. Pass --args_oap_prediction instead"
    }

    // Reject contradictory feature combinations instead of silently skipping stages
    if (flagOn(params.include_binning) && params.assembly_mode == 'none') {
        error("--include_binning requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (flagOn(params.contig_tax_and_arg) && params.assembly_mode == 'none') {
        error("--contig_tax_and_arg requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (flagOn(params.genomad_prediction) && params.assembly_mode == 'none') {
        error("--genomad_prediction requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (flagOn(params.amrfinderplus_prediction) && params.assembly_mode == 'none') {
        error("--amrfinderplus_prediction requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (flagOn(params.integronfinder_prediction) && params.assembly_mode == 'none') {
        error("--integronfinder_prediction requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (flagOn(params.isescan_prediction) && params.assembly_mode == 'none') {
        error("--isescan_prediction requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (flagOn(params.isescan_prediction)
            && !(flagOn(params.contig_tax_and_arg) || flagOn(params.arg_bin_clustering) || flagOn(params.amrfinderplus_prediction))) {
        error("--isescan_prediction runs ISEScan on the contigs that carry an ARG gene, so it needs an ARG tool on the contigs: --contig_tax_and_arg or --arg_bin_clustering (DeepARG), or --amrfinderplus_prediction")
    }
    if (flagOn(params.contig_level_functional) && params.assembly_mode == 'none') {
        error("--contig_level_functional requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'")
    }
    if (params.assembly_read_reduction != 'none' && params.assembly_mode == 'none') {
        error("--assembly_read_reduction ${params.assembly_read_reduction} reduces the assembler input, but --assembly_mode is 'none'")
    }
    // MEGAHIT's own k-list rules, checked before hours of QC or BBNorm. A
    // single value arrives as an Integer on Nextflow 25.10.
    if (params.megahit_k_list.toString()) {
        def k_values = params.megahit_k_list.toString().tokenize(',').collect { k -> k as Integer }.sort()
        def k_steps = (1..<k_values.size()).collect { i -> k_values[i] - k_values[i - 1] }
        if (k_values.any { k -> k < 15 || k > 255 || k % 2 == 0 } || k_steps.any { step -> step > 28 }) {
            error("--megahit_k_list ${params.megahit_k_list}: MEGAHIT needs odd k values from 15 to 255, at most 28 apart")
        }
    }
    if (flagOn(params.checkv_prediction) && !flagOn(params.genomad_prediction)) {
        error("--checkv_prediction requires --genomad_prediction (CheckV checks geNomad's virus contigs and proviruses)")
    }
    if (flagOn(params.gunc_prediction) && !flagOn(params.include_binning)) {
        error("--gunc_prediction requires --include_binning (GUNC checks the refined bins)")
    }
    if (flagOn(params.dereplicate_mags) && !flagOn(params.include_binning)) {
        error("--dereplicate_mags requires --include_binning (galah clusters the refined bins)")
    }
    if (flagOn(params.dereplicate_mags) && binners_list.size() < 2) {
        error("--dereplicate_mags requires at least two --binners: galah picks each cluster's representative from Binette's CheckM2 reports, and Binette only runs with >= 2 binners. Got: ${binners_list.join(', ')}")
    }
    if (flagOn(params.arg_bin_clustering) && !flagOn(params.include_binning)) {
        error("--arg_bin_clustering requires --include_binning (it runs on the refined bins)")
    }
    if (flagOn(params.mag_level_functional) && !flagOn(params.include_binning)) {
        error("--mag_level_functional requires --include_binning (Bakta annotates the refined bins)")
    }
    if (flagOn(params.mag_level_functional) && binners_list.size() < 2) {
        error("--mag_level_functional requires at least two --binners: Binette refinement and its completeness/contamination quality filter only run with >= 2 binners, and Bakta must only annotate quality-filtered bins. Got: ${binners_list.join(', ')}")
    }
    // Read-level functional backend (design doc Section 7: unknown values
    // are rejected at launch). The schema enum already enforces this; kept
    // here so the accepted set lives next to the other launch validations
    def valid_read_functional = ['woltka', 'superfocus', 'humann', 'none']
    if (!(params.read_level_functional in valid_read_functional)) {
        error("Invalid --read_level_functional '${params.read_level_functional}'. Valid options: ${valid_read_functional.join(', ')}")
    }
    // One co-assembly per --coassembly_group_by group (sample -> label; [:]
    // without the param): every check on the param, the table and the labels
    // runs here, before any download
    def coassembly_groups = coassemblyGroups()

    // Multi-sample binning (roadmap Phase 18b, B4): MetaBAT2 gets the depth of
    // every sample of the group, from one extra bwa-mem3 alignment per sample
    // to the concatenation of the group's per-sample assemblies
    if (params.multisample_group_by && !flagOn(params.multisample_binning)) {
        error("--multisample_group_by ${params.multisample_group_by} groups the samples of multi-sample binning: add --multisample_binning")
    }
    if (flagOn(params.multisample_binning)) {
        if (params.assembly_mode != 'assembly') {
            error("--multisample_binning bins per-sample assemblies with every sample's coverage, but --assembly_mode is '${params.assembly_mode}': use --assembly_mode assembly (a co-assembly already gives MetaBAT2 one depth column per sample)")
        }
        if (!flagOn(params.include_binning)) {
            error("--multisample_binning requires --include_binning")
        }
        if (!('metabat2' in binners_list)) {
            error("--multisample_binning gives MetaBAT2 the extra depth columns: add metabat2 to --binners (got: ${binners_list.join(', ')})")
        }
        if (params.read_aligner != 'bwamem3') {
            error("--multisample_binning aligns each sample to its group's concatenated assemblies with bwa-mem3 (one index per group); --read_aligner bowtie2 would build that index inside every sample's alignment: use --read_aligner bwamem3")
        }
    }
    // sample -> group label ('multisample' without --multisample_group_by); [:] when off
    def multisample_groups = multisampleGroups()
    def multisample_max_group = 20
    multisample_groups.groupBy { _sample, label -> label }.each { label, members ->
        if (members.size() > multisample_max_group) {
            log.warn "--multisample_binning: ${params.multisample_group_by ? "group ${label}" : 'the run (one group without --multisample_group_by)'} has ${members.size()} samples, more than ${multisample_max_group}. Each of them is aligned to the concatenation of all ${members.size()} assemblies: indexing it needs more memory as the group grows (2.3 GB for 252 Mbp; ~60-75 GB near a human genome's 3 Gbp), and a genome assembled in k samples has its reads split k ways. Bound the groups with --multisample_group_by"
        }
    }

    // The summary's grouping/ordering columns live in the metadata table
    if (flagOn(params.results_summary) && (params.summary_group_by || params.summary_order_by) && !params.sample_metadata) {
        error("--summary_group_by and --summary_order_by name columns of --sample_metadata: pass a metadata table (TSV/CSV with a 'sample' column) as well")
    }
    // A sylph database and its sylph-tax metadata must come from the same
    // release: a custom database with the registry's metadata (or the reverse)
    // would get wrong or default lineages from sylph-tax without failing
    if (params.taxonomic_profiler == 'sylph' && (params.custom_sylph_db as boolean) != (params.custom_sylph_taxonomy as boolean)) {
        error("--custom_sylph_db and --custom_sylph_taxonomy must be given together: a sylph database and the sylph-tax metadata of the same release (e.g. gtdb-r232-c200-dbv2.syl2db with gtdb_r232_metadata.tsv.gz). Pass both, or neither to download the --sylph_db entry")
    }
    // Custom database options that are ignored in these combinations (review
    // R1-04): PREPARE_DATABASES adds a WildCARD directory only to a custom CARD
    // database, and takes a pre-built decontamination index instead of FASTAs
    if (flagOn(params.rgi_prediction) && params.custom_rgi_wildcard && !params.custom_rgi_card_db) {
        log.warn "--custom_rgi_wildcard is ignored without --custom_rgi_card_db: the pipeline downloads CARD (--rgi_card_version ${params.rgi_card_version}) and, with --rgi_include_wildcard, the latest WildCARD itself. Pass the CARD database the WildCARD directory belongs to with --custom_rgi_card_db"
    }
    if (flagOn(params.quality_control) && params.custom_decontamination_index && (params.custom_host_fasta || params.custom_phiX_fasta)) {
        def fasta_opts = [params.custom_host_fasta ? '--custom_host_fasta' : null, params.custom_phiX_fasta ? '--custom_phiX_fasta' : null].findAll { o -> o }
        log.warn "${fasta_opts.join(' and ')} ${fasta_opts.size() > 1 ? 'are' : 'is'} ignored: --custom_decontamination_index is a pre-built index and is used as it is, so reads are not decontaminated against ${fasta_opts.size() > 1 ? 'these FASTAs' : 'this FASTA'} unless the index was built from ${fasta_opts.size() > 1 ? 'them' : 'it'}. Drop --custom_decontamination_index to build a new index from the FASTAs"
    }
    // --custom_sourmash_db is a [k-mer file, lineages file] pair; a list from a
    // params file, or on the command line a JSON-style list or a comma-separated
    // pair (sourmashCustomFiles). One entry would leave the lineages unset
    if (params.taxonomic_profiler == 'sourmash' && params.custom_sourmash_db && sourmashCustomFiles().size() != 2) {
        error("--custom_sourmash_db needs exactly two files, the sourmash k-mer database and its lineages CSV, got ${sourmashCustomFiles().size()}: ${sourmashCustomFiles().join(', ') ?: '(none)'}. On the command line: --custom_sourmash_db 'kmers.zip,lineages.csv' (or '[\"kmers.zip\",\"lineages.csv\"]'); in a params file, a list of two paths")
    }
    // The default profiler is sylph since 2.0.0 (before, sourmash): a command
    // that names only another profiler's database would now download the
    // sylph database and ignore its own, so say so before the downloads start
    def custom_tax_dbs = [kraken2: params.custom_kraken_db, sourmash: params.custom_sourmash_db, sylph: params.custom_sylph_db]
    def other_tax_dbs = custom_tax_dbs.findAll { profiler, db -> db && profiler != params.taxonomic_profiler }.keySet()
    if (params.taxonomic_profiler != 'none' && !custom_tax_dbs[params.taxonomic_profiler] && other_tax_dbs) {
        def default_note = params.taxonomic_profiler == 'sylph' ? ' (the default since 2.0.0; before, sourmash)' : ''
        log.warn "--taxonomic_profiler is ${params.taxonomic_profiler}${default_note}: it ignores the custom ${other_tax_dbs.join(' and ')} database${other_tax_dbs.size() > 1 ? 's' : ''} given and downloads its own registry database. To use a custom one, set --taxonomic_profiler ${other_tax_dbs.join(' or ')}"
    }
    def valid_superfocus_aligners = ['diamond', 'mmseqs2']
    if (!(params.superfocus_aligner in valid_superfocus_aligners)) {
        error("Invalid --superfocus_aligner '${params.superfocus_aligner}'. Valid options: ${valid_superfocus_aligners.join(', ')}")
    }

    // low_disk deletes the work dir when the run succeeds, so a completed run
    // cannot be resumed or extended with -resume (an interrupted one can) — a bad
    // pairing with the long functional annotation runs and their large
    // databases, where -resume matters most (design doc Q10: warn, stay
    // results-neutral)
    if (workflow.profile.tokenize(',').contains('low_disk') && (flagOn(params.contig_level_functional) || flagOn(params.mag_level_functional) || params.read_level_functional != 'none')) {
        log.warn "functional annotation under -profile low_disk: the work dir is deleted when the run succeeds, so a completed run cannot be resumed (re-running with changed options repeats the long eggNOG-mapper / read-level steps), and the functional databases (eggNOG 7 ~44 GB, dbCAN ~7.4 GB, Bakta full ~31.9 GB download / light ~1.3 GB, WoLr2 ~94 GB, SUPER-FOCUS DB_90 ~0.7-0.9 GB download, HUMAnN ~71 GB with the full ChocoPhlAn / ~33 GB EC-filtered) are stored at --databases_dir regardless of this profile"
    }

    // databases_dir defaults to <output>/../databases in nextflow.config, after
    // the profiles. An output set in a -c config file is merged later and never
    // reaches that default (review R2-03): without a warning, every database
    // would be downloaded again into each new work directory
    if (params.output && !params.databases_dir) {
        log.warn "--databases_dir is not set: output (${params.output}) comes from a -c config file, which is read after the default <output>/../databases is computed, so no database is stored for later runs and each new work directory downloads them again. Set databases_dir in the same file (or pass --databases_dir / --output on the command line)"
    }

    // Databases published by releases before storeDir (roadmap M9) sit where
    // no stored check looks (<databases_dir>/<db>/<key>/ now): say so before
    // they are downloaded a second time
    if (params.databases_dir) {
        // gtdbtk/release[0-9]*: the old unpacked folder (release232), not the
        // current store gtdbtk/release_232/ (roadmap Phase 21, RV12; review R3-01).
        // files(), not file(): file() with a glob pattern warns on every launch
        // from Nextflow 26.04 (roadmap Phase 31, RF1); files() returns a literal
        // path as a one-element list whether or not it exists
        def old_layout = ['kraken/k2_ref_db', 'metabuli_db', 'genomad_db', 'deeparg_db', 'gtdbtk/release[0-9]*',
                          'eggnog/eggnog_db', 'dbcan/dbcan_db', 'bakta/bakta_db', 'woltka/woltka_db',
                          'superfocus/superfocus_db', 'humann/humann_db', 'kmarvel/kmarvel_db', 'rgi/card_db',
                          'sylph/*.syl*db', 'checkm2/*.dmnd', 'cog/*.def.tab']
            .collectMany { p -> files("${params.databases_dir}/${p}", type: 'any').findAll { f -> f.exists() } }
        if (old_layout) {
            log.warn "--databases_dir ${params.databases_dir} holds databases in the layout of an earlier release (${old_layout*.name.join(', ')}), which this release does not reuse: it stores them in <databases_dir>/<database>/<key>/ and downloads any it does not find there. Pass the old ones with the --custom_* options, or delete them to free the space (see CHANGELOG)"
        }
    }

    // bwa-mem3 (the default aligner) builds the human decontamination index
    // with ~57-75 GB RAM, bowtie2 with ~6 GB. Under a lower --max_memory the
    // build stops with exit 3: say so before the downloads start. When the
    // index is already stored in --databases_dir nothing is built (review
    // R3-06), but mapping against it still peaked at ~17 GB per task
    // (docs/benchmarks/bwamem3_vs_bowtie2.md). The path is
    // BWAMEM3_BUILD_COMBINED's storeDir in config/modules.config plus its
    // output name (contaminants_index): keep the two in step. Checked only
    // when bwa-mem3 builds the index, so no other launch touches the store
    if (params.read_aligner == 'bwamem3' && flagOn(params.quality_control) && !params.custom_decontamination_index && !params.custom_host_fasta) {
        def max_memory = params.max_memory as MemoryUnit
        def bwamem3_stored = params.databases_dir != null && !params.custom_phiX_fasta &&
            file("${params.databases_dir}/${workflow.stubRun ? 'stub/' : ''}bwamem3_index/${params.phiX_index}_${params.host_db}${flagOn(params.bwamem3_dense_sa) ? '_dense' : ''}/contaminants_index").exists()
        if (!bwamem3_stored && max_memory < 75.GB) {
            log.warn "--read_aligner bwamem3 builds the ${params.host_db} decontamination index with ~75 GB RAM, but --max_memory is ${params.max_memory}: the build will likely fail. Raise --max_memory, pass a pre-built bwa-mem3 index with --custom_decontamination_index, or use --read_aligner bowtie2 (~6 GB to build)"
        } else if (bwamem3_stored && max_memory < 17.GB) {
            log.warn "--read_aligner bwamem3 maps the reads against the stored ${params.host_db} decontamination index with up to ~17 GB RAM per task, but --max_memory is ${params.max_memory}: host removal will likely fail. Raise --max_memory or use --read_aligner bowtie2 (~4 GB to map)"
        }
    }

    // A pre-built --custom_decontamination_index must match --read_aligner: a
    // Bowtie2 index cannot serve bwa-mem3 (a bwa-mem2 index can), nor the
    // reverse. Checked here, before any channel exists: raised later, while
    // INPUT_CHECK's samplesheet channel was starting, the error could be
    // reported as "Cannot find samplesheet file" instead
    if (flagOn(params.quality_control) && params.custom_decontamination_index) {
        def index_error = decontaminationIndexError(params.read_aligner, params.custom_decontamination_index)
        if ( index_error ) {
            error index_error
        }
    }

    // Print run configuration
    log.info "  Run configuration:"
    log.info "  -------------------"
    log.info "  Input samplesheet    : ${params.input}"
    log.info "  Output directory     : ${params.output}"
    log.info "  Quality control      : ${params.quality_control}"
    log.info "  Nonpareil (coverage) : ${params.nonpareil}"
    log.info "  Read aligner         : ${params.read_aligner}"
    log.info "  Assembly mode        : ${params.assembly_mode}${params.assembly_mode != 'none' && params.assembly_read_reduction != 'none' ? " (assembler input: ${params.assembly_read_reduction})" : ''}"
    if (coassembly_groups) {
        def members = coassembly_groups.groupBy { _sample, label -> label }
        log.info "  Co-assembly groups   : ${members.size()} by ${params.coassembly_group_by} (${members.collect { label, samples -> "${label}: ${samples.size()}" }.sort().join(', ')})"
    }
    log.info "  Taxonomic profiler   : ${params.taxonomic_profiler}${params.taxonomic_profiler == 'sylph' ? " (${params.custom_sylph_db ? 'custom database: ' : ''}${sylphDbLabel()})" : ''}"
    log.info "  Include binning      : ${params.include_binning}"
    log.info "  Binners              : ${binners_list.join(', ')}${binners_list.size() >= 2 ? ' (+ Binette refinement)' : ''}"
    if (multisample_groups) {
        def members = multisample_groups.groupBy { _sample, label -> label }
        log.info "  Multi-sample binning : ${params.multisample_group_by ? "${members.size()} groups by ${params.multisample_group_by} (${members.collect { label, samples -> "${label}: ${samples.size()}" }.sort().join(', ')})" : "one group of ${multisample_groups.size()} samples"}"
    }
    log.info "  GUNC (chimeras)      : ${params.gunc_prediction}"
    log.info "  Dereplicate MAGs     : ${params.dereplicate_mags}${flagOn(params.dereplicate_mags) ? " (galah ${params.dereplicate_ani} % ANI + CoverM)" : ''}"
    log.info "  ARGs-OAP prediction  : ${run_args_oap}"
    log.info "  RGI AMR prediction   : ${params.rgi_prediction}"
    log.info "  K-MARVEL prediction  : ${params.kmarvel_prediction}"
    log.info "  Contig tax and ARG   : ${params.contig_tax_and_arg}"
    log.info "  geNomad (mobile)     : ${params.genomad_prediction}"
    log.info "  CheckV (viruses)     : ${params.checkv_prediction}"
    log.info "  IntegronFinder       : ${params.integronfinder_prediction}"
    log.info "  ISEScan (ARG contigs): ${params.isescan_prediction}"
    log.info "  AMRFinderPlus contigs: ${params.amrfinderplus_prediction}${flagOn(params.amrfinderplus_prediction) ? " (${params.custom_amrfinderplus_db ? 'custom database' : params.amrfinderplus_db})" : ''}"
    log.info "  Contig functional    : ${params.contig_level_functional}"
    log.info "  MAG functional (Bakta): ${params.mag_level_functional}"
    log.info "  Read functional      : ${params.read_level_functional}${params.read_level_functional == 'superfocus' ? " (${params.superfocus_aligner})" : params.read_level_functional == 'humann' ? " (${params.custom_humann_db ? 'custom database' : params.humann_db})" : ''}"
    log.info "  MicrobeCensus        : ${params.microbecensus}"
    log.info "  dbCAN CAZy           : ${params.functional_cazy}"
    log.info ""

    //
    // SUBWORKFLOW: Validate and parse input samplesheet
    //
    INPUT_CHECK(file(params.input, checkIfExists: true))
    ch_reads = INPUT_CHECK.out

    //
    // SUBWORKFLOW: Prepare all databases
    //
    PREPARE_DATABASES()
    
    //
    // SUBWORKFLOW: Quality control and decontamination (single-pass phiX + host removal)
    //
    QC(
        ch_reads,
        PREPARE_DATABASES.out.decontamination_index
    )
    
    // In DSL2, process outputs can be referenced multiple times
    // No need to split channels - just use QC.out.reads directly in each consumer
    ch_clean_reads           = QC.out.reads
    ch_reads_report          = QC.out.report

    // Software provenance: every stage mixes its versions.yml files in here;
    // they are aggregated into pipeline_info/software_versions.yml at the end
    ch_versions = channel.empty()
        .mix(PREPARE_DATABASES.out.versions)
        .mix(QC.out.versions)

    //
    // SUBWORKFLOW: Taxonomic profiling
    //
    // Inputs of the run-level summary; each stays empty when its stage is off
    ch_summary_tax_report = channel.empty()
    ch_summary_tax_tables = channel.empty()
    ch_summary_sylph      = channel.empty()
    ch_summary_kmarvel    = channel.empty()
    ch_summary_kmarvel_db = channel.empty()
    ch_summary_rgi        = channel.empty()
    ch_summary_rgi_kmer   = channel.empty()
    // run-level tables of other stages, laid out by file name in RESULTS_SUMMARY
    // (Nonpareil's per-sample tables come from QC; empty without --nonpareil)
    ch_summary_reports    = QC.out.nonpareil

    if ( params.taxonomic_profiler != "none" ) {
        TAXONOMY(
            ch_clean_reads,
            ch_reads_report,
            PREPARE_DATABASES.out.kraken_db,
            PREPARE_DATABASES.out.sourmash_db,
            PREPARE_DATABASES.out.sylph_db,
            PREPARE_DATABASES.out.sylph_taxonomy
        )
        ch_versions = ch_versions.mix(TAXONOMY.out.versions)
        ch_summary_tax_report = TAXONOMY.out.reads_report
        ch_summary_tax_tables = TAXONOMY.out.tables
        ch_summary_sylph      = TAXONOMY.out.sylph_profiles
    }

    //
    // ARG PREDICTION IN READS
    //
    if ( run_args_oap ) {
        ARGS_OAP(ch_clean_reads)
        // the SARG long table and the per-sample read, 16S and cell estimates
        ARGS_OAP_REPORT(
            ARGS_OAP.out.args_oap.map { _meta, dir -> dir }.collect(sort: true)
        )
        ch_versions = ch_versions.mix(
            ARGS_OAP.out.versions.first(),
            ARGS_OAP_REPORT.out.versions
        )
        // args_oap_long.tsv and args_oap_cells.tsv
        ch_summary_reports = ch_summary_reports.mix(ARGS_OAP_REPORT.out.reports.flatten())

        // every SARG hit mapped to its CARD ARO (argNorm); stage two writes no
        // blastout.filtered.txt for a sample without a SARG hit or without 16S
        ARGNORM_SARG(
            ARGS_OAP.out.args_oap
                .map { meta, dir -> [meta, dir.resolve('blastout.filtered.txt')] }
                .filter { _meta, hits -> hits.exists() },
            'argsoap'
        )
        ch_versions = ch_versions.mix(ARGNORM_SARG.out.versions.first())
        ch_summary_reports = ch_summary_reports.mix(ARGNORM_SARG.out.tsv.map { _meta, tsv -> tsv })
    }

    //
    // RGI AMR PREDICTION IN READS
    //
    if ( flagOn(params.rgi_prediction) ) {
        // Store rgi_card_db to allow reuse
        ch_rgi_db = PREPARE_DATABASES.out.rgi_card_db
            .ifEmpty { error "ERROR: no RGI CARD database. --custom_rgi_card_db must be an RGI database directory (the one rgi load wrote, with localDB/); without it RGI_LOAD loads CARD (--rgi_card_version)." }
        
        // RGI bwt: Align reads to CARD AMR alleles
        ch_rgi_bwt = RGI_BWT(
            ch_clean_reads,
            ch_rgi_db.collect()
        )
        ch_summary_rgi = ch_rgi_bwt.allele_mapping.map { _meta, file -> file }
        
        // RGI kmer: Pathogen-of-origin prediction. The k-mer database comes
        // with WildCARD, so the downloaded CARD-only database has none; a
        // --custom_rgi_card_db needs it loaded
        ch_rgi_kmer_json = channel.value([])
        // A custom database without the k-mer files for --rgi_kmer_size cannot
        // give a pathogen of origin: skip the step with a warning instead of
        // running RGI_KMER on every sample (a database built here is checked
        // by RGI_KMER itself, which also warns and skips)
        // The same two files RGI_KMER checks (modules/local/rgi_kmer/main.nf)
        def rgi_kmer_size = (params.rgi_kmer_size ?: 61) as Integer
        def kmer_files = ["${rgi_kmer_size}mer_database.json", "amr_${rgi_kmer_size}mer.txt"]
        def missing_kmer_files = params.custom_rgi_card_db && !params.custom_rgi_wildcard
            ? kmer_files.findAll { f ->
                def kf = file("${params.custom_rgi_card_db}/localDB/${f}")
                !(kf.exists() && kf.size() > 0)
            }
            : []
        if ( missing_kmer_files ) {
            log.warn "RGI pathogen of origin (rgi kmer_query) is skipped: ${params.custom_rgi_card_db}/localDB has no ${missing_kmer_files.join(' or ')} (load the WildCARD k-mer database with rgi load --kmer_database and --amr_kmers: docs/RGI_WILDCARD_USAGE.md, Manual CARD Database Preparation, step 4)"
        } else if ( params.custom_rgi_card_db || flagOn(params.rgi_include_wildcard) ) {
            ch_rgi_kmer = RGI_KMER(
                ch_rgi_bwt.bam,
                ch_rgi_db.collect()
            )
            ch_rgi_kmer_json = ch_rgi_kmer.kmer_json.map { _meta, file -> file }.collect(sort: true).ifEmpty([])
            ch_summary_rgi_kmer = ch_rgi_kmer.gene_predictions.map { _meta, file -> file }
            ch_versions = ch_versions.mix(ch_rgi_kmer.versions.first())
        } else {
            log.warn "RGI pathogen of origin (rgi kmer_query) is skipped: its k-mer database comes with WildCARD (--rgi_include_wildcard true)"
        }

        // Generate summary report
        RGI_REPORT(
            ch_rgi_bwt.allele_mapping.map { _meta, file -> file }.collect(sort: true),
            ch_rgi_bwt.gene_mapping.map { _meta, file -> file }.collect(sort: true),
            ch_rgi_kmer_json
        )
        ch_versions = ch_versions.mix(
            ch_rgi_bwt.versions.first(),
            RGI_REPORT.out.versions
        )
    }

    //
    // K-MARVEL AMR PREDICTION IN READS
    //
    if ( flagOn(params.kmarvel_prediction) ) {
        ch_kmarvel_db = PREPARE_DATABASES.out.kmarvel_db
            .ifEmpty { error "ERROR: no K-MARVEL database. --custom_kmarvel_db must be a directory with CARD_protein_all.fasta, metadata.tsv and snps.txt; without it FORMAT_KMARVEL_DB prepares the --kmarvel_db release." }

        // Assemble CARD ARGs from each sample's reads
        KMARVEL(
            ch_clean_reads,
            ch_kmarvel_db.collect()
        )

        // Merge the per-sample tables into study-level matrices
        KMARVEL_REPORT(
            KMARVEL.out.tsv.map { _meta, file -> file }.collect(sort: true)
        )
        ch_versions = ch_versions.mix(
            KMARVEL.out.versions.first(),
            KMARVEL_REPORT.out.versions
        )
        ch_summary_kmarvel    = KMARVEL.out.tsv.map { _meta, file -> file }
        ch_summary_kmarvel_db = ch_kmarvel_db
    }

    //
    // SUBWORKFLOW: Assembly
    //
    ch_contigs_meta  = channel.empty()
    ch_bam_meta      = channel.empty()
    ch_counting_bam  = channel.empty()
    ch_refined_bins  = channel.empty()
    ch_contig_bins   = channel.empty()   // [meta, <id>_contig_bins.tsv] when binning is on
    ch_gtdbtk_reports = channel.empty()  // <id>_gtdbtk_{bac120,ar53}.tsv when binning is on

    // pipeline_info/coassembly_groups.tsv: each sample's co-assembly group
    // (--coassembly_group_by only), read by the contig functional aggregation
    // and the summary
    ch_coassembly_groups = channel.value([])
    if ( coassembly_groups ) {
        ch_coassembly_groups = channel
            .of("sample\tgroup\n" + coassembly_groups.collect { sample, label -> "${sample}\t${label}\n" }.join(''))
            .collectFile(name: 'coassembly_groups.tsv', storeDir: "${params.output}/pipeline_info")
            .first()
        ch_summary_reports = ch_summary_reports.mix(ch_coassembly_groups)
    }

    if ( params.assembly_mode != "none" ) {
        ASSEMBLY(
            ch_clean_reads
        )

        ch_contigs_meta = ASSEMBLY.out.contigs_meta
        ch_bam_meta     = ASSEMBLY.out.bam_meta
        ch_counting_bam = ASSEMBLY.out.counting_bam
        ch_versions     = ch_versions.mix(ASSEMBLY.out.versions)
        ch_summary_reports = ch_summary_reports.mix(ASSEMBLY.out.stats, ASSEMBLY.out.filter_summary)
        // pipeline_info/empty_assemblies.tsv: the assemblies dropped before the
        // contig stages for want of contigs (roadmap Phase 21, RV10), written
        // only when there is one. The summary reads the same fact from
        // contig_filtering_summary.txt (contigs_kept 0)
        // a file left by an earlier run into the same --output would list
        // assemblies this run kept: remove it before this run writes its own
        def stale_empty = file("${params.output}/pipeline_info/empty_assemblies.tsv")
        if ( stale_empty.exists() ) {
            stale_empty.delete()
        }
        ASSEMBLY.out.empty_assemblies
            .collectFile(name: 'empty_assemblies.tsv', storeDir: "${params.output}/pipeline_info", sort: true,
                         seed: "assembly\tsamples\tcontigs_before_filter\tmin_length_bp\n")

        //
        // SUBWORKFLOW: Binning
        //
        if ( flagOn(params.include_binning) ) {
            //
            // SUBWORKFLOW: multi-sample coverage for MetaBAT2 (per-sample
            // assemblies, --multisample_binning)
            //
            ch_multisample_depth = channel.empty()
            if ( flagOn(params.multisample_binning) ) {
                MULTISAMPLE_COVERAGE(ch_clean_reads, ASSEMBLY.out.contigs_meta)
                ch_multisample_depth = MULTISAMPLE_COVERAGE.out.depth
                ch_versions = ch_versions.mix(MULTISAMPLE_COVERAGE.out.versions)
                // pipeline_info/multisample_groups.tsv: each sample's group (--multisample_group_by only)
                if ( params.multisample_group_by ) {
                    channel
                        .of("sample\tgroup\n" + multisample_groups.collect { sample, label -> "${sample}\t${label}\n" }.join(''))
                        .collectFile(name: 'multisample_groups.tsv', storeDir: "${params.output}/pipeline_info")
                }
            }

            BINNING(
                ASSEMBLY.out.bam,
                PREPARE_DATABASES.out.checkm2_db
                    .ifEmpty { error "ERROR: no CheckM2 database. --custom_checkm2_db must be the CheckM2 DIAMOND file (uniref100.KO.1.dmnd); without it the --checkm2_db release is downloaded." },
                PREPARE_DATABASES.out.gtdbtk_db
                    .ifEmpty { error "ERROR: no GTDB-Tk database. --custom_gtdbtk_db must be an unpacked GTDB-Tk R232 data directory; without it the --gtdbtk_db release is downloaded." },
                ch_counting_bam,
                ch_multisample_depth
            )
            ch_refined_bins = BINNING.out.refined_bins
            ch_versions = ch_versions.mix(BINNING.out.versions)

            ch_gtdbtk_reports = BINNING.out.gtdbtk.map { _meta, reports -> reports }.flatten()
            ch_summary_reports = ch_summary_reports.mix(
                BINNING.out.refined_quality.map { _meta, reports -> reports }.flatten(),
                ch_gtdbtk_reports,
                BINNING.out.bin_depth
            )

            //
            // MODULE: GUNC chimerism check of each assembly's refined bins
            // (roadmap Phase 16, G1), next to their CheckM2 report. A bin set
            // can be empty (Binette or SemiBin write only SKIPPED.txt when
            // nothing passes): those assemblies are skipped
            //
            if ( flagOn(params.gunc_prediction) ) {
                GUNC_RUN(
                    ch_refined_bins.filter { meta, bins ->
                        def has_bins = bins.listFiles().any { f -> f.name.endsWith('.fa') }
                        if ( !has_bins ) {
                            log.warn "No refined bins for ${meta.id}: skipping GUNC"
                        }
                        has_bins
                    },
                    PREPARE_DATABASES.out.gunc_db
                        .ifEmpty { error "ERROR: no GUNC database. --custom_gunc_db must be a GUNC DIAMOND file (.dmnd, under GUNC's own file name); without it the --gunc_db reference is downloaded." }
                        .first()
                )
                ch_summary_reports = ch_summary_reports.mix(GUNC_RUN.out.maxcss.map { _meta, table -> table })
                ch_versions = ch_versions.mix(GUNC_RUN.out.versions.first())
            }

            //
            // MODULES: run-level MAG dereplication (roadmap Phase 18b, B5):
            // galah over the refined MAGs of every assembly, then CoverM with
            // each sample's reads on the representatives. The clusters and the
            // abundance cover this run's samples only. Assemblies without
            // refined bins are left out; no task without any
            //
            if ( flagOn(params.dereplicate_mags) ) {
                GALAH_CLUSTER(
                    ch_refined_bins
                        .filter { _meta, bins -> bins.listFiles().any { f -> f.name.endsWith('.fa') } }
                        .map { meta, bins -> [meta.id, bins] }
                        .join(BINNING.out.refined_quality.map { meta, report -> [meta.id, report] })
                        .toSortedList { a, b -> a[0] <=> b[0] }
                        .filter { items -> items }
                        .map { items -> [items.collect { item -> item[0] }, items.collect { item -> item[1] }, items.collect { item -> item[2] }] }
                )
                // no representative (galah's quality filter kept no MAG): no abundance
                COVERM_GENOME(ch_clean_reads.combine(
                    GALAH_CLUSTER.out.representatives.filter { reps -> reps.listFiles().any { f -> f.name.endsWith('.fa') } }
                ))
                ch_summary_reports = ch_summary_reports.mix(
                    GALAH_CLUSTER.out.clusters,
                    COVERM_GENOME.out.abundance.map { _meta, table -> table }
                )
                ch_versions = ch_versions.mix(GALAH_CLUSTER.out.versions, COVERM_GENOME.out.versions.first())
            }

            //
            // MODULE: contig -> refined bin, for the bin columns of the
            // contig report (which adds the bin's GTDB-Tk classification) and
            // the bin-level ARG split (Phase 9b, L5 a / M8). From the bins
            // alone, so the split does not wait for the batched GTDB-Tk
            //
            if ( flagOn(params.contig_tax_and_arg) || flagOn(params.arg_bin_clustering) ) {
                // A bin set with no .fa (only SKIPPED.txt) gives a header-only table
                BIN_CONTIG_LABELS(ch_refined_bins)
                ch_contig_bins = BIN_CONTIG_LABELS.out.labels
                ch_versions = ch_versions.mix(BIN_CONTIG_LABELS.out.versions.first())
            }
        }
    }

    //
    // SHARED GENE CALLING ON CONTIGS
    // One Pyrodigal pass (metagenome mode, both assembly modes) whose FAA feeds
    // DeepARG (contig and bin level, M8) and whose FAA/GFF feed the functional
    // annotation branch (Q9).
    //
    ch_contig_proteins  = channel.empty()
    ch_contig_genes_gff = channel.empty()

    def run_contig_deeparg    = (flagOn(params.contig_tax_and_arg) || flagOn(params.arg_bin_clustering)) && params.assembly_mode != "none"
    def run_contig_functional = flagOn(params.contig_level_functional) && params.assembly_mode != "none"
    def run_contig_amrfinderplus = flagOn(params.amrfinderplus_prediction) && params.assembly_mode != "none"
    if ( run_contig_deeparg || run_contig_functional || run_contig_amrfinderplus ) {
        //
        // Run nf-core pyrodigal (NFCORE_PYRODIGAL) for contig ORF prediction
        // nf-core pyrodigal signature:
        //   input:  tuple val(meta), path(fasta) + val(output_format)
        //   output: tuple val(meta), path("*.faa.gz"), emit: faa
        //           tuple val(meta), path("*.gff.gz"), emit: annotations
        //
        NFCORE_PYRODIGAL(
            ch_contigs_meta,
            "gff"  // output_format
        )
        ch_contig_proteins  = NFCORE_PYRODIGAL.out.faa
        ch_contig_genes_gff = NFCORE_PYRODIGAL.out.annotations
        ch_versions = ch_versions.mix(NFCORE_PYRODIGAL.out.versions.first())
    }

    //
    // MODULE: MicrobeCensus average genome size on host-removed reads
    // (design doc Section 4.7). Sits outside the branch subworkflows because
    // both the contig and the read branch (T8) consume its output; the read
    // branch needs no assembly.
    // Failure is non-fatal (errorStrategy in config/modules.config): a failed
    // sample emits nothing here and falls back to TPM-only in aggregation.
    def run_microbecensus = flagOn(params.microbecensus)
    ch_ags = channel.empty()
    def run_read_functional   = params.read_level_functional != "none"
    if ( run_microbecensus && (run_contig_functional || run_read_functional) ) {
        MICROBECENSUS(ch_clean_reads)
        ch_ags = MICROBECENSUS.out.ags
        ch_versions = ch_versions.mix(MICROBECENSUS.out.versions.first())
        ch_summary_reports = ch_summary_reports.mix(MICROBECENSUS.out.ags.map { _meta, ags -> ags })
    }

    //
    // SUBWORKFLOW: Functional annotation — contig branch (eggNOG-mapper +
    // run_dbcan CAZy + featureCounts gene quantification) and/or MAG branch
    // (Bakta on refined bins). The branches are independent; each DB channel
    // is only demanded (.ifEmpty error) when its branch is on
    //
    if ( (flagOn(params.contig_level_functional) || flagOn(params.mag_level_functional)) && params.assembly_mode != "none" ) {
        // With functional_cazy off the dbCAN DB channel is legitimately empty
        // and the subworkflow never consumes it
        def run_functional_cazy = flagOn(params.contig_level_functional) && flagOn(params.functional_cazy)
        ch_dbcan_db = run_functional_cazy
            ? PREPARE_DATABASES.out.dbcan_db
                .ifEmpty { error "ERROR: no dbCAN database. --custom_dbcan_db must be a run_dbcan v5 database directory (CAZy.dmnd, dbCAN.hmm, ...); without it the --dbcan_db release is downloaded." }
            : channel.empty()
        ch_eggnog_db = flagOn(params.contig_level_functional)
            ? PREPARE_DATABASES.out.eggnog_db
                .ifEmpty { error "ERROR: no eggNOG database. --custom_eggnog_db must be an emapper-3.0 data directory (eggnog.db, eggnog_proteins.dmnd, ...); without it the --eggnog_db release is downloaded." }
            : channel.empty()
        ch_cog_def = flagOn(params.contig_level_functional)
            ? PREPARE_DATABASES.out.cog_def
                .ifEmpty { error "ERROR: no COG definitions table for --contig_level_functional. --custom_cog_db must be the COG definitions file (cog-24.def.tab layout); without it the --cog_db table is downloaded." }
            : channel.empty()
        ch_bakta_db = flagOn(params.mag_level_functional)
            ? PREPARE_DATABASES.out.bakta_db
                .ifEmpty { error "ERROR: no Bakta database. --custom_bakta_db must be a Bakta database directory (schema 6: version.json, amrfinderplus-db/, ...); without it the --bakta_db release is downloaded." }
            : channel.empty()
        FUNCTIONAL_ANNOTATION(
            ch_contig_proteins,
            ch_eggnog_db,
            ch_dbcan_db,
            ch_contig_genes_gff,
            ch_counting_bam,
            ch_ags,
            ch_refined_bins,
            ch_bakta_db,
            ch_cog_def,
            ch_coassembly_groups
        )
        ch_versions = ch_versions.mix(FUNCTIONAL_ANNOTATION.out.versions)
        // the contig branch's study tables (summary/; never merged with the read branch's) and per-sample
        // featureCounts summaries, and Bakta's per-MAG feature table and summary
        ch_summary_reports = ch_summary_reports.mix(
            FUNCTIONAL_ANNOTATION.out.function_abundance,
            FUNCTIONAL_ANNOTATION.out.annotated_fraction,
            FUNCTIONAL_ANNOTATION.out.gene_abundance,
            FUNCTIONAL_ANNOTATION.out.gene_counts_summary.map { _meta, summary -> summary },
            FUNCTIONAL_ANNOTATION.out.bakta_tsv.map { _meta, tsv -> tsv },
            FUNCTIONAL_ANNOTATION.out.bakta_txt.map { _meta, txt -> txt }
        )
    }

    //
    // SUBWORKFLOW: Read-level functional profiling (design doc Section 4.6),
    // one backend per run, independent of assembly; its read_* tables are
    // reported separately from the contig branch's
    //
    if ( run_read_functional ) {
        // the selected backend's database (only that one is provisioned)
        def ch_read_db = params.read_level_functional == 'woltka' ?
            PREPARE_DATABASES.out.woltka_db
                .ifEmpty { error "ERROR: no Woltka (WoLr2) database. --custom_woltka_db must be a WoLr2 mirror directory (databases/bowtie2/, proteins/, function/); without it the --woltka_db files are downloaded." } :
            params.read_level_functional == 'humann' ?
            PREPARE_DATABASES.out.humann_db
                .ifEmpty { error "ERROR: no HUMAnN database. --custom_humann_db must be a HUMAnN database root directory (chocophlan/, uniref/, utility_mapping/, metaphlan/); without it the --humann_db release is downloaded." } :
            PREPARE_DATABASES.out.superfocus_db
                .ifEmpty { error "ERROR: no SUPER-FOCUS database. --custom_superfocus_db must be the SUPER-FOCUS database root (the directory containing db/); without it the database is downloaded and built for --superfocus_aligner." }
        // the woltka backend maps WoLr2 COG ids to categories with the
        // contig branch's NCBI COG table (design doc Q14)
        def ch_read_cog_def = params.read_level_functional == 'woltka' ?
            PREPARE_DATABASES.out.cog_def
                .ifEmpty { error "ERROR: no COG definitions table for --read_level_functional woltka. --custom_cog_db must be the COG definitions file (cog-24.def.tab layout); without it the --cog_db table is downloaded." } :
            channel.empty()
        READ_FUNCTIONAL(
            ch_clean_reads,
            ch_read_db,
            ch_ags,
            ch_read_cog_def
        )
        ch_versions = ch_versions.mix(READ_FUNCTIONAL.out.versions)
        ch_summary_reports = ch_summary_reports.mix(
            READ_FUNCTIONAL.out.function_abundance,
            READ_FUNCTIONAL.out.annotated_fraction,
            READ_FUNCTIONAL.out.sample_summary
        )
    }

    //
    // MODULE: DeepARG on the assembly's Pyrodigal proteins, for the contig
    // table and the bin-level ARGs (M8: one run per assembly; per-bin runs
    // min-max scaled over the bin)
    //
    ch_contig_deeparg      = channel.empty()   // [meta, DeepARG outputs]
    ch_contig_deeparg_only = channel.empty()   // DeepARG outputs, for the run-level report
    if ( run_contig_deeparg ) {
        DEEPARG_CONTIGS(ch_contig_proteins.combine(PREPARE_DATABASES.out.deeparg_db
            .ifEmpty { error "ERROR: no DeepARG database. --custom_deeparg_db must be a DeepARG data directory (the one deeparg download_data writes); without it DOWNLOAD_DEEPARG_DB downloads it." }))
        ch_contig_deeparg      = DEEPARG_CONTIGS.out.deeparg
        ch_contig_deeparg_only = DEEPARG_CONTIGS.out.only_deeparg
        ch_versions = ch_versions.mix(DEEPARG_CONTIGS.out.versions.first())
        // every DeepARG hit mapped to its CARD ARO (argNorm); the bin hits are
        // rows of the same table, joined by gene id in the summary
        ARGNORM_DEEPARG(
            DEEPARG_CONTIGS.out.deeparg.map { meta, files ->
                [meta, [files].flatten().find { f -> f.name.endsWith('.out.mapping.ARG') }]
            },
            'deeparg'
        )
        ch_versions = ch_versions.mix(ARGNORM_DEEPARG.out.versions.first())
        ch_summary_reports = ch_summary_reports.mix(ARGNORM_DEEPARG.out.tsv.map { _meta, tsv -> tsv })
        // the hits' gene ids give each ARG gene's abundance per sample (gene_abundance.tsv)
        if ( flagOn(params.contig_level_functional) ) {
            ch_summary_reports = ch_summary_reports.mix(
                DEEPARG_CONTIGS.out.only_deeparg.flatten().filter { f -> f.name.endsWith('.mapping.ARG') })
        }
    }

    //
    // MODULE: AMRFinderPlus on the contigs (roadmap Phase 32b, CT1): nf-core
    // amrfinderplus/run, patched for combined mode (-n contigs -p proteins -g
    // GFF of the shared Pyrodigal calls), --plus. Its table is published;
    // argNorm maps it to CARD for the summary, and with --contig_tax_and_arg
    // its AMR rows join the contig table. Versions come on the topic channel
    //
    ch_contig_amrfinderplus = channel.empty()   // [meta, AMRFinderPlus table]
    if ( run_contig_amrfinderplus ) {
        NFCORE_AMRFINDERPLUS_RUN(
            ch_contigs_meta
                .filter { meta, contigs ->
                    def has_contigs = hasFastaRecord(contigs)
                    if ( !has_contigs ) {
                        log.warn "No contigs for ${meta.id}: skipping AMRFinderPlus"
                    }
                    has_contigs
                }
                .join(ch_contig_proteins)
                .join(ch_contig_genes_gff)
                // no organism (a metagenome), nucleotide FASTA + proteins + GFF
                .map { meta, contigs, faa, gff -> [meta, contigs, '', false, faa, gff] },
            PREPARE_DATABASES.out.amrfinderplus_db
                .ifEmpty { error "ERROR: no AMRFinderPlus database. --custom_amrfinderplus_db must be an indexed AMRFinderPlus database directory (AMRProt.fa and its BLAST files, AMR.LIB, version.txt, ...); without it the --amrfinderplus_db version is downloaded." }
                .first()
        )
        ch_contig_amrfinderplus = NFCORE_AMRFINDERPLUS_RUN.out.report
        ARGNORM_AMRFINDERPLUS(ch_contig_amrfinderplus, 'amrfinderplus')
        ch_versions = ch_versions.mix(ARGNORM_AMRFINDERPLUS.out.versions.first())
        ch_summary_reports = ch_summary_reports.mix(ARGNORM_AMRFINDERPLUS.out.tsv.map { _meta, tsv -> tsv })
    }

    //
    // MODULE: IntegronFinder on the contigs (roadmap Phase 32b, CT2): nf-core
    // integronfinder, default mode (--local-max found only weak CALINs in
    // Phase 32a). Its results are published and its .summary files go to the
    // summary (contig_integrons); with --contig_tax_and_arg its integron spans
    // add the integron columns to the contig table's ARG genes. Versions come on
    // the topic channel
    //
    ch_contig_integrons = channel.empty()   // .integrons tables, for the contig report
    def run_contig_integronfinder = flagOn(params.integronfinder_prediction) && params.assembly_mode != "none"
    if ( run_contig_integronfinder ) {
        NFCORE_INTEGRONFINDER(
            ch_contigs_meta.filter { meta, contigs ->
                def has_contigs = hasFastaRecord(contigs)
                if ( !has_contigs ) {
                    log.warn "No contigs for ${meta.id}: skipping IntegronFinder"
                }
                has_contigs
            }
        )
        ch_contig_integrons = NFCORE_INTEGRONFINDER.out.integrons.map { _meta, table -> table }
        ch_summary_reports = ch_summary_reports.mix(NFCORE_INTEGRONFINDER.out.summary.map { _meta, table -> table })
    }

    //
    // MODULE: ISEScan on the contigs that carry an ARG gene (roadmap Phase
    // 32b, CT3): on whole assemblies it costs about 26 h per Gbp at 8 CPUs
    // (Phase 32a), and the reports use only the distance from an ARG gene to
    // an IS element on the same contig. ARG_CONTIG_SUBSET takes the contigs
    // with a DeepARG hit or an AMRFinderPlus AMR row; an assembly without any
    // is skipped. Versions come on the topic channel
    //
    ch_contig_is = channel.empty()   // ISEScan .tsv tables, for the contig report
    def run_contig_isescan = flagOn(params.isescan_prediction) && params.assembly_mode != "none"
    if ( run_contig_isescan ) {
        // one table per contig ARG tool that ran: an assembly is emitted once it has them all (not when every
        // ARG task of the run is done), in file-name order, so -resume finds ARG_CONTIG_SUBSET and ISEScan cached
        def n_arg_tables = (run_contig_deeparg ? 1 : 0) + (run_contig_amrfinderplus ? 1 : 0)
        ch_arg_tables = ch_contig_deeparg
            .map { meta, files -> [meta, [files].flatten().find { f -> f.name.endsWith('.out.mapping.ARG') }] }
            .mix(ch_contig_amrfinderplus)
            .groupTuple(size: n_arg_tables, remainder: true, sort: { a, b -> a.name <=> b.name })
        ARG_CONTIG_SUBSET(ch_contigs_meta.join(ch_arg_tables))
        ch_versions = ch_versions.mix(ARG_CONTIG_SUBSET.out.versions.first())
        NFCORE_ISESCAN(
            ARG_CONTIG_SUBSET.out.contigs.filter { meta, contigs ->
                def has_contigs = hasFastaRecord(contigs)
                if ( !has_contigs ) {
                    log.info "No ARG-bearing contig in ${meta.id}: ISEScan skipped"
                }
                has_contigs
            }
        )
        ch_contig_is = NFCORE_ISESCAN.out.tsv.map { _meta, table -> table }
        ch_summary_reports = ch_summary_reports.mix(ch_contig_is)
    }

    //
    // MODULE: geNomad plasmid / virus / provirus classification of the
    // contigs (Phase 9b, L6 d; nf-core genomad/endtoend, 1.13.0 image set in
    // config/modules.config). Its summaries are published; with
    // --contig_tax_and_arg they also add the mobile_class columns to the
    // contig table. Versions come on the topic channel
    //
    ch_genomad_tables = channel.empty()
    if ( flagOn(params.genomad_prediction) && params.assembly_mode != "none" ) {
        // geNomad stops on a FASTA without sequences, which BBMAP writes when
        // every contig of a sample is below --bbmap_length. ASSEMBLY no longer
        // emits those (roadmap Phase 21, RV10); the check stays as a guard
        NFCORE_GENOMAD_ENDTOEND(
            ch_contigs_meta.filter { meta, contigs ->
                def has_contigs = hasFastaRecord(contigs)
                if ( !has_contigs ) {
                    log.warn "No contigs for ${meta.id}: skipping geNomad"
                }
                has_contigs
            },
            PREPARE_DATABASES.out.genomad_db
                .ifEmpty { error "ERROR: no geNomad database. --custom_genomad_db must be a geNomad database directory (genomad_db, version.txt, ...); without it the --genomad_db release is downloaded." }
                .map { db -> [[id: 'genomad_db'], db] }
                .first()
        )
        ch_genomad_tables = NFCORE_GENOMAD_ENDTOEND.out.aggregated_classification
            .mix(NFCORE_GENOMAD_ENDTOEND.out.plasmid_summary, NFCORE_GENOMAD_ENDTOEND.out.virus_summary)
            .map { _meta, table -> table }

        //
        // MODULE: CheckV quality of geNomad's virus contigs and proviruses
        // (roadmap Phase 16, G2); with --contig_tax_and_arg its columns join
        // the contig table next to geNomad's
        //
        if ( flagOn(params.checkv_prediction) ) {
            CHECKV_ENDTOEND(
                NFCORE_GENOMAD_ENDTOEND.out.virus_fasta,
                PREPARE_DATABASES.out.checkv_db
                    .ifEmpty { error "ERROR: no CheckV database. --custom_checkv_db must be a CheckV database directory (genome_db/, hmm_db/, README.txt); without it the --checkv_db release is downloaded." }
                    .first()
            )
            ch_genomad_tables = ch_genomad_tables.mix(CHECKV_ENDTOEND.out.quality_summary.map { _meta, table -> table })
            ch_versions = ch_versions.mix(CHECKV_ENDTOEND.out.versions.first())
        }
    }

    //
    // CONTIG-LEVEL TAXONOMY AND ARG PREDICTION
    //
    if ( flagOn(params.contig_tax_and_arg) && params.assembly_mode != "none" ) {
        // Metabuli classifies each contig (Phase 9b, replacing megablast
        // against nt); its calls give the report's ranks and, as a hits file,
        // BlobTools' tables and plots
        METABULI_CLASSIFY(
            ch_contigs_meta,
            PREPARE_DATABASES.out.metabuli_db
                .ifEmpty { error "ERROR: no Metabuli database. --custom_metabuli_db must be a Metabuli database directory (db.parameters, diffIdx, info, taxonomyDB, nodes.dmp, names.dmp); without it the --metabuli_db release is downloaded." }
                .first()
        )
        //
        // Run nf-core SAMTOOLS_INDEX for BAM indexing
        // nf-core SAMTOOLS_INDEX signature:
        //   input:  tuple val(meta), path(input)
        //   output: tuple val(meta), path("*.{bai,csi,crai}"), emit: index
        //   (version on the versions topic)
        //
        NFCORE_SAMTOOLS_INDEX(ch_bam_meta)
        
        // Join BAM with its index for BLOBTOOLS compatibility
        // BLOBTOOLS expects: tuple val(meta), path(bam), path(bam_bai)
        ch_index_bam = ch_bam_meta
            .join(NFCORE_SAMTOOLS_INDEX.out.index)
        // BlobTools' nodesDB from the Metabuli database's [nodes.dmp,
        // names.dmp], parsed once and read by every sample's task
        BLOBTOOLS_NODESDB(PREPARE_DATABASES.out.metabuli_taxdump.first())
        ch_blob_table = BLOBTOOLS(
            METABULI_CLASSIFY.out.hits
                .join(ch_contigs_meta)
                .map { meta, hits, contigs -> [meta, contigs, hits] }
                .join(ch_index_bam),
            BLOBTOOLS_NODESDB.out.nodesdb
        )
        BLOBPLOT(ch_blob_table.only_blob.collect(sort: true))

        ch_arg_contig_data = ARG_CONTIG_LEVEL_REPORT(
            ch_contig_deeparg_only
                .concat(
                    ch_blob_table.only_blob,
                    METABULI_CLASSIFY.out.classifications.map { _meta, calls -> calls },
                    ch_contig_bins.map { _meta, labels -> labels },
                    ch_gtdbtk_reports,
                    // geNomad's tables, AMRFinderPlus' AMR rows,
                    // IntegronFinder's integrons and ISEScan's IS elements, and
                    // the Pyrodigal GFF for the ARG genes' coordinates
                    // (proviruses, integrons, IS distances;
                    // AMRFinderPlus rows called from the contig sequence)
                    ch_genomad_tables,
                    ch_contig_amrfinderplus.map { _meta, table -> table },
                    ch_contig_integrons,
                    ch_contig_is,
                    flagOn(params.genomad_prediction) || run_contig_amrfinderplus || run_contig_integronfinder || run_contig_isescan
                        ? ch_contig_genes_gff.map { _meta, gff -> gff }
                        : channel.empty()
                )
                .collect(sort: true)
        )
        ARG_BLOBPLOT(ch_arg_contig_data.arg_reports)
        // the summary's arg_contig_mobile (ARGs on geNomad's plasmids,
        // viruses and proviruses) reads the contig table
        ch_summary_reports = ch_summary_reports.mix(ch_arg_contig_data.arg_reports)

        ch_versions = ch_versions.mix(
            METABULI_CLASSIFY.out.versions.first(),
            BLOBTOOLS_NODESDB.out.versions,
            BLOBTOOLS.out.versions.first(),
            BLOBPLOT.out.versions,
            ARG_CONTIG_LEVEL_REPORT.out.versions,
            ARG_BLOBPLOT.out.versions
        )
    }

    //
    // ARG PREDICTION IN BINS AND CLUSTERING
    //
    if ( flagOn(params.arg_bin_clustering) && flagOn(params.include_binning) ) {
        // DEEPARG_CONTIGS' hits and the Pyrodigal proteins split by bin (M8),
        // in the per-bin layout ARG_FASTA_FORMATTER reads; a sample without
        // refined bins has nothing to cluster
        BIN_ARG_SPLIT(
            ch_contig_bins
                .join(ch_contig_proteins)
                .join(ch_contig_deeparg.map { meta, files ->
                    [meta, [files].flatten().find { f -> f.name.endsWith('.out.mapping.ARG') }]
                })
        )
        // ARG_FASTA_FORMATTER writes nothing (a missing output) for a sample
        // without a hit in any bin: keep the samples with at least one hit
        // (a .mapping.ARG with more than its header line)
        ARG_FASTA_FORMATTER(
            BIN_ARG_SPLIT.out.bin_args
                .filter { meta, _proteins, deeparg ->
                    def has_hits = deeparg.listFiles().any { f -> f.withReader { reader -> reader.readLine() != null && reader.readLine() != null } }
                    if ( !has_hits ) {
                        log.info "No bin-level ARG hits for ${meta.id}: nothing to cluster"
                    }
                    has_hits
                }
        )
        ch_arg_fasta = ARG_FASTA_FORMATTER.out.arg_reports
        CLUSTERING(ch_arg_fasta.collect(sort: true))
        ch_summary_reports = ch_summary_reports.mix(CLUSTERING.out.clusters.flatten())

        ch_versions = ch_versions.mix(
            BIN_ARG_SPLIT.out.versions.first(),
            ARG_FASTA_FORMATTER.out.versions.first(),
            CLUSTERING.out.versions
        )
    }

    //
    // Aggregate software versions -> pipeline_info/software_versions.yml:
    // the versions.yml files mixed into ch_versions plus the [process, tool,
    // version] tuples nf-core modules emit on the 'versions' topic (a module
    // that emits the topic is not also mixed into ch_versions)
    //
    SOFTWARE_VERSIONS( ch_versions, channel.topic('versions') )
    ch_software_versions = SOFTWARE_VERSIONS.out

    //
    // MODULE: Run-level summary (00_summary/): tables, Excel workbook,
    // figures, HTML and PDF reports, README and LLM guide of every stage that
    // ran (QC, taxonomy, read-level ARG, read functional, MicrobeCensus,
    // assembly, MAGs with GUNC and dereplication, contig ARGs, bin ARG
    // clusters, contig functional; bin/summary_catalog.py lists them). It
    // reads the aggregated software_versions.yml, so its own versions.yml is
    // not part of that file.
    //
    if ( flagOn(params.results_summary) ) {
        // the CARD metadata (K-MARVEL database) for argNorm's ARGs-OAP / DeepARG
        // mapping when K-MARVEL itself did not run
        if ( !flagOn(params.kmarvel_prediction) && argNormCardNeeded() ) {
            ch_summary_kmarvel_db = PREPARE_DATABASES.out.kmarvel_db
        }
        // the profiler's Reads_report.csv adds the classified fraction
        // (TAXONOMY_REPORT's output is already a value channel)
        ch_summary_reads_report = params.taxonomic_profiler != 'none'
            ? ch_summary_tax_report
            : ch_reads_report.flatten().filter { report -> report.name.endsWith('.csv') }.first()
        // assets/report goes in with a hash of its files' contents: a directory input is cached by its own path,
        // size and mtime, so without it an edited template, style or reference would not rerun the summary on -resume
        def report_assets = file("${projectDir}/assets/report", checkIfExists: true)
        def report_assets_hash = files("${report_assets}/**", type: 'file')
            .collect { f -> "${report_assets.relativize(f)} ${f.bytes.md5()}" }
            .sort()
            .join('\n')
            .md5()
        RESULTS_SUMMARY(
            ch_summary_reads_report,
            QC.out.fastp_json.toSortedList { a, b -> a.name <=> b.name },
            ch_summary_tax_tables.toSortedList { a, b -> a.name <=> b.name },
            ch_summary_sylph.toSortedList { a, b -> a.name <=> b.name },
            ch_summary_kmarvel.toSortedList { a, b -> a.name <=> b.name },
            ch_summary_kmarvel_db.toList(),
            ch_summary_rgi.toSortedList { a, b -> a.name <=> b.name },
            ch_summary_rgi_kmer.toSortedList { a, b -> a.name <=> b.name },
            ch_software_versions,
            params.sample_metadata ? file(params.sample_metadata, checkIfExists: true) : [],
            params.card_prevalence ? file(params.card_prevalence, checkIfExists: true) : [],
            file(params.arg_priority_table, checkIfExists: true),
            file(params.summary_watchlist, checkIfExists: true),
            [report_assets, report_assets_hash],
            ch_summary_reports.toSortedList { a, b -> a.name <=> b.name }
        )
    }

    //
    // COMPLETION HANDLERS
    // Registered at the end of the workflow body (strict syntax disallows
    // top-level handlers): a validation error() above throws before these run,
    // so they do not fire on startup failures — same behavior as before.
    //
    workflow.onComplete = {
        def msg = """\
            Pipeline execution summary
            ---------------------------
            Completed at : ${workflow.complete}
            Duration     : ${workflow.duration}
            Success      : ${workflow.success}
            Exit status  : ${workflow.exitStatus}
            Work dir     : ${workflow.workDir}
            Output dir   : ${params.output}
            """
            .stripIndent()

        log.info msg

        if (workflow.success) {
            log.info "\u001B[32m========================================\u001B[0m"
            log.info "\u001B[32m  Pipeline completed successfully!\u001B[0m"
            log.info "\u001B[32m========================================\u001B[0m"
        } else {
            log.error "\u001B[31m========================================\u001B[0m"
            log.error "\u001B[31m  Pipeline completed with errors\u001B[0m"
            log.error "\u001B[31m========================================\u001B[0m"
        }
    }

    workflow.onError = {
        log.error "Pipeline failed. Check error message above or in ${params.output}/pipeline_info/"
    }
}
