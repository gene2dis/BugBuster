/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PREPARE DATABASES SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Provides every database the enabled stages need: a --custom_* path as
    given, or the registry entry of config/databases.config downloaded and
    formatted once and stored under <databases_dir>/<database>/<key>/
    (storeDir, config/modules.config). The decontamination index combines
    phiX and the host genome(s) into one bwa-mem3 or Bowtie2 index
----------------------------------------------------------------------------------------
*/

include { FORMAT_KRAKEN_DB        } from '../../modules/local/format_db/main'
include { FORMAT_SYLPH_DB         } from '../../modules/local/format_db/main'
include { FORMAT_SYLPH_TAXONOMY   } from '../../modules/local/format_db/main'
include { FORMAT_MOTUS_DB         } from '../../modules/local/format_db/main'
include { FORMAT_METABULI_DB      } from '../../modules/local/format_db/main'
include { FORMAT_GENOMAD_DB       } from '../../modules/local/format_db/main'
include { DOWNLOAD_DEEPARG_DB     } from '../../modules/local/format_db/main'
include { FORMAT_CHECKM2_DB       } from '../../modules/local/format_db/main'
include { FORMAT_GUNC_DB          } from '../../modules/local/format_db/main'
include { FORMAT_CHECKV_DB        } from '../../modules/local/format_db/main'
include { FORMAT_PANRES_DB             } from '../../modules/local/format_db/main'
include { PANRES_METAL_BIOCIDE         } from '../../modules/local/panres_metal_biocide/main'
include { FORMAT_AMRFINDERPLUS_DB } from '../../modules/local/format_db/main'
include { FORMAT_EGGNOG_DB        } from '../../modules/local/format_db/main'
include { FORMAT_DBCAN_DB         } from '../../modules/local/format_db/main'
include { FORMAT_BAKTA_DB         } from '../../modules/local/format_db/main'
include { FORMAT_WOLTKA_DB        } from '../../modules/local/format_db/main'
include { FORMAT_SUPERFOCUS_DB    } from '../../modules/local/format_db/main'
include { FORMAT_HUMANN_DB        } from '../../modules/local/format_db/main'
include { FORMAT_COG_DB           } from '../../modules/local/format_db/main'
include { DOWNLOAD_GTDBTK_DB      } from '../../modules/local/format_db/main'
include { SOURMASH_TAX_PREPARE    } from '../../modules/local/format_db/main'
include { FORMAT_KMARVEL_DB       } from '../../modules/local/format_db/main'
include { RGI_LOAD                } from '../../modules/local/rgi_load/main'
include { RGI_LOAD_WILDCARD       } from '../../modules/local/rgi_load_wildcard/main'
include { BOWTIE2_BUILD_COMBINED  } from '../../modules/local/bowtie2_build_combined/main'
include { BWAMEM3_BUILD_COMBINED  } from '../../modules/local/bwamem3_build_combined/main'
include { contigAmrfinderplusOn; flagOn; textOf; taxonomicProfilers; sourmashCustomFiles; argNormCardNeeded; hostRefDb; phixRefDb } from './utils_params'

// The versions file a database process stores with its database (re-emitted
// when the store is reused), or, for a store built before the processes wrote
// one (roadmap Phase 29, CL1; issue #24), a line in software_versions.yml that
// says the versions were not recorded: the store is reused all the same
def storedVersions(versions, process) {
    return versions.ifEmpty { [ "PREPARE_DATABASES:${process}".toString(), 'versions', 'not recorded (database stored by an earlier run)' ] }
}

workflow PREPARE_DATABASES {
    
    main:
    // Initialize empty channels
    ch_kraken_db        = channel.empty()
    ch_sourmash_db      = channel.empty()
    ch_sylph_db         = channel.empty()
    ch_sylph_taxonomy   = channel.empty()
    ch_motus_db         = channel.empty()
    ch_deeparg_db       = channel.empty()
    ch_metabuli_db      = channel.empty()
    ch_metabuli_taxdump = channel.empty()
    ch_genomad_db       = channel.empty()
    ch_checkv_db        = channel.empty()
    ch_amrfinderplus_db = channel.empty()
    ch_panres_mb = channel.empty()   // [metal / biocide proteins, labels]
    ch_gtdbtk_db        = channel.empty()
    ch_checkm2_db       = channel.empty()
    ch_gunc_db          = channel.empty()
    ch_rgi_card_db      = channel.empty()
    ch_kmarvel_db       = channel.empty()
    ch_eggnog_db        = channel.empty()
    ch_dbcan_db         = channel.empty()
    ch_bakta_db         = channel.empty()
    ch_woltka_db        = channel.empty()
    ch_superfocus_db    = channel.empty()
    ch_humann_db        = channel.empty()
    ch_cog_def          = channel.empty()
    ch_versions         = channel.empty()

    //
    // Kraken2 database
    //
    if ( 'kraken2' in taxonomicProfilers(params.taxonomic_profiler) ) {
        if ( params.custom_kraken_db ) {
            ch_kraken_db = channel.fromPath(textOf(params.custom_kraken_db), checkIfExists: true)
        } else {
            ch_kraken_ref = channel.fromList(params.kraken_ref_db[params.kraken2_db]["url"])
            ch_kraken_db = FORMAT_KRAKEN_DB(ch_kraken_ref).kraken_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_KRAKEN_DB.out.versions, 'FORMAT_KRAKEN_DB'))
        }
        // The database release, which no Kraken2 versions entry records
        // (review R2-08): the registry's dbversion, or the custom database's
        // name. A [process, tool, version] tuple, read by SOFTWARE_VERSIONS
        ch_versions = ch_versions.mix(channel.of([ 'PREPARE_DATABASES', 'kraken2_db',
            params.custom_kraken_db ? "custom (${file(textOf(params.custom_kraken_db)).name})" : params.kraken_ref_db[params.kraken2_db]["dbversion"] ]))
    }

    //
    // Sourmash database
    //
    if ( 'sourmash' in taxonomicProfilers(params.taxonomic_profiler) ) {
        if ( params.custom_sourmash_db ) {
            // Custom database: expect list with [kmer_db, lineages_file]
            ch_sourmash_files = channel.fromList(sourmashCustomFiles())
                .map { filepath -> file(filepath, checkIfExists: true) }
                .collect()
            
            ch_sourmash_kmer = ch_sourmash_files.map { files -> files[0] }
            ch_sourmash_lineages = ch_sourmash_files.map { files -> files[1] }
        } else {
            // Reference database: download both k-mer and lineages files
            ch_sourmash_files = channel.fromList(params.sourmash_ref_db[params.sourmash_db]["url"])
                .map { filepath -> file(filepath) }
                .collect()
            
            ch_sourmash_kmer = ch_sourmash_files.map { files -> files[0] }
            ch_sourmash_lineages = ch_sourmash_files.map { files -> files[1] }
        }
        
        ch_versions = ch_versions.mix(channel.of([ 'PREPARE_DATABASES', 'sourmash_db',
            params.custom_sourmash_db ? "custom (${file(sourmashCustomFiles()[0]).name})" : params.sourmash_ref_db[params.sourmash_db]["dbversion"] ]))

        // Prepare taxonomy database ONCE (not per-sample)
        SOURMASH_TAX_PREPARE(ch_sourmash_lineages)
        ch_sourmash_tax_db = SOURMASH_TAX_PREPARE.out.tax_db
        ch_versions = ch_versions.mix(SOURMASH_TAX_PREPARE.out.versions)
        
        // Combine k-mer DB and prepared taxonomy DB for downstream use
        ch_sourmash_db = ch_sourmash_kmer
            .combine(ch_sourmash_tax_db)
            .collect()
    }

    //
    // Sylph database + the sylph-tax taxonomy metadata of the same release:
    // both local (main.nf requires the two custom paths together) or both
    // downloaded from the --sylph_db registry entry
    //
    if ( 'sylph' in taxonomicProfilers(params.taxonomic_profiler) ) {
        if ( params.custom_sylph_db ) {
            ch_sylph_db       = channel.fromPath(textOf(params.custom_sylph_db), checkIfExists: true)
            ch_sylph_taxonomy = channel.fromPath(textOf(params.custom_sylph_taxonomy), checkIfExists: true)
        } else {
            FORMAT_SYLPH_DB(params.sylph_ref_db[params.sylph_db]["url"][0])
            FORMAT_SYLPH_TAXONOMY(params.sylph_ref_db[params.sylph_db]["url"][1])
            ch_sylph_db       = FORMAT_SYLPH_DB.out.db
            ch_sylph_taxonomy = FORMAT_SYLPH_TAXONOMY.out.taxonomy
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_SYLPH_DB.out.versions, 'FORMAT_SYLPH_DB'))
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_SYLPH_TAXONOMY.out.versions, 'FORMAT_SYLPH_TAXONOMY'))
        }
    }

    //
    // mOTUs marker gene database: a local directory (the parent of db_mOTU/;
    // main.nf checks its layout) or the --motus_db registry entry
    //
    if ( 'motus' in taxonomicProfilers(params.taxonomic_profiler) ) {
        if ( params.custom_motus_db ) {
            ch_motus_db = channel.fromPath(textOf(params.custom_motus_db), type: 'dir', checkIfExists: true)
        } else {
            ch_motus_db = FORMAT_MOTUS_DB(channel.of(params.motus_db)).motus_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_MOTUS_DB.out.versions, 'FORMAT_MOTUS_DB'))
        }
    }

    //
    // Combined decontamination index (PhiX + host) for QC
    //
    if ( flagOn(params.quality_control) ) {
        if ( params.custom_decontamination_index ) {
            // Pre-built combined index; main.nf checked at launch that it
            // matches --read_aligner
            ch_decontamination_index = channel.fromPath(textOf(params.custom_decontamination_index), checkIfExists: true)
        } else {
            // Collect FASTA file paths into lists
            def phix_files = params.custom_phiX_fasta ? 
                [textOf(params.custom_phiX_fasta)] : 
                phixRefDb()[textOf(params.phiX_index)]["url"]
            
            // --custom_host_fasta takes one FASTA or a comma-separated list
            // (several host genomes go into the one combined index)
            def host_files = params.custom_host_fasta ?
                params.custom_host_fasta.toString().tokenize(',')*.trim().findAll { f -> f } :
                hostRefDb()[textOf(params.host_db)]["url"]
            
            // Combine lists and create single channel
            def all_fasta_files = phix_files + host_files

            // These entries must be genome FASTA (optionally gzipped) — a prebuilt
            // bowtie2 index cannot be concatenated and rebuilt
            def non_fasta = all_fasta_files.findAll { f ->
                f.toString() ==~ /.*\.(zip|bt2l?|tar|tar\.gz|tgz)$/
            }
            if ( non_fasta ) {
                error "Decontamination references must be genome FASTA files, but got: ${non_fasta.join(', ')}. " +
                      "To use a pre-built index (Bowtie2, or bwa-mem3/bwa-mem2 under --read_aligner bwamem3), pass it via --custom_decontamination_index instead."
            }

            // Build combined index from all FASTA files
            def ch_contaminant_fasta = channel.fromList(all_fasta_files).map { filepath -> file(filepath) }.collect()
            if ( params.read_aligner == 'bwamem3' ) {
                BWAMEM3_BUILD_COMBINED(ch_contaminant_fasta, "contaminants")
                ch_decontamination_index = BWAMEM3_BUILD_COMBINED.out.index
                ch_versions = ch_versions.mix(BWAMEM3_BUILD_COMBINED.out.versions)
            } else {
                BOWTIE2_BUILD_COMBINED(ch_contaminant_fasta, "contaminants")
                ch_decontamination_index = BOWTIE2_BUILD_COMBINED.out.index
                ch_versions = ch_versions.mix(BOWTIE2_BUILD_COMBINED.out.versions)
            }
        }
    } else {
        ch_decontamination_index = channel.empty()
    }

    //
    // DeepARG for contig-level analysis and/or bin-level ARG clustering
    //
    if ( flagOn(params.contig_tax_and_arg) || flagOn(params.arg_bin_clustering) ) {
        if ( params.custom_deeparg_db ) {
            ch_deeparg_db = channel.fromPath(textOf(params.custom_deeparg_db), checkIfExists: true)
        } else {
            DOWNLOAD_DEEPARG_DB()
            ch_deeparg_db = DOWNLOAD_DEEPARG_DB.out.deeparg_db
            ch_versions = ch_versions.mix(DOWNLOAD_DEEPARG_DB.out.versions)
        }
    }

    //
    // Metabuli database for contig-level taxonomy. BLOBTOOLS reads the
    // taxdump the database was built with (nodes.dmp and names.dmp, together
    // at the top level or in one subdirectory, e.g. refseq_standard's
    // ncbi-taxdump/), so every taxid Metabuli reports resolves
    //
    if ( flagOn(params.contig_tax_and_arg) ) {
        if ( params.custom_metabuli_db ) {
            ch_metabuli_db = channel.fromPath(textOf(params.custom_metabuli_db), type: 'dir', checkIfExists: true)
        } else {
            ch_metabuli_ref = channel.fromList(params.metabuli_ref_db[params.metabuli_db]["url"])
            ch_metabuli_db = FORMAT_METABULI_DB(ch_metabuli_ref).metabuli_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_METABULI_DB.out.versions, 'FORMAT_METABULI_DB'))
        }
        // Both files from one directory: the database's top level, else its
        // only subdirectory holding both (two candidates is an error, not a
        // guess: nodes and names of different taxdumps would mismatch)
        ch_metabuli_taxdump = ch_metabuli_db
            .map { db ->
                def has_both = { dir -> dir.resolve('nodes.dmp').exists() && dir.resolve('names.dmp').exists() }
                def taxdump_dir = has_both.call(db) ? db : null
                if ( taxdump_dir == null ) {
                    def subdirs = (db.listFiles() ?: []).findAll { f -> f.isDirectory() && has_both.call(f) }.sort { f -> f.name }
                    if ( subdirs.size() > 1 ) {
                        error("ERROR: several taxdumps in the Metabuli database ${db} (${subdirs*.name.join(', ')}): keep only the one the database was built with")
                    }
                    taxdump_dir = subdirs ? subdirs[0] : null
                }
                if ( taxdump_dir == null ) {
                    error("ERROR: no nodes.dmp and names.dmp in the Metabuli database ${db} (or one directory down): BlobTools needs the taxdump the database was built with")
                }
                [taxdump_dir.resolve('nodes.dmp'), taxdump_dir.resolve('names.dmp')]
            }
    }

    //
    // geNomad database for plasmid / virus classification of the contigs
    // (pinned release; geNomad's own download-database floats to the latest)
    //
    if ( flagOn(params.genomad_prediction) ) {
        if ( params.custom_genomad_db ) {
            ch_genomad_db = channel.fromPath(textOf(params.custom_genomad_db), type: 'dir', checkIfExists: true)
        } else {
            ch_genomad_db = FORMAT_GENOMAD_DB(channel.of(params.genomad_db)).genomad_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_GENOMAD_DB.out.versions, 'FORMAT_GENOMAD_DB'))
        }
    }

    //
    // CheckV database for the quality of geNomad's virus calls (pinned
    // release; CheckV's own download_database floats to the latest)
    //
    if ( flagOn(params.checkv_prediction) ) {
        if ( params.custom_checkv_db ) {
            ch_checkv_db = channel.fromPath(textOf(params.custom_checkv_db), type: 'dir', checkIfExists: true)
        } else {
            ch_checkv_db = FORMAT_CHECKV_DB(channel.of(params.checkv_db)).checkv_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_CHECKV_DB.out.versions, 'FORMAT_CHECKV_DB'))
        }
    }
    // AMRFinderPlus on the contigs: the pinned database version, indexed in
    // the tool's image (its version is reported by NFCORE_AMRFINDERPLUS_RUN)
    if ( contigAmrfinderplusOn() ) {
        if ( params.custom_amrfinderplus_db ) {
            ch_amrfinderplus_db = channel.fromPath(textOf(params.custom_amrfinderplus_db), type: 'dir', checkIfExists: true)
        } else {
            ch_amrfinderplus_db = FORMAT_AMRFINDERPLUS_DB(channel.of(params.amrfinderplus_db)).amrfinderplus_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_AMRFINDERPLUS_DB.out.versions, 'FORMAT_AMRFINDERPLUS_DB'))
        }
    }
    // Metal / biocide genes on the contigs or the reads: PanRes's files (the
    // pinned Zenodo record, or a directory of them), then their metal / biocide
    // proteins and labels, written in the run from either
    if ( flagOn(params.metal_biocide_contigs) || flagOn(params.metal_biocide_reads) ) {
        if ( params.custom_panres_db ) {
            ch_panres_db = channel.fromPath(textOf(params.custom_panres_db), type: 'dir', checkIfExists: true)
        } else {
            ch_panres_db = FORMAT_PANRES_DB(channel.of(params.panres_db)).panres_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_PANRES_DB.out.versions, 'FORMAT_PANRES_DB'))
        }
        PANRES_METAL_BIOCIDE(ch_panres_db)
        ch_panres_mb = PANRES_METAL_BIOCIDE.out.subset
        ch_versions = ch_versions.mix(PANRES_METAL_BIOCIDE.out.versions)
        ch_versions = ch_versions.mix(channel.of([ 'PREPARE_DATABASES', 'panres_db',
            params.custom_panres_db ? "custom (${file(textOf(params.custom_panres_db)).name})" : params.panres_ref_db[params.panres_db]["dbversion"] ]))
    }

    //
    // GTDB-TK and CheckM2 databases for binning
    //
    if ( flagOn(params.include_binning) ) {
        if ( params.custom_gtdbtk_db ) {
            ch_gtdbtk_db = channel.fromPath(textOf(params.custom_gtdbtk_db), checkIfExists: true)
        } else {
            ch_gtdbtk_ref = channel.fromList(params.gtdbtk_ref_db[params.gtdbtk_db]["url"])
            ch_gtdbtk_db = DOWNLOAD_GTDBTK_DB(ch_gtdbtk_ref).gtdbtk_db
            ch_versions = ch_versions.mix(storedVersions(
                DOWNLOAD_GTDBTK_DB.out.versions, 'DOWNLOAD_GTDBTK_DB'))
        }

        if ( params.custom_checkm2_db ) {
            ch_checkm2_db = channel.fromPath(textOf(params.custom_checkm2_db), checkIfExists: true)
        } else {
            ch_checkm2_ref = channel.fromList(params.checkm2_ref_db[params.checkm2_db]["url"])
            ch_checkm2_db = FORMAT_CHECKM2_DB(ch_checkm2_ref).checkm2_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_CHECKM2_DB.out.versions, 'FORMAT_CHECKM2_DB'))
        }
        // GTDB-Tk and CheckM2 database releases, as for Kraken2 above
        ch_versions = ch_versions.mix(channel.of(
            [ 'PREPARE_DATABASES', 'gtdbtk_db',
              params.custom_gtdbtk_db ? "custom (${file(textOf(params.custom_gtdbtk_db)).name})" : params.gtdbtk_ref_db[params.gtdbtk_db]["dbversion"] ],
            [ 'PREPARE_DATABASES', 'checkm2_db',
              params.custom_checkm2_db ? "custom (${file(textOf(params.custom_checkm2_db)).name})" : params.checkm2_ref_db[params.checkm2_db]["dbversion"] ]
        ))
    }

    //
    // GUNC's DIAMOND reference for the chimerism check of the refined MAGs
    //
    if ( flagOn(params.gunc_prediction) ) {
        if ( params.custom_gunc_db ) {
            ch_gunc_db = channel.fromPath(textOf(params.custom_gunc_db), type: 'file', checkIfExists: true)
        } else {
            ch_gunc_db = FORMAT_GUNC_DB(channel.of(params.gunc_db)).gunc_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_GUNC_DB.out.versions, 'FORMAT_GUNC_DB'))
        }
    }

    //
    // eggNOG 7 data for contig-level functional annotation (eggNOG-mapper v3)
    //
    if ( flagOn(params.contig_level_functional) ) {
        if ( params.custom_eggnog_db ) {
            ch_eggnog_db = channel.fromPath(textOf(params.custom_eggnog_db), checkIfExists: true)
        } else {
            ch_eggnog_ref = channel.fromList(params.eggnog_ref_db[params.eggnog_db]["url"])
            ch_eggnog_db = FORMAT_EGGNOG_DB(ch_eggnog_ref).eggnog_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_EGGNOG_DB.out.versions, 'FORMAT_EGGNOG_DB'))
        }
    }

    //
    // NCBI COG definitions table: maps the COG ids eggNOG 7 writes into
    // COG_category (design doc Q16) and the WoLr2 ko-to-cog COG ids of the
    // Woltka read backend (Q14) to COG functional-category letters
    //
    if ( flagOn(params.contig_level_functional) || params.read_level_functional == 'woltka' ) {
        if ( params.custom_cog_db ) {
            ch_cog_def = channel.fromPath(textOf(params.custom_cog_db), checkIfExists: true)
        } else {
            ch_cog_ref = channel.fromList(params.cog_ref_db[params.cog_db]["url"])
            ch_cog_def = FORMAT_COG_DB(ch_cog_ref).cog_def
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_COG_DB.out.versions, 'FORMAT_COG_DB'))
        }
    }

    //
    // dbCAN database for contig-level CAZy annotation (run_dbcan v5)
    //
    if ( flagOn(params.contig_level_functional) && flagOn(params.functional_cazy) ) {
        if ( params.custom_dbcan_db ) {
            ch_dbcan_db = channel.fromPath(textOf(params.custom_dbcan_db), checkIfExists: true)
        } else {
            ch_dbcan_ref = channel.fromList(params.dbcan_ref_db[params.dbcan_db]["url"])
            ch_dbcan_db = FORMAT_DBCAN_DB(ch_dbcan_ref).dbcan_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_DBCAN_DB.out.versions, 'FORMAT_DBCAN_DB'))
        }
    }

    //
    // Bakta database for MAG-level functional annotation (design doc
    // Section 4.5). Full vs light is the user's explicit --bakta_db choice,
    // recorded in provenance via the DB_VERSION file; low_disk never
    // switches it (Q10)
    //
    if ( flagOn(params.mag_level_functional) ) {
        if ( params.custom_bakta_db ) {
            ch_bakta_db = channel.fromPath(textOf(params.custom_bakta_db), checkIfExists: true)
        } else {
            ch_bakta_ref = channel.fromList(params.bakta_ref_db[params.bakta_db]["url"])
            ch_bakta_db = FORMAT_BAKTA_DB(ch_bakta_ref).bakta_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_BAKTA_DB.out.versions, 'FORMAT_BAKTA_DB'))
        }
    }

    //
    // Web of Life (WoLr2) for the Woltka read-level functional backend
    // (design doc Section 4.6.2). ~94 GB; a pre-downloaded mirror of the FTP
    // layout is passed with --custom_woltka_db
    //
    if ( params.read_level_functional == 'woltka' ) {
        if ( params.custom_woltka_db ) {
            ch_woltka_db = channel.fromPath(textOf(params.custom_woltka_db), checkIfExists: true)
        } else {
            ch_woltka_ref = channel.fromList(params.woltka_ref_db[params.woltka_db]["url"])
            ch_woltka_db = FORMAT_WOLTKA_DB(ch_woltka_ref).woltka_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_WOLTKA_DB.out.versions, 'FORMAT_WOLTKA_DB'))
        }
    }

    //
    // SUPER-FOCUS DB_90 for the SUPER-FOCUS read-level functional backend
    // (design doc Section 4.6.3, Q17). Only the --superfocus_aligner archive
    // is fetched (~0.74 GB diamond / ~0.9 GB mmseqs2); a database root
    // (db/database_PKs.txt + db/static/<aligner>/) is passed with
    // --custom_superfocus_db
    //
    if ( params.read_level_functional == 'superfocus' ) {
        if ( params.custom_superfocus_db ) {
            ch_superfocus_db = channel.fromPath(textOf(params.custom_superfocus_db), checkIfExists: true)
        } else {
            ch_superfocus_db = FORMAT_SUPERFOCUS_DB(channel.of(params.superfocus_aligner)).superfocus_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_SUPERFOCUS_DB.out.versions, 'FORMAT_SUPERFOCUS_DB'))
        }
    }

    //
    // HUMAnN 4.0.0a2 database set for the HUMAnN read-level functional
    // backend (design doc Section 4.6.1, Q2, T8c): ChocoPhlAn (--humann_db
    // flavour), UniRef90 EC-filtered, the v4 utility mapping and the MetaPhlAn
    // vOct22_CHOCOPhlAnSGB_202403 database with its Bowtie2 index (~71 GB with
    // the full ChocoPhlAn). A database root with that layout is passed with
    // --custom_humann_db
    //
    if ( params.read_level_functional == 'humann' ) {
        if ( params.custom_humann_db ) {
            ch_humann_db = channel.fromPath(textOf(params.custom_humann_db), checkIfExists: true)
        } else {
            ch_humann_db = FORMAT_HUMANN_DB(channel.of(params.humann_db)).humann_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_HUMANN_DB.out.versions, 'FORMAT_HUMANN_DB'))
        }
    }

    //
    // RGI CARD database for AMR prediction
    //
    // --rgi_contig_prediction (rgi main on the contig proteins) needs CARD
    // only: WildCARD is added for the read-level stage alone
    def rgi_reads = flagOn(params.rgi_prediction)
    if ( rgi_reads || (flagOn(params.rgi_contig_prediction) && params.assembly_mode != 'none') ) {
        if ( rgi_reads && params.custom_rgi_card_db && params.custom_rgi_wildcard ) {
            // Use existing CARD database and add custom WildCARD
            ch_card_base = channel.fromPath(textOf(params.custom_rgi_card_db), checkIfExists: true)
            ch_wildcard = channel.fromPath(textOf(params.custom_rgi_wildcard), checkIfExists: true)
            ch_rgi_card_db = RGI_LOAD_WILDCARD(ch_card_base, ch_wildcard).card_db
            ch_versions = ch_versions.mix(RGI_LOAD_WILDCARD.out.versions)
        } else if ( params.custom_rgi_card_db ) {
            // Use existing pre-prepared CARD database (may or may not include WildCARD)
            ch_rgi_card_db = channel.fromPath(textOf(params.custom_rgi_card_db), checkIfExists: true)
        } else {
            // Download and prepare CARD database (with optional WildCARD)
            ch_rgi_card_db = RGI_LOAD(
                params.rgi_card_version,
                rgi_reads && flagOn(params.rgi_include_wildcard)
            ).card_db
            ch_versions = ch_versions.mix(RGI_LOAD.out.versions)
        }
    }

    //
    // CARD protein models for K-MARVEL (~4.6 MB download): a directory with
    // CARD_protein_all.fasta, metadata.tsv and snps.txt is passed with
    // --custom_kmarvel_db. Also prepared for the summary's CARD families and
    // tiers of argNorm's ARGs-OAP / DeepARG mapping (argNormCardNeeded())
    //
    if ( flagOn(params.kmarvel_prediction) || argNormCardNeeded() ) {
        if ( params.custom_kmarvel_db ) {
            ch_kmarvel_db = channel.fromPath(textOf(params.custom_kmarvel_db), checkIfExists: true)
        } else {
            ch_kmarvel_db = FORMAT_KMARVEL_DB(channel.of(params.kmarvel_db)).kmarvel_db
            ch_versions = ch_versions.mix(storedVersions(
                FORMAT_KMARVEL_DB.out.versions, 'FORMAT_KMARVEL_DB'))
        }
    }

    emit:
    kraken_db              = ch_kraken_db
    sourmash_db            = ch_sourmash_db
    sylph_db               = ch_sylph_db
    sylph_taxonomy         = ch_sylph_taxonomy
    motus_db               = ch_motus_db
    decontamination_index  = ch_decontamination_index  // Combined phiX + host index
    deeparg_db             = ch_deeparg_db
    metabuli_db            = ch_metabuli_db
    metabuli_taxdump       = ch_metabuli_taxdump     // [nodes.dmp, names.dmp] of the Metabuli database
    genomad_db             = ch_genomad_db
    checkv_db              = ch_checkv_db
    amrfinderplus_db       = ch_amrfinderplus_db
    panres_mb              = ch_panres_mb            // [panres_metal_biocide.faa, labels.tsv]
    gtdbtk_db              = ch_gtdbtk_db
    checkm2_db             = ch_checkm2_db
    gunc_db                = ch_gunc_db
    rgi_card_db            = ch_rgi_card_db
    kmarvel_db             = ch_kmarvel_db
    eggnog_db              = ch_eggnog_db
    dbcan_db               = ch_dbcan_db
    bakta_db               = ch_bakta_db
    woltka_db              = ch_woltka_db
    superfocus_db          = ch_superfocus_db
    humann_db              = ch_humann_db
    cog_def                = ch_cog_def
    versions               = ch_versions
}
