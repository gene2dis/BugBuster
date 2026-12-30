/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMETER HELPERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    On Nextflow >= 26.04 a CLI parameter arrives as a String, even an explicit
    boolean: `--include_binning false` is the String "false", which is truthy
    in Groovy, so `if (params.include_binning)` would run the branch
    (Nextflow 25.10 still converts it to a Boolean). nf-schema casts
    the value for its validation only, not in params, and a CLI value overrides any conversion
    written in nextflow.config, so every boolean parameter is read through
    flagOn() at the point of use (design doc Q13). Modules and config files,
    which cannot include this file, use the same expression inline:
    params.<name>.toString().toBoolean()
----------------------------------------------------------------------------------------
*/

// true for Boolean true and the String "true"; false for false, "false" and
// null (nf-schema has already rejected any other value)
def flagOn(value) {
    return value.toString().toBoolean()
}

// A free-text or path parameter as text, null when it is not set. A value made
// of digits (a folder 2024, a column 1) arrives as a number from the command
// line on Nextflow 25.10 and from a params file on any version, and file(),
// channel.fromPath() and a comparison with a String need text (roadmap Phase
// 38b, RW12). Interpolating the param into a string needs no conversion
def textOf(value) {
    return value == null ? null : value.toString()
}

// The launch error of the free-text parameters that also accept a number
// (type ["string", "number"] in the schema), or null. The schema's pattern and
// exists do not apply to a number, so they are applied to the text here; and
// the number 0 is false in Groovy: every "is it set" test, the config files'
// included, would drop the option without a message
def textParamsError(schema_file) {
    def groups = new groovy.json.JsonSlurper().parseText(file(schema_file).text)['$defs'].values()
    return groups.collectMany { group -> group.properties.entrySet() as List }
        .findAll { entry -> entry.value.type instanceof List && 'string' in entry.value.type && 'number' in entry.value.type }
        .findResult { entry -> textParamError(entry.key, params[entry.key], entry.value) }
}

def textParamError(name, value, schema) {
    if (value instanceof Number && value == 0) {
        return "--${name} 0 is read as the number zero, which counts as not set: use a name that is not just 0 (for a file or folder, ./0)".toString()
    }
    if (value != null && schema.pattern && !(value.toString() =~ schema.pattern).find()) {
        return "--${name} ${value}: the value does not match the pattern ${schema.pattern}".toString()
    }
    if (schema.exists && value.toString().isNumber() && !file(value.toString()).exists()) {
        return "--${name} ${value}: the file or directory '${value}' does not exist".toString()
    }
    return null
}

// Label of the sylph database in output file names, the Sylph DB column of
// Reads_report.csv, plots and the run summary: the --sylph_db registry key,
// or a custom database's file name without extension (gtdb-r232-c200-dbv2),
// so a custom release is never shown as the registry default
def sylphDbLabel() {
    return params.custom_sylph_db ? file(textOf(params.custom_sylph_db)).baseName : params.sylph_db
}

// Labels of a custom Kraken2 or sourmash database, as sylphDbLabel() does for
// sylph: the --kraken2_db / --sourmash_db registry key, or the custom
// database's own name, so a custom database is not shown as the registry
// default in file names, the Kraken DB / Sourmash DB columns, plots and the
// summary. Kraken2's database is a directory: its whole name (k2_standard; a
// dated name keeps its dots). sourmash's is a [k-mer file, lineages] list: the
// k-mer file's name without its extension (gtdb-reps-rs226-k31.dna)
def kraken2DbLabel() {
    return params.custom_kraken_db ? file(textOf(params.custom_kraken_db)).name : params.kraken2_db
}

// mOTUs' database is a directory (the parent of db_mOTU/): the --motus_db
// registry key, or the custom directory's whole name (4.1 keeps its dot)
def motusDbLabel() {
    return params.custom_motus_db ? file(textOf(params.custom_motus_db)).name : params.motus_db
}

def sourmashDbLabel() {
    if (!params.custom_sourmash_db) {
        return params.sourmash_db
    }
    return file(sourmashCustomFiles()[0]).baseName
}

// --custom_sourmash_db as its [k-mer file, lineages file] list. A params file
// or a config gives a list; on the command line the value is a String, taken
// as a JSON-style list ('["kmers.zip","lineages.csv"]') or a comma-separated
// pair ('kmers.zip,lineages.csv'). main.nf stops unless it holds two entries
// (review R1-02: the documented command-line form failed validation)
def sourmashCustomFiles() {
    def value = params.custom_sourmash_db
    if (!value) {
        return []
    }
    def entries = value instanceof List ? value : value.toString().trim().replaceAll(/^\[|\]$/, '').tokenize(',')
    return entries.collect { e -> e.toString().trim().replaceAll(/^["']|["']$/, '').trim() }.findAll { e -> e }
}

// The profilers --taxonomic_profiler accepts, besides 'none' (roadmap Phase
// 34c: the option is a comma-separated list)
def taxonomyProfilerNames() {
    return ['kraken2', 'sourmash', 'sylph', 'motus']
}

// The entries of --taxonomic_profiler as written, trimmed and lower-cased; an
// empty entry (sylph,,kraken2 or a trailing comma) is kept, for the check
def taxonomicProfilerEntries(value) {
    return (value.toString().split(',', -1) as List).collect { p -> p.trim().toLowerCase() }
}

// --taxonomic_profiler as the list of profilers to run, in the order given:
// [] for 'none'. The first one is the primary profiler of the run summary
// (samples_qc, read fate, overview); every profiler keeps its own outputs,
// summary tables and report section, and nothing is combined (owner
// 2026-12-08). main.nf, TAXONOMY and PREPARE_DATABASES all read it here
def taxonomicProfilers(value) {
    def entries = taxonomicProfilerEntries(value).findAll { p -> p }
    return entries == ['none'] ? [] : entries
}

// Removes the pipeline_info/ files of an earlier run into the same --output
// that this run would not write, and that would describe it wrongly: the
// profiler list (written only with two or more; it names the primary for the
// summary), the co-assembly and multi-sample groups (only with a grouping
// column; the summary finds a co-assembly's results by them) and, with an
// assembly, the list of empty assemblies (only when there is one). Called from
// main.nf once the launch checks and the samplesheet's have passed, so a run
// that stops at launch leaves the earlier results as they are (roadmap Phase
// 38b, RW14), and never under -preview
def removeStaleRunFiles(profilers) {
    def stale = ['coassembly_groups.tsv', 'multisample_groups.tsv']
    if (profilers.size() < 2) {
        stale << 'taxonomic_profilers.tsv'
    }
    if (params.assembly_mode != 'none') {
        stale << 'empty_assemblies.tsv'
    }
    stale.collect { name -> file("${params.output}/pipeline_info/${name}") }.findAll { f -> f.exists() }.each { f -> f.delete() }
}

// The launch error for a --taxonomic_profiler list the schema pattern lets
// through or a config sets (a repeated name, 'none' next to a profiler, an
// empty or unknown entry), or null when the list is fine
def taxonomicProfilersError(value) {
    def valid = taxonomyProfilerNames()
    def entries = taxonomicProfilerEntries(value)
    def usage = "Give 'none' or a comma-separated list of ${valid.join(', ')} (for example sylph,kraken2; the first listed is the primary profiler of the summary)"
    if (entries.any { p -> !p }) {
        return "Invalid --taxonomic_profiler '${value}': it has an empty entry. ${usage}".toString()
    }
    def unknown = entries.findAll { p -> p != 'none' && !(p in valid) }.unique()
    if (unknown) {
        return "Invalid --taxonomic_profiler '${value}': unknown profiler${unknown.size() > 1 ? 's' : ''} ${unknown.join(', ')}. ${usage}".toString()
    }
    if ('none' in entries && entries.size() > 1) {
        return "Invalid --taxonomic_profiler '${value}': 'none' turns taxonomic profiling off and cannot be listed with a profiler. ${usage}".toString()
    }
    def repeated = entries.countBy { p -> p }.findAll { _p, n -> n > 1 }.keySet()
    if (repeated) {
        return "Invalid --taxonomic_profiler '${value}': ${repeated.join(', ')} listed more than once. ${usage}".toString()
    }
    return null
}

// Database label of each listed profiler (file names, DB columns, the summary)
def taxonomyDbLabels(profilers) {
    def labels = [kraken2: { kraken2DbLabel() }, sourmash: { sourmashDbLabel() }, sylph: { sylphDbLabel() }, motus: { motusDbLabel() }]
    return profilers.collectEntries { p -> [(p): labels[p]()] }
}

// The launch error of the listed profilers' custom databases, or null:
// sylph's database and sylph-tax metadata must come together, sourmash's
// custom database is a pair of files and its registry database serves only
// --sourmash_tax_rank species, mOTUs' is the parent of db_mOTU/ with
// its marker file, and with --create_phyloseq_rds two
// profilers cannot share a database label (<label>_phyloseq.RDS)
def taxonomyDatabaseError(profilers) {
    // A sylph database and its sylph-tax metadata must come from the same
    // release: a custom database with the registry's metadata (or the reverse)
    // would get wrong or default lineages from sylph-tax without failing
    if ('sylph' in profilers && (params.custom_sylph_db as boolean) != (params.custom_sylph_taxonomy as boolean)) {
        return "--custom_sylph_db and --custom_sylph_taxonomy must be given together: a sylph database and the sylph-tax metadata of the same release (e.g. gtdb-r232-c200-dbv2.syl2db with gtdb_r232_metadata.tsv.gz). Pass both, or neither to download the --sylph_db entry"
    }
    // --custom_sourmash_db is a [k-mer file, lineages file] pair; a list from a
    // params file, or on the command line a JSON-style list or a comma-separated
    // pair (sourmashCustomFiles). One entry would leave the lineages unset
    if ('sourmash' in profilers && params.custom_sourmash_db && sourmashCustomFiles().size() != 2) {
        return "--custom_sourmash_db needs exactly two files, the sourmash k-mer database and its lineages CSV, got ${sourmashCustomFiles().size()}: ${sourmashCustomFiles().join(', ') ?: '(none)'}. On the command line: --custom_sourmash_db 'kmers.zip,lineages.csv' (or '[\"kmers.zip\",\"lineages.csv\"]'); in a params file, a list of two paths".toString()
    }
    // The SOURMASH module takes the k-mer size from the rank (genus 21, species
    // 31, strain 51) and the registry's databases are built with k = 31: gather
    // stopped every sample's task with "no compatible signatures found"
    // (roadmap Phase 41a, RX4)
    def sourmash_rank = params.sourmash_tax_rank.toString().toLowerCase()
    if ('sourmash' in profilers && !params.custom_sourmash_db && sourmash_rank != 'species') {
        return "--sourmash_tax_rank ${params.sourmash_tax_rank} needs a sourmash database of k-mer size ${sourmash_rank == 'genus' ? 21 : 51}, and --sourmash_db ${params.sourmash_db} is built with 31 (species). Give a database of that k-mer size with --custom_sourmash_db, or use --sourmash_tax_rank species".toString()
    }
    // motus profile -db takes the parent of db_mOTU/ and refuses a database
    // without the empty marker file "motus downloadMGDB" writes: a tarball
    // extracted by hand has none, and the task would fail after staging
    if ('motus' in profilers && params.custom_motus_db) {
        def motus_dir = file(textOf(params.custom_motus_db))
        if (!motus_dir.resolve('db_mOTU').isDirectory()) {
            return "--custom_motus_db ${params.custom_motus_db} holds no db_mOTU/ directory: give the directory that contains db_mOTU/ (what motus profile takes as -db), not db_mOTU itself".toString()
        }
        if (!motus_dir.resolve('db_mOTU/db_mOTU.downloaded').exists()) {
            return "--custom_motus_db ${params.custom_motus_db}: db_mOTU/ has no db_mOTU.downloaded file, and motus profile refuses a database without it. 'motus downloadMGDB' writes it; for a tarball extracted by hand, create the empty file (touch db_mOTU/db_mOTU.downloaded)".toString()
        }
    }
    if (flagOn(params.create_phyloseq_rds)) {
        def shared = taxonomyDbLabels(profilers).groupBy { _p, label -> label }.findAll { _label, group -> group.size() > 1 }
        if (shared) {
            def (label, group) = [shared.keySet().first(), shared.values().first().keySet()]
            return "--create_phyloseq_rds writes one <database>_phyloseq.RDS per profiler, and ${group.join(' and ')} have the same database label '${label}': rename one of the custom databases, or run without --create_phyloseq_rds".toString()
        }
    }
    return null
}

// The launch warning for a custom database of a profiler that is not in
// --taxonomic_profiler while a listed profiler has none of its own, or null.
// The default profiler is sylph since 2.0.0 (before, sourmash): a command
// that names only another profiler's database would download the sylph
// database and ignore its own, so say so before the downloads start
def taxonomyDatabaseWarning(profilers) {
    def custom_tax_dbs = [kraken2: params.custom_kraken_db, sourmash: params.custom_sourmash_db, sylph: params.custom_sylph_db, motus: params.custom_motus_db]
    def other_tax_dbs = custom_tax_dbs.findAll { profiler, db -> db && !(profiler in profilers) }.keySet()
    def without_custom = profilers.findAll { p -> !custom_tax_dbs[p] }
    if (!profilers || !without_custom || !other_tax_dbs) {
        return null
    }
    def ignored = "the custom ${other_tax_dbs.join(' and ')} database${other_tax_dbs.size() > 1 ? 's' : ''} given"
    if (profilers.size() == 1) {
        def default_note = profilers[0] == 'sylph' ? ' (the default since 2.0.0; before, sourmash)' : ''
        return "--taxonomic_profiler is ${profilers[0]}${default_note}: it ignores ${ignored} and downloads its own registry database. To use a custom one, set --taxonomic_profiler ${other_tax_dbs.join(' or ')}".toString()
    }
    return "--taxonomic_profiler is ${profilers.join(',')}: ${ignored} ${other_tax_dbs.size() > 1 ? 'are' : 'is'} ignored, and ${without_custom.join(' and ')} download${without_custom.size() > 1 ? '' : 's'} ${without_custom.size() > 1 ? 'their' : 'its'} registry database. To use a custom database, add its profiler to --taxonomic_profiler".toString()
}

// The banner text of the profilers: the list as given; sylph with its database
// label; with several, which one the summary treats as the primary
def taxonomyBannerText() {
    def profilers = taxonomicProfilers(params.taxonomic_profiler)
    def sylph_note = 'sylph' in profilers ? " (${profilers.size() > 1 ? 'sylph: ' : ''}${params.custom_sylph_db ? 'custom database: ' : ''}${sylphDbLabel()})" : ''
    def primary_note = profilers.size() > 1 ? "; primary in the summary: ${profilers[0]}" : ''
    return "${params.taxonomic_profiler}${sylph_note}${primary_note}".toString()
}

// --binners as a list of binner names, trimmed and lower-cased, each once:
// main.nf validates it and BINNING runs from it, so both read it the same way
// (roadmap Phase 20, RV4). A repeated name (metabat2,metabat2) counted as two
// binners, which turned on Binette with one bin set and passed the ">= 2
// binners" checks of --dereplicate_mags and --mag_level_functional
def parseBinners() {
    def names = params.binners instanceof List ? params.binners : params.binners.toString().tokenize(',')
    return names.collect { b -> b.toString().trim().toLowerCase() }.findAll { b -> b }.unique()
}

// true when AMRFinderPlus runs on the contigs: its own flag, or
// --metal_biocide_contigs, whose metal / biocide genes come in part from
// AMRFinderPlus's stress rows (roadmap Phase 36b, MR3). Every gate of the
// contig AMRFinderPlus run and of its database reads this, not the flag
def contigAmrfinderplusOn() {
    return flagOn(params.amrfinderplus_prediction) || flagOn(params.metal_biocide_contigs)
}

// The launch error of --metal_biocide_contigs, --metal_biocide_reads and
// --metal_biocide_mags, or null. The MAG flag carries the contig hits to the
// refined bins, so it needs binning and the contig flag. The contig flag needs an assembly and cutoffs between 0 and 100; with
// either flag a --custom_panres_db must hold the PanRes files the metal /
// biocide subset is written from. The read flag needs nothing else
def metalBiocideError() {
    def contigs = flagOn(params.metal_biocide_contigs)
    if (flagOn(params.metal_biocide_mags) && !(contigs && flagOn(params.include_binning))) {
        return "--metal_biocide_mags requires --include_binning and --metal_biocide_contigs: it reports the contig-level metal / biocide genes per refined bin"
    }
    if (!contigs && !flagOn(params.metal_biocide_reads)) {
        return null
    }
    if (contigs && params.assembly_mode == 'none') {
        return "--metal_biocide_contigs requires an assembly (--assembly_mode assembly or coassembly), but --assembly_mode is 'none'"
    }
    def bad = !contigs ? null : ['metal_biocide_min_identity', 'metal_biocide_min_coverage'].find { name ->
        def text = params[name].toString()
        !text.isNumber() || (text as BigDecimal) < 0 || (text as BigDecimal) > 100
    }
    if (bad) {
        return "--${bad} must be a number between 0 and 100 (a percentage), got '${params[bad]}'".toString()
    }
    if (params.custom_panres_db) {
        def panres_dir = file(textOf(params.custom_panres_db))
        def missing = ['panres_proteins.faa', 'PanGenes.tsv', 'PanProteins.tsv', 'version.txt'].findAll { name -> !panres_dir.resolve(name).exists() }
        if (missing) {
            return "--custom_panres_db ${params.custom_panres_db} lacks ${missing.join(', ')}: give the directory of the PanRes files as Zenodo provides them (panres_proteins.faa, PanGenes.tsv, PanProteins.tsv, version.txt)".toString()
        }
    }
    return null
}

// true when the summary reads argNorm's CARD mapping of ARGs-OAP or DeepARG
// hits: ARGNORM_SARG runs with ARGs-OAP, ARGNORM_DEEPARG with the contig
// DeepARG step (--contig_tax_and_arg or --arg_bin_clustering with an
// assembly). The summary then needs the CARD metadata of the K-MARVEL database
// (metadata.tsv, snps.txt) for the gene families and tiers, so PREPARE_DATABASES
// prepares it even without --kmarvel_prediction (roadmap Phase 27b, owner
// 2026-11-26)
def argNormCardNeeded() {
    def args_oap = flagOn(params.args_oap_prediction) || flagOn(params.read_arg_prediction)
    def deeparg = (flagOn(params.contig_tax_and_arg) || flagOn(params.arg_bin_clustering)) && params.assembly_mode != 'none'
    // the AMRFinderPlus CARD tiers (arg_contig_amrfinderplus) come from the
    // contig table, so they need --contig_tax_and_arg too (DeepARG already
    // counts then); --amrfinderplus_prediction alone adds nothing to prepare
    return flagOn(params.results_summary) && (args_oap || deeparg)
}

// The decontamination genome registries (config/databases.config), with the
// entries a -c file still sets under their names before 2.0.0
// (bowtie_ref_host_index, bowtie_ref_genomes_for_build) added, so such a
// config keeps working (main.nf warns at launch; roadmap Phase 29, CL2). For
// a key under both names the new name's entry is used: a config being renamed
// gets what its new block says
def hostRefDb() {
    return (params.bowtie_ref_host_index ?: [:]) + (params.host_ref_db ?: [:])
}

def phixRefDb() {
    return (params.bowtie_ref_genomes_for_build ?: [:]) + (params.phix_ref_db ?: [:])
}

// The launch error for a --host_db / --phiX_index that is no registry key, or
// null. Checked here and not by a schema enum: a -c file can add an entry, and
// an enum of the built-in keys would refuse it (roadmap Phase 38b, RW14)
def decontaminationDbError() {
    return [host_db: hostRefDb(), phiX_index: phixRefDb()]
        .findResult { name, registry ->
            params[name].toString() in registry.keySet()*.toString() ? null :
                "--${name} ${params[name]} is not in the registry (config/databases.config): valid values are ${registry.keySet().join(', ')}. For another genome use ${name == 'host_db' ? '--custom_host_fasta' : '--custom_phiX_fasta'}".toString()
        }
}

// The launch error for a --custom_decontamination_index that does not hold an
// index of --read_aligner, or null when it does: a Bowtie2 index cannot serve
// bwa-mem3 (a bwa-mem2 index can), nor the reverse. One check for both
// aligners (issue #29): the index each needs, the other's index (named in a
// hint when that is what the directory holds) and the hint text
def decontaminationIndexError(aligner, index_path) {
    def bwamem3_index = { name -> name.endsWith('.bwt.2bit.64') }
    def rules = [
        bwamem3: [
            expected: bwamem3_index,
            other: { name -> name ==~ /.*\.bt2l?$/ },
            hint: " It holds a Bowtie2 index: run with --read_aligner bowtie2 to keep using it, rebuild it with bwa-mem3 (or bwa-mem2), or drop --custom_decontamination_index and pass --custom_host_fasta.",
            needs: "a bwa-mem3/bwa-mem2 index (*.bwt.2bit.64)"
        ],
        bowtie2: [
            // the reverse mix-up: the index the pipeline publishes by default
            // (bwamem3_index/) passed under the bowtie2 fallback
            expected: { name -> name ==~ /.*\.[0-9]\.bt2l?$/ },
            other: bwamem3_index,
            hint: " It holds a bwa-mem3/bwa-mem2 index: drop --read_aligner bowtie2 to use it with the default aligner, or point the option at a Bowtie2 index.",
            needs: "a Bowtie2 index (*.bt2)"
        ]
    ]
    def rule = rules[aligner.toString()]
    if ( rule == null ) {
        return "--read_aligner ${aligner} has no decontamination index check (known: ${rules.keySet().join(', ')})".toString()
    }
    def index_dir = file(textOf(index_path), checkIfExists: true)
    def index_files = index_dir.isDirectory() ? index_dir.listFiles().collect { f -> f.name } : []
    if ( index_files.any { name -> rule.expected(name) } ) {
        return null
    }
    def hint = index_files.any { name -> rule.other(name) } ? rule.hint : ""
    return "--read_aligner ${aligner} needs --custom_decontamination_index to be a directory with ${rule.needs}: ${index_path}.${hint}".toString()
}

// true when a (plain, uncompressed) FASTA holds at least one record. BBMAP
// writes a FASTA without sequences when every contig of an assembly is below
// --bbmap_length; ASSEMBLY drops such an assembly before the contig stages
// (roadmap Phase 21, RV10), and the geNomad filter in main.nf uses it too
def hasFastaRecord(fasta) {
    return fasta.withReader { reader -> reader.readLine()?.startsWith('>') ?: false }
}

// Whether a sample's reads after fastp (QFILTER's count, as text) reach
// --min_read_sample. Long: a count above 2,147,483,647 stopped the run as an
// Integer (roadmap Phase 41a, RX3)
def enoughReads(read_count) {
    return (read_count.toString().trim() as Long) >= (params.min_read_sample as Long)
}

// --bbmap_length as BBMAP reads it: an Integer, 0 included (roadmap Phase 21, RV11)
def bbmapMinLength() {
    return (params.bbmap_length != null ? params.bbmap_length : 1000) as Integer
}

// The launch error for a cloud profile (aws, gcp, azure) run without an
// object-storage work directory, or null when the work directory is fine. The
// work directory may come from the profile's --*_workdir parameter or from
// Nextflow's -work-dir. A cloud Path's toString() drops the scheme
// (s3://my-bucket/work gives /my-bucket/work, gs://my-bucket/work gives
// /work), so the scheme is read from toUriString(); comparing toString() made
// -work-dir alone always fail (roadmap Phase 26, RV30)
def cloudWorkdirError(profile, workDir) {
    def requirements = [
        aws  : ['aws_workdir', 's3://my-bucket/work', 's3://'],
        gcp  : ['gcp_workdir', 'gs://my-bucket/work', 'gs://'],
        azure: ['azure_workdir', 'az://my-container/work', 'az://'],
    ]
    def active = (profile ?: '').toString().tokenize(',')*.trim()
    def uri = workDir == null ? '' : (workDir instanceof java.nio.file.Path ? workDir.toUriString() : workDir.toString())
    def failing = requirements.find { name, req -> name in active && !params[req[0]] && !uri.startsWith(req[2]) }
    if (!failing) {
        return null
    }
    def (param_name, example, _scheme) = failing.value
    return "-profile ${failing.key} requires an object-storage work directory: pass --${param_name} ${example} (or -work-dir ${example})"
}
