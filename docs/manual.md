# BugBuster User Manual

**Bacterial Unraveling and metaGenomic Binning with Up-Scale Throughput, Efficient and Reproducible**

[![BugBuster overview: reads go through quality control, then read-level taxonomy, ARG and functional profiling, assembly with binning into MAGs, and contig-level ARG, taxonomy, mobile-element and functional branches; every stage feeds the run summary. Green boxes run by default, dashed boxes are optional.](images/bugbuster_overview.svg)](images/bugbuster_overview.png)

Green boxes run by default; dashed boxes are switched on by a parameter. Every stage and its switch: [WORKFLOW_DIAGRAM.md](WORKFLOW_DIAGRAM.md).

---

## Table of Contents

1. [Introduction](#1-introduction)
2. [Requirements](#2-requirements)
3. [Installation and Test](#3-installation-and-test)
4. [Input Preparation](#4-input-preparation)
5. [Choosing What Runs](#5-choosing-what-runs)
6. [Running the Pipeline](#6-running-the-pipeline)
7. [Outputs and How to Read Them](#7-outputs-and-how-to-read-them)
8. [Databases](#8-databases)
9. [Merging Batches](#9-merging-batches)
10. [Usage Examples](#10-usage-examples)
11. [Advanced Configuration](#11-advanced-configuration)
12. [Troubleshooting](#12-troubleshooting)

---

## 1. Introduction

BugBuster is a comprehensive Nextflow pipeline for microbial metagenomic analysis and antimicrobial resistance gene (ARG) prediction. Built following bioinformatics best practices, it provides:

- **Read Quality Control**: Filtering, trimming, and host decontamination, and each sample's sequencing coverage with Nonpareil
- **Taxonomic Profiling**: Species identification with sylph (default), Kraken2, sourmash or mOTUs, one or several in the same run
- **Genome Assembly**: Per-sample or co-assembly using MEGAHIT (one co-assembly per group of a metadata column with `--coassembly_group_by`), with optional BBNorm normalization of the assembler input
- **Metagenomic Binning**: MAG recovery with SemiBin (default), MetaBAT2 and COMEBin; optionally with every sample of a group's coverage for per-sample assemblies (multi-sample binning)
- **Bin Refinement**: Quality improvement with Binette, scored with CheckM2 (when two or more binners run)
- **Bin Quality Assessment**: Completeness and contamination with CheckM2, and optionally chimerism with GUNC
- **MAG Dereplication**: Optional run-level clusters of the refined MAGs with galah, and each representative's abundance in every sample with CoverM
- **Taxonomic Classification**: Bin taxonomy with GTDB-TK
- **ARG Prediction**: From the reads (RGI, K-MARVEL, ARGs-OAP), on the contigs (DeepARG, AMRFinderPlus, RGI) and per bin, with clusters of similar ARGs across bins
- **Metal and Biocide Resistance Genes**: In the reads, on the contigs and per bin (PanRes, AMRFinderPlus)
- **Contig Taxonomy**: Metabuli, with BlobTools tables and plots
- **Mobile Elements**: Optional plasmid, virus and provirus calls on the contigs with geNomad, the viruses' quality with CheckV, integrons with IntegronFinder, and IS elements near the resistance genes with ISEScan
- **Functional Annotation**: contig genes with eggNOG-mapper v3 and run_dbcan (CAZy), with TPM and CPGE (reads per kb per genome equivalent, section 7.7) tables per ontology (KO, COG, EC, Pfam, CAZy); refined bins (MAGs) with Bakta; and, without an assembly, the reads with one of Woltka, SUPER-FOCUS or HUMAnN 4, reported separately from the contig tables (sections 5.5 and 5.9)
- **Results Summary**: One folder, `00_summary/`, with tables, an Excel workbook, figures and an HTML and a PDF report of every stage that ran

### Pipeline Workflow

The figure at the top of this manual shows the stages from reads to results. [WORKFLOW_DIAGRAM.md](WORKFLOW_DIAGRAM.md) has one diagram per stage, with the parameter that switches each step on.

---

## 2. Requirements

### Software Requirements

| Software | Minimum Version | Purpose |
|----------|-----------------|---------|
| Nextflow | ≥25.10.0 | Workflow engine |
| Java | 17-25 (Nextflow 25.10), 17-26 (26.04) | Nextflow runtime (the Nextflow launcher refuses other versions) |
| Container runtime | - | Docker, Singularity, Apptainer, or Podman |

### Hardware Requirements

What a run asks of the machine follows the options it uses. The memory column is what
the largest task of that set requests on its first attempt (every request is capped by
`--max_memory`); the database column is the extra disk for its databases, which are
stored once per `--databases_dir` (section 8). Work and results disk grow with the
reads; see [`DISK_OPTIMIZATION.md`](DISK_OPTIMIZATION.md).

| Options | Largest memory request | CPUs per task | Databases (disk) |
|---------|------------------------|---------------|------------------|
| QC + taxonomy (`--assembly_mode none`, sylph) | 72 GB (decontamination, peaked at ~16 GB); the human bwa-mem3 index build once needs ~75 GB, or `--read_aligner bowtie2` ~6 GB | up to 16 | human host index ~11 GB (from a 0.9 GB download; Bowtie2's ~4 GB), sylph 20 GB |
| Default run: + per-sample assembly | 72 GB (MEGAHIT) | 16 | as above |
| Co-assembly | 6 GB per GB of gzipped pooled reads, at least 72 GB (MEGAHIT) | 16 | as above |
| + binning (`--include_binning`) | 256 GB requested by GTDB-Tk (60-142 GB measured) | 16 | + CheckM2 2.9 GB, GTDB-Tk r232 ~94 GB (~61 GB download; both need room while it unpacks) |
| + contig taxonomy and ARGs (`--contig_tax_and_arg`) | 36 GB (Metabuli, 5-12 GB used) | 8 | + Metabuli 110 GB, DeepARG 4.8 GB |
| + contig functional (`--contig_level_functional`) | 96 GB (eggNOG-mapper search, ~80 GB peak) | 16 | + eggNOG 46 GB, dbCAN 7.4 GB |
| + read functional, Woltka / HUMAnN | 80 GB requested by the Woltka alignment (65 GB peak; plan for ≥ 68 GB) / 72 GB (HUMAnN, ~23.5 GB peak) | 16 | + WoLr2 ~94 GB / HUMAnN ~71 GB |

The database sizes of every option are in [Automatic Download Databases](#automatic-download-databases),
and the measured peaks behind this table under each stage in section 5.

- **CPU:** the default aligner, bwa-mem3, needs an x86-64 CPU with AVX2
  (x86-64-v3, Haswell 2013 or newer). On older CPUs use `--read_aligner bowtie2`.
- **Set `--max_memory` to the node's RAM** (default 128 GB). Task requests are
  capped by it, and on a local machine it is also the memory pool Nextflow
  schedules from, so it decides what runs, not the table above. Decontamination
  and per-sample MEGAHIT request 72 GB each on the first attempt
  (`process_high`), although decontamination peaked at ~16 GB. Co-assembly
  MEGAHIT requests memory from its input: 6 GB per GB of gzipped pooled reads,
  at least 72 GB (a co-assembly of 404M clean reads needed ~86 GB at k=21 for
  the graph build alone; for its ~25 GB of reads, estimated, the request is
  ~150 GB). The request is capped by `--max_memory`, so **a large co-assembly
  needs `--max_memory` above its 128 GB default**; otherwise it gets 128 GB
  and may run out of memory (see
  [Out of memory](troubleshooting.md#out-of-memory-a-task-fails-with-exit-status-137)). Binette bin refinement
  requests 36 GB on the first attempt (peaks of 11-13 GB measured).
- **The bwa-mem3 index build** needs ~75 GB for the human host (the request is
  ~90 GB for the default gzipped genome, capped by `--max_memory`). It runs
  once per `--databases_dir`: later runs find the stored index
  (`<databases_dir>/bwamem3_index/phiX174_human/contaminants_index`) and skip
  the build. An index built from `--custom_host_fasta` / `--custom_phiX_fasta`
  is rebuilt every run; pass its copy
  (`<databases_dir>/bwamem3_index/contaminants_index`) with
  `--custom_decontamination_index`. Below ~75 GB, pass a pre-built index or use
  `--read_aligner bowtie2` (~6 GB to build).

### Resource Limits

`--max_cpus` (default 16), `--max_memory` (128 GB) and `--max_time` (240 h) cap every
task's request; on a local machine `--max_cpus` and `--max_memory` are also the pool
Nextflow schedules from. Set them to the machine (or the largest node) you run on:
[Resource Limit Parameters](parameters.md#resource-limit-parameters), and section 11.1
for raising them in a config file.

---

## 3. Installation and Test

### Install Java and Nextflow

Nextflow needs Java 17 to 25 (Nextflow 25.10) or 17 to 26 (Nextflow 26.04):

```bash
# Ubuntu/Debian; or any Temurin build in that range (for example with SDKMAN)
sudo apt-get install openjdk-17-jdk
java -version

# Nextflow
curl -s https://get.nextflow.io | bash
chmod +x nextflow
sudo mv nextflow /usr/local/bin/

# Verify installation
nextflow -version
```

### Install Container Runtime

Choose one of the following:

**Docker:**
```bash
# Ubuntu/Debian
sudo apt-get update
sudo apt-get install docker.io
sudo usermod -aG docker $USER
# Log out and back in (or run: newgrp docker), so that the new group applies

# Verify
docker run hello-world
```

**Apptainer or Singularity** (HPC): follow the
[Apptainer installation guide](https://apptainer.org/docs/admin/main/installation.html)
(most distributions no longer ship a `singularity` package). The pipeline needs
Singularity 3.6 or later, or any Apptainer release.
```bash
# Verify
apptainer --version    # or: singularity --version
```

### Clone the Pipeline

```bash
git clone https://github.com/gene2dis/BugBuster.git
cd BugBuster
```

The commands in this manual are run from this folder. From any other folder, give the
full path (`nextflow run /path/to/BugBuster/main.nf ...`): `work/` and relative paths then
belong to the folder you launch from.

### Check the Installation (Test Profile)

```bash
nextflow run main.nf -profile test,docker    # or test,singularity / test,apptainer
```

The `test` profile brings its own input: two small paired-end samples, fetched from
the nf-core test-data repository on GitHub (`assets/test_samplesheet.csv`, so the
machine needs internet access), and tiny phiX and host genomes from `tests/data/`
in place of the human genome. It runs fastp, the decontamination index build and
decontamination with bwa-mem3, the read-count report and the results summary: no
taxonomy, assembly or other optional stage, and no database download. It is capped
at 2 CPUs and 6 GB of memory and took about two minutes once the container images
were pulled (the first run also downloads the fastp, bwa-mem3 and report images).
Results go to `test_results/` in the launch directory (`00_summary/` with the
report, `01_quality_control/`, `pipeline_info/`) and the small test index to
`databases/`. A run that ends with `Pipeline completed successfully` shows that
Nextflow, the container engine and the pipeline work together; since it runs
bwa-mem3, it also shows that the CPU has the AVX2 the default aligner needs.

---

## 4. Input Preparation

### Samplesheet Format

Create a CSV file with your sample information:

```csv
sample,r1,r2,s
sample1,/path/to/sample1_R1.fastq.gz,/path/to/sample1_R2.fastq.gz,
sample2,/path/to/sample2_R1.fastq.gz,/path/to/sample2_R2.fastq.gz,
sample3,/path/to/sample3_R1.fastq.gz,/path/to/sample3_R2.fastq.gz,/path/to/sample3_singletons.fastq.gz
```

| Column | Required | Description |
|--------|----------|-------------|
| `sample` | Yes | Unique sample identifier: letters, digits, underscore, dot or hyphen, starting with a letter or digit (it becomes file/directory names); see *Sample names* below for the ids that are rejected |
| `r1` | Yes | Path to the forward reads (R1), FASTQ or gzipped FASTQ |
| `r2` | Yes | Path to the reverse reads (R2): single-end data are not supported |
| `s` | No | Path to the singleton reads of the sample (reads whose mate was lost, for example in an earlier trimming step); leave it empty if there are none |

Singleton reads are processed in both QC modes: with `--quality_control true`
(default) they are trimmed by a dedicated single-end fastp run, decontaminated
alongside the paired reads, and carried into downstream assembly/profiling
steps that accept them. A few caveats: the `--min_read_sample` threshold counts
the reads of the paired files only, R1 and R2 each (twice the read pairs), not the
singletons; Kraken2 profiles the paired reads only (it runs in
`--paired` mode); and read-level RGI ARG prediction (`--rgi_prediction`) also
uses the paired reads only (`rgi bwt` accepts a single read pair); sylph and
mOTUs profile the paired reads only too (sylph would treat a singleton file as
a separate sample). Sourmash, K-MARVEL (`--kmarvel_prediction`, which pools R1,
R2 and singletons into one read set, as upstream asks for paired-end data) and
assembly use singletons as well.

### Input Requirements

- **Format**: FASTQ or gzipped FASTQ: `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` (other extensions stop the run at launch)
- **Paired-end**: required (R1 and R2); there is no single-end mode
- **Naming**: Sample names must be unique
- **Sample names**: the run stops at launch, naming each offending id, when a
  sample name
  - reads as a number: digits only (`001`, `12`), a decimal (`1.5`, `1.`), an
    exponent form (`1e5`, `2E-3`) or `inf` / `infinity`;
  - is a missing-value or true/false word, in any case: `NA`, `N/A`, `NaN`,
    `null`, `None`, `true`, `false`;
  - contains `__` or ends in `_`;
  - is `coassembly` or `multisample`.

  Sample names are read back from the pipeline's tables, where table readers
  (pandas, R) would turn `001` into `1` and `NA` into an empty cell; `__`
  separates the sample from the bin name when GTDB-Tk classifies every
  sample's bins together (a trailing `_` would make `___`); and `coassembly` / `multisample` are the names of the
  pipeline's own pooled co-assembly and multi-sample group. Add a letter
  (`S001`, `site1`) or use a single `_`. The same rules apply to the group
  labels of `--coassembly_group_by` and `--multisample_group_by` (5.6, 5.7).
- **Paths**: a path can be absolute or relative to the directory you launch Nextflow in, or a cloud URI (next section). Every task must be able to read it: on a cluster use a path on a filesystem the compute nodes share (absolute paths are safest), on a cloud executor a bucket URI. A missing file stops the run at launch (`No such file or directory`)
- **Read file names in co-assembly without QC** (`--assembly_mode coassembly
  --quality_control false`): the pooled reads are sorted into R1, R2 and
  singleton lists by file name (`bin/read_role.sh`), so each name needs a role.
  The name minus its extension is split on `_` and `.`; the last `R1`, `R2`,
  `singleton`, `singletons` or `unpaired` token wins (any case), otherwise the
  last bare `1` or `2` (`sample_1.fastq.gz`), and last a role after a hyphen at
  the end of the name (`sample-R1.fastq.gz`, `sample-R1_001.fastq.gz`). A trailing chunk number does not
  override an explicit token (`S1_R1_2.fastq.gz` is R1). A file whose name has
  no role (`sample.fastq.gz`) stops the run with an error. With QC on the clean
  reads are renamed `<sample>_{R1,R2,Singleton}_clean.fastq.gz`, so any input
  names work

### Sample Metadata (optional)

`--sample_metadata` takes a TSV (or a `.csv`) with a `sample` column, holding the same
names as the samplesheet, and any other columns (site, subject, visit). The results
summary carries them into its tables, and they define the groups of
`--coassembly_group_by` (5.6, with an example) and `--multisample_group_by` (5.7).

### Cloud Storage Paths

For cloud execution, use the URI scheme of your provider (one line per provider is shown
here; a real samplesheet uses one):

```csv
sample,r1,r2,s
sample1,s3://bucket/data/sample1_R1.fastq.gz,s3://bucket/data/sample1_R2.fastq.gz,
sample2,gs://bucket/data/sample2_R1.fastq.gz,gs://bucket/data/sample2_R2.fastq.gz,
sample3,az://container/data/sample3_R1.fastq.gz,az://container/data/sample3_R2.fastq.gz,
```

---

## 5. Choosing What Runs

For a first run with the defaults, go to [6.1](#61-basic-execution); come back here to
add stages.

**What a default run does and costs.** With no option beyond `--input`, `--output` and
a profile, BugBuster runs fastp quality control, removes phiX and human reads with
bwa-mem3, estimates each sample's sequencing coverage with Nonpareil, profiles the
reads with sylph (GTDB r232), assembles each sample with MEGAHIT (contigs of at least
1000 bp kept) and writes the results summary in `00_summary/`. On first use it
downloads the human genome (940 MB) and the sylph database (20 GB plus 5.5 MB of
taxonomy metadata) and builds the human bwa-mem3 index, which needs ~75 GB of RAM
(once per `--databases_dir`); decontamination and MEGAHIT request 72 GB each. The two
usual changes:

- taxonomy and read-level analyses only, no assembly: `--assembly_mode none`;
- a machine with less than ~75 GB of RAM, or a CPU without AVX2: `--read_aligner bowtie2`
  (its human index needs ~6 GB to build), or a pre-built index with
  `--custom_decontamination_index`.

Everything else is switched on by a parameter: the table below lists the switches, and
5.2-5.10 describe each stage (what it does, what it needs, what it costs, where its
outputs are explained). [WORKFLOW_DIAGRAM.md](WORKFLOW_DIAGRAM.md) shows every stage
with the parameter that gates it.

Parameters are validated against `nextflow_schema.json` at startup (nf-schema). Passing a parameter that the pipeline does not declare — including misspelled or removed ones — stops the run at launch and names the parameter. See [`parameters.md`](parameters.md) for the complete reference.

### 5.1 Stage Switches

| Parameter | Default | Options | Description |
|-----------|---------|---------|-------------|
| `--quality_control` | `true` | `true`, `false` | Enable QC and host filtering |
| `--read_aligner` | `bwamem3` | `bwamem3`, `bowtie2` | Aligner for host removal and reads-to-contigs mapping; see 5.2 |
| `--nonpareil` | `true` | `true`, `false` | Nonpareil sequencing coverage, diversity (Nd) and read pairs for 95 % coverage per sample, from R1 of the clean reads; see 7.3 |
| `--assembly_mode` | `assembly` | `assembly`, `coassembly`, `none` | Genome assembly strategy |
| `--coassembly_group_by` | — | a `--sample_metadata` column | With `coassembly`: one co-assembly per value of the column (see 5.6) |
| `--taxonomic_profiler` | `sylph` | `kraken2`, `sourmash`, `sylph`, `motus`, a comma-separated list of them, `none` | Taxonomic profiling tool or tools; the first listed is the primary one (default `sourmash` before 2.0.0) |
| `--include_binning` | `false` | `true`, `false` | Enable binning and refinement (needs an assembly); see 5.7 |
| `--binners` | `semibin` | `comebin`, `semibin`, `metabat2` | Comma-separated binners to run; ≥2 enables Binette refinement |
| `--multisample_binning` | `false` | `true`, `false` | Per-sample assemblies: MetaBAT2 gets a depth column per sample of the group (needs `--include_binning`, `metabat2` in `--binners` and `--read_aligner bwamem3`); see 5.7 |
| `--multisample_group_by` | — | a `--sample_metadata` column | With `--multisample_binning`: groups to cross-map within (see 5.7) |
| `--dereplicate_mags` | `false` | `true`, `false` | Run-level MAG clusters (galah) and their abundance in every sample (CoverM); needs `--include_binning` and ≥2 `--binners`; see 5.7 |
| `--gunc_prediction` | `false` | `true`, `false` | GUNC chimerism check of the refined MAGs (needs `--include_binning`); see 5.7 |
| `--args_oap_prediction` | `false` | `true`, `false` | Read-level ARG prediction with ARGs-OAP against SARG (see 5.4; `--read_arg_prediction` is a deprecated alias) |
| `--rgi_prediction` | `false` | `true`, `false` | AMR prediction with pathogen-of-origin (RGI/CARD) |
| `--kmarvel_prediction` | `false` | `true`, `false` | Read-level ARG assembly against CARD protein models with K-MARVEL (needs no assembly; see 5.4) |
| `--contig_tax_and_arg` | `false` | `true`, `false` | Contig taxonomy (Metabuli; BlobTools tables and plots) and ARG prediction (DeepARG) (needs an assembly); see 5.8 |
| `--genomad_prediction` | `false` | `true`, `false` | Plasmid / virus / provirus classification of the contigs with geNomad (needs an assembly); see 5.8 |
| `--checkv_prediction` | `false` | `true`, `false` | CheckV quality of geNomad's virus contigs and proviruses (needs `--genomad_prediction`); see 5.8 |
| `--amrfinderplus_prediction` | `false` | `true`, `false` | AMRFinderPlus (combined mode, `--plus`) on the contigs and their genes, next to DeepARG (needs an assembly); see 5.8 |
| `--rgi_contig_prediction` | `false` | `true`, `false` | RGI (`rgi main`, protein mode, CARD) on the genes of the contigs (needs an assembly); see 5.8 |
| `--metal_biocide_contigs` | `false` | `true`, `false` | Metal and biocide resistance genes on the contigs: AMRFinderPlus's stress genes and DIAMOND against PanRes (needs an assembly; turns AMRFinderPlus on); see 5.8 |
| `--metal_biocide_mags` | `false` | `true`, `false` | The contig-level metal and biocide resistance genes per refined bin (needs `--include_binning` and `--metal_biocide_contigs`; no search of its own); see 5.8 |
| `--metal_biocide_reads` | `false` | `true`, `false` | Metal and biocide resistance genes in the reads: ARGs-OAP with PanRes's metal / biocide proteins as its database (needs no assembly); see 5.4 |
| `--integronfinder_prediction` | `false` | `true`, `false` | Integrons on the contigs with IntegronFinder (needs an assembly); see 5.8 |
| `--isescan_prediction` | `false` | `true`, `false` | IS elements with ISEScan on the contigs that carry an ARG gene or, with `--metal_biocide_contigs`, a metal / biocide resistance gene (needs a gene tool on the contigs: `--contig_tax_and_arg`, `--arg_bin_clustering`, `--amrfinderplus_prediction` or `--metal_biocide_contigs`); see 5.8 |
| `--contig_level_functional` | `false` | `true`, `false` | Contig functional annotation (Pyrodigal + eggNOG-mapper v3 + run_dbcan CAZy + featureCounts gene abundance + TPM/CPGE summary tables) (needs an assembly); see the container note in 5.9 |
| `--microbecensus` | `true` | `true`, `false` | MicrobeCensus average genome size for CPGE normalization (with the contig or read functional branch; failure is non-fatal — affected samples get no CPGE: TPM-only in the contig tables, native read counts only in the read tables) |
| `--functional_cazy` | `true` | `true`, `false` | run_dbcan v5 CAZy annotation of the predicted proteins (only with the functional branch; reported separately from the eggNOG CAZy calls, never merged) |
| `--dbcan_consensus` | `recommended` | `recommended`, `any` | Which dbCAN calls feed the summary tables (`recommended` = supported by ≥2 tools; `any` = per-tool union) |
| `--mag_level_functional` | `false` | `true`, `false` | MAG-level functional annotation: Bakta on every refined bin (requires `--include_binning` and ≥2 `--binners`; see 5.9) |
| `--read_level_functional` | `none` | `woltka`, `superfocus`, `humann`, `none` | Read-level functional profiling backend (needs no assembly; see 5.5) |
| `--woltka_uniq` | `false` | `true`, `false` | Woltka: leave reads whose reported alignments hit several ORFs unassigned instead of dividing them 1/k |
| `--superfocus_aligner` | `diamond` | `diamond`, `mmseqs2` | SUPER-FOCUS search backend (DIAMOND blastx or MMseqs2); selects which DB_90 archive is downloaded |
| `--arg_bin_clustering` | `false` | `true`, `false` | ARGs per bin and their clusters across bins, to look for horizontal gene transfer (HGT): the assembly's DeepARG hits split by refined bin, then MMseqs2 (needs `--include_binning`; runs DeepARG by itself); see 5.8 |
| `--min_read_sample` | `0` | Integer ≥ 0 | Minimum reads after fastp, counted as single reads (R1 + R2, twice the read pairs; singletons not counted); only with `--quality_control true` (a launch warning says so otherwise) |
| `--publish_intermediates` | `false` | `true`, `false` | Also publish MEGAHIT's contigs before the length filter and, with ≥2 binners, each binner's bins before Binette refines them |
| `--store_clean_reads` | `false` | `true`, `false` | Publish the decontaminated reads to `<output>/clean_reads/` (publishing only; `-resume` is the task cache) |
| `--featurecounts_multimap` | `primary` | `primary`, `all`, `none` | featureCounts multi-mapping policy for gene counts: primary alignments only, every reported alignment (`-M`), or no multi-mapping reads |
| `--results_summary` | `true` | `true`, `false` | The run summary in `00_summary/`: tables, workbook, figures, HTML and PDF report; see 5.10 |

### 5.2 Quality Control, Decontamination and Sequencing Coverage

- **Does:** fastp filters and trims the reads (R1 and R2 together, singletons in their
  own run); samples with fewer reads than `--min_read_sample` are dropped; the reads of
  phiX and the host (human by default) are removed with bwa-mem3; Nonpareil estimates
  each sample's sequencing coverage from R1 of the clean reads.
- **Switches:** `--quality_control` (default `true`; `false` takes the reads as they are,
  for reads cleaned elsewhere, and skips fastp, decontamination and the
  `--min_read_sample` filter), `--nonpareil` (default `true`), `--read_aligner`.
- **Needs:** the human genome (940 MB, downloaded) and its bwa-mem3 index (~75 GB RAM to
  build, once per `--databases_dir`), or bowtie2, or a pre-built index (below and
  section 8, *Using Custom Host Genomes*).
- **Costs:** decontamination requests 72 GB (peaked at ~16 GB); Nonpareil about 3 min
  and 5 CPU-minutes per 10 M read pairs.
- **Outputs:** `01_quality_control/`, explained in section 7.3; with
  `--store_clean_reads`, the clean reads in `clean_reads/`.
- **Options:** [Quality Control Parameters](parameters.md#quality-control-parameters)
  (fastp thresholds, `--min_read_sample`) and
  [Alignment Parameters](parameters.md#alignment-parameters) (aligner, bwa-mem3 and
  bowtie2 settings).

#### Read aligner

`--read_aligner` picks the aligner for host/phiX removal and reads-to-contigs
mapping (contig depth, binning, gene counting, co-assembly bin depth).
Woltka and HUMAnN always use bowtie2 with their own databases.

bwa-mem3 replaced bowtie2 as the default after a benchmark on five real
metagenomes ([docs/benchmarks](benchmarks/bwamem3_vs_bowtie2.md)): host removal
4.1× faster, reads-to-contigs mapping 3.9–6.2× faster, the same bins and GTDB
species, and a stricter host removal (a pair is clean only when both mates are
unmapped). Use `--read_aligner bowtie2`:

- on a CPU without AVX2 (x86-64-v3, Haswell 2013+): the `BWAMEM3_*` tasks
  stop with "Illegal instruction" (exit status 132);
- on nodes with less than ~75 GB RAM, which the human bwa-mem3 index build
  needs (bowtie2: ~6 GB, but about an hour). The build runs once per
  `--databases_dir` and later runs reuse the stored index;
- to keep using a Bowtie2 `--custom_decontamination_index` from an earlier
  release. A Bowtie2 index is rejected at launch under `bwamem3`.

Clean-read counts from the two aligners are not directly comparable: bowtie2
keeps a pair without a concordant alignment, so a pair with a single host mate
survives.

Bowtie2's alignment settings (`--bowtie_*`, used with `--read_aligner bowtie2` only) are listed under
[Alignment Parameters](parameters.md#alignment-parameters).

### 5.3 Taxonomic Profiling

- **Does:** profiles the clean reads with one profiler or several: sylph (default; GTDB
  genomes, relative abundance and estimated read pairs per genome), Kraken2 with Bracken
  abundance re-estimation, sourmash, or mOTUs (marker genes; GTDB taxonomy). Tables,
  figures per rank and phyloseq-ready files follow.
- **Switch:** `--taxonomic_profiler sylph | kraken2 | sourmash | motus | none`, or a
  comma-separated list (`sylph,kraken2`), with the database key `--sylph_db`,
  `--kraken2_db`, `--sourmash_db` or `--motus_db` of each listed profiler.
- **Several profilers:** each one runs on the same clean reads and keeps its own files,
  summary tables and report section; nothing is combined across them, because their
  databases, taxonomies and abundance definitions differ. The first listed is the
  primary one: it keeps every name of a one-profiler run, and each further profiler
  gets `Reads_report_taxonomy_<profiler>.csv`, the summary tables
  `taxonomy_<profiler>_*` and `watchlist_<profiler>`, the `samples_qc` columns ending
  in `_<profiler>` and a report section "Taxonomy (<profiler>)".
  `pipeline_info/taxonomic_profilers.tsv` lists them. Cost is the sum of the
  profilers'. When results directories are merged into one summary, the primary
  profiler and its database must be the same in all of them; a further profiler run
  against different databases is left out of the merged summary, with a note.
- **Needs:** the profiler's database: sylph `gtdb_r232` 20 GB, Kraken2 `standard-8`
  7.5 GB (6.0 GB to download; `gtdb_220` 497 GB, **415 GB to download**), sourmash 3.0 GB, mOTUs `v4.1` 5.6 GB to download and
  9.1 GB on disk (table in section 8).
- **Costs:** Kraken2 needs about 1.1 × its database's `hash.k2d` + 2 GB of RAM, which
  rules out `gtdb_220` on most nodes
  ([troubleshooting](troubleshooting.md#kraken2-is-killed-exit-137-or-runs-for-hours-with-a-large-kraken2-database)).
  The sourmash k-mer database is fetched again into every new work directory unless it
  is passed with `--custom_sourmash_db` (section 8). `MOTUS_PROFILE` takes 8 CPUs and
  20 GB per sample (measured: 16 GB peak whatever the sample size, about 0.17 CPU-h per
  million reads).
- **Outputs:** `02_taxonomy/`, explained in section 7.3.
- **Caveats:** sylph, Kraken2 and mOTUs profile R1 and R2 only, not the singleton
  file; sourmash uses the singletons as well. mOTUs uses only the reads on its marker
  genes (0.08 to 0.45 % of the reads when measured), so its classified fraction is a
  share of marker-gene inserts, not of reads, and a profile resting on few inserts (a
  small or low-biomass sample) is low-confidence: see the mOTUs point of section 7.3. Sylph's classified fraction depends on its
  read-identity estimate, which reads from genomes absent from the database skew;
  `--sylph_read_seq_id 99.5` corrects it (see
  [`--sylph_read_seq_id`](parameters.md#--sylph_read_seq_id)).
- **Options:** [Taxonomy Profiling Parameters](parameters.md#taxonomy-profiling-parameters)
  and, for the figures and `--create_phyloseq_rds`,
  [Taxonomy Visualization Parameters](parameters.md#taxonomy-visualization-parameters).

### 5.4 Read-level ARG Prediction

Three independent ARG tools, and a fourth stage for metal and biocide resistance genes
(last heading of this section), each with its own switch; none needs an assembly. The ARG
tools report in different units and are compared in the summary only where they can be (section 7.2).

- **Does:** RGI maps the reads to CARD and WildCARD (`rgi bwt`) and assigns each gene's
  reads to species with its k-mer step (pathogen of origin); K-MARVEL assembles CARD
  protein ARGs from the reads; ARGs-OAP profiles the reads against SARG, normalised
  per cell and per 16S copy.
- **Switches:** `--rgi_prediction`, `--kmarvel_prediction`, `--args_oap_prediction`
  (all `false` by default).
- **Needs:** RGI the CARD database with WildCARD (downloaded and loaded by the pipeline,
  500 MB to 50 GB; or prepared by hand, [`RGI_WILDCARD_USAGE.md`](RGI_WILDCARD_USAGE.md));
  K-MARVEL the CARD 4.0.1 data (4.6 MB); ARGs-OAP nothing (SARG ships in its image).
- **Costs:** `RGI_BWT` 4 CPUs and 8 GB; `RGI_KMER` 2 CPUs and 36 GB (72 and 108 GB on
  retries); K-MARVEL and ARGs-OAP 8 CPUs and 36 GB per sample.
- **Outputs:** `05_arg_prediction/read_level/`, explained in section 7.4, and the
  summary's ARG tables (section 7.2).
- **Options:** [ARG Prediction Parameters](parameters.md#arg-prediction-parameters).

#### RGI

RGI runs `rgi bwt` (aligner `--rgi_aligner`, KMA by default) on R1 and R2 of each
sample, then `rgi kmer_query` on the mapped reads for the pathogen of origin. A CARD
database without the k-mer files for `--rgi_kmer_size` still runs `rgi bwt`; the
pathogen-of-origin step is then skipped with a warning. `--rgi_include_wildcard false`
loads CARD alone: a much smaller download, without WildCARD's variants and without the
pathogen of origin. Manual CARD and WildCARD
preparation: [`RGI_WILDCARD_USAGE.md`](RGI_WILDCARD_USAGE.md) ("Manual CARD Database
Preparation").

#### K-MARVEL

K-MARVEL read-level ARG detection (`--kmarvel_prediction`).
[K-MARVEL](https://bitbucket.org/amr-avengers/k-marvel) assembles CARD protein
ARGs straight from the reads (translated k-mer search, gene-centric protein
assembly), removes chimeric assemblies, keeps housekeeping-gene variant models
only when they carry a resistance SNP from CARD's `snps.txt`, and confirms
every assembled ARG with blastp. It runs per sample on the host-removed reads
(R1, R2 and singletons pooled) in short-read mode, whose k-mer (6) and
extension (9) sizes are fixed by the tool and not exposed.

Its thresholds (`--kmarvel_min_coverage` and `--kmarvel_min_identity`, 90 % each, and
`--kmarvel_min_read_length`, 100 bp) are under
[ARG Prediction Parameters](parameters.md#arg-prediction-parameters).

**Notes**:
- K-MARVEL has no bioconda package; the pipeline runs it from its own image
  (`ghcr.io/gene2dis/bugbuster-kmarvel`, built from `containers/kmarvel/`),
  which also carries BLAST+ 2.17.0.
- The default database is the CARD 4.0.1 data release (~4.6 MB). CARD is free
  for academic use; commercial use needs a licence from CARD.
- A sample with no ARG found still gets a (header-only) table and an all-zero
  column in the summary matrices. If blastp fails for a sample with ARGs, the
  task fails instead of publishing unfiltered results.
- Counts are K-MARVEL's supporting reads, which count read pairs (both mates
  of a fragment count once). They are not normalised here; the results summary
  turns them into RPM and RPKM of clean read pairs.
- The allele K-MARVEL reports among close variants of one gene is not stable
  (simulated TEM-1 reads were called TEM-117, TEM-192 or TEM-246 depending on
  the read subset). Compare samples with `KMARVEL_gene_family_matrix.tsv`;
  treat the per-ARO matrix as allele-level detail.

#### ARGs-OAP

[ARGs-OAP](https://github.com/xinehc/args_oap) 4.0.0 (`--args_oap_prediction`)
profiles ARGs against its structured SARG database. Stage one estimates each
sample's 16S copies (GreenGenes) and cells (essential single-copy marker
genes) and extracts ARG-like reads with DIAMOND; stage two searches those reads
with BLASTX against SARG and normalises the hits by SARG type (antibiotic
class), subtype and gene. Both stages run in one task per sample on the
host-removed reads. SARG ships inside the image, so there is no database to
download or point to.

**Notes**:
- Copies per cell = SARG copies / nCell, where a copy is a read weighted by
  the share of the reference it covers (a read on a two- or three-component
  reference also counts 1/2 or 1/3). It is not RPKM: compare ARGs-OAP with
  K-MARVEL / RGI only qualitatively. ppm counts single reads.
- ARGs-OAP treats a singleton file as a separate sample and normalises it by
  its own cells; `args_oap_summary/` adds each sample's singletons to its pairs
  and recomputes the normalisation over both, so its numbers differ slightly
  from ARGs-OAP's own per-sample tables when a sample has singletons.
- A sample where stage two has nothing to normalise (no 16S or cell estimate:
  stage two is skipped; or no read left after the SARG search) keeps
  `metadata.txt` only, and `stage_two_status.txt` says `not_normalised` or
  `no_sarg_hit` (else `ok`); the report carries that status instead of failing.
  If stage one drops an input file after an error (ARGs-OAP only logs a
  warning), the task fails (exit 137, retried with more memory, when a stage
  one process was killed for memory). An empty singleton file is skipped.
- The image indexes its bundled databases on first use; the task runs a copy
  of the `args_oap` package from its work directory so this also works on a
  read-only singularity/apptainer image (~12 s per task).
- `--read_arg_prediction` is a deprecated alias of `--args_oap_prediction`
  (it used to run KARGA, KARGVA and ARGs-OAP together; KARGA and KARGVA were
  removed).

#### Metal and biocide resistance genes in the reads

`--metal_biocide_reads` quantifies the genes that confer resistance to metals
or to biocides in each sample's clean reads, as two classes. It runs ARGs-OAP
4.0.0 a second time, at its defaults, with the 748 metal / biocide proteins of
PanRes 3.0.0 (`--panres_db`, `--custom_panres_db`) as a custom database
(`args_oap make_db`, once per run), and reports copies per cell and per 16S
copy per gene. It needs no assembly and no other option.

**Notes**:
- With `--args_oap_prediction`, each sample takes the read, 16S and cell
  estimates of the SARG run (`metadata.txt`) and stage one only extracts the
  candidate reads (`--skip`). Without it, stage one makes the estimates itself:
  the same values, at the cost of the estimate (about 5 min instead of 2 min
  per sample of 3.8 M read pairs).
- Outputs: `05_arg_prediction/read_level/metal_biocide/<sample>_metal_biocide_args_oap/`
  (ARGs-OAP's own folder, with `stage_two_status.txt`: `ok`, `no_hit` or
  `not_normalised`) and `metal_biocide_summary/` with
  `metal_biocide_read_genes.tsv` (one row per sample and PanRes protein with
  reads: `class` metal, biocide or metal+biocide, `also_drug`, `compound`,
  `hits`, `copies_per_cell`, `copies_per_16S`; singletons added to the pairs as
  in `args_oap_summary/`) and `metal_biocide_read_cells.tsv` (nRead, n16S,
  nCell, reads with a hit and the status per sample).
- A gene of class metal+biocide counts in both class totals, so the two totals
  cannot be added.
- The reads are assigned among the metal / biocide proteins only. A read of a
  related gene that is not in that set (another efflux pump, for example) can
  therefore be counted. Measured against the whole of PanRes on three samples:
  at most 0.6 % of the metal and 2.8 % of the biocide copies per cell belonged
  to proteins PanRes types as antimicrobial resistance only. Searching the
  whole of PanRes instead was not adopted: it lowered the class totals by
  1-7 % (metal) and 5-26 % (biocide), and nearly all of that went to 296
  PanRes entries taken from MegaRes that carry no resistance type. Half or less
  of those copies were on an entry with the name of the very gene that lost
  them (silC, acrB, tolC, mdfA); the rest, up to 3 % of the metal and 10 % of
  the biocide copies per cell of a sample, on entries with another name, which
  may be other genes that the subset counts as a metal / biocide gene.
- Many of the biocide genes are multidrug efflux pumps that ARG databases also
  hold (`also_drug` = 1): the read-level ARG tables can count the same reads.
  These genes are in no ARG table, tier or count, and the two are never merged.
- As for the contigs (5.8), the search is by similarity to known genes: no hit
  is not evidence of absence in a community far from the reference organisms.

### 5.5 Read-level Functional Profiling

- **Does:** profiles the functions in the clean reads with one backend per run: Woltka
  (KO, EC, COG, Pfam and MetaCyc read counts against the Web of Life genomes), SUPER-FOCUS
  (SEED subsystem levels 1-3) or HUMAnN 4 (MetaCyc pathways, KO and EC in RPK). Woltka
  and HUMAnN also give CPGE (reads per kb per genome equivalent), with MicrobeCensus.
- **Switch:** `--read_level_functional woltka | superfocus | humann | none` (default
  `none`). Needs no assembly.
- **Needs:** WoLr2 ~94 GB, SUPER-FOCUS DB_90 ~0.7-0.9 GB, or HUMAnN ~71 GB (~33 GB with
  `--humann_db v4_alpha-ec_filtered`); best downloaded once (section 8).
- **Costs:** the Woltka alignment needs at least 68 GB of RAM; HUMAnN peaked at ~23.5 GB
  and ~9 min per test sample; SUPER-FOCUS ~16 GB and 66-93 min per real sample (more in
  section 5.9, *Functional annotation branches*).
- **Outputs:** `07_functional_annotation/reads/` and the `read_*` tables of
  `07_functional_annotation/summary/`, explained in section 7.7; never merged with the
  contig tables.
- **Options:** [Functional Annotation Parameters](parameters.md#functional-annotation-parameters).

> **Note for `--read_level_functional woltka`:** host-removed reads are aligned with
> Bowtie2 to the Web of Life release 2 (WoLr2, 15,953 genomes) using the SHOGUN
> multi-hit settings (`-k 16`, the WoL/Qiita standard), and Woltka assigns each read
> to the WoLr2 ORF it overlaps (≥ 80 % of the read inside the ORF). Mates are counted
> as separate reads, and a read whose reported alignments (up to 16 within the
> score threshold) hit k ORFs contributes 1/k to each
> (`--woltka_uniq` leaves such reads unassigned instead). ORF counts are then
> summarized to KO, EC (via KO), COG functional categories (via KO), Pfam families
> and MetaCyc pathways from the WoLr2 maps, using the contig branch's COG and Pfam
> vocabularies (details in section 7.7). **A read contributes its full weight once to each distinct
> term its ORF carries** (an ORF with two KOs counts toward both; the same intentional
> double counting as the contig branch). The branch runs on any container engine,
> needs no assembly (it also works with `--assembly_mode none`), and its tables are
> reported **separately** (`read_*` files). Woltka identifies reads by name, so input
> reads must have unique names (normal for sequencer output; some simulated test
> datasets reuse names, and Woltka then counts same-named reads once). Read-level
> profiling recovers the unassembled fraction but over-predicts, so it is never
> merged with the assembly-based tables. The WoLr2 database is ~94 GB and
> alignment needs **≥ 68 GB RAM** per task; pre-download it once and pass
> `--custom_woltka_db` (section 8, Manual Database Download).

> **Note for `--read_level_functional superfocus`:** each sample's host-removed R1, R2
> and singleton reads are concatenated into one query (mates counted as separate
> reads) and profiled with SUPER-FOCUS 1.8 against its DB_90 SEED subsystem cluster
> database, using DIAMOND blastx (default) or MMseqs2 (`--superfocus_aligner
> mmseqs2`). For each read, its equal-best-e-value hits passing the SUPER-FOCUS
> defaults (≥ 60 % identity, ≥ 15 aa alignment, e-value ≤ 1e-5; set in the
> `SUPERFOCUS` `ext.args`) are counted, and **each read with a hit contributes
> exactly 1**, divided 1/k across the k distinct SEED (subsystem, function)
> assignments of its best hits. The pipeline sums these function-level counts to SEED
> subsystem levels 1–3 (ontologies `seed_level1`, `seed_level2`, `seed_level3`;
> accessions are path-qualified — `L1`, `L1 | L2`, `L1 | L2 | L3` — because the
> level-2 placeholder `-` occurs under many level-1 categories). SEED is never
> mapped to KO or EC, and the read tables are never merged with the contig branch.
> **No CPGE is produced:** a SEED hit carries no gene
> length, so no RPK (and no CPGE) exists — `abundance_cpge` stays blank and
> `cpge_status` is `not_applicable`; MicrobeCensus still runs and its AGS / genome
> equivalents are reported in `read_sample_summary.tsv`. The cluster level is fixed
> at DB_90 (~0.74 GB DIAMOND / ~0.9 GB MMseqs2 download, only the selected
> aligner's archive). MMseqs2 builds its k-mer index for the database at every run
> (~13 GB RAM, ~45 s on 16 CPUs), and in its fast mode its result for borderline
> reads can vary slightly with the thread count; DIAMOND results are stable. In its
> fast mode MMseqs2 was also somewhat less sensitive in a single spot check (one
> 2,000-read test sample: DIAMOND 1,011 reads hit, MMseqs2 924). The branch runs on
> any container engine (docker included) and needs no assembly.

> **Note for `--read_level_functional humann`:** HUMAnN 4 is an **alpha** release;
> the pipeline pins exactly HUMAnN 4.0.0a2 with MetaPhlAn 4.1.2 and the MetaPhlAn
> database `mpa_vOct22_CHOCOPhlAnSGB_202403` (the only combination this HUMAnN
> build accepts — an existing MetaPhlAn 4 database such as vJun23 is refused).
> Each sample's host-removed R1, R2 and singleton reads are concatenated into one
> input (mates counted as separate reads). HUMAnN prescreens the community with
> MetaPhlAn, aligns the reads to the pangenomes of the detected species
> (ChocoPhlAn, nucleotide search), then searches the remaining reads against
> UniRef90 (translated search; HUMAnN 4 offers only the EC-filtered UniRef90
> database). It runs with `--count-normalization RPKs`, so **`abundance_native` is
> RPK** (`native_unit = rpk`) and CPGE is computed as for
> Woltka (`CPGE = RPK / genome_equivalents`, blank without MicrobeCensus). Three
> ontologies are reported: `metacyc` (HUMAnN's MetaCyc pathway abundance), and
> `ko` / `ec`, which the pipeline derives from HUMAnN's gene families with the
> HUMAnN 4 mapping files — a gene family carrying several terms contributes its
> full RPK to each (the same intentional double counting as the other branches).
> HUMAnN 4 gene families are a mix of UniRef90 and UniClust90 clusters: only
> UniRef90 families can map to a KO, while EC maps cover both, so KO coverage is
> lower than EC coverage. **KO tables from this backend are sparse:** HUMAnN
> 4.0.0a2's utility mapping ships a legacy UniRef90→KO map that does not cover
> most HUMAnN 4 gene families — on the nf-core test reads only 17–18 % of the
> gene-family abundance mapped to a KO, against 39–61 % for EC (UniClust90
> families were only 3–4 % of the abundance, so they are not the cause). Check
> the `ko` row of `read_annotated_fraction.tsv` for your data before relying on
> HUMAnN KO tables; for KO profiles, the Woltka backend or the contig branch are
> better sources. `read_annotated_fraction.tsv` reports, for HUMAnN, the
> share of reads mapped by HUMAnN (`any` row: reads given minus `READS_UNMAPPED`)
> and, per ontology, the share of the gene-family RPK that carries a term (blank
> read columns; for `metacyc`, the share of pathway abundance outside `UNMAPPED` /
> `UNINTEGRATED`). The raw HUMAnN tables (MetaPhlAn profile, gene families,
> MetaCyc reactions, pathway abundance, log) are published per sample; HUMAnN
> 4.0.0a2 writes no pathway-coverage table. Two defects of this alpha are worked
> around: its own `humann_renorm_table` / `humann_regroup_table` mishandle the
> `READS_UNMAPPED` row (the pipeline does its own regrouping — drop that row if you
> post-process the raw tables), and a sample name containing `s__` or `t__`
> crashes its MetaPhlAn-profile parsing, so such names are rejected at launch.
> Database footprint: ~71 GB with the full ChocoPhlAn (`--humann_db
> v4_alpha-full`, default) or ~33 GB with the EC-filtered one
> (`v4_alpha-ec_filtered`: fewer gene families and KOs); the MetaPhlAn prescreen
> loads a ~20 GB Bowtie2 index. The branch runs on any container engine and needs
> no assembly.

### 5.6 Assembly

- **Does:** assembles the clean reads with MEGAHIT, per sample (`assembly`, the default)
  or pooled (`coassembly`, optionally one co-assembly per metadata group), and keeps the
  contigs of at least `--bbmap_length` bp (1000). An assembly left with no contig is
  dropped before the contig stages, with a warning; its sample keeps its read-level
  results.
- **Switch:** `--assembly_mode assembly | coassembly | none`.
- **Needs:** no database.
- **Costs:** per-sample MEGAHIT requests 72 GB and 16 CPUs; a co-assembly 6 GB per GB of
  gzipped pooled reads (at least 72 GB), capped by `--max_memory`, so a large
  co-assembly needs `--max_memory` above its 128 GB default.
- **Outputs:** `03_assembly/`, and the summary's `assembly_stats` and
  `assembly_read_use` (section 7.2).
- **Options:** [Assembly Parameters](parameters.md#assembly-parameters)
  (`--assembly_read_reduction`, `--megahit_k_list`, `--megahit_min_count`,
  `--bbmap_length`).

**Only the assembler input is reduced.** With `--assembly_read_reduction
normalize`, MEGAHIT assembles the normalized reads, and everything after it
(BBMap's contig filter, the read alignments, coverage, binning and gene
counting) uses the full clean reads, so abundances and bin depths are not
affected. Normalization pays off on deep co-assemblies; on a 19.4 M-pair
co-assembly it cost more CPU time than it saved (see
[the assembly benchmark](benchmarks/assembly_2026.md) and `docs/parameters.md`
for the numbers behind each setting).

**Co-assembly per group.** `--assembly_mode coassembly` pools every sample of
the run into one co-assembly. To co-assemble groups of samples instead (one
site, one subject, one time point), name a column of the metadata table with
`--coassembly_group_by`; each distinct value gets its own co-assembly:

```
sample	site	visit
S01	river north	V1
S02	river north	V2
S03	lake	V1
```

```bash
nextflow run main.nf --input samplesheet.csv --output ./results \
    --assembly_mode coassembly --sample_metadata samples.tsv --coassembly_group_by site \
    --include_binning true -profile docker
```

This makes two co-assemblies, `river_north` (S01, S02) and `lake` (S03): the
label is the value with characters other than letters, digits, `.`, `_` and
`-` replaced by `_`. A label is the id of its co-assembly, so it follows the
sample-name rules (*Input Requirements* in section 4: not `1` or `NA`, no `__`, no
trailing `_`, not `coassembly` or `multisample`) and may not be a sample name; a value that
breaks them stops the run at launch. Every sample of the samplesheet needs a row with a value;
rows for other samples are ignored, so one table can serve several batches.
Each sample is aligned once, to its own group's co-assembly, and every later
step (binning, MAG depth, contig taxonomy and ARGs, geNomad, the contig and MAG
functional branches) runs per group. A group's outputs go under
`<stage>/coassembly/<label>/` (for example `03_assembly/coassembly/lake/` and
`04_binning/coassembly/lake/`), and `pipeline_info/coassembly_groups.tsv` lists
each sample's group; in the run summary the `assembly` column holds the label.
A one-sample group is allowed: it is that sample's assembly, binned like a
co-assembly (SemiBin2's `--semibin_coassembly_env_model`). Without
`--coassembly_group_by` nothing changes: one co-assembly called `coassembly`.
Use a new `--output` when you change the assembly design (per sample, one co-assembly,
groups): the group table is replaced, but the folders of the earlier design stay beside
the new ones.
To keep per-sample assemblies but bin them with every sample of a group's
coverage, see *Multi-sample binning* in 5.7.

**Keep each group's samples in one batch.** A co-assembly only sees the samples
of its run: a group split across two runs is co-assembled twice, and the two
co-assemblies' MAGs are not the same genomes. The summary of several batches
keeps same-named groups of different batches apart by the `batch` column.

### 5.7 Binning

- **Does:** bins each assembly's contigs into genomes (MAGs, metagenome-assembled
  genomes) with one to three binners, refines them with Binette when two or more ran,
  scores them with CheckM2 and classifies them with GTDB-Tk; optionally checks them for
  chimerism (GUNC), bins per-sample assemblies with every sample's coverage
  (multi-sample binning) and dereplicates the run's MAGs (galah + CoverM).
- **Switches:** `--include_binning` (needs an assembly), `--binners`, and
  `--gunc_prediction`, `--multisample_binning`, `--dereplicate_mags`.
- **Needs:** CheckM2 (2.9 GB) and GTDB-Tk r232 (~61 GB download, ~94 GB unpacked) databases; GUNC's
  reference (7.2 GB download) with `--gunc_prediction`.
- **Costs:** GTDB-Tk requests 256 GB (60-142 GB measured), capped by `--max_memory`;
  Binette 36 GB (11-13 GB measured); COMEBin is the costly binner (below); GUNC,
  multi-sample binning and dereplication under *Cost of ...* at the end of this section.
- **Outputs:** `04_binning/`, explained in section 7.5, and the summary's `mags` and
  `mag_abundance` tables (section 7.2).
- **Options:** [Binning Parameters](parameters.md#binning-parameters).

This section covers the binners and their refinement, the coverage they bin on
(co-assembly and its groups, 5.6; multi-sample binning of per-sample assemblies) and
run-level dereplication. The MAG depth and how to read GUNC's result are in 7.5.

#### Binner Selection

`--binners` is a comma-separated list of `semibin` (the default), `metabat2` and
`comebin`; at least one (case is ignored, and a name given twice counts once).

```bash
--include_binning true --binners semibin                    # default: one fast binner, no refinement
--include_binning true --binners semibin,metabat2           # two binners + Binette refinement
--include_binning true --binners semibin,metabat2,comebin   # all three + Binette (COMEBin is costly, below)
```

**Selection logic:**
- **1 binner selected** → runs that binner only, no refinement, binner output used directly; CheckM2 scores its bins in a separate step
- **≥2 binners selected** → runs selected binners + Binette bin refinement; Binette's own CheckM2 run scores the raw and the refined bins, and the pipeline publishes those reports in `quality/checkm2/` (no separate CheckM2 step)

**Co-assembly coverage.** Under `--assembly_mode coassembly` each sample's reads
are aligned once against the co-assembly (its group's, with
`--coassembly_group_by`). Those per-sample BAMs give MetaBAT2
and COMEBin one coverage column per sample, count genes for the functional
branch and give each refined bin its per-sample depth; SemiBin2 (whose
pre-trained models take one coverage column) gets their `samtools merge`, the
pooled BAM. On a five-sample co-assembly the per-sample depths raised
MetaBAT2's MIMAG high-quality bins from 11 to 23
(`docs/benchmarks/binning_2026.md`); on a three-sample one COMEBin cost the
same with the per-sample BAMs as with the pooled BAM, and Binette kept 9 MAGs
instead of 8 (`docs/benchmarks/coassembly_comebin_bams_2026.md`).

> **COMEBin is costly.** It runs on CPU only (the pipeline has no GPU path; 8 CPUs
> per sample) and took 38 CPU-hours (6 h wall) on a 37 Mbp per-sample assembly,
> about 370 times SemiBin2; its cost grows with the assembly, about 1-1.6
> CPU-hours per Mbp of contigs. In the
> [binning benchmark](benchmarks/binning_2026.md) adding it to SemiBin2 + MetaBAT2 gave
> Binette one more genome and one more high-quality bin on one sample, and the
> only passing bin on a small one. A failed attempt is retried with smaller
> batches; if the last attempt fails too, the run goes on without it, with a
> warning and a line in `pipeline_info/binners_without_bins.tsv`.

#### Multi-sample binning and run-level dereplication

Both are optional and off by default; a run without them keeps its outputs.

Their parameters: `--multisample_binning` and `--multisample_group_by` (a column of
`--sample_metadata`; cross-mapping inside each group only), `--dereplicate_mags` and
`--dereplicate_ani` (95 for species, 99 for strains), under
[Binning Parameters](parameters.md#binning-parameters).

**Multi-sample binning.** In the default per-sample mode, MetaBAT2 bins each
assembly with one depth column, its own sample's. With `--multisample_binning`
each sample is aligned once more (bwa-mem3, with the per-sample alignment's
filters) to the concatenation of all its group's assemblies, contigs named
`<sample>:<contig>`; the concatenation's depth table is split back per assembly,
and MetaBAT2 bins each assembly with one depth column per sample of the group:
contigs of one genome rise and fall together across samples, which separates
genomes that composition alone cannot. SemiBin2 keeps its pre-trained model on
the sample's own alignment (a pre-trained model takes one coverage column), and
Binette refines as before. On four samples (the
[multi-sample binning benchmark](benchmarks/multisample_binning_2026.md)) the
refined bins went from 27 to 29 CheckM2 high-quality and from 3 to 4 MIMAG high,
with the same 31 species: multi-sample coverage completes existing bins rather
than finding new genomes. It needs `--assembly_mode assembly` (a co-assembly
already gives MetaBAT2 one column per sample), `--include_binning`, `metabat2` in
`--binners` and `--read_aligner bwamem3`.

- **Cost.** One extra alignment per sample, against a reference that grows with
  its group: 2.1 CPU-hours for the four samples of the benchmark, ~40 % more
  alignment-plus-binning CPU. An alignment's cost follows the sample's reads
  more than the reference's size. N × N alignments (every sample to every
  assembly) were not chosen: they grow with the square of the samples (400 at
  20 samples) for no better bins.
- **Groups.** `--multisample_group_by <column>` cross-maps inside each group of
  a metadata column (one site, one subject), with the rules of
  `--coassembly_group_by` (every sample needs a value; labels become
  `pipeline_info/multisample_groups.tsv`). Groups bound the concatenation:
  indexing it takes memory that grows with the group (2.3 GB for 252 Mbp; a
  human genome's 3 Gbp takes ~60-75 GB), and a read from a genome assembled in
  k samples is placed on one of its k copies. The run warns at launch when a
  group (or the ungrouped run) has more than 20 samples. A group with one
  sample in the samplesheet is binned as without the option; one that QC
  leaves with a single sample still goes through the concatenation alone.
- **The concatenation's depths are not abundance.** Because reads split
  between copies of a genome, a sample's depth on a contig of the
  concatenation was 0.32-0.97 of its true depth in the benchmark. They feed
  MetaBAT2 only: the MAG depth (`coverage/<sample>_bin_depth.tsv`,
  `mag_abundance`), featureCounts and everything else keep the sample's own
  alignment. Nothing new is published apart from the group table
  (`pipeline_info/multisample_groups.tsv`, with `--multisample_group_by`).
- COMEBin keeps the sample's own BAM. With the group's columns its own bins
  improved, but the refined bins did not change by more than COMEBin's spread
  under a change of contig names ([multi-sample binning benchmark](benchmarks/multisample_binning_2026.md)).

**Run-level dereplication.** Per-sample assemblies recover the same genome
from several samples. `--dereplicate_mags` clusters the refined MAGs of every
assembly of the run with galah 0.6.2 at `--dereplicate_ani` (skani ANI; 95 %
groups MAGs of one species) and keeps one representative per cluster, the MAG
with the highest completeness − 5 × contamination (Binette's CheckM2 reports;
the representatives dRep would choose, in seconds). CoverM 0.8.0 then maps each
sample's read pairs to the representatives (strobealign, reads at ≥ 97 %
identity) for each representative's share of the sample's reads, mean and
trimmed mean depth and covered fraction: one set of genomes, measured in every
sample of the run. Outputs in `04_binning/dereplicated/`: `mag_clusters.tsv`,
`representatives/<assembly>_<bin>.fa` and `abundance/<sample>_coverm_genome.tsv`;
the summary's `mag_clusters` and `mag_cluster_abundance` tables. It works with
or without multi-sample binning, in either assembly mode, and needs
`--include_binning` with at least two `--binners`. On the benchmark's four
samples, 45 MAGs gave 31 clusters at 95 % (32 at 99 %); CoverM took ~1.3
CPU-hours and ~14 GB in all.

**Dereplication covers this run's samples only.** A study processed in several
runs (batches) gets one set of clusters per run, and a species' cluster has a
different name in each. Dereplicate the merged MAGs downstream, from the
results of every batch, for study-wide clusters; the merged summary keeps each
batch's clusters apart by the `batch` column. `mag_abundance` (each MAG against
its own assembly's alignment) and `mag_cluster_abundance` (the representatives
against every sample's reads) are different measures: do not mix them.

#### Binner and refinement parameters

The CheckM2 thresholds of a refined bin (`--bin_min_completeness` 50,
`--bin_max_contamination` 10; used only with two or more binners), the SemiBin2 models
and co-assembly mode, the random seeds, GTDB-Tk's pplacer threads and MetaBAT2's
settings are under [Binning Parameters](parameters.md#binning-parameters).
`--semibin_env_model` (default `human_gut`, with a launch warning when it is not set)
picks SemiBin2's pre-trained model for per-sample assemblies; use `global` for samples
that are not from a human gut.

**SemiBin Environment Models:**
- `human_gut`, `dog_gut`, `cat_gut`, `mouse_gut`, `pig_gut`
- `human_oral`, `chicken_caecum`
- `ocean`, `soil`, `wastewater`, `built_environment`
- `global` (for mixed/unknown environments)

#### Cost of GUNC

`--gunc_prediction` (GUNC 1.1.1, 8 CPUs, 16 GB requested) took 15-35 min per
assembly and 8.9-9.1 GB peak memory on the pipeline's validation runs (6-36 refined
MAGs each, ~7 of the 8 CPUs busy): Prodigal on each bin, then one DIAMOND
search of all the bins' genes against the 13.5 GB reference.

#### Cost of multi-sample binning and dereplication

`--multisample_binning` aligns each sample once more, to the concatenation of
its group's assemblies. On the samples of the
[multi-sample binning benchmark](benchmarks/multisample_binning_2026.md) (four per-sample
assemblies, 252 Mbp concatenated) the concatenation's bwa-mem3 index took
40 s and 2.3-2.5 GB, and an alignment took from 22 s to 12 min and up to 17.7 GB,
like the sample's own alignment; the index's memory grows with the group
(see *Groups* above). `--dereplicate_mags`: galah took seconds for 45 MAGs; CoverM
22 s to 8 min and 1.3-9.8 GB per sample (8 CPUs, 16 GB requested).

### 5.8 Contig Taxonomy, ARGs, Mobile Elements, Metal and Biocide Genes

- **Does:** classifies every contig with Metabuli and predicts the ARGs on its genes
  with DeepARG (`--contig_tax_and_arg`); classifies contigs as chromosome, plasmid or
  virus and finds proviruses with geNomad (`--genomad_prediction`); rates geNomad's
  viruses with CheckV (`--checkv_prediction`); predicts ARGs a second way with
  AMRFinderPlus (`--amrfinderplus_prediction`) and against CARD with RGI
  (`--rgi_contig_prediction`); finds integrons with IntegronFinder
  (`--integronfinder_prediction`) and IS elements near the ARGs with ISEScan
  (`--isescan_prediction`); reports metal and biocide resistance genes on the contigs
  (`--metal_biocide_contigs`: AMRFinderPlus's stress genes and DIAMOND against PanRes)
  and per refined bin (`--metal_biocide_mags`). With binning, each contig also carries
  its bin and the bin's GTDB-Tk classification.
- **Needs:** an assembly for each of them (`--checkv_prediction` also needs
  `--genomad_prediction`); the Metabuli `refseq_standard` database (110 GB on disk, an
  80 GB download) and DeepARG's (4.8 GB); geNomad 1.9 (2.2 GB), CheckV 1.5 (6.4 GB) and
  AMRFinderPlus 2026-10-29.1 (245 MB); for RGI on the contigs the CARD database of
  `--rgi_prediction` (CARD alone is enough); for `--metal_biocide_contigs` PanRes 3.0.0
  (19 MB) and AMRFinderPlus's database (the flag runs AMRFinderPlus). `--metal_biocide_mags`
  needs `--include_binning` and `--metal_biocide_contigs`, and no database.
- **Costs:** Metabuli 5-12 GB and 443-942 CPU-s per assembly, geNomad ~18 GB and
  1.1-5.5 CPU-hours per assembly, CheckV and AMRFinderPlus a few minutes, RGI on the
  contigs up to 23 min on 8 CPUs, IntegronFinder up to 1.5 h on one CPU, ISEScan up to
  half an hour on the ARG-bearing contigs (*Cost of ...* below); the metal / biocide
  search under half a minute per assembly, next to AMRFinderPlus's few minutes.
- **Outputs:** `05_arg_prediction/contig_level/` and `06_contig_taxonomy/`, and
  `05_arg_prediction/bin_level/` for `--arg_bin_clustering` and (`metal_biocide/`)
  `--metal_biocide_mags`; the
  combined contig table is explained in section 7.6, and the summary's contig ARG
  tables (`arg_contig_long`, `arg_contig_hosts`, `arg_contig_mobile`,
  `arg_contig_amrfinderplus`, `arg_contig_rgi`, `arg_contig_method_overlap`, `contig_integrons`,
  `arg_contig_is_elements`) and the metal / biocide tables (`metal_biocide_contig`,
  `metal_biocide_cooccurrence`, `metal_biocide_contig_identity`, `metal_biocide_mags`)
  in section 7.2.
- **Options:** [Contig Taxonomy Parameters](parameters.md#contig-taxonomy-parameters)
  (Metabuli scores) and [ARG Prediction Parameters](parameters.md#arg-prediction-parameters)
  (DeepARG).

**How it works.** Metabuli 1.2.0 classifies each contig as one sequence
(`classify --seq-mode 3 --lineage 1`) against `--metabuli_db`; a call needs
`--metabuli_min_score` (0.2), and a species call `--metabuli_min_sp_score` (0.5),
else it stops at genus or higher. DeepARG runs once per assembly on the proteins of the
shared Pyrodigal gene calling (`07_functional_annotation/gene_calling/`), the gene set
`--contig_level_functional` uses too. geNomad 1.13.0 runs end to end (nf-core
`genomad/endtoend`, with `--cleanup`) on each assembly. How Metabuli was chosen:
[contig classifiers benchmark](benchmarks/contig_classifiers_2026.md).

**ARGs per bin and their clusters.** `--arg_bin_clustering` (needs `--include_binning`,
not `--contig_tax_and_arg`) splits the assembly's DeepARG hits by refined bin and
clusters the ARG proteins of all bins with MMseqs2 at 90, 95, 99 and 100 % identity.
DeepARG is not run again per bin. The same sequence in different genomes is consistent
with horizontal transfer, not proof of it. Outputs in `05_arg_prediction/bin_level/`
(`deeparg/`, `proteins/`, `arg_fasta/`, `clustering/`) and the summary's `arg_mag_long`
and `arg_cluster_sharing` (7.2).

**Virus quality (CheckV).** `--checkv_prediction` (needs
`--genomad_prediction`) runs CheckV 1.1.1 `end_to_end` on each assembly's
geNomad virus FASTA: whole virus contigs and the provirus regions geNomad cut
out of contigs. CheckV estimates completeness from amino-acid identity to its
database's genomes (or, without a close one, from its viral HMMs), finds host
genes at a provirus's edges, and looks for terminal repeats. Its tiers:
`Complete` (terminal repeats or flanking host regions), `High-quality`
(> 90 % complete), `Medium-quality` (50-90 %), `Low-quality` (< 50 %),
`Not-determined` (nothing to estimate completeness from). Low-quality and
Not-determined mean a fragment, or a virus too novel for the database, not a
false virus call. The database (`--checkv_db` v1.5, 6.4 GB unpacked) is only
read. An assembly without virus calls gets a header-only quality summary, without a
CheckV run. Outputs in `06_contig_taxonomy/checkv/<sample>/<sample>_checkv/`
(co-assembly: `checkv/coassembly/coassembly_checkv/`, or
`checkv/coassembly/<group>/<group>_checkv/` with `--coassembly_group_by`).

**AMRFinderPlus (a second contig ARG tool).** `--amrfinderplus_prediction` runs
AMRFinderPlus 4.2.7 (nf-core `amrfinderplus/run`, patched for combined mode) on each
assembly's contigs together with their Pyrodigal proteins and GFF (`-n -p -g`), with
`--plus` and no `--organism`. Combined mode keeps what the nucleotide search finds:
allele names (`blaMUN-1`, `qnrB19`) and exact matches where Pyrodigal chose another
start codon than the reference's, which protein mode alone reports as the gene family
(BLASTP). Its table (all rows, stress and virulence included) and argNorm's CARD
mapping of it are in `05_arg_prediction/contig_level/amrfinderplus/<sample>/`. With
`--contig_tax_and_arg` its AMR rows join the contig table by Pyrodigal gene: a gene
both tools call is one row; a row called from the contig sequence on no predicted gene
keeps its own row. The two tools differ by design: on six test assemblies 214 genes
were called by both (the class agreeing every time), 130 by AMRFinderPlus only (gene
families, partial genes at a contig end) and 533 by DeepARG only, mostly broad efflux
and housekeeping families AMRFinderPlus does not report as resistance genes. The
database (`--amrfinderplus_db`, a pinned NCBI version) is only read; a Bakta database's
`amrfinderplus-db/<version>/` folder can be passed as `--custom_amrfinderplus_db`.

**RGI on the contigs (CARD).** `--rgi_contig_prediction` runs RGI 6.0.8 (`rgi main`
in protein mode) on each assembly's Pyrodigal proteins against CARD, with BLAST:
Perfect hits (identical to a CARD reference over its whole length) and Strict hits
(bit score at or above the model's curated cutoff); no Loose hits and no nudge. Protein
mode reads the genes the pipeline already has, so the hits join the other tools' by
gene id, and it finds the genes RGI's contig mode finds (to within 0-3 per assembly) at
a fraction of the cost. BLAST is used because DIAMOND's sequence masking scores some
exact matches below the cutoff: on six test assemblies DIAMOND missed 1-32 genes per
assembly that BLAST found, a Perfect QnrB19 among them. RGI's table is in
`05_arg_prediction/contig_level/rgi/<sample>/<sample>.rgi_main.txt`; with
`--contig_tax_and_arg` its hits join the contig table (the `rgi_*` columns) and the
summary (`arg_contig_rgi`, `arg_contig_method_overlap`). Read its hits with their
identity: a Strict hit passes a bit-score cutoff, not an identity one. On the six test
assemblies, the genes RGI shares with DeepARG or AMRFinderPlus had a median identity
of 98 % to the CARD reference, the genes only RGI reports 40 % (distant homologs of
van-cluster, efflux and regulator families: 434 of 670 RGI genes). For that reason
RGI's hits do not select contigs for ISEScan. For alleles, RGI's Perfect hits agree
with AMRFinderPlus' exact and allele matches (15 of 16 on the largest assembly). The
database is the one `--rgi_prediction` uses (`--rgi_card_version`,
`--custom_rgi_card_db`); WildCARD is not read by this stage, so with the read-level
stage off the pipeline loads CARD alone.

**Integrons (IntegronFinder).** `--integronfinder_prediction` runs IntegronFinder 2.0.5
(nf-core `integronfinder`, default mode; it ships its models, so no database) on each
assembly's contigs, which it treats as linear. It reports complete integrons (an
integron integrase and attC sites), In0 (an integrase without attC sites) and CALIN
(clusters of attC sites without an integrase); `00_summary/tables/contig_integrons.tsv`
counts them per assembly. With `--contig_tax_and_arg`, an ARG gene with at least half
its length inside an integron (the span of its integrase, attC sites and cassette
proteins) gets the integron's id and type in the contig table, and
`arg_contig_mobile.tsv` counts those genes (`arg_genes_in_integron`). The more sensitive
`--local-max` search is not used: on six test assemblies it found only CALINs of two
weak attC sites (E-values 0.0007-0.85), which changed from one assembly of the same
reads to another. To add it: `process { withName: 'NFCORE_INTEGRONFINDER' { ext.args =
'--local-max' } }` in a `-c` file. Outputs in
`06_contig_taxonomy/integronfinder/<sample>/Results_Integron_Finder_<sample>_filtered_contigs/`.

**IS elements near the ARGs (ISEScan).** `--isescan_prediction` runs ISEScan 1.7.3
(nf-core `isescan`; it ships its models) on the contigs of each assembly that carry an
ARG gene, a DeepARG hit or an AMRFinderPlus AMR row (`ARG_CONTIG_SUBSET`); with
`--metal_biocide_contigs`, also on those with a metal / biocide resistance gene. So it needs
`--contig_tax_and_arg`, `--arg_bin_clustering`, `--amrfinderplus_prediction` or
`--metal_biocide_contigs` (which turns AMRFinderPlus on). On whole
assemblies ISEScan took longer than any other contig-branch task (about 26 h per Gbp at
8 CPUs); the contig table and the summary only use the distance from an ARG gene to the
nearest IS element on the same contig, which the subset keeps (on six test assemblies:
7-8 % of the bases, the same elements found there). Each ARG gene on a contig with an
element gets `is_nearest_family`, `is_nearest_type` and `is_distance_bp` (0 =
overlapping), `arg_contig_mobile.tsv` counts the genes within 5 kb of one
(`arg_genes_near_is`), and `arg_contig_is_elements.tsv` lists the elements on the
ARG-bearing contigs per family. 5 kb is where the excess of ARG genes near IS elements
over other genes was largest on contigs of 50 kb or more (2-3x); on short contigs every
gene is near everything. Two caveats: ISEScan's E-value cutoffs depend on how much
sequence it searches, so its near-cutoff elements and its complete / partial call move
with the set of contigs (which depends on the ARG tools that ran); and some DeepARG
"vanS" calls (best hit `AY082011.1.gene2.p1`) lie inside IS200/IS605 elements and look
like their transposases, so they make up many of the genes at distance 0. Outputs in
`06_contig_taxonomy/isescan/<sample>/` (empty files when no element is found).

BlobTools' tables and phylum plot use Metabuli's calls and the database's own
taxdump; its 2025 `domain` rank is renamed `superkingdom` for BlobTools 1.1.1,
which otherwise wrote `undef` as every contig's superkingdom.

#### Metal and biocide resistance genes on the contigs and in the MAGs

`--metal_biocide_contigs` reports the genes of
each assembly that confer resistance to metals (mercury, arsenic, copper, silver, ...)
or to biocides (quaternary ammonium compounds and other disinfectants), as two classes.
They are not ARGs: they are in no ARG table, tier or count. Two sources are joined by
Pyrodigal gene:

- AMRFinderPlus's stress genes of subtype METAL or BIOCIDE (NCBI's Reference Gene
  Catalog, at AMRFinderPlus's own cutoffs). The flag turns AMRFinderPlus on (the launch
  log says so), with `--amrfinderplus_db`; its ACID and HEAT rows stay in its own table.
- The 748 metal and biocide resistance proteins of PanRes 3.0.0 (`--panres_db`, 19 MB,
  licence CC BY-NC 4.0; or `--custom_panres_db`, a directory of the PanRes files as
  Zenodo provides them), searched with DIAMOND 2.1.13 `blastp --very-sensitive`. The
  best hit by bit score counts when it has at least `--metal_biocide_min_identity` (90)
  % identity over at least `--metal_biocide_min_coverage` (80) % of the PanRes protein.

Outputs in `05_arg_prediction/contig_level/metal_biocide/<sample>/`:
`<sample>.panres.blastp.tsv` (every DIAMOND hit, before the cutoffs),
`<sample>.metal_biocide_genes.tsv` (one row per gene: `class` metal, biocide or
metal+biocide, `compound`, `found_by` amrfinderplus / panres / both, and each source's
columns) and `<sample>.metal_biocide_identity_bands.tsv`. The run-level
`05_arg_prediction/contig_level/summary/Contig_metal_biocide_genes.tsv` adds, from the
tools that ran, the bin, geNomad's plasmid / virus call, the integron
(`--integronfinder_prediction`), the nearest IS element (`--isescan_prediction`, which
then also reads the contigs of these genes;
`06_contig_taxonomy/isescan/<sample>/<sample>.isescan_contigs.tsv` says why each
contig was chosen) and the ARG genes on the same contig. ISEScan's E-values depend on
the size of its input, so with both flags an IS element close to its cutoff can appear
or disappear on an ARG-bearing contig too (measured on six assemblies: 127 of 129
elements unchanged, one 171 bp partial element lost, one assigned to another cluster of
the same family). `--metal_biocide_contigs` needs no `--contig_tax_and_arg`. The summary gains `metal_biocide_contig`,
`metal_biocide_cooccurrence` and `metal_biocide_contig_identity` (7.2).

`--metal_biocide_mags` (needs `--include_binning` and `--metal_biocide_contigs`) reports
these genes per refined bin. It runs no search: `METAL_BIOCIDE_MAG_REPORT` takes the rows
of `Contig_metal_biocide_genes.tsv` whose contig is in a refined bin (Binette's bins with
two or more binners, the binner's own with one) and writes
`05_arg_prediction/bin_level/metal_biocide/Mag_metal_biocide_genes.tsv` (one row per bin
and gene, with the contig table's columns) and `Mag_metal_biocide_counts.tsv` (genes per
bin and class; a metal+biocide gene counts in both). The flag also labels the contigs
with their bin, which otherwise needs `--contig_tax_and_arg` or `--arg_bin_clustering`,
so the contig table then has its `bin` column. The summary gains `metal_biocide_mags`
(each gene with the MAG's quality tier, GTDB-Tk classification and, with
`--dereplicate_mags`, its cluster) and the `mags` columns `n_metal_genes` and
`n_biocide_genes`. A MAG holds only the contigs a binner placed in it: plasmids,
integrons and other mobile elements are often left unbinned, so a gene on an unbinned
contig is in the contig table only.

With any of the three flags the report has the section "Metal and biocide resistance"
(7.2): what ran, the read-level abundance by compound, the contig genes with their
mobile context and co-occurrence with ARGs, and the genes per MAG.

How to read it: the search is by similarity to known genes at high identity, so a
community far from the reference organisms has few or no hits, which is no evidence of
absence; the identity-band table counts every hit by identity in fixed bands (50-70,
70-90 and >= 90 %, whatever `--metal_biocide_min_identity`, which its `min_identity`
column records), and the hits below the cutoff were not verified. Many PanRes hits AMRFinderPlus does not report are
chromosomal housekeeping genes of *Enterobacteriaceae* (`panres_ecoli_homolog` = 1:
transport, regulation, stress response), and many biocide genes are multidrug efflux
pumps that the ARG tools call too (`is_arg` = 1; such a gene does not count as
co-occurring with an ARG).

#### Cost of Metabuli and geNomad

`--contig_tax_and_arg` classifies the contigs with Metabuli against
`refseq_standard` (`METABULI_CLASSIFY`, 8 CPUs, 36 GB requested): in the
[contig classifiers benchmark](benchmarks/contig_classifiers_2026.md) it used 5-12 GB with `--max-ram 32` (the module passes 90 % of the
task's memory) and 443-942 CPU-s per assembly at 16 threads. The database is
110 GB on disk (an 80 GB download, streamed into place: no extra disk for the tarball).
`--genomad_prediction` (geNomad 1.13.0, 8 CPUs, 36 GB requested) needed 17.4-18.4 GB
and 1.1-5.5 CPU-h per assembly.

#### Cost of CheckV

`--checkv_prediction` (CheckV 1.1.1, 8 CPUs, 8 GB requested) runs on geNomad's
virus calls only: 0.6-6.6 min and 1.6-2.5 GB per assembly (46-997 virus
contigs and proviruses).

#### Cost of AMRFinderPlus

`--amrfinderplus_prediction` (8 CPUs, 16 GB requested) took 25 s to 8.5 min per
assembly on six test assemblies of 3.8-166 Mbp (combined mode, 6.8 of the 8 CPUs
busy, 4.8 GB peak on the largest): about 3 s per Mbp, so about 51 min for a 1 Gbp
co-assembly. That is 1-2 % of the CPU time of the rest of the contig branch.

#### Cost of RGI on the contigs

`--rgi_contig_prediction` (8 CPUs, 8 GB requested) took 41 s to 23 min per assembly on
six test assemblies of 3.7-166 Mbp (protein mode, BLAST; 1.7 GB peak and 2.7 CPU-hours
on the largest, 171,276 proteins): about 0.016 CPU-hours per Mbp, so about 2 h on 8
CPUs for a 1 Gbp co-assembly. DIAMOND would take a minute but misses genes (above).

#### Cost of IntegronFinder

`--integronfinder_prediction` uses one CPU whatever it is given, about 0.2 s per contig:
5.5 min to 1 h 35 min on six test assemblies of 2,000-28,000 contigs (0.2-0.3 GB), so
about 9.5 h for a 1 Gbp co-assembly (the task's time limit is 24 h × attempt). On the
largest assembly that was about half the time of the longest contig-branch task
(run_dbcan) but a small part of the branch's CPU time.

#### Cost of ISEScan

`--isescan_prediction` (8 CPUs, 8 GB requested) took 15-32 min and under 0.5 GB on the
ARG-bearing contigs of three test assemblies (7-14 Mbp of 94-166 Mbp), 1.3-3.0 CPU-h:
about 2-3 h per Gbp of assembly, against about 26 h per Gbp on whole assemblies.

### 5.9 Contig and MAG Functional Annotation

- **Does:** the contig branch (`--contig_level_functional`) annotates the genes of every
  assembly with eggNOG-mapper v3 and run_dbcan v5 (CAZy), counts each sample's reads on
  them with featureCounts, estimates average genome sizes with MicrobeCensus and
  writes TPM and CPGE (reads per kb per genome equivalent) tables per ontology. The MAG branch
  (`--mag_level_functional`) annotates every refined bin with Bakta.
- **Needs:** an assembly; eggNOG 7 (~46 GB) and dbCAN (~7.4 GB) for the contig branch;
  binning with at least two `--binners` and the Bakta database (31.9 GB full, 1.3 GB
  light download) for the MAG branch.
- **Costs:** the eggNOG-mapper search requests 16 CPUs and 96 GB (17-80 GB peak, 10-44
  min per assembly); run_dbcan is the longest step (8 CPUs, 9 min to 3 h 15 min per
  assembly, growing with its proteins); Bakta 4 CPUs and 16 GB per bin, 16-40 min each
  (*Functional annotation branches* below).
- **Outputs:** `07_functional_annotation/`, explained in section 7.7, and the summary's
  `function_contig_*` tables (section 7.2).
- **Options:** [Functional Annotation Parameters](parameters.md#functional-annotation-parameters).

> **Container note for `--contig_level_functional`:** the branch uses eggNOG-mapper
> 3.0.0-beta6, whose authors publish only an Apptainer image. Under
> `-profile singularity` or `-profile apptainer` the pipeline uses that official image;
> under docker/podman and the docker-based cloud profiles (`aws`, `gcp`, `azure`) it
> uses `ghcr.io/gene2dis/bugbuster-eggnog-mapper`, an image of the same beta6 built by
> this pipeline from the authors' own recipe, with the same tool versions (both were
> checked to give identical results). Both engines apply a run-time fix for an
> eggNOG-mapper beta6 bug that cost some genes their COG category (upstream issue
> #620; see troubleshooting). The pipeline will switch to the official bioconda image
> once eggNOG-mapper v3.0.0 final is released.

> **Note for `--mag_level_functional`:** Bakta annotates the refined bins, one task
> per bin, publishing per-bin GFF3/GBFF/FAA/FNA/TSV/summary files under
> `07_functional_annotation/mags/<sample>/`. It requires `--include_binning` **and at
> least two `--binners`**: Binette refinement and its completeness/contamination
> quality filter (defaults 50/10) only run when ≥2 binners are selected, and only
> quality-filtered bins are annotated. Bins are expected to be **bacterial** — Bakta
> is a bacterial annotator, and the pipeline does not detect or exclude
> archaeal/eukaryotic/viral bins; interpret annotations of such bins with caution
> (check the GTDB-Tk bin taxonomy report). This branch is independent of
> `--contig_level_functional` and runs on any container engine.

> **Combining the functional branches:** `--contig_level_functional`,
> `--mag_level_functional` and `--read_level_functional` are independent and can
> all be enabled in one launch (one read backend per run). MicrobeCensus then
> runs once per sample and its genome equivalents feed both the contig and the
> read tables; the read branch still writes only its own `read_*` files and
> per-backend directories, never the contig-branch tables.

#### Functional annotation branches

The functional branches add a few memory-heavy steps. Peak memory (RSS) and run
time observed on the pipeline's own validation runs:

| Step | Branch | Peak memory | Run time | Data |
|------|--------|-------------|----------|------|
| `EGGNOG_MAPPER_SEARCH` | contig | 73.5–76.2 GB | 30–44 min | five assemblies of 39,000–171,000 proteins |
| `EGGNOG_MAPPER_SEARCH` | contig | 17.4 GB | 10 min | an assembly of 4,442 proteins |
| `EGGNOG_MAPPER_ANNOTATE` | contig | 25.9–35.5 GB | 3 min–1 h 11 min | the same six assemblies |
| `RUN_DBCAN` | contig | 3.0–7.1 GB | 9 min–3 h 15 min | the same six assemblies |
| `WOLTKA_ALIGN` | read (woltka) | 64.8–65.0 GB | 2–59 min per sample | test data and real samples; the peak is the WoLr2 index with 16 threads, plan for ≥ 68 GB RAM; requests 80 GB |
| `HUMANN` | read (humann) | 23.5 GB | ~9 min per sample | test data, full ChocoPhlAn |
| `SUPERFOCUS` | read (superfocus) | ~16 GB | 66–93 min per sample | real samples, DIAMOND |
| `NFCORE_BAKTA_BAKTA` | MAG | 7.9–12.7 GB | 16–40 min per bin | real bins |

These are observations, not limits: needs grow with input size and community
complexity. The eggNOG search requests 16 CPUs and 96 GB on the first attempt;
an out-of-memory failure is retried with 2 × 96 GB, capped at `--max_memory`
(default 128 GB). The search has peaked at up to 79.9 GB, so make at least ~96 GB
available to it where memory is enforced (docker, SLURM, cloud batch). When
`--max_memory` holds the search below 96 GB, it passes DIAMOND a smaller block
size and more index chunks for the memory it has (eggNOG-mapper would size
them from the machine's total RAM). The search runs DIAMOND in `fast` mode
(`--dmnd_sensmode fast`; eggNOG-mapper's default is `sensitive`): on an assembly
of 4,442 proteins it took 11 min instead of 56, for 1.6 % fewer proteins with a
seed ortholog. The annotate step (8 CPUs, 48 GB on the first
attempt) peaked at 35.5 GB. `RUN_DBCAN` runs on 8 CPUs (16 GB), as fast as on
16, and `NFCORE_BAKTA_BAKTA` on 4 CPUs (16 GB) per bin.

### 5.10 Results Summary Options

- **Does:** collects the results of every stage that ran into one folder, `00_summary/`:
  tables, an Excel workbook, figures, an HTML report and a PDF report, a README and a
  guide for language models (section 7.2).
- **Switch:** `--results_summary` (default `true`).
- **Needs:** nothing beyond the run; optional inputs are a sample metadata table
  (`--sample_metadata`, a `sample` column and any metadata columns, carried into every
  table) and WildCARD's `card_prevalence.txt` (`--card_prevalence`, candidate ARG hosts).
- **Options:** grouping and ordering of the samples (`--summary_group_by`,
  `--summary_order_by`; both need `--sample_metadata`), the batch label, the low-depth threshold
  (`--summary_min_clean_pairs`, 1,000,000 clean read pairs: a gene or taxon not found in
  a sample below it is reported as `NA_low_depth`, not as absent), the Nonpareil note,
  the ARG sequencing-depth note (`--summary_min_arg_saturation`), the fewest ARGs-OAP hits
  that count in the method comparison (`--summary_args_oap_min_hits`), heatmap sizes, the ARG tier rules and the watchlist:
  [Results Summary Parameters](parameters.md#results-summary-parameters).

---

## 6. Running the Pipeline

### 6.1 Basic Execution

```bash
# With Docker
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker

# With Singularity
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile singularity
```

### 6.2 Available Profiles

| Profile | Description |
|---------|-------------|
| `docker` | Run with Docker containers |
| `singularity` | Run with Singularity containers |
| `podman` | Run with Podman containers |
| `apptainer` | Run with Apptainer containers |
| `slurm` | Submit jobs to SLURM scheduler |
| `slurm_singularity` | Legacy name for `-profile slurm,singularity` (same settings) |
| `local_docker` | Legacy name for `-profile docker` (same settings) |
| `aws` | Run on AWS Batch (needs `--aws_workdir s3://...` or `-work-dir`) |
| `gcp` | Run on Google Cloud Batch (needs `--gcp_workdir gs://...` or `-work-dir`) |
| `azure` | Run on Azure Batch (needs `--azure_workdir az://...` or `-work-dir`) |
| `low_disk` | Deletes the work dir after a successful run (`cleanup = true`; does not lower peak usage during the run; a completed run cannot be resumed, an interrupted one can) plus `--store_clean_reads` — see [`DISK_OPTIMIZATION.md`](DISK_OPTIMIZATION.md) |
| `test` | Run with minimal test data |
| `debug` | Keeps the work dir, dumps task hashes and prints each task's host name (for `-resume` problems) |

> **`low_disk` with the functional branches:** the profile only cleans the work
> directory. The functional annotation databases are stored at
> `--databases_dir`, outside the work directory (eggNOG 7 ~46 GB, dbCAN ~7.4 GB,
> Bakta up to ~31.9 GB download, WoLr2 ~94 GB, HUMAnN up to ~71 GB — see
> section 8): they survive the cleanup and later runs reuse them. And
> because the work directory is deleted when a `low_disk` run succeeds, the run
> cannot be resumed afterwards: re-running with a changed or added option
> repeats the long eggNOG-mapper, run_dbcan and read-level steps from scratch. The
> pipeline warns about this combination at launch; see
> [`DISK_OPTIMIZATION.md`](DISK_OPTIMIZATION.md).

**Combine profiles as needed:**
```bash
-profile slurm,singularity
-profile aws,docker
```

Name `slurm` first (`-profile slurm,apptainer`); alone it runs singularity. The cloud
profiles run docker and cannot be combined with another engine. See
[deployment.md](deployment.md) and
[troubleshooting](troubleshooting.md#cannot-enable-more-than-one-container-engine).

### 6.3 Resume Failed Runs

Nextflow caches completed tasks. Run the same command again with `-resume` to reuse
every task whose inputs, parameters and script have not changed. It needs the same
launch directory (`.nextflow/`) and work directory; `nextflow clean -f` before a resume
deletes the tasks it would reuse
([what `-resume` needs, what `nextflow clean` deletes](troubleshooting.md#resume-not-working-or-freeing-space-safely-nextflow-clean)):

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker \
    -resume
```

### 6.4 Background Execution

For long-running analyses:

```bash
# Run in background
nohup nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker \
    > pipeline.log 2>&1 &

# Or use screen/tmux
screen -S bugbuster
nextflow run main.nf --input samplesheet.csv --output ./results -profile docker
# Ctrl+A, D to detach
# screen -r bugbuster to reattach
```

### 6.5 Display Help

```bash
nextflow run main.nf --help
```

### 6.6 Output Directory and Publishing Mode

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input` | *required* | Path to samplesheet CSV file |
| `--output` | *required* | Output directory for results |
| `--publish_dir_mode` | `copy` | How to save results: `copy`, `copyNoFollow`, `symlink`, `rellink`, `link`, `move` (see below) |

**Saving space with `--publish_dir_mode link`.** By default every result is copied
from the work directory into `--output`, so large outputs (clean reads with
`--store_clean_reads`, RGI BAMs, bins) take their space twice. With `link`, each
result is a hard link to the file in the work directory: publishing is instant and
takes no extra space. A hard link is a full file, not a pointer:

- copying the results folder elsewhere (`cp -r`, `rsync`, `scp`) copies full files;
- deleting the work directory (by hand, `nextflow clean` or the `low_disk` profile)
  keeps the results; the space is freed when the last of the two names is gone;
- do not edit a published file in place: it is the same file as the one in the work
  directory, which `-resume` reuses.

Hard links only work within one filesystem. If the work directory and `--output` are
on different filesystems (`df <work dir> <output dir>` shows two devices), the first
task that publishes fails with `Failed to publish file ... [link]` (`Invalid
cross-device link` in `.nextflow.log`) and the run stops: Nextflow does not fall back
to copying (tested with Nextflow 25.10.7 and 26.04.4). Use `copy` there, or move the
work directory with `-work-dir`; an interrupted run continues with `-resume`. This is
why `copy` stays the default. `symlink` and `rellink` are different: they publish
links that point into the work directory, which break when it is deleted, and a copy
of the results folder copies only the links unless the copy follows them. Don't use
`move`: it removes outputs that later tasks still read from the work directory and
breaks `-resume`.

---

## 7. Outputs and How to Read Them

Start with `00_summary/` (7.2): it holds the run's results in one place, with every
table's columns defined in its README, its workbook and the report's data dictionary,
in read pairs and normalised units. The numbered folders are each stage's own output,
for checking a result or going further than the summary does; 7.3-7.7 explain the
files there that need it, and the tree below points to them.

### 7.1 Output Directory Tree

Under co-assembly, read `{sample}/` in the contig, bin and gene folders as `coassembly/`, and
`{sample}` in their file names as `coassembly`; with `--coassembly_group_by` they are
`coassembly/<group>/` and `<group>`. The per-sample stages (reads, `gene_abundance/`,
`microbecensus/`, bin depth) keep the sample's name.

```
results/
├── pipeline_info/                              # Execution reports
│   ├── execution_report_*.html                 # Resource usage report
│   ├── execution_timeline_*.html               # Timeline visualization
│   ├── execution_trace_*.txt                   # Task trace: timing, %CPU, peak RSS, I/O, requested cpus/memory/time, attempt, work dir
│   ├── pipeline_dag_*.svg                      # Pipeline DAG
│   ├── software_versions.yml                   # Versions of every tool used in the run
│   ├── coassembly_groups.tsv                   # Each sample's co-assembly group (if coassembly_group_by is set)
│   ├── multisample_groups.tsv                  # Each sample's multi-sample binning group (if multisample_group_by is set)
│   ├── taxonomic_profilers.tsv                 # The profilers of a taxonomic_profiler list, their databases and which is primary (only with two or more)
│   ├── empty_assemblies.tsv                    # Assemblies with no contig after the length filter, dropped before the contig stages (only when there is one)
│   ├── binners_without_bins.tsv                # Binners that gave no bins for an assembly, skipped or failed, and why (only when there is one)
│   └── contig_filtering_summary.txt            # Contig filtering summary (if assembly_mode != 'none')
├── 00_summary/                                 # Run-level summary (if results_summary=true)
│   ├── report/                                 # HTML report: index.html (overview), a page per section, methods,
│   │   │                                       # data dictionary; interactive figures, sortable tables, works offline
│   │   ├── samples.html                        # The list of samples, each linking to its page
│   │   └── samples/<sample>.html               # One page per sample (HTML only; not in the PDF)
│   ├── results_summary.html                    # Opens report/index.html
│   ├── results_summary.pdf                     # The same report, typeset (Typst), without the per-sample pages
│   ├── results_summary.xlsx                    # Every table, plus a README sheet defining the columns
│   ├── README.md                               # What the summary holds: stages run, tables, figures, units, caveats
│   ├── LLM_GUIDE.md                            # The summary folder (tables, figures, methods), for a language model or a script
│   ├── tables/                                 # samples_qc, taxonomy_long, taxonomy_<rank>_wide, taxonomy_species_prevalence,
│   │                                           # watchlist, arg_long, arg_gene_rpkm, arg_family_rpkm,
│   │                                           # arg_presence, arg_drug_class_rpkm, arg_priority_panel, group_arg_detection (with summary_group_by),
│   │                                           # arg_method_comparison, arg_method_overlap (K-MARVEL and RGI, or ARGs-OAP and one of them),
│   │                                           # arg_sarg_long, arg_sarg_type_cpc, arg_sarg_subtype_cpc (ARGs-OAP),
│   │                                           # function_read_long, function_read_<ontology> (read functional),
│   │                                           # arg_gene_rpkg, arg_family_rpkg, arg_drug_class_rpkg (MicrobeCensus),
│   │                                           # assembly_stats, assembly_read_use (assembly), mags, mag_abundance
│   │                                           # (binning), arg_contig_long, arg_contig_hosts, arg_contig_abundance
│   │                                           # (contig ARGs), arg_mag_long, arg_cluster_sharing (bin ARG clustering),
│   │                                           # function_contig_long, function_contig_<ontology> (contig functional),
│   │                                           # arg_contig_mobile (geNomad / CheckV), mag_clusters,
│   │                                           # mag_cluster_abundance (dereplication), diversity (taxonomy or a
│   │                                           # read-level ARG method), sequencing_depth, arg_rarefaction
│   │                                           # (Nonpareil or a read-level ARG method),
│   │                                           # taxonomy_<profiler>_*, watchlist_<profiler> (each further profiler of a list),
│   │                                           # arg_sarg_card (ARGs-OAP hits mapped to CARD), arg_deeparg_card (DeepARG hits, the same),
│   │                                           # arg_contig_amrfinderplus, arg_contig_rgi, arg_contig_method_overlap (AMRFinderPlus /
│   │                                           # RGI on the contigs, with contig_tax_and_arg), contig_integrons (IntegronFinder),
│   │                                           # arg_contig_is_elements (ISEScan), metal_biocide_read_long (metal_biocide_reads),
│   │                                           # metal_biocide_contig, metal_biocide_cooccurrence, metal_biocide_contig_identity
│   │                                           # (metal_biocide_contigs), metal_biocide_mags (metal_biocide_mags)
│   └── figures/                                # qc_read_fate, taxonomy heatmaps and genus bars, watchlist, ARG heatmaps,
│                                               # arg_vs_depth, arg_method_upset, arg_method_by_category,
│                                               # arg_sarg_type_heatmap, function_cog_heatmap, function_contig_cog_heatmap,
│                                               # mag_quality, mag_abundance_heatmap, arg_contig_hosts, nonpareil_curves,
│                                               # arg_rarefaction_curves, metal_biocide_read_heatmap,
│                                               # metal_biocide_contig_heatmap, taxonomy_<profiler>_* (each further profiler of a list)
│                                               # (.pdf/.svg/.png, plotted values in .csv)
├── clean_reads/                                # Decontaminated reads (only if --store_clean_reads)
│   └── {sample}/                               # Per-sample clean R1/R2/Singleton FASTQs
├── 01_quality_control/                         # Quality control
│   ├── fastp/                                  # FastP reports per sample (if quality_control=true)
│   │   └── {sample}/                           # Per-sample QC results
│   │       ├── {sample}.fastp.html             # HTML report
│   │       ├── {sample}.fastp.json             # JSON report
│   │       └── {sample}.fastp.log              # Log file
│   ├── summary/                                # Aggregated read counts (also with quality_control=false)
│   │   ├── Reads_report.csv                    # Reads per sample after each step, single reads (7.3)
│   │   └── Box_plot_reads.*                    # Reads per step (.pdf/.svg/.png, values in .csv; only with quality_control=true)
│   └── nonpareil/                              # Sequencing coverage (if nonpareil=true)
│       └── {sample}/
│           ├── {sample}.npo                    # Nonpareil curve (R1 of the clean reads)
│           ├── {sample}.npl                    # Nonpareil log
│           ├── {sample}_nonpareil.tsv          # Coverage, diversity Nd, LR*, read pairs for 95 % coverage
│           └── {sample}_nonpareil_curve.tsv    # Curve as the R package reads it + the model's projection
├── 02_taxonomy/                                # Taxonomic profiling (if taxonomic_profiler != 'none')
│   ├── kraken2/                                # Kraken2 results (if taxonomic_profiler lists kraken2)
│   │   └── {sample}_*.report.txt               # Per-sample Kraken2 reports
│   ├── bracken/                                # Bracken abundance estimates (kraken2 only)
│   │   ├── {sample}_{sample}.tsv               # Per-sample Bracken abundances
│   │   └── {sample}_{sample}.kraken2.report_bracken.txt  # Kraken-style report
│   ├── sourmash/                               # Sourmash results (if taxonomic_profiler lists sourmash)
│   │   └── *.with-lineages.csv                 # Per-sample Sourmash results
│   ├── sylph/                                  # Sylph results (if taxonomic_profiler lists sylph)
│   │   ├── {sample}_sylph_{db}.tsv             # Per-sample sylph genome profile (sylph profile -u)
│   │   └── {sample}_sylph_{db}.sylphmpa        # Per-sample lineage profile (sylph-tax, every rank down to t__ genome)
│   ├── motus/                                  # mOTUs results (if taxonomic_profiler lists motus)
│   │   ├── {sample}_motus_{db}.motus           # Per-sample counts per mOTU (unit of --motus_count_mode)
│   │   ├── {sample}_motus_{db}.motus.relab     # The same as fractions, the unassigned row included
│   │   ├── {sample}_motus_{db}.motus.mgc       # Counts per marker gene cluster (inserts and bases)
│   │   └── {sample}_motus_{db}.motus.log       # mOTUs' log
│   ├── tables/                                 # Taxonomy tables
│   │   ├── *_otu_table.tsv, *_tax_table.tsv, *_sample_metadata.tsv  # Abundance, lineage and per-sample tables (7.3)
│   │   ├── sylph_{db}_read_counts.tsv          # Sylph: estimated read pairs per genome
│   │   ├── motus_{db}_read_counts.tsv          # mOTUs: its own counts per mOTU (marker-gene inserts, not read pairs)
│   │   ├── Reads_report_taxonomy.csv           # Reads_report.csv plus the profiler's DB, Unclassified, Classified (scale per profiler, 7.3)
│   │   └── Reads_report_taxonomy_{profiler}.csv  # The same for each further profiler of a --taxonomic_profiler list
│   ├── phyloseq/                               # Phyloseq objects
│   │   ├── *.h5                                # HDF5 format
│   │   └── *.RDS                               # R phyloseq object (if create_phyloseq_rds=true)
│   └── figures/                                # Classified reads and abundance bars per level
│       └── *.{pdf,svg,png,csv}                 # (figure files, plotted values in .csv)
├── 03_assembly/                                # Genome assembly (if assembly_mode != 'none')
│   ├── per_sample/                             # Per-sample assemblies (if assembly_mode='assembly')
│   │   └── {sample}/
│   │       ├── {sample}_filtered_contigs.fa    # Filtered contigs (≥ bbmap_length bp)
│   │       ├── {sample}_contig.stats           # Assembly statistics
│   │       ├── {sample}_contigs.fa             # MEGAHIT contigs before the length filter (if publish_intermediates=true)
│   │       └── {sample}_read_reduction.tsv     # Pairs in/kept, + {sample}_bbnorm.log (if assembly_read_reduction='normalize')
│   └── coassembly/                             # Co-assembly (if assembly_mode='coassembly'; {group}/{group}_* with coassembly_group_by)
│       ├── coassembly_filtered_contigs.fa      # Filtered contigs
│       ├── coassembly_contig.stats             # Assembly statistics
│       ├── coassembly_contigs.fa               # MEGAHIT contigs before the length filter (if publish_intermediates=true)
│       └── coassembly_read_reduction.tsv       # Pairs in/kept, + coassembly_bbnorm.log (if assembly_read_reduction='normalize')
├── 04_binning/                                 # Metagenomic binning (if include_binning=true)
│   ├── per_sample/                             # Per-sample binning (if assembly_mode='assembly')
│   │   └── {sample}/
│   │       ├── raw_bins/                       # Raw bins, one folder per selected binner (with >= 2 binners only if publish_intermediates=true)
│   │       │   ├── metabat2/                   # MetaBAT2 bins
│   │       │   ├── semibin/                    # SemiBin bins
│   │       │   └── comebin/                    # COMEBin bins
│   │       ├── refined_bins/                   # Binette refined bins (if >= 2 binners); only SKIPPED.txt, with the reason, when no bin passed the cutoffs
│   │       ├── quality/                        # CheckM2 quality reports
│   │       │   ├── checkm2/
│   │       │   └── gunc/                       # GUNC maxCSS-level table (if gunc_prediction=true)
│   │       ├── taxonomy/                       # GTDB-TK taxonomy
│   │       │   └── gtdbtk/
│   │       └── coverage/                       # MAG depth in the sample ({sample}_bin_depth.tsv)
│   ├── coassembly/                             # Co-assembly binning (if assembly_mode='coassembly'; one {group}/ level per group with coassembly_group_by)
│   │   ├── raw_bins/                           # Raw bins, one folder per selected binner (with >= 2 binners only if publish_intermediates=true)
│   │   ├── refined_bins/                       # Binette refined bins (if >= 2 binners)
│   │   ├── quality/                            # CheckM2 quality reports
│   │   │   ├── checkm2/
│   │   │   └── gunc/                           # GUNC maxCSS-level table (if gunc_prediction=true)
│   │   ├── taxonomy/                           # GTDB-TK taxonomy
│   │   │   └── gtdbtk/
│   │   ├── coverage/                           # MAG depth per sample (<sample>_bin_depth.tsv)
│   │   └── summary/                            # Bin_summary.csv: quality, taxonomy and depth per refined bin (7.5)
│   ├── dereplicated/                           # Run-level MAG clusters (if dereplicate_mags=true)
│   │   ├── mag_clusters.tsv                    # assembly, bin, genome, representative, ani_pct
│   │   ├── representatives/                    # One FASTA per cluster, <assembly>_<bin>.fa
│   │   └── abundance/                          # CoverM per sample ({sample}_coverm_genome.tsv)
│   ├── quality/                                # Aggregated quality reports (if assembly_mode='assembly')
│   │   └── summary/
│   │       ├── *.csv                           # Mag_quality_summary.csv, All_/Refined_Mag_quality_table.csv (7.5; Total_bins_quality_plot.csv: plotted values)
│   │       └── Total_bins_quality_plot.*       # Quality plot (.pdf/.svg/.png)
│   └── taxonomy/                               # Aggregated taxonomy reports (if assembly_mode='assembly')
│       └── summary/
│           ├── *.csv                           # MAGs_tax_summary.csv (7.5; MAGs_tax_plot.csv: plotted values)
│           └── MAGs_tax_plot.*                 # MAGs per phylum (.pdf/.svg/.png)
├── 05_arg_prediction/                          # ARG predictions
│   ├── read_level/                             # Read-level ARG
│   │   ├── args_oap/                           # ARGs-OAP per sample (if args_oap_prediction=true)
│   │   │   ├── {sample}_args_oap/              # metadata.txt (nRead, n16S, nCell), normalized_cell / normalized_16S / ppm tables by type, subtype, gene
│   │   │   └── argnorm/                        # argNorm: each SARG hit mapped to a CARD ARO
│   │   │       └── {sample}.args_oap.argnorm.tsv
│   │   ├── args_oap_summary/                   # ARGs-OAP run-level tables (if args_oap_prediction=true)
│   │   │   ├── args_oap_long.tsv               # One row per sample and SARG type, subtype or gene (copies per cell, per 16S, ppm)
│   │   │   └── args_oap_cells.tsv              # nRead, n16S, nCell, SARG reads and status per sample
│   │   ├── metal_biocide/                      # Metal / biocide resistance genes in the reads (if metal_biocide_reads=true)
│   │   │   └── {sample}_metal_biocide_args_oap/ # ARGs-OAP's folder against the PanRes metal / biocide proteins; stage_two_status.txt
│   │   ├── metal_biocide_summary/              # Its run-level tables (if metal_biocide_reads=true)
│   │   │   ├── metal_biocide_read_genes.tsv    # One row per sample and PanRes protein with reads (class, compound, hits, copies per cell, per 16S)
│   │   │   └── metal_biocide_read_cells.tsv    # nRead, n16S, nCell, reads with a hit and status per sample
│   │   ├── rgi/                                # RGI per-sample results (if rgi_prediction=true)
│   │   │   └── {sample}/
│   │   │       ├── {sample}_rgi_bwt.allele_mapping_data.txt
│   │   │       ├── {sample}_rgi_bwt.gene_mapping_data.txt
│   │   │       ├── {sample}_rgi_bwt.overall_mapping_stats.txt
│   │   │       ├── {sample}_rgi_bwt.reference_mapping_stats.txt
│   │   │       ├── {sample}_rgi_bwt.artifacts_mapping_stats.txt  # when RGI writes it
│   │   │       └── {sample}_rgi_bwt.sorted.length_100.bam        # absent for a sample without hits
│   │   ├── rgi_kmer/                           # RGI pathogen-of-origin (if rgi_prediction=true and the CARD database has the k-mers: rgi_include_wildcard=true, the default)
│   │   │   └── {sample}/
│   │   │       ├── *_61mer_analysis.json
│   │   │       ├── *_61mer_analysis.allele.txt
│   │   │       └── *_61mer_analysis.gene.txt
│   │   ├── rgi_summary/                        # RGI aggregated reports (if rgi_prediction=true)
│   │   │   ├── RGI_summary_report.csv
│   │   │   ├── RGI_amr_gene_family_distribution.png
│   │   │   ├── RGI_drug_class_profile.png
│   │   │   ├── RGI_resistance_mechanisms.png
│   │   │   └── RGI_sample_amr_counts.png
│   │   ├── kmarvel/                            # K-MARVEL per-sample results (if kmarvel_prediction=true)
│   │   │   └── {sample}/
│   │   │       ├── {sample}_kmarvel.tsv        # One row per assembled ARG (CARD ARO, drug class, identity, coverage, supporting read pairs, blast_* columns); header-only when none
│   │   │       ├── {sample}_kmarvel.json       # K-MARVEL JSON result
│   │   │       └── {sample}_kmarvel.log        # K-MARVEL stdout
│   │   └── kmarvel_summary/                    # K-MARVEL aggregated reports (if kmarvel_prediction=true)
│   │       ├── KMARVEL_summary_long.tsv        # One row per sample and ARG
│   │       ├── KMARVEL_supporting_reads_matrix.tsv  # ARG (CARD ARO) x sample supporting read pairs
│   │       ├── KMARVEL_gene_family_matrix.tsv  # AMR gene family x sample supporting read pairs (use this to compare samples)
│   │       └── KMARVEL_drug_class_matrix.tsv   # Drug class x sample number of ARGs
│   ├── contig_level/                           # Contig-level ARGs and metal / biocide genes (each folder names its option)
│   │   ├── deeparg/                            # DeepARG predictions per sample (if contig_tax_and_arg=true or arg_bin_clustering=true)
│   │   │   └── {sample}/                       # (coassembly/ under co-assembly)
│   │   │       ├── *_contigs_deep_arg.out.mapping.ARG  # + .out.mapping.potential.ARG: DeepARG's low-probability hits, not used by the pipeline
│   │   │       └── {sample}.deeparg.argnorm.tsv  # argNorm: each DeepARG hit mapped to a CARD ARO
│   │   ├── amrfinderplus/                      # AMRFinderPlus (if amrfinderplus_prediction=true or metal_biocide_contigs=true)
│   │   │   └── {sample}/                       # (coassembly/ under co-assembly)
│   │   │       ├── {sample}.amrfinderplus.tsv  # combined mode, --plus: AMR, stress and virulence rows
│   │   │       └── {sample}.amrfinderplus.argnorm.tsv  # argNorm: each row mapped to a CARD ARO
│   │   ├── metal_biocide/                      # Metal / biocide resistance genes (if metal_biocide_contigs=true)
│   │   │   └── {sample}/                       # (coassembly/ under co-assembly)
│   │   │       ├── {sample}.panres.blastp.tsv  # every DIAMOND hit on PanRes's metal / biocide proteins
│   │   │       ├── {sample}.metal_biocide_genes.tsv  # one row per gene: PanRes hits at the cutoffs + AMRFinderPlus stress genes
│   │   │       └── {sample}.metal_biocide_identity_bands.tsv  # genes per class and identity band
│   │   ├── rgi/                                # RGI on the contig genes (if rgi_contig_prediction=true)
│   │   │   └── {sample}/                       # (coassembly/ under co-assembly)
│   │   │       └── {sample}.rgi_main.txt       # rgi main, protein mode: Perfect and Strict hits
│   │   ├── summary/                            # Run-level contig tables
│   │   │   ├── Contig_tax_and_arg_prediction.tsv  # One row per contig or contig ARG (7.6; if contig_tax_and_arg=true)
│   │   │   └── Contig_metal_biocide_genes.tsv  # Metal / biocide genes with their context; Contig_metal_biocide_identity_bands.tsv (if metal_biocide_contigs=true)
│   │   └── figures/                            # ARG blob plot per assembly (if contig_tax_and_arg=true)
│   │       └── {sample}_ARG_blob_plot.*        # (.pdf/.svg/.png, values in .csv; coassembly_* under co-assembly)
│   └── bin_level/                              # Bin-level ARGs (if arg_bin_clustering=true) and metal / biocide genes
│       ├── metal_biocide/                      # Metal / biocide genes per refined bin (if metal_biocide_mags=true)
│       │   ├── Mag_metal_biocide_genes.tsv     # One row per bin and gene (the contig table's rows with a bin)
│       │   └── Mag_metal_biocide_counts.tsv    # Genes per bin: all, metal, biocide
│       ├── proteins/                           # Per-bin Pyrodigal proteins (shared gene calling, split by bin)
│       │   └── {sample}/                       # (coassembly/ under co-assembly)
│       ├── deeparg/                            # Per-bin DeepARG hits (DEEPARG_CONTIGS split by bin)
│       │   └── {sample}/                       # (coassembly/ under co-assembly)
│       ├── arg_fasta/                          # ARG proteins per bin, the clustering input
│       │   └── {sample}/                       # {sample}_{bin}_ARGs.faa (coassembly/ under co-assembly)
│       └── clustering/                         # MMseqs2 clustering results
│           └── *_cluster.tsv
├── 06_contig_taxonomy/                         # Contig taxonomy, plasmids / viruses, integrons, IS elements (each folder names its option)
│   ├── metabuli/                               # Metabuli per contig (if contig_tax_and_arg=true)
│   │   └── {sample}/                           # (coassembly/ under co-assembly)
│   │       ├── {sample}_classifications.tsv    # Per-contig call, score, rank and lineage
│   │       └── {sample}_report.tsv             # Clade report
│   ├── genomad/                                # geNomad (if genomad_prediction=true)
│   │   └── {sample}/                           # *_summary/ (plasmid/virus summaries, genes, sequences), *_aggregated_classification/, *_find_proviruses/, ...
│   ├── checkv/                                 # CheckV on geNomad's viruses (if checkv_prediction=true)
│   │   └── {sample}/{sample}_checkv/           # quality_summary.tsv, completeness.tsv, contamination.tsv, complete_genomes.tsv, viruses.fna, proviruses.fna
│   ├── integronfinder/                         # IntegronFinder (if integronfinder_prediction=true)
│   │   └── {sample}/Results_Integron_Finder_{sample}_filtered_contigs/  # .integrons (each integron's elements), .summary (counts per contig), integron_finder.out
│   ├── isescan/                                # ISEScan on the ARG-bearing contigs (if isescan_prediction=true)
│   │   └── {sample}/                           # {sample}.isescan.tsv (elements), .sum (per family), .gff, .is.fna, .orf.fna, .orf.faa; {sample}.isescan_contigs.tsv with metal_biocide_contigs
│   └── figures/                                # Phylum blob plot per assembly (if contig_tax_and_arg=true)
│       └── {sample}_Phylum_blob_plot.*         # (.pdf/.svg/.png, values in .csv; coassembly_* under co-assembly)
└── 07_functional_annotation/                   # Functional annotation
    ├── gene_calling/                           # Pyrodigal ORF predictions on contigs
    │   └── {sample}/ or coassembly/            # (if contig_tax_and_arg, arg_bin_clustering, contig_level_functional,
    │                                           #  amrfinderplus_prediction, metal_biocide_contigs or rgi_contig_prediction)
    │       ├── {sample}.faa.gz
    │       ├── {sample}.fna.gz
    │       ├── {sample}.gff.gz
    │       └── {sample}.score.gz
    ├── eggnog/                                 # eggNOG-mapper v3 functional annotation
    │   └── {sample}/ or coassembly/            # (if contig_level_functional=true)
    │       ├── {sample}.emapper.seed_orthologs
    │       └── {sample}.emapper.annotations
    ├── dbcan/                                  # run_dbcan v5 CAZy annotation
    │   └── {sample}/ or coassembly/            # (if contig_level_functional=true and functional_cazy=true)
    │       ├── {sample}.overview.tsv           # per-gene CAZy calls with per-tool columns retained
    │       ├── {sample}.dbCANsub_hmm_results.tsv  # dbCAN-sub results incl. substrate predictions
    │       ├── {sample}.dbCAN_hmm_results.tsv  # raw dbCAN HMM results (provenance)
    │       └── {sample}.diamond.out            # raw DIAMOND-vs-CAZy results (provenance)
    ├── gene_abundance/                         # featureCounts per-gene read counts
    │   └── {sample}/                           # (if contig_level_functional=true; per sample in both assembly modes)
    │       ├── {sample}.featureCounts.txt      # Geneid, coordinates, Length, read count
    │       └── {sample}.featureCounts.txt.summary  # assigned vs unassigned alignments
    ├── microbecensus/                          # MicrobeCensus average genome size
    │   └── {sample}/                           # (if microbecensus=true and contig_level_functional=true or read_level_functional != none;
    │                                           #  per sample in both assembly modes)
    │       ├── {sample}.ags.tsv                # AGS, genome equivalents, total bases
    │       └── {sample}.microbecensus.txt      # raw MicrobeCensus output (provenance)
    ├── summary/                                # study-level tables (if contig_level_functional=true)
    │   ├── gene_annotations.tsv                # long format: one row per gene per functional term
    │   ├── gene_abundance.tsv                  # per-gene counts + TPM + CPGE per sample
    │   ├── function_abundance.tsv              # per-ontology TPM and CPGE (ko, cog, ec, pfam, cazy; backend column separates eggnog-mapper and run_dbcan rows)
    │   ├── function_wide_{ontology}_tpm.tsv    # wide TPM matrix per ontology (rows terms, columns samples; ko/cog/ec/pfam/cazy from eggNOG, cazy_dbcan from run_dbcan)
    │   ├── function_wide_{ontology}_cpge.tsv   # wide CPGE matrix per ontology (blank columns for samples without AGS)
    │   ├── annotated_fraction.tsv              # per-sample annotated fraction by count and abundance
    │   ├── ags_and_ge.tsv                      # per-sample AGS summary with status ok / unavailable
    │   ├── read_function_abundance.tsv         # read branch (if read_level_functional != none): same schema, source=reads
    │   ├── read_function_wide_{ontology}_native.tsv  # wide native matrix (woltka: ko, ec, cog, pfam, metacyc read counts; superfocus: seed_level1/2/3 read counts; humann: ko, ec, metacyc RPK)
    │   ├── read_function_wide_{ontology}_cpge.tsv    # wide CPGE matrix (woltka and humann; blank columns for samples without AGS)
    │   ├── read_annotated_fraction.tsv         # share annotated, per ontology (woltka: of ORF-assigned reads; superfocus: of all reads; humann: reads mapped + RPK share per ontology)
    │   └── read_sample_summary.tsv             # reads assigned / ambiguous, AGS, CPGE status, tool + DB version
    ├── reads/                                  # read-level functional profiling, one backend per run
    │   ├── woltka/{sample}/                    # (if read_level_functional=woltka; needs no assembly)
    │   │   ├── {sample}.bowtie2.log            # alignment summary against WoLr2
    │   │   ├── {sample}.woltka_orf.tsv         # Woltka per-ORF read counts
    │   │   ├── {sample}.woltka_functions.tsv   # per-function read counts and RPK
    │   │   ├── {sample}.woltka_summary.tsv     # reads assigned / annotated per ontology
    │   │   └── {sample}.woltka_unassigned.tsv  # reads left unassigned by --woltka_uniq
    │   ├── superfocus/{sample}/                # (if read_level_functional=superfocus; needs no assembly)
    │   │   ├── {sample}.superfocus_functions.tsv   # SEED level 1-3 read counts (seed_level1/2/3)
    │   │   ├── {sample}.superfocus_summary.tsv     # reads given to SUPER-FOCUS / with an accepted hit
    │   │   ├── {sample}.superfocus_all_levels_and_function.xls  # raw SUPER-FOCUS table (tab-separated)
    │   │   ├── {sample}.superfocus_subsystem_level_{1,2,3}.xls  # raw SUPER-FOCUS per-level tables (not used, see note)
    │   │   └── {sample}.superfocus.log         # SUPER-FOCUS run log
    │   └── humann/{sample}/                    # (if read_level_functional=humann; needs no assembly)
    │       ├── {sample}_1_metaphlan_profile.tsv    # MetaPhlAn 4.1.2 prescreen profile
    │       ├── {sample}_2_genefamilies.tsv     # HUMAnN gene families (RPK; UniRef90 / UniClust90, stratified rows included)
    │       ├── {sample}_3_reactions.tsv        # HUMAnN MetaCyc reactions (RPK)
    │       ├── {sample}_4_pathabundance.tsv    # HUMAnN MetaCyc pathway abundance (RPK)
    │       ├── {sample}_0.log                  # HUMAnN run log
    │       ├── {sample}.humann_functions.tsv   # ko / ec / metacyc RPK composed by the pipeline
    │       └── {sample}.humann_summary.tsv     # reads given / mapped, RPK share annotated per ontology
    └── mags/                                   # Bakta MAG-level annotation, one file set per bin
        └── {sample}/ or coassembly/            # (if mag_level_functional=true; requires binning with >= 2 binners)
            ├── {sample}_{bin}.gff3             # annotation in GFF3 (coassembly_{bin}.* under co-assembly)
            ├── {sample}_{bin}.gbff             # annotation in GenBank flat file
            ├── {sample}_{bin}.faa              # protein sequences
            ├── {sample}_{bin}.fna              # replicon/contig sequences
            ├── {sample}_{bin}.tsv              # per-feature annotation table
            ├── {sample}_{bin}.txt              # per-bin annotation summary
            └── {sample}_{bin}.hypotheticals.tsv  # hypothetical-protein table (+ .hypotheticals.faa)
```

### 7.2 The Results Summary (`00_summary/`)

The run-level summary in `00_summary/` consolidates the QC, taxonomy, read-level ARG (K-MARVEL, RGI, ARGs-OAP),
read functional and MicrobeCensus results, and the assembly, MAG, contig ARG, bin-level ARG cluster and contig
functional results: tidy and wide TSV tables, an Excel workbook (`results_summary.xlsx`, with a
README sheet defining every column), figures (PDF, SVG and 600 dpi PNG, each with its plotted values as CSV), a
multi-page HTML report (`report/`, opened at `report/index.html` or through `results_summary.html`; it works offline,
from the file system), the same report as a typeset PDF (`results_summary.pdf`), a `README.md` and `LLM_GUIDE.md`.
The HTML report also has one page per sample (`report/samples/<sample>.html`, listed in `report/samples.html` and
linked from every sample name in a table): the sample's read counts, sequencing depth, alpha diversity, most
abundant taxa per profiler, watchlist taxa, read-level resistance genes (tier 1 first) and the Attention items
that name it. Every value on it is a cell of a table in `tables/`; its two small graphics (read fate, ARG
rarefaction) are drawn inside the page and have no file in `figures/`. The PDF has no per-sample part.
Each part appears only when its stage ran; the README and the guide list every pipeline stage and whether it ran in
each results directory.

How the summary reports the results:

- **Read pairs throughout.** `Reads_report.csv` counts single reads (both mates); the summary divides by two, the unit K-MARVEL and sylph use.
- **ARG abundance is normalised.** K-MARVEL's supporting read pairs become RPM (per million clean read pairs) and RPKM (RPM per kb of the CARD reference gene). The raw matrices in `kmarvel_summary/` are not comparable between samples of different depth.
- **ARG tiers.** Each call is assigned a pipeline-defined reporting tier by `--arg_priority_table`: 1 high-concern acquired (carbapenemases, mcr, vanA/B/D/E/L/M/N, mecA/C, 16S rRNA methyltransferases, cfr/optrA/poxtA, tet(X3+)), 2 other acquired, 3 intrinsic, efflux or regulator, 4 mutation dependent. The tiers are this pipeline's rules, not a published ranking: the table's `basis` column says why each tier 1 rule is there, either consistent with a resistance of the WHO Bacterial Priority Pathogens List 2024 (carbapenemases, VRE van ligases, mecA/mecC) or the pipeline's judgement (resistance to a last-resort drug, usually on mobile elements: mcr, tet(X), optrA/poxtA, cfr, 16S rRNA methyltransferases). The WHO list's critical third-generation cephalosporin resistance (ESBL and AmpC genes) is tier 2 here. The rules are regular expressions on CARD gene families and names, top to bottom, first match wins; copy the file to change them.
- **Mutation-dependent hits are checked.** For variant-model hits (gyrA, parC, rpoB, ...), K-MARVEL lists every difference from the reference. The summary checks them against the CARD `snps.txt` of the K-MARVEL database. Only rows with `resistance_snp_status = card_snp_present` carry a mutation CARD lists for resistance; the others are detections of the gene, not of resistance.
- **Genes, not alleles.** Read-level allele calls among close variants are unstable and share their reads (TEM-1 and TEM-256 with 16,032 and 16,029 pairs), so each gene is represented by its best-supported allele, never by the sum.
- **Candidate hosts are co-occurrence.** With `--card_prevalence`, each ARG call lists the species of the same sample that CARD finds carrying that ARO. Reads are not linked to a host; confirming one needs assembly or long reads.
- **Several profilers stay apart.** With a `--taxonomic_profiler` list, `taxonomy_*`, `watchlist` and the `samples_qc` columns `n_species`, `shannon`, `classified_fraction` and `taxonomy_db` are the first listed profiler's; each further profiler has `taxonomy_<profiler>_*`, `watchlist_<profiler>`, the same four columns ending in `_<profiler>` and its own report section. No table sums, averages or joins profilers. The read-fate figure and the candidate hosts use the primary profiler.
- **Sylph confidence.** `taxonomy_long.tsv` adds sylph's ANI, ANI interval and coverage per genome; `species_call_uncertain` marks genomes whose ANI interval reaches below 95%.
- **RGI genes need a coverage cutoff.** `rgi bwt` lists every gene with at least one mapped read, fragments of related genes included (548 genes in one sample of a 32-sample batch). The summary counts an RGI gene when reads cover at least `--rgi_summary_min_coverage` % (80) of its best-covered reference sequence; the raw RGI tables are unchanged. RGI counts mates separately, so its read pairs are mapped reads / 2.
- **RGI pathogen of origin.** RGI's k-mer step assigns the gene's reads to species. `rgi_kmer_hosts` lists the top ones and `rgi_host_check` says whether the top host is a watchlist pathogen. WildCARD holds resistance-gene sequences from many species, gut commensals among them, so a tier 1 gene whose reads point to a commensal (poxtA from *Blautia*, vanD-type genes from *Enterocloster*) is flagged as a possible related gene rather than reported as a pathogen's resistance.
- **Method comparison.** When K-MARVEL and RGI both ran, or ARGs-OAP and one of them, `arg_method_comparison.tsv`, `arg_method_overlap.tsv`, an UpSet plot and a per-category bar chart show, gene by gene (alleles collapsed), what each method found, on the samples the CARD methods ran on. A K-MARVEL gene RGI saw below its cutoff is marked `rgi_below_cutoff`, which is partial coverage, not absence. The ARG matrices and figures use one method (`--arg-primary` in the script; K-MARVEL when present); `arg_long.tsv` holds every method's calls.
- **ARGs-OAP (SARG).** With `--args_oap_prediction`, the summary reads `ARGS_OAP_REPORT`'s tables into `arg_sarg_long` (one row per sample and SARG subtype), `arg_sarg_type_cpc` and `arg_sarg_subtype_cpc` (copies per cell, samples as columns), `samples_qc` `args_oap_n16S`, `args_oap_ncell`, `sarg_n_subtypes` and `sarg_copies_per_cell`, and a heatmap by SARG type.
  - **CARD mapping**: SARG names its types and subtypes differently from CARD: argNorm (`ARGNORM_SARG`) maps each hit's SARG sequence to a CARD ARO, and `arg_sarg_card` gives every sample, SARG subtype and ARO its read hits, CARD gene, tier and drug classes.
  - **Method comparison**: ARGs-OAP joins the method comparison by detection: a sample x gene counts when at least `--summary_args_oap_min_hits` (3) hits map to the gene with a Perfect, Strict or Manual mapping; Loose mappings, which often name a homolog (argNorm maps DeepARG's penA to mecA), get no tier and never count. ARGs-OAP counts any read with a filtered hit, so it lists more genes than K-MARVEL and RGI, many of them below their thresholds; its tier 1 genes stay out of the Attention list, which follows the CARD methods.
  - **CARD metadata**: The CARD families and tiers come from the K-MARVEL database's CARD metadata, which the pipeline prepares for this even without `--kmarvel_prediction` (about 4.6 MB, or `--custom_kmarvel_db`).
  - **Units and blanks**: Copies per cell is not RPKM: compare samples within one unit only. A sample ARGs-OAP could not normalise (no 16S or cells) is blank, not 0. The ARGs-OAP genes of `sequencing_depth` and `diversity` are counted from argNorm's tables too, so they are blank, not 0, for a sample with no count: one not normalised, or one whose results directory has no argNorm table (none of its samples had a SARG hit).
  - **Older results directories**: Results directories made before argNorm was added carry no CARD mapping: their ARGs-OAP tables are read as before, and their CARD view, comparison counts and ARGs-OAP depth values are blank.
- **Watchlist.** The default `assets/summary_watchlist.tsv` lists the ESKAPE pathogens and the bacteria of the WHO Bacterial Priority Pathogens List 2024 and the CDC Antibiotic Resistance Threats Report 2019, plus a few other species; each row's note names its source. The report's Methods section shows the list.
- **Sequencing coverage (Nonpareil).** With `--nonpareil`, `samples_qc` adds `nonpareil_coverage`, `nonpareil_diversity` and `nonpareil_depth_95pct` (read pairs for 95 % coverage), the report's Sequencing depth section shows the coverage curves (`nonpareil_curves`) and Attention lists the samples below `--summary_min_nonpareil_coverage`. See 7.3.
- **Diversity and ARG sequencing depth.** `diversity` has one row per sample and method (each profiler's species; each read-level ARG method's genes after the summary's cutoffs): richness, Shannon, Gini-Simpson, Hill numbers of order 1 and 2, Pielou's evenness. Methods are never combined and are not comparable with each other; richness grows with depth.
  - **`sequencing_depth`**: one row per sample: clean read pairs, Nonpareil's values and, per read-level ARG method, the genes counted (`arg_richness_<method>`: K-MARVEL genes, RGI ARO terms at `--rgi_summary_min_coverage`, SARG subtypes with at least `--summary_args_oap_min_hits` hits), the half-depth ratio (`arg_saturation_<method>`: genes expected with half the reads over genes at full depth) and the reads a gene needs to be reported (`arg_detection_reads_<method>`: on a 1 kb gene, K-MARVEL's supporting read pairs or RGI's mapped reads; read hits of a subtype for ARGs-OAP).
  - **`arg_rarefaction`**: the curves of figure `arg_rarefaction_curves`.
  - **Attention**: An ARGs-OAP ratio below `--summary_min_arg_saturation` (0.8) is listed under Attention; the K-MARVEL and RGI ratios raise no item, so a run without ARGs-OAP has no ARG depth item.
  - **Accuracy**: The ARGs-OAP curve thins its read hits and was within about 8 % of real subsamples; the K-MARVEL and RGI curves come from a coverage model that was off by up to 23 % on the one sample tested and reads low for RGI. The ratio describes what a method reports under its cutoff, not the genes present in the sample.
- **Read functional profile and MicrobeCensus.** With `--read_level_functional`, `function_read_long` holds AGGREGATE_READ_FUNCTIONS' table of every batch and `function_read_<ontology>` one wide table per ontology, in CPGE (reads per kb per genome equivalent) when the backend computes it (Woltka, HUMAnN), else in its native unit; a sample without a MicrobeCensus estimate is `NA_no_ags` there. `samples_qc` adds the reads assigned, the annotated fraction, the MicrobeCensus average genome size and genome equivalents. With Woltka, a COG-category heatmap gives an overview. An ORF can carry several terms, so the tables are not compositional.
- **Assembly.** With an assembly, `assembly_stats` gives each assembly's contigs, length, N50 / L50, GC and the contigs the length filter kept, and `assembly_read_use` the share of each sample's reads on the contigs and on their predicted genes (with `--contig_level_functional`; `NA_not_run` otherwise). Reads not on contigs are outside every contig-based table.
- **MAGs.** With binning, `mags` has one row per refined MAG: CheckM2 completeness and contamination, a MIMAG tier (`quality_tier`: high needs completeness > 90 %, contamination < 5 %, 23S + 16S + 5S rRNA and at least 18 tRNA amino acids; medium completeness >= 50 %, contamination < 10 %), the GTDB-Tk lineage and, with `--mag_level_functional`, Bakta's rRNA, tRNA, CDS and CRISPR counts. Without Bakta the rRNA/tRNA part is unchecked and a MAG is at most medium (`tier_basis checkm2_only`). The High/Mid/Low classes of `04_binning/` come from CheckM2 alone: High is not the MIMAG high tier. `mag_abundance` gives each MAG's depth per sample and `pct_sample_bases` (depth x MAG size / bases sequenced): the length-weighted mean of its contigs' MetaBAT2 depths (alignments at >= 97 % identity), for every sample under co-assembly and for the MAG's own sample under per-sample assembly. With `--dereplicate_mags`, `mag_clusters` gives each MAG's run-level cluster and representative (galah) and `mag_cluster_abundance` each representative's share of every sample's reads (CoverM); both cover this run's samples only.
- **Contig ARGs (linkage).** With `--contig_tax_and_arg`, `arg_contig_long` lists every DeepARG hit with its contig's Metabuli taxon (lowest rank reached), bin, MIMAG tier and geNomad class, and `arg_contig_hosts` the ARG genes per host genus. The ARG and the taxon are on one assembled contig, unlike the read-level candidate hosts; the counts are genes on contigs, not read abundance.
  - **Reads on the genes**: With `--contig_level_functional`, `arg_contig_abundance` adds each gene's reads per sample (count, TPM, CPGE).
  - **DeepARG and CARD (argNorm)**: `arg_deeparg_card` gives every DeepARG hit (contig and bin) the CARD ARO argNorm maps its best hit to (`ARGNORM_DEEPARG`), with the CARD gene, tier, drug classes and the contig's bin; Loose mappings get no tier.
  - **AMRFinderPlus**: With `--amrfinderplus_prediction`, `arg_contig_amrfinderplus` lists every AMRFinderPlus ARG gene the same way (with whether DeepARG calls it too), and `arg_contig_method_overlap` counts the genes each tool calls, by each tool's class.
  - **Integrons**: With `--integronfinder_prediction`, `contig_integrons` counts the complete integrons, In0 and CALIN per assembly, and `arg_contig_mobile` gains `arg_genes_in_integron`.
  - **IS elements**: With `--isescan_prediction`, `arg_contig_is_elements` lists the IS elements on the ARG-bearing contigs per family, and `arg_contig_mobile` gains `arg_genes_near_is` (within 5 kb).
  - **RGI**: With `--rgi_contig_prediction` too, `arg_contig_rgi` lists every gene RGI calls on the contigs (Perfect or Strict) with its CARD ARO, identity, the gene and tier of the read-level calls and whether DeepARG and AMRFinderPlus call the same gene; `arg_contig_method_overlap` then names the tools that call each gene, joined by `+` (`deeparg+amrfinderplus+rgi`, `deeparg+rgi`, `rgi`, ...), with `rgi_drug_class`, and exists for DeepARG and RGI without AMRFinderPlus as well. Most genes only RGI calls are low-identity Strict hits.
- **Metal and biocide resistance genes.** With `--metal_biocide_contigs`, `metal_biocide_contig` lists the genes of each assembly that AMRFinderPlus reports as METAL or BIOCIDE stress genes or whose best PanRes hit passes the cutoffs (`class`, `compound`, `found_by`, each source's columns), with the bin, geNomad call, integron and nearest IS element of the tools that ran. `metal_biocide_cooccurrence` holds the genes whose contig also carries a gene an ARG tool calls: `cooccurs_with_arg` = 1 for a gene that shares a contig with a different ARG gene, while a gene an ARG tool itself calls (`is_arg` = 1, mostly multidrug efflux pumps) is marked and does not count. `metal_biocide_contig_identity` counts, per class, the genes whose best PanRes hit has 50-70, 70-90 and >= 90 % identity at the coverage cutoff; only the top band is reported as genes. None of these genes enters an ARG table, tier or count; the report shows them in a section of their own (below).
- **Metal and biocide resistance genes in the reads.** With `--metal_biocide_reads`, `metal_biocide_read_long` has one row per sample and PanRes protein with reads (`gene`, `class`, `also_drug`, `compound`, `hits`, `copies_per_cell`, `copies_per_16S`), and `samples_qc` gains `metal_copies_per_cell`, `biocide_copies_per_cell`, `metal_copies_per_16S` and `biocide_copies_per_16S` (0 for a sample with no hit, blank for a sample the stage did not run on or that could not be normalised) and `metal_biocide_read_status`, which says which of these it is. A gene of class metal+biocide counts in both totals. The table carries no metadata column (join `samples_qc` by `sample`). These values are in no ARG table, method comparison, depth table or Attention item; the report shows them in a section of their own (below).
- **Metal and biocide resistance genes per MAG.** With `--metal_biocide_mags`, `metal_biocide_mags` has one row per refined MAG and gene (`mag_tier`, `mag_phylum` to `mag_species`, `cluster` when the MAGs were dereplicated, then the gene's columns), and `mags` gains `n_metal_genes` and `n_biocide_genes` (0 for a MAG without a gene, blank for a results directory where the stage did not run). No search of its own: the contig-level genes whose contig is in a refined bin.
- **The report section "Metal and biocide resistance".** Present when any of the three levels ran, each part only for a level that ran.
  - **Reads**: the figure `metal_biocide_read_heatmap` (copies per cell by compound and sample), the class totals per sample with `metal_biocide_read_status` (`ok`, `no_hit`, `not_normalised`; blank where the stage did not run) and the most abundant genes.
  - **Contigs**: the figure `metal_biocide_contig_heatmap` (genes by compound and assembly), the genes with the source that found them, the plasmid / virus call, integron and nearest IS element (the text says when geNomad, IntegronFinder or ISEScan did not run, which is not the same as none found), the co-occurrence with ARGs and the identity bands.
  - **MAGs**: the genes per MAG.
  - **Compound rows**: In both figures a gene with several compounds counts in full under each, so rows do not add up to the class totals; a compound is in the metal group when it is an element name or its gene is a metal gene only, otherwise in the biocide group; the antimicrobial drug classes that multidrug pumps typed as biocide also carry are left out of the figures (the tables keep them); the acid-resistance genes PanRes classes as biocide are shown under `Acid`, and the text says what they are.
  - **Sample pages**: Each sample page has the sample's totals, status and genes. No Attention item is raised.
- **Bin-level ARG clusters.** With `--arg_bin_clustering`, `arg_mag_long` lists the ARG genes of the MAGs and their MMseqs2 cluster at 90, 95, 99 and 100 % identity, and `arg_cluster_sharing` the 90 % clusters found in more than one MAG. A shared cluster is the same sequence in different genomes: consistent with transfer, not evidence of it alone.
- **Contig functional profile.** With `--contig_level_functional`, `function_contig_long` and `function_contig_<ontology>` (ko, cog, ec, pfam, cazy from eggNOG, cazy_dbcan from dbCAN) hold AGGREGATE_FUNCTIONS' tables, in CPGE when MicrobeCensus ran, else in TPM. TPM_i = RPK_i / (sum of RPK_j) x 1e6 is a share of the reads on predicted genes (compositional); CPGE_i = RPK_i / genome equivalents is reads per kb per genome equivalent (not compositional; a single-copy gene is about 1000 / read length). A gene with two terms of one ontology counts for each. KOs (from KEGG's list of 2026-12-31, shipped with the pipeline), COG categories and eggNOG CAZy families are named; a KO the list lacks has a blank name, and EC and Pfam keep their identifiers only. These tables are never merged with the read-level `function_read_*`.
- **ARGs per genome equivalent.** When MicrobeCensus ran, `arg_gene_rpkg`, `arg_family_rpkg` and `arg_drug_class_rpkg` repeat the RPKM matrices per genome equivalent (RPKM x clean read pairs / 1e6 / genome equivalents).
- **Report and figures.** The HTML report has an overview (facts, the attention list, the stages, read fate and the
  per-sample table), one page per section whose stage ran, a methods page (how to read the report, the ARG tiers, the
  caveats, the settings, every tool and database with its version and reference) and a data dictionary of every table.
  The large figures (heatmaps, read fate) are interactive there (hover for values, a group menu, zoom on the
  quantitative axis), tables sort and filter, and every figure links its static PDF, SVG, PNG and CSV. The Vega
  libraries and the Inter font are bundled, so nothing is loaded from the network. `results_summary.pdf` holds the same
  sections, figures and numbering, typeset by Typst; long tables stop at 60 rows with a pointer to the TSV. Figures
  share one style with the pipeline's stage figures: 89, 120 or 183 mm wide at their exact size, Inter embedded,
  colours that stay apart with colour blindness (blue scales for taxonomy and MAGs, brown for ARGs and metals, purple
  for functions; red only for low depth, cutoffs and failed checks), samples in natural order inside their group (`--summary_group_by`, else the batch
  when several results directories are merged), low-depth samples hatched and marked with a dagger, and samples as
  rows above 60 samples. Above 80 samples only the groups are labelled, and the caption names the low-depth samples. A
  heatmap draws at most 60 taxa, genes or MAGs (the caption says when it leaves some out and how many its CSV holds), gives its
  colours in the values' own unit on a log scale, and becomes a bar chart when there is one sample. Figures and
  documents follow the run's data: their content changes with every run, their layout does not.
- **README and LLM guide.** `README.md` lists the stages that ran in each results directory, every table and figure with its rows and meaning, the units, the tiers, the caveats and the software versions. `LLM_GUIDE.md` describes the summary folder for a language model or a script: run facts as YAML, the stages that ran, methods, every table column and figure, pitfalls (single reads vs pairs, non-comparable units, NA codes) and recipes. The summary folder is the part meant to be shared, so neither file names a local path: paths are relative to the folder, batches appear by label and input files by name. Which stages ran is read from `software_versions.yml`; a stage that ran without its table in the results directory is reported as "ran, no table found".
- **Interpretation in the report.** Each section has a "How to interpret" box with three lines: what the value means, what makes it high or low, and what not to conclude from it. Under the title, one sentence in bold gives the section's main result. It is made by a fixed rule from the summary tables, with the limits the report already uses, so it can be checked against them: for example the lowest and highest acquired ARG load and the samples they belong to, or the number of MAGs above 90 % completeness and below 5 % contamination. Low-depth samples and samples without a value are left out of a range and counted in brackets (the share of reads on the contigs covers every sample with an assembly); a section without values has no such sentence. The overview (and the resistance gene page) has a key to the four ARG tiers. None of these texts compares a sample with reference ranges or makes a clinical statement.
- **Attention list and reading guide.** The report's overview lists the tier 1 genes (found by every method, by one only, or with a commensal host), the low-depth samples, the samples below `--summary_min_nonpareil_coverage` (Nonpareil) or `--summary_min_arg_saturation` (ARGs-OAP), the assemblies with no contig after the length filter and, in a merge of batches, the further profilers left out because their databases differ. The methods page starts with "Reading this report": the units, the ARG tiers (built from the tier rule file in use) and the ARG methods.

The same script summarises several finished results directories (batches) without rerunning any tool; see [Merging Batches](#9-merging-batches).

### 7.3 Quality Control, Sequencing Coverage and Taxonomy

#### Read counts (`Reads_report.csv`)

`01_quality_control/summary/Reads_report.csv` has one row per sample (`Id`) and one
column per step: `Raw reads`, `Fastp` (after quality filtering) and
`Clean reads (contaminants removed)`, plus the same columns for the singleton file when
a sample has one. When `--min_read_sample` dropped a sample, a `Status` column reads
`dropped (--min_read_sample)` on its row and `kept` on the others, and its clean reads are
blank: they were not counted, which is not 0. It counts **single reads**: both mates of a pair count, so a column is
twice the read pairs; the summary's `samples_qc` divides by two. `Box_plot_reads.*`
draws it. With `--quality_control false` the table has only `Id` and `Raw reads` (and the
singleton count), and there is no `Box_plot_reads.*`. With a profiler, `02_taxonomy/tables/Reads_report_taxonomy.csv` is the same
table with the profiler's columns added (next point).

#### Taxonomy tables (`02_taxonomy/tables/`)

- `Reads_report_taxonomy.csv`: `Reads_report.csv` plus the profiler's database,
  `Unclassified` and `Classified`. With a list of profilers it is the first listed
  one's, and each further profiler has `Reads_report_taxonomy_<profiler>.csv`. **Their scale depends on the profiler**: Kraken2
  writes percentages (0-100, from its report's unclassified row), sylph, sourmash and
  mOTUs fractions (0-1). Convert before comparing runs with different profilers; the
  summary and the classified-reads figure already do. mOTUs' fraction is of marker-gene
  inserts, not of reads (below), and its report has one more column, `Marker inserts`.
- `<profiler>_<db>_otu_table.tsv`: taxa as rows, samples as columns. The values are
  sylph's relative (taxonomic) abundance of each genome, Kraken2's Bracken-re-estimated
  reads per species, sourmash's abundance-weighted k-mer count (unique k-mers ×
  average abundance) per genome, or mOTUs' abundance in percent among the mOTUs it
  assigned (rows are mOTU ids).
- `<profiler>_<db>_tax_table.tsv`: the lineage of each row of the OTU table, one column
  per rank; `<profiler>_<db>_sample_metadata.tsv`: per sample, the profiler, the
  database, the total abundance and the taxa detected. Together they are what the
  phyloseq objects in `02_taxonomy/phyloseq/` hold.
- Sylph only, `sylph_<db>_read_counts.tsv`: **estimated read pairs per genome**,
  `sequence_abundance / 100 × the read pairs given to sylph`. Sylph runs with `-u`
  (estimate the unknown fraction), so `sequence_abundance` is the genome's share of all
  input reads, unknown included, and the column sums to the classified pairs. Its
  `Classified` is the sum of `sequence_abundance / 100` (capped at 1.0); see
  `--sylph_read_seq_id` when it looks too high.
- mOTUs only:
  - **What it counts.** mOTUs aligns the reads to marker genes and counts inserts
    (read pairs) on them, so it uses a small share of a sample: 0.08 % of the reads
    of three 2 M-pair samples (about 1,800 inserts each) and 0.29 to 0.45 % of four
    larger ones when measured. `motus_<db>_read_counts.tsv` holds its counts per mOTU
    in the unit of `--motus_count_mode` (default `INSERT_SCALED`); they are not read
    pairs. mOTUs computes its relative abundance and unassigned share from that unit,
    so another mode gives somewhat different abundances and `Classified` values: keep
    one mode within a study.
  - **Classified.** Its table has a row for inserts it could not assign to a mOTU.
    `Classified` is 1 minus that row's share: the share of marker-gene inserts
    assigned, not of reads, and not comparable with another profiler's. `Marker
    inserts` (the summary's `motus_marker_inserts`) is the number of inserts the
    profile rests on, the sum of `INSERT_RAW` in the sample's `.mgc` table.
  - **Low confidence.** A profile resting on few marker inserts calls few species and
    leaves a large unassigned share (23 to 36 % on the 2 M-pair samples, 2 to 6 % on
    the larger ones). The pipeline sets no threshold and no flag: read
    `motus_marker_inserts` next to the profile.
  - **Abundance.** The OTU table and the summary drop the unassigned row and rescale
    the rest to 100 %. The per-sample `.relab` files keep mOTUs' own fractions.
  - **Taxonomy.** GTDB, in the release the mOTUs database was built with (R226 for
    database release 4.1, key `v4.1`), which can differ from the release of the sylph or sourmash
    database of the same run. A row is a mOTU: two mOTUs can carry one species name,
    and tables by species name sum them.
  - **No mOTU.** A sample with no read on a marker gene gets header-only tables
    (mOTUs itself stops with an error there) and has `Classified` 0.


#### Sequencing coverage (Nonpareil)

With `--nonpareil` (on by default), Nonpareil 3.5.5 estimates how much of each sample's community its reads cover, from the
redundancy of the reads themselves: no reference database is involved. It takes 10,000 query reads from R1 of the
clean reads and asks, at sequencing efforts from a fraction of the sample up to all of it, how often a query's
k-mers (k = 24) are found in the other reads. A read that matches sequence seen before adds no new diversity, so
this share, plotted against the effort, is the **coverage curve**. The Nonpareil R package (`Nonpareil.curve`)
corrects it and fits a model that projects it to larger efforts. Three values come out per sample
(`00_summary/tables/samples_qc.tsv`, and `01_quality_control/nonpareil/<sample>/<sample>_nonpareil.tsv`):

- `nonpareil_coverage`: the estimated average coverage at the sample's sequenced depth (0-1). 0.9 means about
  nine in ten new reads would match sequence already sequenced; the rest of the community is still unsampled.
- `nonpareil_diversity`: the sequence diversity index Nd, the position of the fitted curve on the log scale of
  sequencing effort. A more diverse community needs more sequencing to reach the same coverage and has a higher Nd.
  It correlates with alpha diversity (Rodriguez-R et al. 2018) but does not depend on a reference database.
- `nonpareil_depth_95pct`: the read pairs the model projects for 95 % coverage. Compare it with `clean_pairs`:
  far above it, much of the community's diversity is still unsampled. It is an extrapolation, and from a low
  coverage an uncertain one: a sample at coverage 0.09 projected 2.7 G read pairs from 2 M pairs of its reads and
  10-13 G from 10 M pairs of the same sample. Read it as an order of magnitude.

**The figure** (`nonpareil_curves`, in the report's Sequencing depth section) draws each sample's observed curve (solid, with its
25th-75th percentiles when there are few samples) and the model's projection (dashed) against read pairs on a log
axis. The point is the sample's sequenced depth at its coverage. Where the dashed line crosses the dotted 95 % line
is `nonpareil_depth_95pct`. A curve that is still climbing steeply at its point would gain much from more
sequencing, and a flat one would gain little. The dashed red line is the low-coverage cutoff,
`--summary_min_nonpareil_coverage` (0.6 by default). Samples below it are listed under Attention and in the README: a
taxon or gene missing there is weak evidence, and an assembly recovers mainly the dominant populations. The
low-depth flag (`--summary_min_clean_pairs`) stays a read count and is not changed by Nonpareil.

Nonpareil uses R1 only (R2 comes from the same fragments and adds none of its own) and leaves the singleton file
out. Its values are per sample, so they are valid in any batch and comparable across batches. Its k-mer mode has
no random seed, so a rerun gives slightly different values. When the curve cannot be fitted (too few reads, or a
curve the package rejects), the coverage is still reported and Nd and the 95 % depth are blank; the package's
warning is in the `warning` column of `<sample>_nonpareil.tsv`. Failure is non-fatal: the sample has no Nonpareil
values. Reads shorter than k (24 bp; fastp keeps reads down to 15 bp) stop Nonpareil's k-mer mode, so they are left
out first (`reads_shorter_than_k`, about 0.1 % of the reads). Cost per 10 M read pairs: about 3 min with 2 CPUs (5
CPU-minutes), a few MB of memory and 3 GB of transient disk; it grows with the read count, and more CPUs do not
shorten it. `--nonpareil false` turns it off.

### 7.4 Read-level ARG Outputs

**RGI and K-MARVEL.** Their files are listed in the tree (7.1) and their summary tables in
7.2. In `rgi_summary/RGI_summary_report.csv`, `Total_AMR_Genes` counts every gene with a
mapped read; the columns ending in `_cov80` count only the genes covered over at least 80 %
of the reference: use those.

**ARGs-OAP.** `05_arg_prediction/read_level/args_oap/<sample>_args_oap/` holds
ARGs-OAP's own files (`metadata.txt` with nRead, n16S and nCell,
`normalized_cell.*`, `normalized_16S.*`, `ppm.*` and the other tables by type,
subtype and gene). `args_oap_summary/` holds `ARGS_OAP_REPORT`'s run-level
`args_oap_long.tsv` (one row per sample and SARG type, subtype or gene:
read count, copies, copies per cell, per 16S copy, ppm) and `args_oap_cells.tsv`
(nRead, n16S, nCell, SARG reads and a status per sample). `args_oap/argnorm/`
holds argNorm's table of each sample's hits (`ARGNORM_SARG`): the stage two hit
columns (named 0-17) followed by the CARD ARO, its name, the cut-off of the
mapping and the drug classes.

### 7.5 MAGs

**Stage tables.** With per-sample assemblies, `04_binning/quality/summary/` and
`04_binning/taxonomy/summary/` hold the run's bin reports:

- `All_Mag_quality_table.csv` (every bin, raw and refined) and
  `Refined_Mag_quality_table.csv` (Binette's refined bins): `Sample`, `Binner`,
  `Bin name`, `Quality classify`, `Completeness`, `Contamination` (CheckM2, %);
  `Mag_quality_summary.csv` counts the bins per binner and class
  (`Total_bins_quality_plot.*` draws it). The classes are this report's own, from
  CheckM2 alone: **High** completeness ≥ 90 % and contamination ≤ 5 %, **Mid** the other
  bins with completeness ≥ 50 % and contamination < 10 %, **Low** everything else. They
  are not the MIMAG tiers of the summary's `mags` table (`quality_tier`, below and 7.2):
  its medium tier has the same limits as Mid, but its high tier also needs rRNA and tRNA
  genes, so a High bin can be medium there.
- `MAGs_tax_summary.csv`: `sample`, `bin_name`, `closest_genome_reference` and the GTDB-Tk
  ranks `Domain` to `Species` (`MAGs_tax_plot.*` counts MAGs per phylum).

Under co-assembly, `04_binning/coassembly[/<group>]/summary/Bin_summary.csv` replaces
them: one row per refined bin with `Name`, `Completeness`, `Contamination`,
`Contig_N50`, `Genome_Size`, `Total_Coding_Sequences` (CheckM2), `Total_contigs`, the
GTDB-Tk ranks and one `<sample>_avgcov` depth column per sample.

**MAG depth.** In both assembly modes `coverage/<sample>_bin_depth.tsv` gives
each refined bin's mean read depth in each sample aligned to its assembly (its
own sample under per-sample assembly, every sample under co-assembly): the
contig depths MetaBAT2 bins on without multi-sample binning (`jgi_summarize_bam_contig_depths`: alignments
at >= 97 % identity, 75 bp at each contig end left out), averaged over the
bin's contigs weighted by their length. These depths are computed whenever
binning runs, whether or not MetaBAT2 is one of the binners.

**Chimerism check (GUNC).** `--gunc_prediction` runs GUNC 1.1.1 on each
assembly's refined MAGs (Binette's, or the single binner's bins). GUNC calls
each MAG's genes (Prodigal), maps them to its reference (`--gunc_db`,
proGenomes 2.1 by default) and, at the taxonomic level where they split the
most, scores how cleanly they separate into clades by contig: the clade
separation score (CSS, 0-1). A MAG fails (`pass.GUNC` False) when the CSS is
above 0.45: its genes come from different lineages and sit on different
contigs, the mark of a chimera. CheckM2's completeness and contamination come
from marker and protein features of the whole MAG, so they can miss a MAG
assembled from two distant genomes; co-assembly bins are prone to such
mixtures. `contamination_portion` is the share of mapped genes outside the
main clade at that level, and `reference_representation_score` (RRS, 0-1) how
close the MAG is to GUNC's reference genomes: with a low RRS (a lineage the
reference lacks; proGenomes 2.1 dates from 2020, older than the GTDB r232
GTDB-Tk uses) the score is unreliable. When fewer than 40 % of a MAG's genes
fall in its abundant clades, GUNC sets the CSS to 0, so such a MAG passes by
default. A MAG with fewer than 11 genes mapped is not scored (blank). The table is in
`04_binning/per_sample/<sample>/quality/gunc/` (co-assembly:
`04_binning/coassembly[/<group>]/quality/gunc/`), and the summary's `mags` table gains
`gunc_pass`, `clade_separation_score`, `contamination_portion` and
`reference_representation_score`. A GUNC fail flags the MAG; it does not
change the MIMAG `quality_tier`: check the MAG (its contigs' taxonomy, its
GTDB-Tk placement) before using it as one genome. On a four-sample per-sample
assembly validation run of the pipeline, GUNC failed 11 of the 45 refined MAGs (4 of
the 26 that CheckM2 rates more than 90 % complete and less than 5 % contaminated); run
on the MAGs of a five-sample co-assembly, it failed 7 of 36. A MIMAG high-quality MAG can
fail too.

### 7.6 Contig Taxonomy and ARG Table

`Contig_tax_and_arg_prediction.tsv` (`05_arg_prediction/contig_level/summary/`)
has one row per contig, or per ARG gene on a contig with several:

- `Sample`, `contig_name`: the assembly (the sample, or the co-assembly's id or group
  label) and the contig.
- `gene_id`: the ARG gene, as the Pyrodigal gene id `<contig>_<n>` (the gene
  names of `07_functional_annotation/gene_calling/` and DeepARG's `read_id`);
  empty on the row of a contig without an ARG gene.
- `contig_length`, `GC`, `coverage`: from BlobTools.
- `superkingdom` ... `species` (with `class`), `taxonomy_rank`, `taxonomy_score`:
  Metabuli's lineage, the rank it called at and its score (`unclassified`, 0
  for no call). `superkingdom` is NCBI's `domain` (renamed in 2025), or
  Viruses. Calls below `--metabuli_min_score` are not made, and species calls
  need `--metabuli_min_sp_score` (else genus or higher).
- `bin`, `bin_gtdb_classification` (with `--include_binning`): the refined bin
  and its GTDB-Tk string, never copied into the NCBI ranks.
- `mobile_class` (`chromosome`, `plasmid`, `virus`), `plasmid_score`,
  `virus_score`, `provirus` (geNomad provirus regions overlapping the ARG gene),
  `virus_taxonomy`, `plasmid_conjugation_genes` (with `--genomad_prediction`).
  geNomad's plasmid class also takes integrative conjugative elements and
  transposon cargo. `00_summary/tables/arg_contig_mobile.tsv` counts the ARG
  genes per class on plasmid and virus contigs and in proviruses.
- `checkv_quality`, `checkv_completeness`, `checkv_contamination`,
  `checkv_provirus` (with `--checkv_prediction`): CheckV's quality tier,
  completeness (%), contamination (%, host genes) and its own provirus call
  (`Yes` when it trimmed host genes from the sequence), for virus contigs and,
  for an ARG gene inside a provirus, for each overlapping region (`;`-joined,
  in the order of `provirus`). `arg_contig_mobile.tsv` then counts the ARG
  genes on virus contigs and in proviruses by tier
  (`arg_genes_viral_checkv_high`, `_medium`, `_low`, `_not_determined`).
- `ARG_gene` ... `counts`: DeepARG.
- `amrfinderplus_symbol`, `amrfinderplus_name`, `amrfinderplus_class`,
  `amrfinderplus_subclass`, `amrfinderplus_method`, `amrfinderplus_identity`,
  `amrfinderplus_coverage`, `amrfinderplus_accession`, `amrfinderplus_start`,
  `amrfinderplus_stop` (with `--amrfinderplus_prediction`): AMRFinderPlus' AMR call on
  the gene (its stress and virulence rows stay in its own table). A gene only
  AMRFinderPlus calls has its own row with the DeepARG columns empty; a call from the
  contig sequence on no predicted gene has an empty `gene_id`. Of several calls on one
  gene the table keeps the best (exact or allele matches first).
- `rgi_aro_name`, `rgi_aro_id`, `rgi_cut_off`, `rgi_identity`, `rgi_coverage`,
  `rgi_model_type`, `rgi_snps`, `rgi_drug_class`, `rgi_resistance_mechanism`,
  `rgi_gene_family` (with `--rgi_contig_prediction`): RGI's hit on the gene: the CARD
  ARO of the best hit (name and `ARO:` accession), `Perfect` or `Strict`, the
  identity to the CARD reference (%), the protein's length as a percentage of the
  reference's, the CARD model type, the resistance mutations found (variant and
  overexpression models) and CARD's drug classes, mechanism and gene family. A gene
  only RGI calls has its own row with the DeepARG and AMRFinderPlus columns empty.
  Such a row gets the provirus and integron columns but not the IS columns (ISEScan
  searches the contigs DeepARG or AMRFinderPlus select).
- `integron_id`, `integron_type` (with `--integronfinder_prediction`): the
  integron(s) the ARG gene lies in, with at least half its length inside the
  integron's span (its id on the contig, e.g. `integron_01`, and `complete`, `In0`
  or `CALIN`; `;`-joined for several).
- `is_nearest_family`, `is_nearest_type`, `is_distance_bp` (with
  `--isescan_prediction`): the nearest IS element on the ARG gene's contig, its
  type (`complete` or `partial`) and the distance in bp (0 when they overlap);
  empty when the contig has no element.

### 7.7 Functional Annotation Tables

> **Gene identifiers and assembly mode:** in the gene abundance tables, `Geneid`
> is `<contig>_<n>`, matching the protein ids in `gene_calling/` and the query
> ids in the eggNOG annotations. Under `--assembly_mode coassembly` every
> sample is counted against the same co-assembly gene set, so gene ids are
> shared across samples and gene-level comparisons between samples within the
> run are valid. Under `--assembly_mode assembly` each sample has its own
> assembly and gene set: gene ids are sample-specific, and only function-level
> results (not per-gene rows) may be compared across samples. The directory
> keys follow the same split: under co-assembly, `gene_calling/`, `eggnog/`,
> `dbcan/` and `mags/` hold one set per co-assembly, keyed `coassembly` (files named
> `coassembly.*` / `coassembly_<bin>.*`) or, with `--coassembly_group_by`, by the
> group's label (`coassembly/<group>/`, files `<group>.*`), while `gene_abundance/` and
> `microbecensus/` stay per sample in both modes. Counts are
> read-level (each mate counted separately), not fragment-level; the
> multi-mapping policy is set by `--featurecounts_multimap`.

> **TPM normalization (`summary/` tables):**
>
> ```
> RPK_i = count_i / (length_i / 1000)
> TPM_i = RPK_i / (sum over all j of RPK_j) * 1e6
> ```
>
> The share of the sample's functional pool attributable to that gene.
> Compositional. Use for within-sample composition and for compositionally
> aware differential testing. TPM sums to 1e6 per sample; a sample whose genes
> attracted no reads at all has TPM 0 for every gene instead. In
> `function_abundance.tsv`, a gene carrying two terms of the same ontology
> contributes its full abundance to each — this double-counting is
> intentional, so ontology-level TPM totals can exceed 1e6. The `description`
> column is empty for eggNOG terms (eggNOG-mapper v3 dropped the Description
> field). Pfam terms are Pfam family names (e.g. `BPD_transp_1`): eggNOG-mapper
> v3 reports one value per domain hit with its coordinates appended
> (`BPD_transp_1_210_403`), which the aggregation strips, so a gene with a
> repeated domain counts once toward that family. COG terms are COG
> functional categories (one letter, e.g. `P` = inorganic ion transport and
> metabolism): eggNOG 7 reports most genes with a COG ortholog id instead of a
> category (e.g. `COG1629`), which is mapped to its category letters with
> NCBI's COG definitions table (`cog-24.def.tab`, downloaded with the branch);
> a COG with several categories contributes to each. The table's name is
> appended to `db_version` on the COG rows of `gene_annotations.tsv`.

> **Two CAZy backends (`--functional_cazy`, on by default):** CAZy calls come
> from both eggNOG-mapper (coarse, orthology-transferred) and run_dbcan v5
> (dedicated CAZyme annotation with family/subfamily resolution). They are
> reported **separately, never merged**: in the long tables the `db`
> (`eggnog_cazy` vs `dbcan`) and `backend` (`eggnog-mapper` vs `run_dbcan`)
> columns distinguish them, and the wide matrices are split into
> `function_wide_cazy_*` (eggNOG) and `function_wide_cazy_dbcan_*`
> (run_dbcan) — a merged matrix would double-count genes called by both
> tools. For CAZy-focused analyses prefer the dbCAN matrices. Which dbCAN
> calls feed the tables is set by `--dbcan_consensus` (`recommended` =
> supported by ≥2 of DIAMOND / dbCAN HMM / dbCAN-sub, the default; `any` =
> per-tool union); the published `overview.tsv` always retains the per-tool
> columns. In `annotated_fraction.tsv` the `cazy` rows count a CAZy call
> from either backend and the `cazy_dbcan` rows count run_dbcan alone. With
> `--functional_cazy false` the `cazy_dbcan` outputs are still written but
> empty. dbCAN rows carry no per-call e-value/score (the overview has no
> single per-call value), and their `description` column is empty. dbCAN
> accessions are kept exactly as the tool emits them: plain families
> (`GH13`), CAZy subfamilies (`GH5_4`), and dbCAN-sub subfamily cluster ids
> (`GH78_e118`) all occur. eggNOG's CAZy accessions carry the family's name after a
> `|` (`AA10|Auxiliary Activities 10.`); the run summary splits the two.

> **CPGE (`cpge` / `abundance_cpge` columns and the
> `function_wide_*_cpge.tsv` matrices):** reads per kb of gene per genome
> equivalent.
>
> ```
> RPK_i = count_i / (length_i / 1000)        (reads, mates counted separately)
> genome_equivalents = total_bases / average_genome_size_bp   (from MicrobeCensus)
> CPGE_i = RPK_i / genome_equivalents
> ```
>
> `total_bases` counts every base of the clean reads. The name stands for
> "copies per genome equivalent", but the value is proportional to copies per
> genome, not an estimate of them: a gene present once in every genome and
> recovered in full is about 1000 / read length (about 7 for 140 bp reads),
> and less where only part of the community is assembled (contig branch) or
> in the reference (read branch). Single-copy marker genes measured on real
> samples sat at 0.5-0.7 × 1000 / read length where most reads reached a gene.
> Not compositional. Use it to compare a function between samples and between
> functions, and across communities of different composition.
> TPM and CPGE answer different questions: they are not interchangeable and
> neither replaces the other — the most common error in this kind of analysis
> is treating one as the other.
>
> The genome-equivalents estimate comes from MicrobeCensus run on the
> host-removed reads (on by default with the branch; disable with
> `--microbecensus false`). MicrobeCensus failure is deliberately **non-fatal**:
> if it fails for a sample (reads shorter than 50 bp, too few marker-gene
> hits in very small datasets, or an estimate rejected by the module's
> 0.5–20 Mb plausibility check), the run continues and that sample's `cpge`
> fields stay empty (TPM-only fallback). `summary/ags_and_ge.tsv` records the
> per-sample estimates, with `status = unavailable` marking exactly the
> samples that fell back. Note MicrobeCensus estimates need a few hundred
> thousand reads to be accurate — on very small datasets the value is
> mechanical, not meaningful.

> **Read-level tables (`read_*` files, `--read_level_functional`):** the read
> branch uses the same long schema as `function_abundance.tsv` with
> `source = reads` and `backend` naming the tool, but is written to its own
> files and never merged with the contig branch. `abundance_native` is the
> backend's own unit — for Woltka, reads assigned (mates counted separately;
> fractional when a read is divided 1/k across its hit ORFs) with
> `native_unit = reads`. `abundance_tpm` is empty (TPM is contig-branch only).
> `abundance_cpge` uses the same definition as above, with RPK computed over the
> WoLr2 reference ORF lengths: `CPGE = (reads / (ORF length / 1000)) /
> genome_equivalents`, blank when MicrobeCensus is unavailable for the sample
> (`read_sample_summary.tsv` then shows `cpge_status = unavailable`). Read-branch
> and contig-branch values are **not directly comparable**: they count different
> things (reads hitting reference genomes vs reads mapped back to the sample's own
> assembled genes), and read-level profiling recovers the unassembled fraction
> but over-predicts, while the assembly-based branch is more precise. The KO, COG
> and Pfam accessions match the contig branch's, so the same term can be looked up in
> both. EC numbers differ in form: the contig tables write `ec:1.1.1.1`, the read
> tables `1.1.1.1`, so remove the `ec:` prefix before joining. Woltka COG accessions are COG functional-category letters (the WoLr2 KO →
> COG ortholog ids are mapped with the same NCBI `cog-24.def.tab` table, which is
> downloaded for `--read_level_functional woltka` too; a COG with several categories
> contributes to each, and a read counts once per category even when its ORF
> reaches that category through several COGs). Nine WoLr2 `ko-to-cog` entries
> cannot be mapped (five malformed ids in the release, e.g. `COG:1140`, and four
> ids absent from COG 2024, e.g. `COG3632`); they are skipped with a warning in the
> task log, and the KO's other COGs still count. Pfam accessions are Pfam family
> names (`AAA`), with the versioned WoLr2 accession (`PF00004.32`) in
> `description`. MetaCyc accessions are pathways (`PWY-5101`); EC numbers are
> derived via KO.
>
> For SUPER-FOCUS, `abundance_native` is reads with an accepted SEED hit (mates
> counted separately; each read contributes 1 in total, fractional when divided
> 1/k across its best-hit assignments), summed per level into `seed_level1`,
> `seed_level2` and `seed_level3` with path-qualified accessions (`L1`,
> `L1 | L2`, `L1 | L2 | L3`) and the level's own name as `description`; every
> level sums to the reads with a hit. `abundance_cpge` is always empty (a SEED
> hit has no gene length, so no RPK) and `cpge_status = not_applicable`; only
> the three `_native` wide matrices are written. The raw SUPER-FOCUS tables are
> kept for provenance (tab-separated despite the `.xls` suffix), but their `%`
> columns and per-level files are **not** used: SUPER-FOCUS's own level files
> aggregate by level name, merging the level-2 placeholder `-` across 33
> level-1 categories; the pipeline recomputes the levels from the
> function-level counts.
>
> For HUMAnN, `abundance_native` is HUMAnN's RPK (`native_unit = rpk`;
> `--count-normalization RPKs`), unstratified: `metacyc` is the pathway
> abundance (accession = pathway id, description = its name; `UNMAPPED` /
> `UNINTEGRATED` excluded), `ko` / `ec` the summed RPK of the gene families
> carrying each term (`READS_UNMAPPED` excluded). `abundance_cpge` = RPK /
> genome equivalents, blank when MicrobeCensus is unavailable for the sample.

### 7.8 Conditional Outputs

The following outputs are only generated when specific parameters are enabled:

| Output Directory | Required Parameter | Description |
|------------------|-------------------|-------------|
| `00_summary/` | `results_summary=true` (default) | Run-level summary: tables, Excel workbook, figures, HTML report |
| `01_quality_control/fastp/` | `quality_control=true` | FastP reports per sample |
| `01_quality_control/nonpareil/` | `nonpareil=true` | Nonpareil curve, values and model per sample |
| `01_quality_control/summary/` | always | Read-count report (`Reads_report.csv`, single reads; with a profiler, `02_taxonomy/tables/Reads_report_taxonomy.csv` adds `Unclassified` and `Classified`, percentages for Kraken2 and fractions for sylph, sourmash and mOTUs: 7.3) |
| `02_taxonomy/` | `taxonomic_profiler != 'none'` | Taxonomic profiling results |
| `02_taxonomy/phyloseq/*.RDS` | `create_phyloseq_rds=true` | R phyloseq object for downstream analysis |
| `03_assembly/` | `assembly_mode != 'none'` | Assembly results |
| `03_assembly/per_sample/` | `assembly_mode='assembly'` | Per-sample assemblies |
| `03_assembly/coassembly/` | `assembly_mode='coassembly'` | Co-assembly results |
| `03_assembly/**/*_contigs.fa`, `04_binning/**/raw_bins/` | `publish_intermediates=true` (`raw_bins/` also with a single binner) | Contigs before the length filter; each binner's own bins |
| `clean_reads/` | `store_clean_reads=true` (with `quality_control=true`) | Decontaminated reads per sample |
| `04_binning/` | `include_binning=true` | Binning and bin refinement results |
| `04_binning/*/quality/gunc/` | `gunc_prediction=true` | GUNC chimerism table of each assembly's refined MAGs |
| `04_binning/dereplicated/` | `dereplicate_mags=true` | Run-level MAG clusters, their representatives and CoverM abundance per sample |
| `05_arg_prediction/read_level/args_oap/`, `args_oap_summary/` | `args_oap_prediction=true` | ARGs-OAP (SARG) ARG profiles and read, 16S and cell estimates; `args_oap/argnorm/` the hits mapped to CARD |
| `05_arg_prediction/read_level/metal_biocide/`, `metal_biocide_summary/` | `metal_biocide_reads=true` | Metal and biocide resistance genes in the reads (ARGs-OAP against PanRes's metal / biocide proteins), copies per cell and per 16S |
| `05_arg_prediction/read_level/rgi/` | `rgi_prediction=true` | RGI AMR predictions with pathogen-of-origin |
| `05_arg_prediction/read_level/kmarvel/` | `kmarvel_prediction=true` | K-MARVEL per-sample ARG tables and the `kmarvel_summary/` matrices |
| `05_arg_prediction/contig_level/deeparg/` | `contig_tax_and_arg=true` or `arg_bin_clustering=true` | DeepARG hits on the contig genes and their CARD mapping |
| `05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv`, `figures/` | `contig_tax_and_arg=true` | Combined contig table (7.6) and ARG blob plots |
| `05_arg_prediction/contig_level/amrfinderplus/` | `amrfinderplus_prediction=true` or `metal_biocide_contigs=true` | AMRFinderPlus on the contigs and their genes, and its CARD mapping |
| `05_arg_prediction/contig_level/rgi/` | `rgi_contig_prediction=true` | RGI (CARD) on the contig genes |
| `05_arg_prediction/contig_level/metal_biocide/`, `summary/Contig_metal_biocide_*.tsv` | `metal_biocide_contigs=true` | Metal and biocide resistance genes on the contigs, per assembly and for the run |
| `05_arg_prediction/bin_level/proteins/`, `deeparg/`, `arg_fasta/`, `clustering/` | `arg_bin_clustering=true` | Bin-level ARGs and their clusters |
| `05_arg_prediction/bin_level/metal_biocide/` | `metal_biocide_mags=true` | The contig-level metal and biocide resistance genes per refined bin |
| `06_contig_taxonomy/metabuli/`, `figures/` | `contig_tax_and_arg=true` | Contig taxonomy with Metabuli and BlobTools plots |
| `06_contig_taxonomy/genomad/` | `genomad_prediction=true` | geNomad plasmid / virus / provirus calls |
| `06_contig_taxonomy/checkv/` | `checkv_prediction=true` | CheckV quality of geNomad's viruses and proviruses |
| `06_contig_taxonomy/integronfinder/` | `integronfinder_prediction=true` | Integrons on the contigs |
| `06_contig_taxonomy/isescan/` | `isescan_prediction=true` | IS elements on the contigs with an ARG gene (and, with `metal_biocide_contigs=true`, a metal / biocide gene) |
| `07_functional_annotation/gene_calling/` | any of `contig_tax_and_arg`, `arg_bin_clustering`, `contig_level_functional`, `amrfinderplus_prediction`, `metal_biocide_contigs`, `rgi_contig_prediction` `=true` | Pyrodigal ORF predictions on contigs (one `coassembly/` set under co-assembly) |
| `07_functional_annotation/eggnog/` | `contig_level_functional=true` | eggNOG-mapper functional annotation of predicted proteins (one `coassembly/` set under co-assembly) |
| `07_functional_annotation/dbcan/` | `contig_level_functional=true` and `functional_cazy=true` | run_dbcan CAZy annotation with per-tool calls and substrate predictions (one `coassembly/` set under co-assembly) |
| `07_functional_annotation/gene_abundance/` | `contig_level_functional=true` | featureCounts per-gene read counts (per sample in both assembly modes) |
| `07_functional_annotation/microbecensus/` | `microbecensus=true` and (`contig_level_functional=true` or `read_level_functional != 'none'`) | MicrobeCensus average genome size and genome equivalents (per sample in both assembly modes) |
| `07_functional_annotation/summary/` | `contig_level_functional=true` | Study-level tables: gene/function abundance with TPM and CPGE, wide matrices per ontology, annotated fraction, AGS summary |
| `07_functional_annotation/mags/` | `mag_level_functional=true` (needs `include_binning=true` and ≥2 binners) | Bakta per-bin MAG annotation (GFF3, GBFF, FAA, FNA, TSV, summary per refined bin; under `coassembly/` with co-assembly binning) |
| `07_functional_annotation/reads/woltka/` | `read_level_functional='woltka'` | Woltka read-level ORF and function tables per sample (no assembly needed) |
| `07_functional_annotation/reads/superfocus/` | `read_level_functional='superfocus'` | SUPER-FOCUS SEED level 1-3 tables and raw SUPER-FOCUS outputs per sample (no assembly needed) |
| `07_functional_annotation/reads/humann/` | `read_level_functional='humann'` | HUMAnN 4 raw tables (MetaPhlAn profile, gene families, reactions, pathway abundance) and the composed ko / ec / metacyc tables per sample (no assembly needed) |
| `07_functional_annotation/summary/read_*.tsv` | `read_level_functional != 'none'` | Study-level read-branch tables (same schema, `source=reads`), reported separately from the contig branch |

---

## 8. Databases

BugBuster automatically downloads required databases on first use and stores them in `<output_dir>/../databases/` by default (configurable via `--databases_dir`), separate from the results directory. Each one goes into a folder named after the database and its registry key (`<databases_dir>/<database>/<key>/`, e.g. `kraken/standard-8/k2_ref_db`; the full layout is under [Database Storage Directory](#database-storage-directory)). A later run with the same `--databases_dir` finds them there and skips the download or build (Nextflow `storeDir`; the log shows `[skipping] Stored process`), whatever its work directory; the sourmash k-mer database is the exception, below. Selecting another version (e.g. `--kraken2_db gtdb_220`) downloads it into its own folder. The files are moved out of the work directory, so each database is stored once, in `--databases_dir` only: nothing is copied into the results directory.

- **Refreshing a database**: delete its `<databases_dir>/<database>/<key>/` folder; the next run downloads it again. Do the same if a download was interrupted while being stored (a folder with missing files is taken as complete). RGI's default `--rgi_card_version latest` is stored as `rgi/latest_wildcard_k61`: the first run fixes which CARD release `latest` means for that `--databases_dir` (the stored `versions.yml` records the real version); delete the folder or pin `--rgi_card_version` to update it. `--rgi_contig_prediction` without `--rgi_prediction` stores CARD without WildCARD under `rgi/latest`, a separate folder that fixes its own `latest`: with both folders in one `--databases_dir`, RGI on the contigs can use a different CARD release with and without `--rgi_prediction`. Pin `--rgi_card_version` to keep them the same.
- **Builds from your own files** (the decontamination index from `--custom_host_fasta` / `--custom_phiX_fasta`, RGI with `--custom_rgi_wildcard`, the sourmash taxonomy from a `--custom_sourmash_db` lineages file) have no version to key a folder on: they run in every new run and are copied to `<databases_dir>` for reuse through the matching `--custom_*` option (under `<databases_dir>/stub/` in a `-stub` run).
- **`-stub` runs** store their placeholder files under `<databases_dir>/stub/`, never where a real run would take them for a database.
- **`--custom_*` paths** are used in place and never copied, except the genome FASTA options (`--custom_host_fasta`, `--custom_phiX_fasta`): they are the input of an index build that runs in every run (previous point).
- **The sourmash k-mer database** (`gtdb-reps-rs220-k31.zip`, `--taxonomic_profiler sourmash`) is not downloaded by a pipeline task but staged by Nextflow from its URL into each work directory: a new work directory fetches it again. Download it once and pass it with `--custom_sourmash_db` to avoid that.
- **One run at a time fills a new database folder.** Nextflow has no lock on these folders: two runs started together against an empty `--databases_dir` both download, and a run started while another is still moving a large database into place can take the half-moved folder as complete. Let the first run store its databases before starting others that share the directory.
- **Earlier releases** published databases without the `<key>/` level (e.g. `kraken/k2_ref_db`); this release does not find them there. Pass them with the `--custom_*` options, or delete them and let the pipeline download again.

### Automatic Download Databases

| Database | Size | Used For | Download Trigger | Your own copy |
|----------|------|----------|------------------|---------------|
| **phiX174 genome (FASTA)** | 5.4 kB | PhiX contamination removal | `quality_control=true` | `--custom_phiX_fasta` (index built in every run) or `--custom_decontamination_index` |
| **Human host genome T2T-CHM13v2.0 (FASTA)** | 940 MB | Host read removal | `quality_control=true` | `--custom_host_fasta` (index built in every run) or `--custom_decontamination_index` |
| **Kraken2 Standard-8** | 6.0 GB download, 7.5 GB unpacked | Taxonomic profiling | `taxonomic_profiler='kraken2'` | `--custom_kraken_db` |
| **Kraken2 GTDB r220** | 415 GB download, 497 GB unpacked (the download task may run 48 h; both need room at once); `KRAKEN2` needs about 1.1 × the size of the database's `hash.k2d` + 2 GB of RAM, capped by `--max_memory`: several hundred GB for this one | Taxonomic profiling | `kraken2_db='gtdb_220'` | `--custom_kraken_db` |
| **Sourmash GTDB r220** | 3.0 GB | Taxonomic profiling | `taxonomic_profiler='sourmash'` | `--custom_sourmash_db` |
| **Sylph GTDB r232 (c200 .syl2db) + sylph-tax metadata** | 20 GB + 5.5 MB (`gtdb_r226` 18.4 GB, `gtdb_r220` 14.1 GB) | Taxonomic profiling | `taxonomic_profiler='sylph'` | `--custom_sylph_db` with `--custom_sylph_taxonomy` |
| **mOTUs 4.1 marker gene database** | 5.6 GB download, 9.1 GB unpacked | Taxonomic profiling | `taxonomic_profiler` lists `motus` | `--custom_motus_db` (the directory that holds `db_mOTU/`) |
| **Metabuli refseq_standard** | 80 GB download, 110 GB unpacked (`metabuli_db='gtdb232'`: 634 GB download, 744 GB unpacked) | Contig taxonomy; its own NCBI taxdump (2026-04-03) feeds BlobTools | `contig_tax_and_arg=true` | `--custom_metabuli_db` |
| **geNomad 1.9** | 0.84 GB download, 2.2 GB unpacked | Plasmid / virus / provirus classification of contigs | `genomad_prediction=true` | `--custom_genomad_db` |
| **CheckV 1.5** | 1.68 GB download, 6.4 GB unpacked with its DIAMOND index | Quality of geNomad's virus contigs and proviruses | `checkv_prediction=true` | `--custom_checkv_db` |
| **DeepARG** | 4.8 GB | Contig and bin ARG prediction | `contig_tax_and_arg=true` or `arg_bin_clustering=true` | `--custom_deeparg_db` |
| **CARD (RGI)** | ~500 MB (CARD alone) to ~20 GB (with WildCARD, its raw files kept) | AMR gene prediction with pathogen-of-origin | `rgi_prediction=true`, or `rgi_contig_prediction=true` (CARD alone when `rgi_prediction` is off) | `--custom_rgi_card_db` (+ `--custom_rgi_wildcard`) |
| **CARD 4.0.1 (K-MARVEL)** | 4.6 MB download, 4.1 MB stored | Read-level ARG assembly with K-MARVEL; CARD gene families and tiers of the summary | `kmarvel_prediction=true`; with `results_summary=true` also `args_oap_prediction`, `contig_tax_and_arg` or `arg_bin_clustering` | `--custom_kmarvel_db` |
| **AMRFinderPlus 2026-10-29.1** | 127 MB download, 245 MB indexed (`amrfinderplus_db='2025-12-03.1'`: the previous version) | ARGs, metal and biocide resistance genes on the contigs | `amrfinderplus_prediction=true` or `metal_biocide_contigs=true` | `--custom_amrfinderplus_db` (an indexed database directory) |
| **PanRes 3.0.0** | 19 MB | Metal and biocide resistance genes on the contigs and in the reads | `metal_biocide_contigs=true` or `metal_biocide_reads=true` | `--custom_panres_db` (the directory of the PanRes files) |
| **CheckM2** | 2.9 GB | Bin quality assessment | `include_binning=true` | `--custom_checkm2_db` |
| **GTDB-TK r232** | ~61 GB download, ~94 GB unpacked (both need room at once) | Bin taxonomic classification (GTDB-Tk 2.8.0; only R232 data works) | `include_binning=true` | `--custom_gtdbtk_db` |
| **GUNC proGenomes 2.1** | 7.2 GB download, 13.5 GB unpacked | MAG chimerism check | `gunc_prediction=true` (`gunc_db='gtdb_214'`: the GTDB r214 reference, 37.9 GB download) | `--custom_gunc_db` |
| **eggNOG 7 (emapper-3.0)** | 46 GB | Contig functional annotation | `contig_level_functional=true` | `--custom_eggnog_db` |
| **dbCAN (db_v5-2-9_5-5-2026)** | 7.4 GB | CAZy annotation of predicted proteins | `contig_level_functional=true` (unless `functional_cazy=false`) | `--custom_dbcan_db` |
| **NCBI COG 2024 definitions (cog-24.def.tab)** | 410 KB | Maps eggNOG's and WoLr2's COG ids to COG functional categories | `contig_level_functional=true` or `read_level_functional=woltka` | `--custom_cog_db` |
| **Bakta DB v6.0 full** | 31.9 GB download | MAG (bin) annotation | `mag_level_functional=true` | `--custom_bakta_db` (refresh its AMRFinderPlus database first, below) |
| **Bakta DB v6.0 light** | 1.3 GB download | MAG (bin) annotation, reduced annotation sources | `mag_level_functional=true` with `bakta_db='v6.0-light'` (explicit choice, recorded in provenance) | `--custom_bakta_db` (same) |
| **Web of Life WoLr2** | ~94 GB (Bowtie2 index 93.6 GB + coordinates/maps ~0.6 GB) | Read-level functional profiling (Woltka); alignment needs ≥ 68 GB RAM | `read_level_functional='woltka'` | `--custom_woltka_db` |
| **SUPER-FOCUS DB_90** | ~0.74 GB download (~1.9 GB unpacked) for DIAMOND, or ~0.9 GB (~2.5 GB unpacked) for MMseqs2; only the selected aligner's archive | Read-level SEED subsystem profiling (SUPER-FOCUS) | `read_level_functional='superfocus'` | `--custom_superfocus_db` |
| **HUMAnN 4 databases + MetaPhlAn vOct22** | ~71 GB download with the full ChocoPhlAn (44.8 GB), ~33 GB with the EC-filtered one (6.9 GB); plus UniRef90 EC-filtered 0.94 GB, utility mapping 2.8 GB and MetaPhlAn `mpa_vOct22_CHOCOPhlAnSGB_202403` with its Bowtie2 index ~22.5 GB | Read-level profiling with HUMAnN 4.0.0a2 | `read_level_functional='humann'` (`humann_db='v4_alpha-full'` or `'v4_alpha-ec_filtered'`) | `--custom_humann_db` |

### Database Sources

- **phiX_index**: [`phage phiX174 genome`](https://www.ncbi.nlm.nih.gov/nuccore/NC_001422.1?report=genbank)
- **host_db**: [`T2T-CHM13v2.0 genome (chm13v2.0.fa.gz)`](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz)
- **kraken2_db**: [`kraken2 index`](https://benlangmead.github.io/aws-indexes/k2)
- **sourmash_db**: [`sourmash kmers`](https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs220/)
- **sylph_db**: [`sylph pre-built databases`](https://sylph-docs.github.io/pre%E2%80%90built-databases/) + [`sylph-tax metadata`](https://github.com/bluenote-1577/sylph-tax)
- **motus_db**: [`mOTUs marker gene database 4.1`](https://zenodo.org/records/20322482) (CC BY 4.0; GTDB R226 taxonomy)
- **metabuli_db**: [`Metabuli databases`](https://jaebeom-kim.github.io/metabuli-doc/databases/new-database/) (`refseq_standard`: the Kraken2 PlusPF genome set)
- **genomad_db**: [`geNomad database 1.9`](https://zenodo.org/records/14886553) (pinned; `genomad download-database` would take the latest)
- **deeparg_db**: [`deeparg`](https://github.com/gaarangoa/deeparg)
- **card_db**: [`CARD`](https://card.mcmaster.ca/) - Comprehensive Antibiotic Resistance Database
- **kmarvel_db**: [`CARD 4.0.1 data`](https://card.mcmaster.ca/download/0/broadstreet-v4.0.1.tar.bz2) - protein homolog, overexpression and variant models, `aro_index.tsv` and `snps.txt` (CARD is free for academic use; commercial use needs a CARD licence)
- **amrfinderplus_db**: [`AMRFinderPlus database 2026-10-29.1`](https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1/) (NCBI, format 4.2; pinned, `amrfinder_update` would take the latest)
- **panres_db**: [`PanRes 3.0.0`](https://zenodo.org/records/24012302) (CC BY-NC 4.0; its metal and biocide resistance proteins, for `--metal_biocide_contigs` and `--metal_biocide_reads`)
- **checkm2_db**: [`Checkm2_docs`](https://github.com/chklovski/CheckM2)
- **gunc_db**: [`GUNC proGenomes 2.1 database`](https://zenodo.org/records/19631736)
- **checkv_db**: [`CheckV database 1.5`](https://portal.nersc.gov/CheckV/)
- **gtdbtk_db**: [`gtdbtk_db`](https://ecogenomics.github.io/GTDBTk/installing/index.html)
- **eggnog_db**: [`emapper-3.0 data`](https://data.cgmlab.org/eggnog-mapper/emapper-3.0/data/)
- **dbcan_db**: [`dbCAN S3 release db_v5-2-9_5-5-2026`](https://dbcan.s3.us-west-2.amazonaws.com/db_v5-2-9_5-5-2026/)
- **woltka_db**: [`Web of Life release 2 (WoLr2)`](https://ftp.microbio.me/pub/wol2/)
- **superfocus_db**: [`SUPER-FOCUS DB_90 (figshare, CC0): DIAMOND`](https://doi.org/10.25451/flinders.25009748.v2) / [`MMseqs2`](https://doi.org/10.25451/flinders.25009751.v2)
- **humann_db**: [`HUMAnN v4_alpha databases`](https://github.com/biobakery/humann) (ChocoPhlAn, UniRef90 EC-filtered, utility mapping) + [`MetaPhlAn mpa_vOct22_CHOCOPhlAnSGB_202403`](https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/)
- **cog_db**: [`NCBI COG 2024 definitions (cog-24.def.tab)`](https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/)

### Manual Database Download

Letting the pipeline download its databases is the normal route: a shared `--databases_dir`
is enough for several runs or users. The commands below are for the databases that are simple
to fetch by hand. For the others (Metabuli, geNomad, CheckV, DeepARG, CARD, K-MARVEL, GUNC,
eggNOG, dbCAN), run the pipeline once with the option that needs them. The layout a copy of
your own must have is in [Custom Database Paths](parameters.md#custom-database-paths); for
CARD see also [RGI_WILDCARD_USAGE.md](RGI_WILDCARD_USAGE.md).

```bash
# Create database directory
mkdir -p /shared/databases/bugbuster/kraken2_standard8

# Download Kraken2 Standard-8
wget -O - https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20250402.tar.gz | \
    tar -xzf - -C /shared/databases/bugbuster/kraken2_standard8

# Download Sourmash GTDB
wget -P /shared/databases/bugbuster/sourmash/ \
    https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs220/gtdb-reps-rs220-k31.zip
wget -P /shared/databases/bugbuster/sourmash/ \
    https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs220/gtdb-rs220.lineages.reps.csv

# Download Sylph GTDB r232 (20 GB) + its sylph-tax taxonomy metadata (5.5 MB)
# -> --custom_sylph_db .../gtdb-r232-c200-dbv2.syl2db
#    --custom_sylph_taxonomy .../gtdb_r232_metadata.tsv.gz
wget -P /shared/databases/bugbuster/sylph/ \
    https://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c200-dbv2.syl2db
wget -P /shared/databases/bugbuster/sylph/ \
    https://zenodo.org/records/19646381/files/gtdb_r232_metadata.tsv.gz

# Download the mOTUs 4.1 marker gene database (5.6 GB, 9.1 GB unpacked)
# -> --custom_motus_db /shared/databases/bugbuster/motus/4.1   (the directory that holds db_mOTU/)
mkdir -p /shared/databases/bugbuster/motus/4.1
wget -O /shared/databases/bugbuster/motus/db_mOTU.tar.gz \
    https://zenodo.org/records/20322482/files/db_mOTU.tar.gz
tar -xzf /shared/databases/bugbuster/motus/db_mOTU.tar.gz -C /shared/databases/bugbuster/motus/4.1
# motus profile refuses a database without this empty marker file
touch /shared/databases/bugbuster/motus/4.1/db_mOTU/db_mOTU.downloaded

# PanRes 3.0.0 (19 MB) -> --custom_panres_db /shared/databases/bugbuster/panres/3.0.0
mkdir -p /shared/databases/bugbuster/panres/3.0.0
for f in panres_proteins.faa PanGenes.tsv PanProteins.tsv version.txt; do
    wget -O /shared/databases/bugbuster/panres/3.0.0/$f \
        https://zenodo.org/api/records/24012302/files/$f/content
done

# AMRFinderPlus: amrfinder_update takes NCBI's latest database, not the version the
# pipeline pins; it is written, indexed, into a folder named after its version
# -> --custom_amrfinderplus_db /shared/databases/bugbuster/amrfinderplus/<version>
# (for the pinned version, let one pipeline run store it in the shared --databases_dir)
mkdir -p /shared/databases/bugbuster/amrfinderplus
docker run --rm -u $(id -u):$(id -g) \
    -v /shared/databases/bugbuster/amrfinderplus:/amrdb \
    community.wave.seqera.io/library/ncbi-amrfinderplus:4.2.7--01f7d2a8fad0d3aa \
    amrfinder_update --database /amrdb

# Download CheckM2
wget -O /shared/databases/bugbuster/checkm2_db.tar.gz \
    "https://zenodo.org/records/14897628/files/checkm2_database.tar.gz?download=1"
# The tarball holds CheckM2_database/uniref100.KO.1.dmnd; move the .dmnd up so
# it is .../checkm2/uniref100.KO.1.dmnd (--custom_checkm2_db)
mkdir -p /shared/databases/bugbuster/checkm2
tar -xzf /shared/databases/bugbuster/checkm2_db.tar.gz -C /shared/databases/bugbuster/checkm2
find /shared/databases/bugbuster/checkm2 -mindepth 2 -name '*.dmnd' -exec mv {} /shared/databases/bugbuster/checkm2/ \;

# Download GTDB-TK (large download)
wget -O /shared/databases/bugbuster/gtdbtk_r232.tar.gz \
    https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz
tar -xzf /shared/databases/bugbuster/gtdbtk_r232.tar.gz -C /shared/databases/bugbuster/

# Bakta database v6.0: simplest is to let the pipeline download it into the
# shared --databases_dir (one run with --mag_level_functional true), which also
# refreshes its AMRFinderPlus database. By hand (full, 31.9 GB; db-light.tar.xz
# for the 1.3 GB light DB, which changes annotation results and unpacks to
# db-light/ instead of db/: use that folder name below), the refresh is
# required: the tarball's AMRFinderPlus database is too old for the AMRFinderPlus
# in the pipeline's Bakta 1.12.2 image, and without the refresh every
# NFCORE_BAKTA_BAKTA task fails at its AMR step (~300 MB from NCBI)
wget -P /shared/databases/bugbuster/bakta/ \
    https://zenodo.org/record/14916843/files/db.tar.xz
tar -xJf /shared/databases/bugbuster/bakta/db.tar.xz -C /shared/databases/bugbuster/bakta/
docker run --rm -u $(id -u):$(id -g) \
    -v /shared/databases/bugbuster/bakta/db/amrfinderplus-db:/amrdb \
    quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0 \
    amrfinder_update --force_update --database /amrdb
# (singularity/apptainer: singularity exec -B .../amrfinderplus-db:/amrdb
#  docker://quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0 amrfinder_update ...)

# Download the Web of Life (WoLr2) subset the Woltka read-level backend uses
# (~94 GB), keeping the FTP layout so the directory works as --custom_woltka_db.
# The .md5 files are checksums of the UNCOMPRESSED content.
BASE=https://ftp.microbio.me/pub/wol2
DEST=/shared/databases/bugbuster/wol2
get() { mkdir -p "$DEST/$(dirname "$1")"; wget -c --tries=10 -nv -O "$DEST/$1" "$BASE/$1"; }
for f in WoLr2.1.bt2l WoLr2.2.bt2l WoLr2.3.bt2l WoLr2.4.bt2l WoLr2.rev.1.bt2l WoLr2.rev.2.bt2l; do
    get databases/bowtie2/$f; done
for f in coords.txt length.map; do get proteins/$f.xz; get proteins/$f.md5; done
for f in orf-to-ko.map.xz orf-to-ko.map.md5 ko-to-ec.map ko-to-cog.map ko_name.txt; do get function/kegg/$f; done
for f in orf-to-protein.map.xz orf-to-protein.map.md5 protein-to-enzrxn.map enzrxn-to-reaction.map \
         reaction-to-pathway.map pathway_name.txt; do get function/metacyc/$f; done
for f in orf-to-pfam.map.xz orf-to-pfam.map.md5 pfam_name.txt; do get function/pfam/$f; done
for x in proteins/coords.txt proteins/length.map function/kegg/orf-to-ko.map \
         function/metacyc/orf-to-protein.map function/pfam/orf-to-pfam.map; do
    [ "$(xz -dc $DEST/$x.xz | md5sum | cut -d' ' -f1)" = "$(cut -d' ' -f1 $DEST/$x.md5)" ] \
        && echo "OK  $x" || echo "BAD $x"; done

# SUPER-FOCUS DB_90 for the SUPER-FOCUS read-level backend (figshare, CC0).
# The database ROOT is the directory CONTAINING db/; pass it as
# --custom_superfocus_db. DIAMOND archive shown (~0.74 GB); for
# --superfocus_aligner mmseqs2 use file 44075237 into db/static/mmseqs2 instead.
mkdir -p /shared/databases/bugbuster/superfocus/db/static/diamond
wget -O db90.zip https://ndownloader.figshare.com/files/44075225
unzip -j db90.zip -d /shared/databases/bugbuster/superfocus/db/static/diamond
wget -O /shared/databases/bugbuster/superfocus/db/database_PKs.txt \
    https://raw.githubusercontent.com/metageni/SUPER-FOCUS/739404db8816de967cd4ac3e0d9effcdab7f1489/superfocus_app/db/database_PKs.txt

# HUMAnN 4.0.0a2 database ROOT for the HUMAnN read-level backend (~71 GB with
# the full ChocoPhlAn; for the EC-filtered one use chocophlan_EC_FILTERED.v4_alpha.tar.gz).
# Pass the root as --custom_humann_db. The MetaPhlAn database MUST be
# mpa_vOct22_CHOCOPhlAnSGB_202403 (HUMAnN 4.0.0a2 refuses any other).
H=https://huttenhower.sph.harvard.edu/humann_data
M=https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases
R=/shared/databases/bugbuster/humann
mkdir -p $R/chocophlan $R/uniref $R/utility_mapping $R/metaphlan
wget -O - $H/chocophlan/chocophlan.v4_alpha.tar.gz | tar -xz -C $R/chocophlan
wget -O - $H/uniprot/uniref_ec_filtered/uniref90_annotated_v4_alpha_ec_filtered.tar.gz | tar -xz -C $R/uniref
wget -O - $H/full_mapping_v4_alpha.tar.gz | tar -xz -C $R/utility_mapping
for t in mpa_vOct22_CHOCOPhlAnSGB_202403 bowtie2_indexes/mpa_vOct22_CHOCOPhlAnSGB_202403_bt2; do
    wget -O $(basename $t).tar $M/$t.tar && wget -O - $M/$t.md5 | md5sum -c - \
        && tar -xf $(basename $t).tar -C $R/metaphlan; done
# the .pkl and all six .bt2l files must sit directly in $R/metaphlan
find $R/metaphlan -mindepth 2 -type f -exec mv -t $R/metaphlan {} +

# NCBI COG 2024 definitions table (~410 KB; maps eggNOG's COG ids to COG
# functional categories in the contig branch)
wget -P /shared/databases/bugbuster/cog/ \
    https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/cog-24.def.tab
```

The human host genome needs no download step: with the default `--host_db human`
the pipeline downloads it (940 MB) and builds the combined phiX + host index once
per `--databases_dir`, stored in
`<databases_dir>/bwamem3_index/phiX174_human/contaminants_index/`
(`bowtie_index/phiX174_human/` under `--read_aligner bowtie2`). Later runs with the
same `--databases_dir` find it there and skip both. Do not pass the default genome
with `--custom_host_fasta`: an index built from a custom FASTA is rebuilt in every
run (~75 GB RAM for a human host). To use the stored index from another
`--databases_dir`, pass it with
`--custom_decontamination_index <databases_dir>/bwamem3_index/phiX174_human/contaminants_index`.

### Using Custom Databases

Specify custom database paths to skip automatic downloads. Each path below is a
database prepared as above (the Bakta one with its AMRFinderPlus refresh); the
decontamination index is the one an earlier run with
`--databases_dir /shared/databases/bugbuster` stored. Passing that
`--databases_dir` instead finds every stored database without any `--custom_*`
option:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --custom_sylph_db /shared/databases/bugbuster/sylph/gtdb-r232-c200-dbv2.syl2db \
    --custom_sylph_taxonomy /shared/databases/bugbuster/sylph/gtdb_r232_metadata.tsv.gz \
    --custom_decontamination_index /shared/databases/bugbuster/bwamem3_index/phiX174_human/contaminants_index \
    --custom_checkm2_db /shared/databases/bugbuster/checkm2/uniref100.KO.1.dmnd \
    --custom_gtdbtk_db /shared/databases/bugbuster/release232 \
    --custom_bakta_db /shared/databases/bugbuster/bakta/db \
    --custom_woltka_db /shared/databases/bugbuster/wol2 \
    --custom_superfocus_db /shared/databases/bugbuster/superfocus \
    --custom_humann_db /shared/databases/bugbuster/humann \
    --custom_cog_db /shared/databases/bugbuster/cog/cog-24.def.tab \
    --custom_amrfinderplus_db /shared/databases/bugbuster/amrfinderplus/<version> \
    --custom_panres_db /shared/databases/bugbuster/panres/3.0.0 \
    -profile docker
```

`<version>` is the folder `amrfinder_update` wrote. A `--custom_*` path only says where a
database is; it does not turn its stage on. Add the option of each stage you want (for
example `--include_binning`, or `--metal_biocide_reads` for PanRes) and leave out the paths
you do not need. `--read_level_functional` takes one backend per run.

### Using Custom Host Genomes

To filter reads from non-human hosts, point the pipeline at the host genome
FASTA (plain or gzipped) — it builds the combined phiX + host index for
`--read_aligner` automatically:

```bash
# Download your host genome
wget -O host_genome.fasta.gz <URL_TO_HOST_GENOME>

# Use in pipeline
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --custom_host_fasta ./host_genome.fasta.gz \
    -profile docker
```

If you already have a pre-built combined (phiX + host) index, pass its
directory with `--custom_decontamination_index` instead: a bwa-mem3 or bwa-mem2
index (`*.bwt.2bit.64`) under the default aligner, or a Bowtie2 index (`*.bt2`)
under `--read_aligner bowtie2`.

### Database Keys and Custom Paths

Each database has a key parameter that selects its release (`--kraken2_db`,
`--sylph_db`, `--gunc_db`, ...; the keys and their sizes are in the table above) and a
`--custom_*` parameter for a copy you already have, with the layout each one expects:
[Database Selection Parameters](parameters.md#database-selection-parameters) and
[Custom Database Paths](parameters.md#custom-database-paths). `--databases_dir` (default
`<output>/../databases`) is where they are stored:
[`--databases_dir`](parameters.md#--databases_dir).

### Database Storage Directory

By default, databases are stored separately from results at `<output_dir>/../databases/`, one folder per database and registry key (the default keys are shown):

```
databases/                            # Database storage (configurable via --databases_dir)
├── bwamem3_index/phiX174_human/      # Combined bwa-mem3 decontamination index (host + phiX; _dense with --bwamem3_dense_sa)
├── bowtie_index/phiX174_human/       # Combined Bowtie2 index instead, under --read_aligner bowtie2
├── kraken/standard-8/                # Kraken2 database (--kraken2_db), k2_ref_db/
├── sourmash/gtdb_220_k31/            # sourmash taxonomy (taxonomy.sqldb)
├── sylph/gtdb_r232/                  # Sylph database (sylph_db/*.syl2db) + sylph-tax metadata (sylph_db/*.tsv.gz)
├── motus/v4.1/                       # mOTUs marker gene database (motus_db/db_mOTU/, ~9.1 GB)
├── metabuli/refseq_standard/         # Metabuli database for contig taxonomy (metabuli_db/, ~110 GB, with its taxdump)
├── genomad/v1.9/                     # geNomad database 1.9 (genomad_db/, ~2.2 GB)
├── checkv/v1.5/                      # CheckV database 1.5 (checkv_db/, ~6.4 GB with its DIAMOND index)
├── deeparg/1.0.4/                    # DeepARG database (deeparg_db/; unversioned upstream, keyed by the deeparg version)
├── rgi/latest_wildcard_k61/          # CARD database for RGI (card_db/; --rgi_card_version, _wildcard_k<--rgi_kmer_size> with WildCARD;
│                                     #   rgi/latest/ for --rgi_contig_prediction without --rgi_prediction: CARD alone)
├── kmarvel/card_v4.0.1_blastdb/      # CARD 4.0.1 protein models for K-MARVEL and their BLAST index (kmarvel_db/, ~7 MB)
├── amrfinderplus/2026-10-29.1/       # AMRFinderPlus database, indexed (amrfinderplus_db/, 245 MB)
├── panres/v3.0.0/                    # PanRes 3.0.0 files (panres_db/, 19 MB)
├── checkm2/v3/                       # CheckM2 database (*.dmnd)
├── gunc/progenomes_2.1/              # GUNC reference (gunc_db_progenomes2.1.dmnd, 13.5 GB)
├── gtdbtk/release_232/               # GTDB-TK database (gtdbtk_db/)
├── eggnog/emapper-3.0/               # eggNOG 7 data for eggNOG-mapper v3 (eggnog_db/, ~46 GB)
├── dbcan/db_v5-2-9_5-5-2026/         # dbCAN database for run_dbcan v5 (dbcan_db/, ~7.4 GB)
├── cog/cog-24/                       # NCBI COG definitions table (cog-24.def.tab, ~410 KB)
├── bakta/v6.0-full/                  # Bakta database v6.0 (bakta_db/; full 31.9 GB / light 1.3 GB download)
├── woltka/wolr2/                     # Web of Life WoLr2 subset for Woltka (woltka_db/, ~94 GB)
├── superfocus/db90/diamond/          # SUPER-FOCUS DB_90 root for the selected aligner (superfocus_db/, ~1.9-2.5 GB unpacked)
├── humann/v4_alpha-full/             # HUMAnN 4 database root + MetaPhlAn vOct22 (humann_db/, ~71 GB / ~33 GB EC-filtered)
└── stub/                             # Placeholder databases of -stub runs (same layout)
```

Copies of builds from your own files (not reused automatically, pass them with `--custom_*`): `bwamem3_index/contaminants_index` or `bowtie_index/contaminants_index` (from `--custom_host_fasta` / `--custom_phiX_fasta`), `rgi/card_db_with_wildcard` (from `--custom_rgi_wildcard`) and `sourmash/taxonomy.sqldb` (from a `--custom_sourmash_db` lineages file); a `-stub` run puts its placeholders for these under `stub/` too.

---

## 9. Merging Batches

Large studies are often run in batches (one results directory each). `bin/results_summary.py` reads the
published results only, so it merges finished batches without rerunning any tool. Sample names must be unique
across batches; taxa are matched by genome/taxon ID. All batches must use the same primary taxonomic profiler (the
first in `--taxonomic_profiler`) and the same database for it, or the script stops. A further profiler run against
different databases is left out of the merged summary, with a warning and an Attention item.

The script needs Python 3 with pandas, numpy, matplotlib 3.7 or newer (its figure legends use a placement
older versions lack), Jinja2 and PyYAML; openpyxl or xlsxwriter adds the Excel workbook, Typst the PDF, Altair with
vl-convert-python the interactive figures and font-inter the figures' font (each is skipped with a warning when
missing). The pipeline runs it with Python 3.13, pandas 3.1.0, numpy 2.5.4, matplotlib 3.11.2, openpyxl 3.1.5,
Typst 0.15.1, Jinja2 3.1.6, Altair 6.3.0, vl-convert-python 1.9.0.post1, Inter 4.1 and PyYAML 6.0.3
(`modules/local/results_summary/main.nf`; every report process uses this image), and it also runs with pandas 2. Run it from a BugBuster checkout: it imports the `summary_*.py`
modules next to it in `bin/` and reads its default tier rules, watchlist and report templates from `assets/`.
Either way works:

**With the pipeline's container image**, which has everything installed:

```bash
IMG=community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:6bff5ca407ba1454
docker run --rm -u $(id -u):$(id -g) -v $PWD:$PWD -v /path/to/BugBuster:/bb:ro -v /dbs:/dbs:ro -w $PWD $IMG \
    python /bb/bin/results_summary.py \
        --results batch1/results batch2/results batch3/results \
        --outdir project_summary \
        --metadata samples.tsv --group-by subject --order-by visit \
        --kmarvel-db /dbs/kmarvel/card_v4.0.1 \
        --card-prevalence /dbs/rgi/wildcard/card_prevalence.txt
```

Under Singularity/Apptainer, use `singularity exec -B /path/to/BugBuster:/bb oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib-base_pruned:2ce015cec686e756 python /bb/bin/results_summary.py ...`.

**With a local Python** that has the packages above (for example
`conda install -c conda-forge pandas numpy "matplotlib-base>=3.7" openpyxl jinja2 pyyaml typst altair
vl-convert-python font-inter`):

```bash
python /path/to/BugBuster/bin/results_summary.py \
    --results batch1/results batch2/results batch3/results \
    --outdir project_summary \
    --metadata samples.tsv --group-by subject --order-by visit \
    --kmarvel-db /dbs/kmarvel/card_v4.0.1 \
    --card-prevalence /dbs/rgi/wildcard/card_prevalence.txt
```

`--metadata`, `--group-by` and `--order-by` are optional. The `batch` column is each directory's name, or its
parent's when it is called `results` (`batch1` above); `--batch-labels` sets the labels instead, one per
`--results` directory in the same order. Without `--kmarvel-db`, mutation-dependent ARG hits
are reported as `not_checked`, and argNorm's ARGs-OAP and DeepARG tables (`args_oap/argnorm/`,
`deeparg/<assembly>/*.deeparg.argnorm.tsv`, read when present) get no CARD gene family or tier, so ARGs-OAP is left
out of the method comparison. RGI results (`05_arg_prediction/read_level/rgi/` and `rgi_kmer/`) are read when
present; `--rgi-min-coverage` sets their cutoff (default 80). ARGs-OAP (`05_arg_prediction/read_level/args_oap_summary/`),
the read functional profile (`07_functional_annotation/summary/read_*.tsv`) and MicrobeCensus
(`07_functional_annotation/microbecensus/`) are read when present; batches without them get `NA_not_run`. The
README and `LLM_GUIDE.md` say which stages ran in each batch. `results_summary.py --help` lists every option.

---

## 10. Usage Examples

### Example 1: Quick Taxonomy Profiling

Minimal analysis with QC and taxonomy only:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --assembly_mode none \
    -profile docker
```

### Example 2: Standard Metagenomic Analysis

QC, taxonomy, and per-sample assembly: the default run (section 5), with its two
defaults spelled out:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    -profile docker
```

### Example 3: Full Pipeline with Binning (Single Binner - Fast)

Complete analysis using the default single binner (no refinement):

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    --include_binning true \
    --binners semibin \
    --semibin_env_model human_gut \
    -profile singularity
```

### Example 3b: Full Pipeline with Binning + Binette Refinement

Run multiple binners and combine results with Binette for higher quality MAGs:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    --include_binning true \
    --binners semibin,metabat2 \
    --semibin_env_model human_gut \
    --bin_min_completeness 50 \
    --bin_max_contamination 10 \
    -profile singularity
```

**YAML equivalent (`params.yaml`):**
```yaml
input: "samplesheet.csv"
output: "./results"
quality_control: true
assembly_mode: "assembly"
include_binning: true
binners: "semibin,metabat2"
semibin_env_model: "human_gut"
bin_min_completeness: 50
bin_max_contamination: 10
```
```bash
nextflow run main.nf -params-file params.yaml -profile singularity
```

With every sample's coverage for MetaBAT2 (samples cross-mapped
within each `site` of the metadata table), GUNC, and run-level MAG clusters
with their abundance in every sample (see 5.7):

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --assembly_mode assembly \
    --include_binning true \
    --binners semibin,metabat2 \
    --semibin_env_model human_gut \
    --multisample_binning true \
    --sample_metadata samples.tsv \
    --multisample_group_by site \
    --gunc_prediction true \
    --dereplicate_mags true \
    -profile singularity
```

### Example 4: ARG-Focused Analysis

ARGs in the reads (ARGs-OAP, RGI), on the contigs (DeepARG, AMRFinderPlus, RGI) and in the
MAGs. `--kmarvel_prediction true` adds a third read-level method:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    --args_oap_prediction true \
    --rgi_prediction true \
    --contig_tax_and_arg true \
    --amrfinderplus_prediction true \
    --rgi_contig_prediction true \
    --include_binning true \
    --arg_bin_clustering true \
    -profile docker
```

The contig ARGs with their mobile context (plasmids and viruses, integrons, IS elements)
and the metal and biocide resistance genes of the reads and contigs, with two taxonomic
profilers (the first listed is the primary one):

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --taxonomic_profiler sylph,kraken2 \
    --assembly_mode assembly \
    --contig_tax_and_arg true \
    --amrfinderplus_prediction true \
    --rgi_contig_prediction true \
    --genomad_prediction true \
    --integronfinder_prediction true \
    --isescan_prediction true \
    --metal_biocide_contigs true \
    --metal_biocide_reads true \
    -profile docker
```

### Example 5: Co-Assembly for Related Samples

Pool samples for improved assembly:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --assembly_mode coassembly \
    --include_binning true \
    -profile singularity
```

One co-assembly per site instead of one for every sample (the `site` column of
the metadata table; see [Co-assembly per group](#56-assembly)):

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --assembly_mode coassembly \
    --sample_metadata samples.tsv \
    --coassembly_group_by site \
    --include_binning true \
    -profile singularity
```

### Example 6: HPC Cluster Execution (SLURM)

```bash
nextflow run main.nf \
    --input /scratch/user/samplesheet.csv \
    --output /scratch/user/results \
    --quality_control true \
    --assembly_mode assembly \
    --include_binning true \
    --max_cpus 32 \
    --max_memory 256.GB \
    --max_time 168.h \
    --slurm_queue general \
    --slurm_account my_allocation \
    -profile slurm,singularity
```

Start it from a job script; the [deployment guide](deployment.md#hpc-clusters-slurm) has one, and
explains the partitions, the image cache and clusters without internet access.

### Example 7: AWS Batch Execution

```bash
export AWS_ACCESS_KEY_ID="your_key"
export AWS_SECRET_ACCESS_KEY="your_secret"

nextflow run main.nf \
    --input s3://bucket/samplesheet.csv \
    --output s3://bucket/results \
    --quality_control true \
    --assembly_mode assembly \
    -profile aws,docker \
    --aws_workdir s3://bucket/work
```

### Example 8: Using Pre-downloaded Databases

Each `--custom_*` path is used in place: the decontamination index is the one an
earlier run stored in its `--databases_dir` (`bwamem3_index/phiX174_human/contaminants_index`,
copied here to `/shared/db/`), the Kraken2 directory an extracted Kraken2 index, the
CheckM2 file and the GTDB-Tk directory downloads prepared as in section 8 (*Manual
Database Download*). Kraken2 is the profiler here because the example passes its
database; any profiler takes its database this way.

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    --taxonomic_profiler kraken2 \
    --include_binning true \
    --custom_decontamination_index /shared/db/bwamem3_index/phiX174_human/contaminants_index \
    --custom_kraken_db /shared/db/kraken2_standard8 \
    --custom_checkm2_db /shared/db/checkm2/uniref100.KO.1.dmnd \
    --custom_gtdbtk_db /shared/db/release232 \
    -profile singularity
```

### Example 9: Non-Human Host Analysis

For mouse gut microbiome:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --custom_host_fasta /path/to/mouse_genome.fa \
    --semibin_env_model mouse_gut \
    --include_binning true \
    -profile docker
```

### Example 10: Environmental Samples (Ocean)

```bash
nextflow run main.nf \
    --input ocean_samples.csv \
    --output ./results \
    --quality_control true \
    --assembly_mode assembly \
    --include_binning true \
    --semibin_env_model ocean \
    -profile singularity
```

### Example 11: Custom Taxonomy Visualization

Enhanced taxonomy profiling with custom visualization:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --taxonomy_plot_levels "Phylum,Class,Order,Family,Genus" \
    --taxonomy_top_n_taxa 20 \
    --create_phyloseq_rds true \
    --assembly_mode none \
    -profile docker
```

### Example 12: Shared Database Storage

Every run that names the same `--databases_dir` shares its databases: the first run
downloads and builds what it needs into `<databases_dir>/<database>/<key>/`, and later
runs (other users, other output directories) find them there and skip the download,
with no `--custom_*` option. Let the first run finish storing its databases before
starting others that share the directory (section 8).

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    --databases_dir /shared/databases/bugbuster \
    --include_binning true \
    -profile singularity
```

---

## 11. Advanced Configuration

### 11.1 Custom Configuration File

Two files describe your environment, each for its own kind of setting:

- **Pipeline parameters** (everything written `--name` on the command line) go on the
  command line or in a `-params-file`.
- **Process and engine settings** (resources of one process, extra tool flags, cache
  directories, the executor) go in a config file passed with `-c`.

```yaml
# my_params.yaml
max_cpus: 32
max_memory: "256.GB"
max_time: "120.h"

# Pre-downloaded databases
custom_sylph_db: "/shared/db/sylph/gtdb-r232-c200-dbv2.syl2db"
custom_sylph_taxonomy: "/shared/db/sylph/gtdb_r232_metadata.tsv.gz"
custom_kraken_db: "/shared/db/kraken2_standard8"   # used when kraken2 is in taxonomic_profiler
custom_checkm2_db: "/shared/db/checkm2/uniref100.KO.1.dmnd"
custom_gtdbtk_db: "/shared/db/release232"
custom_decontamination_index: "/shared/db/bwamem3_index/phiX174_human/contaminants_index"
```

```groovy
// my_config.config
process {
    withName: 'MEGAHIT' {
        time = '96.h'
    }
}

singularity {
    cacheDir = '/shared/singularity_cache'
}
```

Run with both:
```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -params-file my_params.yaml \
    -c my_config.config \
    -profile singularity
```

> **A `params {}` block in a `-c` file** is read after the pipeline's own configuration. Tool
> options and database paths set there do reach their process, but these do not:
> `max_cpus`/`max_memory` for the local executor's pool (next note), `publish_dir_mode`,
> `output` for the default `databases_dir`, and the options a profile reads (`slurm_*`,
> `aws_*`, `gcp_*`, `azure_*`, `singularity_*`). A `-params-file` has none of these exceptions.

> **Raising the resource limits.** `--max_cpus`, `--max_memory` and `--max_time` cap every
> task, and with the local executor `max_cpus`/`max_memory` are also the run's machine-wide
> pool. On the command line or in a `-params-file`, they set both. In a `-c` file, the
> `params` values cap each task, but the pool keeps the profile's values unless the file also
> has `executor { $local { cpus = 32; memory = '256.GB' } }`. Without it, a task asking for more than the pool fails with
> `Process requirement exceeds available CPUs` (or `memory`). This matters most on top of
> `-profile test`, whose pool and caps are 2 CPUs / 6 GB / 6 h.

### 11.2 Institutional Profile

On a SLURM cluster, `-profile slurm,singularity` with a params file is usually enough
([deployment guide](deployment.md#hpc-clusters-slurm)). For other shared HPC systems, or settings
the `--slurm_*` parameters do not cover, create a reusable institutional profile:

```groovy
// conf/my_institution.config
params {
    max_cpus   = 48
    max_memory = '512.GB'
}

process {
    executor = 'slurm'
    queue    = 'general'
    
    withLabel:process_high {
        queue = 'highmem'
    }
}

singularity {
    enabled    = true
    autoMounts = true
    cacheDir   = '/shared/containers'
}
```

Add to `nextflow.config`:
```groovy
profiles {
    my_institution {
        includeConfig 'conf/my_institution.config'
    }
}
```

### 11.3 Seqera Platform Integration

Monitor runs with Seqera Platform:

```bash
export TOWER_ACCESS_TOKEN="your_token"

nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker \
    -with-tower
```

---

## 12. Troubleshooting

All troubleshooting is in [`troubleshooting.md`](troubleshooting.md). The usual first
stops:

- a task killed for memory (exit status 137), or a large co-assembly or Kraken2
  database: [Out of memory](troubleshooting.md#out-of-memory-a-task-fails-with-exit-status-137),
  [KRAKEN2 is killed](troubleshooting.md#kraken2-is-killed-exit-137-or-runs-for-hours-with-a-large-kraken2-database);
- raised limits that seem ignored on a local machine:
  [Process requirement exceeds available CPUs](troubleshooting.md#process-requirement-exceeds-available-cpus-or-memory-or-raised-limits-seem-ignored);
- out of disk space, or `-resume` not reusing tasks:
  [Out of disk space](troubleshooting.md#out-of-disk-space) and
  [Resume not working](troubleshooting.md#resume-not-working-or-freeing-space-safely-nextflow-clean);
- images that cannot be pulled: [Container Issues](troubleshooting.md#container-issues);
- database downloads: [Database Issues](troubleshooting.md#database-issues);
- SLURM: [a job fails, or is killed at its time limit](troubleshooting.md#slurm-a-job-fails-or-is-killed-at-its-time-limit);
- logs, a failed task's work directory, `-profile debug`, `-stub` and `-preview`:
  [Debug Mode](troubleshooting.md#debug-mode).

---

## Contact and Support

- **GitHub Issues**: [github.com/gene2dis/BugBuster/issues](https://github.com/gene2dis/BugBuster/issues)
- **Email**: ffuentessantander@gmail.com
- **Documentation**: [github.com/gene2dis/BugBuster](https://github.com/gene2dis/BugBuster)

---

## Citation

If you use BugBuster in your research, please cite the pipeline with its version
(`nextflow run main.nf --version`) and repository, and cite the tools that ran: the
Methods page of the run's report (`00_summary/report/`, and `results_summary.pdf`)
lists every tool and database with its version and reference.
[`CITATIONS.md`](../CITATIONS.md) lists the references of every tool and database the
pipeline can run, by pipeline step.

```
BugBuster: Bacterial Unraveling and metaGenomic Binning with Up-Scale Throughput, Efficient and Reproducible
Microbial Data Science Lab, Facultad de Ingeniería, Universidad del Desarrollo
https://github.com/gene2dis/BugBuster
```

BugBuster is released under the MIT licence ([`LICENSE`](../LICENSE)); the tools and
databases it uses keep their own licences.

---

*BugBuster v2.1.0dev - Built with Nextflow*
