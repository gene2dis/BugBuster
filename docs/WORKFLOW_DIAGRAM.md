# BugBuster Pipeline Workflow Diagram

BugBuster is a Nextflow DSL2 pipeline for microbial metagenomics: read QC and host
decontamination, taxonomic profiling, assembly, binning, read-, contig- and bin-level
antimicrobial resistance gene (ARG) prediction, functional annotation and a run-level
summary report. This page shows how the stages connect and which parameter switches each
one on. The one-figure overview is [`images/bugbuster_overview.svg`](images/bugbuster_overview.svg);
parameters are described in [`parameters.md`](parameters.md) and the outputs in
[`manual.md`, section 7](manual.md#7-outputs-and-how-to-read-them).

**How to read the diagrams.** Every box is a process or subworkflow named as in `main.nf`
(nf-core modules under their import alias, e.g. `NFCORE_SAMTOOLS_INDEX`). An edge label is
the parameter condition under which the next step runs, written as in `main.nf`. Boxes with
a solid green border run with the default parameters; boxes with a dashed border are
optional and need a parameter.

`tests/bin/test_workflow_diagram.sh` (run in CI) fails when a process or subworkflow that
`main.nf` or a subworkflow includes is not named on this page.

---

## Main workflow

```mermaid
flowchart TD
    Input([Samplesheet CSV<br/>sample, r1, r2, s]) --> INPUT_CHECK
    INPUT_CHECK --> QC
    PREPARE_DATABASES[PREPARE_DATABASES<br/>download or format only the<br/>databases the run needs] -.->|every stage's database| QC

    QC["QC<br/>fastp + bwa-mem3 host/phiX removal"] --> Clean{{clean reads}}

    %% Read-level branches
    Clean -->|"taxonomic_profiler != 'none'<br/>(default sylph; one or a list)"| TAXONOMY["TAXONOMY<br/>sylph | kraken2 + Bracken | sourmash | mOTUs"]
    Clean -->|"args_oap_prediction<br/>(or deprecated read_arg_prediction)"| ARGS_OAP["ARGS_OAP → ARGS_OAP_REPORT<br/>SARG, stage one + two"]
    Clean -->|metal_biocide_reads| MetalBiocideReads["READ_METAL_BIOCIDE<br/>ARGs-OAP on PanRes metal / biocide proteins"]
    ARGS_OAP -.->|"cell and 16S estimate<br/>(when it ran)"| MetalBiocideReads
    Clean -->|rgi_prediction| RgiSteps["RGI_BWT → RGI_KMER → RGI_REPORT<br/>CARD + pathogen of origin"]
    Clean -->|kmarvel_prediction| KMARVEL["KMARVEL → KMARVEL_REPORT<br/>CARD ARG assembly from reads"]
    QC -->|"nonpareil (default)"| NONPAREIL["NONPAREIL<br/>sequencing coverage (R1)"]
    Clean -->|"microbecensus (default)<br/>and a contig or read<br/>functional branch"| MICROBECENSUS["MICROBECENSUS<br/>average genome size"]
    Clean -->|"read_level_functional != 'none'"| READ_FUNCTIONAL["READ_FUNCTIONAL<br/>woltka | superfocus | humann"]
    MICROBECENSUS --> READ_FUNCTIONAL

    %% Assembly side
    Clean -->|"assembly_mode != 'none'<br/>(default assembly)"| ASSEMBLY["ASSEMBLY<br/>MEGAHIT + BBMap filter"]
    ASSEMBLY -->|include_binning| BINNING["BINNING<br/>SemiBin2 | MetaBAT2 | COMEBin<br/>→ Binette, CheckM2, GTDB-Tk"]
    ASSEMBLY -->|"multisample_binning<br/>(per-sample assembly)"| MULTISAMPLE_COVERAGE["MULTISAMPLE_COVERAGE<br/>each sample → its group's<br/>concatenated assemblies"]
    MULTISAMPLE_COVERAGE -->|MetaBAT2 depth columns| BINNING
    BINNING -->|gunc_prediction| GUNC_RUN["GUNC_RUN<br/>chimerism of the refined MAGs"]
    BINNING -->|"dereplicate_mags<br/>(≥ 2 binners)"| Derep["GALAH_CLUSTER → COVERM_GENOME<br/>run-level MAG clusters and<br/>their abundance per sample"]
    Clean -->|dereplicate_mags| Derep
    ASSEMBLY -->|"contig_tax_and_arg or<br/>arg_bin_clustering or<br/>contig_level_functional or<br/>amrfinderplus_prediction or<br/>rgi_contig_prediction or<br/>metal_biocide_contigs"| NFCORE_PYRODIGAL["NFCORE_PYRODIGAL<br/>shared gene calling"]
    NFCORE_PYRODIGAL -->|"contig_tax_and_arg or<br/>arg_bin_clustering"| DEEPARG_CONTIGS
    NFCORE_PYRODIGAL -->|"amrfinderplus_prediction or<br/>metal_biocide_contigs"| NFCORE_AMRFINDERPLUS_RUN["NFCORE_AMRFINDERPLUS_RUN<br/>combined mode, --plus"]
    NFCORE_AMRFINDERPLUS_RUN -->|with contig_tax_and_arg| ContigTax
    NFCORE_PYRODIGAL -->|metal_biocide_contigs| MetalBiocide["DIAMOND_PANRES → METAL_BIOCIDE_GENES → METAL_BIOCIDE_CONTIG_REPORT<br/>metal and biocide resistance genes"]
    NFCORE_AMRFINDERPLUS_RUN -->|stress genes| MetalBiocide
    MetalBiocide -->|metal_biocide_mags| MetalBiocideMags["METAL_BIOCIDE_MAG_REPORT<br/>the genes per refined bin"]
    NFCORE_PYRODIGAL -->|rgi_contig_prediction| RGI_MAIN["RGI_MAIN<br/>rgi main on the proteins (CARD)"]
    RGI_MAIN -->|with contig_tax_and_arg| ContigTax
    ASSEMBLY -->|integronfinder_prediction| NFCORE_INTEGRONFINDER["NFCORE_INTEGRONFINDER<br/>integrons"]
    NFCORE_INTEGRONFINDER -->|with contig_tax_and_arg| ContigTax
    DEEPARG_CONTIGS & NFCORE_AMRFINDERPLUS_RUN -->|isescan_prediction| ISEScanSteps["ARG_CONTIG_SUBSET (ISESCAN_CONTIG_SUBSET<br/>with metal_biocide_contigs) → NFCORE_ISESCAN<br/>IS elements on the contigs with an ARG<br/>or metal / biocide gene"]
    MetalBiocide -->|isescan_prediction| ISEScanSteps
    ISEScanSteps -->|with contig_tax_and_arg| ContigTax
    ASSEMBLY -->|genomad_prediction| NFCORE_GENOMAD_ENDTOEND["NFCORE_GENOMAD_ENDTOEND<br/>plasmid / virus / provirus"]
    ASSEMBLY -->|contig_tax_and_arg| ContigTax["Contig taxonomy + ARG<br/>METABULI_CLASSIFY, BLOBTOOLS,<br/>ARG_CONTIG_LEVEL_REPORT"]
    DEEPARG_CONTIGS --> ContigTax
    NFCORE_GENOMAD_ENDTOEND -->|with contig_tax_and_arg| ContigTax
    NFCORE_GENOMAD_ENDTOEND -->|checkv_prediction| CHECKV_ENDTOEND["CHECKV_ENDTOEND<br/>quality of the viruses<br/>and proviruses"]
    CHECKV_ENDTOEND -->|with contig_tax_and_arg| ContigTax
    BINNING -->|"contig_tax_and_arg or<br/>arg_bin_clustering or<br/>metal_biocide_mags"| BIN_CONTIG_LABELS
    BIN_CONTIG_LABELS --> ContigTax
    BIN_CONTIG_LABELS -->|arg_bin_clustering| BinARG["Bin-level ARG clustering<br/>BIN_ARG_SPLIT → ARG_FASTA_FORMATTER<br/>→ CLUSTERING"]
    DEEPARG_CONTIGS --> BinARG
    NFCORE_PYRODIGAL -->|contig_level_functional| FUNCTIONAL_ANNOTATION["FUNCTIONAL_ANNOTATION<br/>contig: eggNOG-mapper, run_dbcan,<br/>featureCounts → AGGREGATE_FUNCTIONS<br/>MAG: Bakta per refined bin"]
    BINNING -->|"mag_level_functional<br/>(≥ 2 binners)"| FUNCTIONAL_ANNOTATION
    MICROBECENSUS --> FUNCTIONAL_ANNOTATION

    %% Provenance and summary
    Versions{{versions.yml files +<br/>topic 'versions' tuples<br/>from every stage}} --> SOFTWARE_VERSIONS["SOFTWARE_VERSIONS<br/>pipeline_info/software_versions.yml"]
    SOFTWARE_VERSIONS --> RESULTS_SUMMARY
    QC -.-> RESULTS_SUMMARY
    NONPAREIL -.-> RESULTS_SUMMARY
    TAXONOMY -.-> RESULTS_SUMMARY
    ARGS_OAP -.-> RESULTS_SUMMARY
    MetalBiocideReads -.-> RESULTS_SUMMARY
    RgiSteps -.-> RESULTS_SUMMARY
    KMARVEL -.-> RESULTS_SUMMARY
    MICROBECENSUS -.-> RESULTS_SUMMARY
    READ_FUNCTIONAL -.-> RESULTS_SUMMARY
    ASSEMBLY -.-> RESULTS_SUMMARY
    BINNING -.-> RESULTS_SUMMARY
    GUNC_RUN -.-> RESULTS_SUMMARY
    Derep -.-> RESULTS_SUMMARY
    ContigTax -.-> RESULTS_SUMMARY
    NFCORE_INTEGRONFINDER -.-> RESULTS_SUMMARY
    ISEScanSteps -.-> RESULTS_SUMMARY
    MetalBiocide -.-> RESULTS_SUMMARY
    MetalBiocideMags -.-> RESULTS_SUMMARY
    BinARG -.-> RESULTS_SUMMARY
    FUNCTIONAL_ANNOTATION -.-> RESULTS_SUMMARY
    DEEPARG_CONTIGS -.->|with contig_level_functional| RESULTS_SUMMARY
    RESULTS_SUMMARY["RESULTS_SUMMARY<br/>results_summary (default)<br/>00_summary/: tables, Excel, figures,<br/>HTML report, PDF, README, LLM guide"]

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    classDef data fill:#FFF8E6,stroke:#E69F00,stroke-width:1.5px,color:#111
    class INPUT_CHECK,PREPARE_DATABASES,QC,NONPAREIL,TAXONOMY,ASSEMBLY,SOFTWARE_VERSIONS,RESULTS_SUMMARY on
    class ARGS_OAP,MetalBiocideReads,RgiSteps,KMARVEL,MICROBECENSUS,READ_FUNCTIONAL,BINNING,MULTISAMPLE_COVERAGE,GUNC_RUN,Derep,NFCORE_PYRODIGAL,DEEPARG_CONTIGS,NFCORE_AMRFINDERPLUS_RUN,MetalBiocide,MetalBiocideMags,RGI_MAIN,NFCORE_INTEGRONFINDER,ISEScanSteps,NFCORE_GENOMAD_ENDTOEND,CHECKV_ENDTOEND,ContigTax,BIN_CONTIG_LABELS,BinARG,FUNCTIONAL_ANNOTATION opt
    class Input,Clean,Versions data
```

`MICROBECENSUS` runs once per sample when `microbecensus` (default `true`) is on and either
`contig_level_functional` (with an assembly) or `read_level_functional != 'none'` is set; both
functional branches read its output. `SOFTWARE_VERSIONS` always runs; `RESULTS_SUMMARY`
(default on) waits for it because it reads `software_versions.yml`.

---

## Parameter gates

Each stage runs under the condition below, exactly as `main.nf` (and, inside a stage, the
subworkflow) tests it. Launch checks stop a run whose switches contradict each other.

| Stage | Runs when | Launch check |
|-------|-----------|--------------|
| `INPUT_CHECK`, `PREPARE_DATABASES`, `QC`, `SOFTWARE_VERSIONS` | always | — |
| `QC`: fastp + decontamination | `quality_control` (default `true`); otherwise `COUNT_READS` only | — |
| `NONPAREIL` (in `QC`, on the clean reads) | `nonpareil` (default `true`) | — |
| `TAXONOMY` | `taxonomic_profiler != 'none'` (default `sylph`; one profiler or a comma-separated list, each listed one runs) | `custom_sylph_db` and `custom_sylph_taxonomy` given together; `custom_motus_db` holds `db_mOTU/` with its `db_mOTU.downloaded` file; no name listed twice; `sourmash_tax_rank` matches the sourmash database's k-mer size; with `create_phyloseq_rds`, no two profilers share a database label |
| `ARGS_OAP`, `ARGS_OAP_REPORT` | `args_oap_prediction` or `read_arg_prediction` (deprecated alias, with a warning) | — |
| `READ_METAL_BIOCIDE` (`METAL_BIOCIDE_READ_DB`, `METAL_BIOCIDE_READS`, `METAL_BIOCIDE_READ_REPORT`) | `metal_biocide_reads`; needs no assembly. With `args_oap_prediction` each sample takes the SARG run's `metadata.txt` and stage one runs with `--skip` | — |
| `ARGNORM_SARG` | ARGs-OAP runs (samples whose stage two wrote `blastout.filtered.txt`) | — |
| `RGI_BWT`, `RGI_REPORT` | `rgi_prediction` | — |
| `RGI_KMER` | `rgi_prediction` and: with `custom_rgi_card_db`, its k-mer files for `rgi_kmer_size` present or `custom_rgi_wildcard` given; without, `rgi_include_wildcard` (default `true`) | — |
| `KMARVEL`, `KMARVEL_REPORT` | `kmarvel_prediction` | — |
| `ASSEMBLY` | `assembly_mode != 'none'` (default `assembly`) | — |
| One co-assembly per group | `coassembly_group_by` (a `sample_metadata` column) with `assembly_mode == 'coassembly'` | needs `coassembly` and `sample_metadata`; the column exists; every sample has a value; labels distinct, not a sample id or `coassembly` |
| `BBNORM` | `assembly_read_reduction == 'normalize'` (default `none`) | needs an assembly |
| Reads → contigs alignment | `include_binning` or `contig_tax_and_arg` or `contig_level_functional` | — |
| `NFCORE_SAMTOOLS_MERGE` (pooled co-assembly BAM) | `assembly_mode == 'coassembly'` and (`include_binning` or `contig_tax_and_arg`) | — |
| `BINNING` | `include_binning` (and an assembly) | needs an assembly |
| `BINETTE` / `CHECKM2_BATCH` | ≥ 2 `binners` / 1 binner (default `semibin`) | — |
| `MULTISAMPLE_COVERAGE` | `multisample_binning` and `include_binning` (groups of ≥ 2 samples; by `multisample_group_by`, else the whole run) | needs `assembly_mode == 'assembly'`, `include_binning`, `metabat2` in `binners`, `read_aligner == 'bwamem3'`; `multisample_group_by` needs `multisample_binning` and `sample_metadata`, with the group rules of `coassembly_group_by` (label not `multisample`); warning above 20 samples per group |
| `GUNC_RUN` | `gunc_prediction` and `include_binning` (assemblies without refined bins skipped) | `gunc_prediction` needs `include_binning` |
| `GALAH_CLUSTER`, `COVERM_GENOME` | `dereplicate_mags` and `include_binning` (assemblies without refined bins left out; no task without any); either assembly mode, with or without `multisample_binning` | `dereplicate_mags` needs `include_binning` and ≥ 2 `binners`; `dereplicate_ani` 80-100 |
| `NFCORE_PYRODIGAL` | (`contig_tax_and_arg` or `arg_bin_clustering` or `contig_level_functional` or `amrfinderplus_prediction` or `metal_biocide_contigs` or `rgi_contig_prediction`) and an assembly | — |
| `DEEPARG_CONTIGS` | (`contig_tax_and_arg` or `arg_bin_clustering`) and an assembly | — |
| `ARGNORM_DEEPARG` | `DEEPARG_CONTIGS` runs | — |
| `ARG_CONTIG_SUBSET`, `NFCORE_ISESCAN` | `isescan_prediction` and an assembly; on the contigs with a DeepARG hit or an AMRFinderPlus AMR row, and with `metal_biocide_contigs` those with a metal / biocide gene (`ISESCAN_CONTIG_SUBSET` then takes `ARG_CONTIG_SUBSET`'s place; assemblies without one skipped); its columns in the contig table with `contig_tax_and_arg` | needs an assembly and `contig_tax_and_arg`, `arg_bin_clustering`, `amrfinderplus_prediction` or `metal_biocide_contigs` |
| `NFCORE_INTEGRONFINDER` | `integronfinder_prediction` and an assembly (assemblies without contigs skipped); its columns in the contig table with `contig_tax_and_arg` | needs an assembly |
| `NFCORE_AMRFINDERPLUS_RUN`, `ARGNORM_AMRFINDERPLUS` | (`amrfinderplus_prediction` or `metal_biocide_contigs`) and an assembly (assemblies without contigs skipped); its columns in the contig table with `contig_tax_and_arg` | needs an assembly |
| `RGI_MAIN` | `rgi_contig_prediction` and an assembly (assemblies without contigs skipped); its columns in the contig table with `contig_tax_and_arg`; its hits do not select contigs for ISEScan | needs an assembly |
| `PANRES_METAL_BIOCIDE` | `metal_biocide_contigs` or `metal_biocide_reads` (the PanRes subset both use) | — |
| `DIAMOND_PANRES`, `METAL_BIOCIDE_GENES`, `METAL_BIOCIDE_CONTIG_REPORT` | `metal_biocide_contigs` and an assembly; the flag also turns `NFCORE_AMRFINDERPLUS_RUN` on (its stress genes), and with `isescan_prediction` its contigs join ISEScan's set | needs an assembly; `metal_biocide_min_identity` / `metal_biocide_min_coverage` in 0-100; `custom_panres_db` holds PanRes's files |
| `METAL_BIOCIDE_MAG_REPORT` | `metal_biocide_mags`; the flag also turns `BIN_CONTIG_LABELS` on | needs `include_binning` and `metal_biocide_contigs` |
| K-MARVEL CARD database for the summary (`FORMAT_KMARVEL_DB` or `custom_kmarvel_db`) | `kmarvel_prediction`, or `results_summary` with `ARGNORM_SARG` or `ARGNORM_DEEPARG` (the CARD families and tiers of their hits) | — |
| `BIN_CONTIG_LABELS` | `include_binning` and (`contig_tax_and_arg` or `arg_bin_clustering` or `metal_biocide_mags`) | — |
| `NFCORE_GENOMAD_ENDTOEND` | `genomad_prediction` and an assembly (assemblies without contigs skipped) | needs an assembly |
| `CHECKV_ENDTOEND` | `checkv_prediction` and `genomad_prediction` (on each assembly geNomad ran on) | `checkv_prediction` needs `genomad_prediction` |
| `DEEPARG_CONTIGS` hits in the summary (`.mapping.ARG`, ARG gene abundance) | `DEEPARG_CONTIGS` runs and `contig_level_functional` | — |
| Contig taxonomy + ARG (`METABULI_CLASSIFY` … `ARG_BLOBPLOT`) | `contig_tax_and_arg` and an assembly | needs an assembly |
| Bin-level ARG clustering | `arg_bin_clustering` and `include_binning` | `arg_bin_clustering` needs `include_binning` |
| `MICROBECENSUS` | `microbecensus` (default `true`) and (`contig_level_functional` with an assembly, or `read_level_functional != 'none'`) | — |
| `FUNCTIONAL_ANNOTATION` | (`contig_level_functional` or `mag_level_functional`) and an assembly | `contig_level_functional` needs an assembly; `mag_level_functional` needs `include_binning` and ≥ 2 `binners` |
| `RUN_DBCAN` | `contig_level_functional` and `functional_cazy` (default `true`) | — |
| `READ_FUNCTIONAL` | `read_level_functional != 'none'` (default `none`) | value in `woltka`, `superfocus`, `humann`, `none` |
| `RESULTS_SUMMARY` | `results_summary` (default `true`) | `summary_group_by` / `summary_order_by` need `sample_metadata` |

---

## Stage diagrams

### 1. INPUT_CHECK

```mermaid
flowchart LR
    Sheet[Samplesheet CSV] --> Validate[Validate columns<br/>and that files exist]
    Validate --> Meta["meta.id = sample<br/>reads = r1, r2, s (optional)"]
    Meta --> Reads(["channel: [meta, reads]"])
```

### 2. PREPARE_DATABASES

Only the databases of the enabled stages are prepared. Every database has a `--custom_*`
parameter that bypasses its process and uses the given path in place. Builds from the
registry (`config/databases.config`) are kept with `storeDir` in
`<databases_dir>/<database>/<registry key>/`, so a later run with the same `databases_dir`
skips them; builds from the user's own files keep a `publishDir` copy instead.

```mermaid
flowchart LR
    subgraph Reads["QC and read-level stages"]
        direction TB
        BWAMEM3_BUILD_COMBINED["BWAMEM3_BUILD_COMBINED<br/>quality_control,<br/>read_aligner bwamem3 (default)"]
        BOWTIE2_BUILD_COMBINED["BOWTIE2_BUILD_COMBINED<br/>quality_control,<br/>read_aligner bowtie2"]
        FORMAT_SYLPH_DB["FORMAT_SYLPH_DB + FORMAT_SYLPH_TAXONOMY<br/>taxonomic_profiler sylph (default)"]
        FORMAT_KRAKEN_DB["FORMAT_KRAKEN_DB<br/>taxonomic_profiler kraken2"]
        SOURMASH_TAX_PREPARE["SOURMASH_TAX_PREPARE<br/>taxonomic_profiler sourmash"]
        FORMAT_MOTUS_DB["FORMAT_MOTUS_DB<br/>taxonomic_profiler motus"]
        RGI_LOAD["RGI_LOAD<br/>rgi_prediction or rgi_contig_prediction<br/>(RGI_LOAD_WILDCARD with rgi_prediction,<br/>custom_rgi_card_db + custom_rgi_wildcard)"]
        FORMAT_KMARVEL_DB["FORMAT_KMARVEL_DB<br/>kmarvel_prediction, or results_summary<br/>with ARGs-OAP or contig DeepARG"]
    end
    subgraph Asm["Assembly-side stages"]
        direction TB
        FORMAT_CHECKM2_DB["FORMAT_CHECKM2_DB + DOWNLOAD_GTDBTK_DB<br/>include_binning"]
        FORMAT_GUNC_DB["FORMAT_GUNC_DB<br/>gunc_prediction"]
        DOWNLOAD_DEEPARG_DB["DOWNLOAD_DEEPARG_DB<br/>contig_tax_and_arg or arg_bin_clustering"]
        FORMAT_METABULI_DB["FORMAT_METABULI_DB<br/>contig_tax_and_arg<br/>(its taxdump feeds BLOBTOOLS_NODESDB)"]
        FORMAT_GENOMAD_DB["FORMAT_GENOMAD_DB<br/>genomad_prediction"]
        FORMAT_CHECKV_DB["FORMAT_CHECKV_DB<br/>checkv_prediction"]
        FORMAT_AMRFINDERPLUS_DB["FORMAT_AMRFINDERPLUS_DB<br/>amrfinderplus_prediction or metal_biocide_contigs"]
        FORMAT_PANRES_DB["FORMAT_PANRES_DB → PANRES_METAL_BIOCIDE<br/>metal_biocide_contigs or metal_biocide_reads"]
    end
    subgraph Func["Functional stages"]
        direction TB
        FORMAT_EGGNOG_DB["FORMAT_EGGNOG_DB<br/>contig_level_functional"]
        FORMAT_DBCAN_DB["FORMAT_DBCAN_DB<br/>contig_level_functional and functional_cazy"]
        FORMAT_COG_DB["FORMAT_COG_DB<br/>contig_level_functional or<br/>read_level_functional woltka"]
        FORMAT_BAKTA_DB["FORMAT_BAKTA_DB<br/>mag_level_functional"]
        FORMAT_WOLTKA_DB["FORMAT_WOLTKA_DB<br/>read_level_functional woltka"]
        FORMAT_SUPERFOCUS_DB["FORMAT_SUPERFOCUS_DB<br/>read_level_functional superfocus"]
        FORMAT_HUMANN_DB["FORMAT_HUMANN_DB<br/>read_level_functional humann"]
    end
    Custom(["--custom_* path given"]) -->|"used in place,<br/>process skipped"| Stages
    Reads & Asm & Func --> Store[("storeDir<br/>databases_dir/database/key/<br/>found there: skipped next run")]
    Store --> Stages(["stages that use them"])

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class BWAMEM3_BUILD_COMBINED,FORMAT_SYLPH_DB on
    class BOWTIE2_BUILD_COMBINED,FORMAT_KRAKEN_DB,SOURMASH_TAX_PREPARE,RGI_LOAD,FORMAT_KMARVEL_DB,FORMAT_CHECKM2_DB,FORMAT_GUNC_DB,DOWNLOAD_DEEPARG_DB,FORMAT_METABULI_DB,FORMAT_GENOMAD_DB,FORMAT_CHECKV_DB,FORMAT_AMRFINDERPLUS_DB,FORMAT_PANRES_DB,FORMAT_EGGNOG_DB,FORMAT_DBCAN_DB,FORMAT_COG_DB,FORMAT_BAKTA_DB,FORMAT_WOLTKA_DB,FORMAT_SUPERFOCUS_DB,FORMAT_HUMANN_DB opt
```

Exceptions to the storeDir rule: the decontamination index built from
`--custom_host_fasta` / `--custom_phiX_fasta`, `RGI_LOAD_WILDCARD` and `SOURMASH_TAX_PREPARE`
on a custom lineages file are rebuilt each run and published to `databases_dir` for reuse
through their `--custom_*` option.

### 3. QC

```mermaid
flowchart TD
    Reads(["[meta, reads]"]) --> Q{quality_control<br/>default true}
    Q -->|true| NFCORE_FASTP["NFCORE_FASTP (R1/R2)<br/>+ NFCORE_FASTP_SINGLETON (s)"]
    NFCORE_FASTP --> QFILTER["QFILTER<br/>read counts after fastp"]
    QFILTER -->|"reads >= min_read_sample<br/>(default 0: no filter)"| Decon{read_aligner}
    Decon -->|"bwamem3 (default)"| BWAMEM3_DECONTAMINATE
    Decon -->|bowtie2| BOWTIE2_DECONTAMINATE
    BWAMEM3_DECONTAMINATE & BOWTIE2_DECONTAMINATE -->|"one pass vs the combined<br/>phiX + host index"| READS_REPORT
    QFILTER -->|"per-sample read counts<br/>(raw, after fastp)"| READS_REPORT
    Q -->|false| COUNT_READS["COUNT_READS<br/>counts only"]
    COUNT_READS --> READS_REPORT["READS_REPORT<br/>Reads_report.csv<br/>(+ Box_plot_reads with quality_control)"]
    BWAMEM3_DECONTAMINATE & BOWTIE2_DECONTAMINATE & COUNT_READS --> Clean(["clean reads"])
    Clean -->|"nonpareil (default true)<br/>(R1 only)"| NONPAREIL["NONPAREIL<br/>k-mer redundancy curve<br/>+ Nonpareil.curve fit"]

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    class NFCORE_FASTP,QFILTER,BWAMEM3_DECONTAMINATE,READS_REPORT,NONPAREIL on
```

### 4. TAXONOMY

```mermaid
flowchart TD
    Clean(["clean reads"]) --> Prof{"taxonomic_profiler<br/>(every listed profiler runs)"}
    Prof -->|"sylph (default)"| SYLPH_PROFILE["SYLPH_PROFILE<br/>sylph profile -u, R1/R2"]
    SYLPH_PROFILE --> SYLPH_TAXPROF["SYLPH_TAXPROF<br/>sylph-tax lineages"]
    Prof -->|kraken2| KRAKEN2["KRAKEN2<br/>nf-core, --memory-mapping"]
    KRAKEN2 --> BRACKEN
    Prof -->|sourmash| SOURMASH["SOURMASH<br/>gather + tax"]
    Prof -->|motus| MOTUS_PROFILE["MOTUS_PROFILE<br/>motus profile, marker genes, R1/R2"]

    SYLPH_PROFILE & KRAKEN2 & SOURMASH & MOTUS_PROFILE --> TAXONOMY_REPORT["TAXONOMY_REPORT, one task per profiler<br/>Reads_report_taxonomy.csv<br/>(classified fraction)"]
    SYLPH_TAXPROF & BRACKEN & SOURMASH & MOTUS_PROFILE --> TAXONOMY_PHYLOSEQ["TAXONOMY_PHYLOSEQ, one task per profiler<br/>OTU / tax tables, figures"]
    SYLPH_PROFILE -->|read pairs per genome| TAXONOMY_PHYLOSEQ
    TAXONOMY_PHYLOSEQ -->|create_phyloseq_rds| PHYLOSEQ_CONVERTER["PHYLOSEQ_CONVERTER<br/>R phyloseq object"]

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class SYLPH_PROFILE,SYLPH_TAXPROF,TAXONOMY_REPORT,TAXONOMY_PHYLOSEQ on
    class KRAKEN2,BRACKEN,SOURMASH,MOTUS_PROFILE,PHYLOSEQ_CONVERTER opt
```

### 5. Read-level ARG prediction

Three independent switches (no subworkflow; wired in `main.nf`). ARGs-OAP is reported against
SARG; `ARGNORM_SARG` (argNorm) maps each of its hits to a CARD ARO, so the summary compares it with
the two CARD methods by gene. `metal_biocide_reads` (subworkflow `READ_METAL_BIOCIDE`) is a fourth,
independent switch: ARGs-OAP again, with PanRes's metal / biocide proteins as its database; its
tables are never merged with the ARG tables.

```mermaid
flowchart TD
    Clean(["clean reads"])
    Clean -->|args_oap_prediction| ARGS_OAP["ARGS_OAP<br/>stage one (16S, cells)<br/>+ stage two (SARG)"]
    ARGS_OAP --> ARGS_OAP_REPORT["ARGS_OAP_REPORT<br/>args_oap_long.tsv, args_oap_cells.tsv"]
    ARGS_OAP -->|blastout.filtered.txt| ARGNORM_SARG["ARGNORM_SARG<br/>argNorm: SARG hit → CARD ARO"]
    PanresSubset(["PanRes metal / biocide<br/>proteins + labels"]) --> METAL_BIOCIDE_READ_DB["METAL_BIOCIDE_READ_DB<br/>args_oap make_db + structure file"]
    Clean -->|metal_biocide_reads| METAL_BIOCIDE_READS["METAL_BIOCIDE_READS<br/>ARGs-OAP stage one + two,<br/>custom database"]
    METAL_BIOCIDE_READ_DB --> METAL_BIOCIDE_READS
    ARGS_OAP -.->|"metadata.txt (16S, cells):<br/>stage one --skip"| METAL_BIOCIDE_READS
    METAL_BIOCIDE_READS --> METAL_BIOCIDE_READ_REPORT["METAL_BIOCIDE_READ_REPORT<br/>metal_biocide_read_genes.tsv,<br/>metal_biocide_read_cells.tsv"]
    METAL_BIOCIDE_READ_REPORT --> RESULTS_SUMMARY

    Clean -->|rgi_prediction| RGI_BWT["RGI_BWT<br/>KMA vs CARD (+ WildCARD)"]
    RGI_BWT -->|"rgi_include_wildcard (default);<br/>custom_rgi_card_db: its k-mer files<br/>or custom_rgi_wildcard"| RGI_KMER["RGI_KMER<br/>pathogen of origin"]
    RGI_BWT --> RGI_REPORT
    RGI_KMER --> RGI_REPORT

    Clean -->|kmarvel_prediction| KMARVEL["KMARVEL<br/>CARD protein ARG assembly,<br/>blastp-confirmed"]
    KMARVEL --> KMARVEL_REPORT["KMARVEL_REPORT<br/>sample × ARG matrices"]

    ARGS_OAP_REPORT & ARGNORM_SARG & RGI_BWT & RGI_KMER & KMARVEL --> RESULTS_SUMMARY

    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class ARGS_OAP,ARGS_OAP_REPORT,ARGNORM_SARG,METAL_BIOCIDE_READ_DB,METAL_BIOCIDE_READS,METAL_BIOCIDE_READ_REPORT,RGI_BWT,RGI_KMER,RGI_REPORT,KMARVEL,KMARVEL_REPORT opt
```

### 6. ASSEMBLY

MEGAHIT runs per sample (`assembly`, default) or once on the pooled reads (`coassembly`):
once for every sample, or once per group of `--sample_metadata` with `coassembly_group_by`,
each sample then aligned to its own group's co-assembly and every later step running per
group. BBNorm, when selected, reduces only MEGAHIT's input: BBMap, the alignments and
everything downstream use the full reads.

```mermaid
flowchart TD
    Clean(["clean reads"]) --> Mode{assembly_mode}
    Mode -->|"assembly (default)<br/>per sample"| Red
    Mode -->|"coassembly<br/>reads pooled: all samples,<br/>or per coassembly_group_by group"| Red
    Red{assembly_read_reduction} -->|normalize| BBNORM["BBNORM<br/>assembler input only"]
    Red -->|"none (default)"| MEGAHIT
    BBNORM --> MEGAHIT
    MEGAHIT --> BBMAP["BBMAP<br/>contigs ≥ bbmap_length (1000)<br/>+ contig stats"]

    BBMAP -->|"include_binning or contig_tax_and_arg<br/>or contig_level_functional"| Aln{read_aligner}
    Aln -->|"bwamem3 (default)"| BWAMEM3_INDEX --> BWAMEM3_SAMTOOLS
    Aln -->|bowtie2| BOWTIE2_SAMTOOLS
    BWAMEM3_SAMTOOLS & BOWTIE2_SAMTOOLS --> SampleBAM(["per-sample BAM<br/>assembly: vs its own contigs<br/>coassembly: each sample once<br/>vs its co-assembly"])
    SampleBAM -->|"coassembly and<br/>(include_binning or contig_tax_and_arg)"| NFCORE_SAMTOOLS_MERGE["NFCORE_SAMTOOLS_MERGE<br/>pooled BAM per co-assembly:<br/>SemiBin2, BlobTools"]
    SampleBAM -->|"featureCounts, MetaBAT2 depths,<br/>COMEBin, bin depth"| Out(["counting_bam"])

    BBMAP -->|filter reports| CONTIG_FILTER_SUMMARY
    BWAMEM3_SAMTOOLS & BOWTIE2_SAMTOOLS -->|empty-contig reports| CONTIG_FILTER_SUMMARY["CONTIG_FILTER_SUMMARY<br/>contig_filtering_summary.txt"]

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class MEGAHIT,BBMAP,CONTIG_FILTER_SUMMARY on
    class BBNORM,BWAMEM3_INDEX,BWAMEM3_SAMTOOLS,BOWTIE2_SAMTOOLS,NFCORE_SAMTOOLS_MERGE opt
```

**Outputs:** `contigs_meta` (`[meta, contigs]`), `bam` (`[meta, contigs, bam]`; the pooled
BAM under co-assembly), `bam_meta`, `counting_bam` (one BAM per sample in both modes), BBMap
`*_contig.stats` and `contig_filtering_summary.txt` (both read by `RESULTS_SUMMARY`). An assembly
with no contig after BBMAP's filter is in none of the contig and BAM outputs; it is listed in
`pipeline_info/empty_assemblies.tsv` (`empty_assemblies`).

### 7. BINNING

```mermaid
flowchart TD
    In(["[meta, contigs, bam]<br/>+ per-sample BAMs"]) --> CALCULATE_DEPTH["CALCULATE_DEPTH<br/>jgi depths<br/>coassembly: one column per sample"]
    In --> Sel{binners<br/>default semibin}
    Sel -->|"semibin (default)"| SEMIBIN["SEMIBIN<br/>per sample: human_gut model<br/>coassembly: pre-trained global"]
    Sel -->|metabat2| METABAT2
    CALCULATE_DEPTH --> METABAT2
    MultiDepth(["MULTISAMPLE_COVERAGE depths<br/>(multisample_binning)"]) -->|"instead, for groups<br/>of ≥ 2 samples"| METABAT2
    Sel -->|comebin| COMEBIN["COMEBIN<br/>CPU only, slow<br/>coassembly: per-sample BAMs"]

    SEMIBIN & METABAT2 & COMEBIN --> N{number of binners}
    SEMIBIN & METABAT2 & COMEBIN -.->|"no bins"| BINNER_NOTES["BINNER_NOTES<br/>pipeline_info/binners_without_bins.tsv"]
    N -->|"≥ 2"| BINETTE["BINETTE<br/>refinement; CheckM2 of raw<br/>and refined bins"]
    N -->|1| CHECKM2_BATCH["CHECKM2_BATCH<br/>the binner's bins"]
    BINETTE & CHECKM2_BATCH --> Bins(["refined_bins"])
    Bins --> GTDB_TK_BATCH["GTDB_TK_BATCH<br/>all samples in one run"]
    Bins -->|gunc_prediction| GUNC_RUN["GUNC_RUN<br/>chimerism per assembly<br/>(skipped without bins)"]
    GUNC_RUN -.->|"mags gunc_pass, scores"| Summary(["RESULTS_SUMMARY"])
    Bins -->|dereplicate_mags| GALAH_CLUSTER["GALAH_CLUSTER<br/>every assembly's MAGs,<br/>dereplicate_ani (95)"]
    Quality -->|Binette's reports| GALAH_CLUSTER
    GALAH_CLUSTER -->|representatives| COVERM_GENOME["COVERM_GENOME<br/>each sample's reads"]
    GALAH_CLUSTER & COVERM_GENOME -.->|"mag_clusters,<br/>mag_cluster_abundance"| Summary

    BINETTE & CHECKM2_BATCH --> Quality(["CheckM2 reports"])

    Quality -->|assembly| BIN_QUALITY_REPORT
    GTDB_TK_BATCH -->|assembly| BIN_TAX_REPORT
    Bins --> BIN_DEPTH["BIN_DEPTH<br/>length-weighted MAG depth<br/>per sample (skipped without bins)"]
    CALCULATE_DEPTH --> BIN_DEPTH
    BIN_DEPTH -->|coassembly| BIN_SUMMARY
    GTDB_TK_BATCH -->|coassembly| BIN_SUMMARY
    Quality -->|"coassembly<br/>(refined bins' reports)"| BIN_SUMMARY

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class SEMIBIN,CHECKM2_BATCH,GTDB_TK_BATCH,BIN_QUALITY_REPORT,BIN_TAX_REPORT,CALCULATE_DEPTH,BIN_DEPTH on
    class METABAT2,COMEBIN,BINETTE,BIN_SUMMARY,GUNC_RUN,GALAH_CLUSTER,COVERM_GENOME opt
```

The whole subworkflow needs `include_binning` (default `false`); the green boxes are what a
binning run does with the default `binners`. Binette keeps bins at `bin_min_completeness` 50
and `bin_max_contamination` 10. **Outputs:** `refined_bins`, `gtdbtk` (bac120/ar53
summaries), `refined_quality` (CheckM2 of the refined bins), `bin_depth` (`BIN_DEPTH`, both assembly modes).
`GUNC_RUN` (`gunc_prediction`) is called in `main.nf` on the subworkflow's refined bins; it
adds columns to the summary's `mags` table and does not change the MIMAG tier.
`GALAH_CLUSTER` and `COVERM_GENOME` (`dereplicate_mags`) are called in `main.nf` too, on the
refined bins of every assembly of the run and each sample's clean reads; the clusters and the
abundance cover this run's samples only (`04_binning/dereplicated/`).

#### Multi-sample coverage (MULTISAMPLE_COVERAGE)

```mermaid
flowchart TD
    Contigs(["per-sample contigs"]) -->|"groups of ≥ 2 samples<br/>(multisample_group_by,<br/>else the whole run)"| MULTISAMPLE_CONCAT["MULTISAMPLE_CONCAT<br/>one FASTA per group,<br/>contigs &lt;sample&gt;:&lt;contig&gt;"]
    MULTISAMPLE_CONCAT --> MULTISAMPLE_BWAMEM3_INDEX
    Reads(["clean reads"]) --> MULTISAMPLE_BWAMEM3_SAMTOOLS["MULTISAMPLE_BWAMEM3_SAMTOOLS<br/>each sample once to<br/>its group's concatenation"]
    MULTISAMPLE_BWAMEM3_INDEX --> MULTISAMPLE_BWAMEM3_SAMTOOLS
    MULTISAMPLE_BWAMEM3_SAMTOOLS --> MULTISAMPLE_CALCULATE_DEPTH["MULTISAMPLE_CALCULATE_DEPTH<br/>jgi depths, one column<br/>per sample of the group"]
    MULTISAMPLE_CALCULATE_DEPTH --> MULTISAMPLE_SPLIT_DEPTH["MULTISAMPLE_SPLIT_DEPTH<br/>one table per assembly"]
    MULTISAMPLE_SPLIT_DEPTH --> Out(["BINNING: METABAT2"])

    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class MULTISAMPLE_CONCAT,MULTISAMPLE_BWAMEM3_INDEX,MULTISAMPLE_BWAMEM3_SAMTOOLS,MULTISAMPLE_CALCULATE_DEPTH,MULTISAMPLE_SPLIT_DEPTH opt
```

Called in `main.nf` before `BINNING` with `multisample_binning` (per-sample assembly mode). The
split tables replace MetaBAT2's depth table only: `CALCULATE_DEPTH` on the sample's own BAM
still gives the MAG depth, and SemiBin2, COMEBin and featureCounts keep the per-sample BAM. A
one-sample group's assembly is binned as without the option. Nothing is published except
`pipeline_info/multisample_groups.tsv` (with `multisample_group_by`).

### 8. Contig taxonomy, contig ARGs and geNomad

One Pyrodigal pass per assembly (`NFCORE_PYRODIGAL`, nf-core) feeds DeepARG, AMRFinderPlus, RGI,
the metal / biocide search, the bin-level split and the functional branch. DeepARG runs once per assembly; its hits give the contig table and,
split by bin, the bin-level ARGs.

```mermaid
flowchart TD
    Contigs(["contigs + BAM"]) -->|"contig_tax_and_arg or arg_bin_clustering<br/>or contig_level_functional<br/>or amrfinderplus_prediction<br/>or metal_biocide_contigs<br/>or rgi_contig_prediction"| NFCORE_PYRODIGAL["NFCORE_PYRODIGAL<br/>proteins + GFF"]
    NFCORE_PYRODIGAL -->|"contig_tax_and_arg or<br/>arg_bin_clustering"| DEEPARG_CONTIGS["DEEPARG_CONTIGS<br/>one run per assembly"]
    NFCORE_PYRODIGAL -->|"amrfinderplus_prediction or<br/>metal_biocide_contigs:<br/>proteins + GFF + contigs"| NFCORE_AMRFINDERPLUS_RUN["NFCORE_AMRFINDERPLUS_RUN<br/>AMRFinderPlus 4.2.7, combined, --plus"]
    NFCORE_AMRFINDERPLUS_RUN -->|"amrfinderplus_* columns,<br/>one row per ARG gene"| ARG_CONTIG_LEVEL_REPORT
    NFCORE_PYRODIGAL -->|"rgi_contig_prediction:<br/>proteins"| RGI_MAIN["RGI_MAIN<br/>RGI 6.0.8, rgi main, protein mode, BLAST"]
    RGI_MAIN -->|"rgi_* columns,<br/>one row per ARG gene"| ARG_CONTIG_LEVEL_REPORT
    Contigs -->|integronfinder_prediction| NFCORE_INTEGRONFINDER["NFCORE_INTEGRONFINDER<br/>IntegronFinder 2.0.5"]
    NFCORE_INTEGRONFINDER -->|"integron_* columns<br/>(+ Pyrodigal GFF)"| ARG_CONTIG_LEVEL_REPORT
    NFCORE_INTEGRONFINDER -.->|".summary (contig_integrons)"| RESULTS_SUMMARY
    DEEPARG_CONTIGS & NFCORE_AMRFINDERPLUS_RUN -->|"isescan_prediction:<br/>ARG tables + contigs"| ARG_CONTIG_SUBSET["ARG_CONTIG_SUBSET<br/>contigs with an ARG gene"]
    ARG_CONTIG_SUBSET --> NFCORE_ISESCAN["NFCORE_ISESCAN<br/>ISEScan 1.7.3"]
    NFCORE_ISESCAN -->|"is_* columns<br/>(+ Pyrodigal GFF)"| ARG_CONTIG_LEVEL_REPORT
    NFCORE_ISESCAN -.->|".tsv (arg_contig_is_elements)"| RESULTS_SUMMARY
    NFCORE_AMRFINDERPLUS_RUN --> ARGNORM_AMRFINDERPLUS["ARGNORM_AMRFINDERPLUS<br/>argNorm: AMRFinderPlus row → CARD ARO"]
    ARGNORM_AMRFINDERPLUS -.-> RESULTS_SUMMARY
    NFCORE_PYRODIGAL -->|"metal_biocide_contigs:<br/>proteins"| DIAMOND_PANRES["DIAMOND_PANRES<br/>DIAMOND 2.1.13 blastp, PanRes metal / biocide proteins"]
    DIAMOND_PANRES --> METAL_BIOCIDE_GENES["METAL_BIOCIDE_GENES<br/>best PanRes hit at the cutoffs<br/>+ AMRFinderPlus METAL / BIOCIDE rows"]
    NFCORE_AMRFINDERPLUS_RUN -->|"stress genes<br/>(+ Pyrodigal GFF)"| METAL_BIOCIDE_GENES
    METAL_BIOCIDE_GENES -->|"with isescan_prediction:<br/>ARG tables + its table + contigs"| ISESCAN_CONTIG_SUBSET["ISESCAN_CONTIG_SUBSET<br/>in ARG_CONTIG_SUBSET's place:<br/>contigs with an ARG or a<br/>metal / biocide gene"]
    ISESCAN_CONTIG_SUBSET --> NFCORE_ISESCAN
    METAL_BIOCIDE_GENES --> METAL_BIOCIDE_CONTIG_REPORT["METAL_BIOCIDE_CONTIG_REPORT<br/>bin, plasmid / virus, integron, IS<br/>and ARG context, from the tools that ran"]
    METAL_BIOCIDE_CONTIG_REPORT -.->|"metal_biocide_contig,<br/>_cooccurrence, _contig_identity"| RESULTS_SUMMARY
    METAL_BIOCIDE_CONTIG_REPORT -->|"metal_biocide_mags:<br/>rows with a bin"| METAL_BIOCIDE_MAG_REPORT["METAL_BIOCIDE_MAG_REPORT<br/>genes and counts per refined bin"]
    METAL_BIOCIDE_MAG_REPORT -.->|"metal_biocide_mags,<br/>mags n_metal_genes / n_biocide_genes"| RESULTS_SUMMARY

    Contigs -->|contig_tax_and_arg| METABULI_CLASSIFY["METABULI_CLASSIFY<br/>refseq_standard"]
    Contigs -->|contig_tax_and_arg| NFCORE_SAMTOOLS_INDEX
    Taxdump(["Metabuli DB taxdump"]) --> BLOBTOOLS_NODESDB["BLOBTOOLS_NODESDB<br/>once per run"]
    METABULI_CLASSIFY -->|hits| BLOBTOOLS
    NFCORE_SAMTOOLS_INDEX --> BLOBTOOLS
    BLOBTOOLS_NODESDB --> BLOBTOOLS
    BLOBTOOLS --> BLOBPLOT["BLOBPLOT<br/>phylum blob plot per assembly"]

    Contigs -->|genomad_prediction| NFCORE_GENOMAD_ENDTOEND["NFCORE_GENOMAD_ENDTOEND<br/>geNomad 1.13.0, DB v1.9"]
    Bins(["BINNING<br/>(include_binning)"]) -->|refined bins| BIN_CONTIG_LABELS
    Bins -->|"GTDB-Tk summaries:<br/>bin_gtdb_classification"| ARG_CONTIG_LEVEL_REPORT

    DEEPARG_CONTIGS & BLOBTOOLS & METABULI_CLASSIFY --> ARG_CONTIG_LEVEL_REPORT["ARG_CONTIG_LEVEL_REPORT<br/>Contig_tax_and_arg_prediction.tsv"]
    BIN_CONTIG_LABELS -->|bin| ARG_CONTIG_LEVEL_REPORT
    NFCORE_GENOMAD_ENDTOEND -->|"mobile_class columns<br/>(+ Pyrodigal GFF)"| ARG_CONTIG_LEVEL_REPORT
    NFCORE_GENOMAD_ENDTOEND -->|"checkv_prediction:<br/>virus FASTA"| CHECKV_ENDTOEND["CHECKV_ENDTOEND<br/>CheckV 1.1.1, DB v1.5"]
    CHECKV_ENDTOEND -->|"checkv_* columns"| ARG_CONTIG_LEVEL_REPORT
    ARG_CONTIG_LEVEL_REPORT --> ARG_BLOBPLOT["ARG_BLOBPLOT<br/>ARG blob plot per assembly"]
    ARG_CONTIG_LEVEL_REPORT -.-> RESULTS_SUMMARY
    DEEPARG_CONTIGS -.->|"contig_level_functional:<br/>.mapping.ARG (ARG gene abundance)"| RESULTS_SUMMARY
    DEEPARG_CONTIGS -->|.mapping.ARG| ARGNORM_DEEPARG["ARGNORM_DEEPARG<br/>argNorm: DeepARG hit → CARD ARO"]
    ARGNORM_DEEPARG -.-> RESULTS_SUMMARY

    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class NFCORE_PYRODIGAL,DEEPARG_CONTIGS,ARGNORM_DEEPARG,NFCORE_AMRFINDERPLUS_RUN,ARGNORM_AMRFINDERPLUS,DIAMOND_PANRES,METAL_BIOCIDE_GENES,METAL_BIOCIDE_CONTIG_REPORT,METAL_BIOCIDE_MAG_REPORT,ISESCAN_CONTIG_SUBSET,RGI_MAIN,NFCORE_INTEGRONFINDER,ARG_CONTIG_SUBSET,NFCORE_ISESCAN,METABULI_CLASSIFY,NFCORE_SAMTOOLS_INDEX,BLOBTOOLS_NODESDB,BLOBTOOLS,BLOBPLOT,NFCORE_GENOMAD_ENDTOEND,CHECKV_ENDTOEND,BIN_CONTIG_LABELS,ARG_CONTIG_LEVEL_REPORT,ARG_BLOBPLOT opt
```

`METABULI_CLASSIFY` through `ARG_BLOBPLOT` need `contig_tax_and_arg`; geNomad runs on its own
with `genomad_prediction`, and adds its columns to the contig table only when
`contig_tax_and_arg` is on too. CheckV (`checkv_prediction`, which needs `genomad_prediction`)
runs on geNomad's virus contigs and proviruses; its quality columns reach the contig table
with `contig_tax_and_arg`. `bin/blobtools_nodes_fix.sh` renames NCBI's `domain` rank to
`superkingdom` for BlobTools. AMRFinderPlus (`amrfinderplus_prediction`) runs on its own on the
contigs and their Pyrodigal proteins and GFF; with `contig_tax_and_arg` its AMR rows join the
contig table by gene, next to DeepARG's. RGI (`rgi_contig_prediction`) runs on its own on the
Pyrodigal proteins against CARD; with `contig_tax_and_arg` its hits join the contig table by
gene too, but they do not select contigs for ISEScan. IntegronFinder (`integronfinder_prediction`) runs
on its own on the contigs; its integron counts go to the summary, and with
`contig_tax_and_arg` its integrons add columns to the ARG genes inside them. ISEScan
(`isescan_prediction`) runs on the contigs with a DeepARG or AMRFinderPlus ARG gene and, with
`metal_biocide_contigs`, also on those with a metal or biocide resistance gene;
its elements go to the summary, and with `contig_tax_and_arg` each ARG gene gets its
nearest element and the distance. The metal and biocide search (`metal_biocide_contigs`)
compares the Pyrodigal proteins with PanRes, adds AMRFinderPlus's metal and biocide genes, and
writes its own table; it needs no `contig_tax_and_arg`. `metal_biocide_mags` then lists those
genes per refined bin.

### 9. Bin-level ARG clustering

```mermaid
flowchart LR
    BIN_CONTIG_LABELS["BIN_CONTIG_LABELS<br/>contig → bin"] --> BIN_ARG_SPLIT
    NFCORE_PYRODIGAL["NFCORE_PYRODIGAL proteins"] --> BIN_ARG_SPLIT
    DEEPARG_CONTIGS["DEEPARG_CONTIGS hits"] --> BIN_ARG_SPLIT["BIN_ARG_SPLIT<br/>hits and proteins by bin"]
    BIN_ARG_SPLIT -->|"samples with ≥ 1 hit"| ARG_FASTA_FORMATTER["ARG_FASTA_FORMATTER<br/>ARG proteins per bin"]
    ARG_FASTA_FORMATTER --> CLUSTERING["CLUSTERING<br/>MMseqs2 at four identity levels"]

    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class BIN_CONTIG_LABELS,NFCORE_PYRODIGAL,DEEPARG_CONTIGS,BIN_ARG_SPLIT,ARG_FASTA_FORMATTER,CLUSTERING opt
```

Runs with `arg_bin_clustering` and `include_binning` (a launch check requires both).

### 10. FUNCTIONAL_ANNOTATION

Two independent branches. Both need an assembly; the MAG branch also needs binning with ≥ 2
binners (Bakta annotates only Binette's quality-filtered bins).

```mermaid
flowchart TD
    Prot(["NFCORE_PYRODIGAL proteins + GFF"]) -->|contig_level_functional| EGGNOG_MAPPER_SEARCH["EGGNOG_MAPPER_SEARCH<br/>DIAMOND, --dmnd_sensmode fast"]
    EGGNOG_MAPPER_SEARCH --> EGGNOG_MAPPER_ANNOTATE["EGGNOG_MAPPER_ANNOTATE<br/>eggNOG-mapper 3.0.0-beta6"]
    Prot -->|"contig_level_functional and<br/>functional_cazy (default)"| RUN_DBCAN["RUN_DBCAN<br/>run_dbcan v5 CAZy"]
    BAMs(["counting_bam"]) --> FEATURECOUNTS_GENES
    Prot -->|"GFF; coassembly: the co-assembly's<br/>GFF for each of its samples"| FEATURECOUNTS_GENES
    Ags(["MICROBECENSUS AGS<br/>(optional, non-fatal)"]) --> AGGREGATE_FUNCTIONS
    EGGNOG_MAPPER_ANNOTATE & RUN_DBCAN & FEATURECOUNTS_GENES --> AGGREGATE_FUNCTIONS["AGGREGATE_FUNCTIONS<br/>TPM + CPGE tables<br/>(KO, COG, EC, Pfam, CAZy)"]

    Bins(["refined bins"]) -->|"mag_level_functional<br/>(include_binning, ≥ 2 binners)"| NFCORE_BAKTA_BAKTA["NFCORE_BAKTA_BAKTA<br/>one task per bin"]

    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class EGGNOG_MAPPER_SEARCH,EGGNOG_MAPPER_ANNOTATE,RUN_DBCAN,FEATURECOUNTS_GENES,AGGREGATE_FUNCTIONS,NFCORE_BAKTA_BAKTA opt
```

### 11. READ_FUNCTIONAL

One backend per run, on the clean reads; needs no assembly. Its `read_*` tables are reported
apart from the contig branch and never merged with it.

```mermaid
flowchart TD
    Clean(["clean reads"]) --> B{read_level_functional<br/>default none}
    B -->|woltka| WOLTKA_ALIGN["WOLTKA_ALIGN<br/>Bowtie2 vs WoLr2"] --> WOLTKA_CLASSIFY["WOLTKA_CLASSIFY<br/>KO, EC, COG, Pfam, MetaCyc"]
    B -->|superfocus| SUPERFOCUS["SUPERFOCUS<br/>DIAMOND or MMseqs2 vs DB_90<br/>SEED levels 1-3"]
    B -->|humann| HUMANN["HUMANN<br/>HUMAnN 4.0.0a2 + MetaPhlAn 4.1.2<br/>KO, EC, MetaCyc (RPK)"]
    WOLTKA_CLASSIFY & SUPERFOCUS & HUMANN --> AGGREGATE_READ_FUNCTIONS["AGGREGATE_READ_FUNCTIONS<br/>read_* tables, source = reads"]
    Ags(["MICROBECENSUS AGS<br/>(CPGE for woltka, humann)"]) --> AGGREGATE_READ_FUNCTIONS

    classDef opt fill:#F7F7F7,stroke:#777,stroke-width:1.5px,stroke-dasharray:5 4,color:#111
    class WOLTKA_ALIGN,WOLTKA_CLASSIFY,SUPERFOCUS,HUMANN,AGGREGATE_READ_FUNCTIONS opt
```

### 12. SOFTWARE_VERSIONS and RESULTS_SUMMARY

```mermaid
flowchart TD
    VersionFiles(["versions.yml files<br/>(local modules)"]) --> SOFTWARE_VERSIONS
    VersionTopic(["channel.topic('versions')<br/>(current nf-core modules)"]) --> SOFTWARE_VERSIONS["SOFTWARE_VERSIONS<br/>pipeline_info/software_versions.yml"]

    SOFTWARE_VERSIONS --> RESULTS_SUMMARY
    QCin(["Reads_report.csv (taxonomy's copy with a profiler)<br/>+ fastp JSON"]) --> RESULTS_SUMMARY
    Taxin(["profiler OTU / tax / read-count tables<br/>+ sylph profiles"]) --> RESULTS_SUMMARY
    ARGin(["K-MARVEL tables + its CARD dir<br/>RGI alleles + k-mer genes"]) --> RESULTS_SUMMARY
    Stage(["stage_reports, by file name:<br/>Nonpareil tables, ARGs-OAP tables,<br/>MicrobeCensus AGS, co-assembly groups,<br/>BBMap stats, contig filter summary,<br/>CheckM2 / GTDB-Tk / bin depth,<br/>GUNC maxCSS, galah clusters +<br/>CoverM abundance,<br/>contig ARG table, DeepARG mapping,<br/>bin ARG clusters, contig + read<br/>functional tables, featureCounts<br/>summaries, Bakta tsv / txt"]) --> RESULTS_SUMMARY
    User(["sample_metadata, card_prevalence,<br/>ARG priority table, watchlist,<br/>assets/report (+ content hash)"]) --> RESULTS_SUMMARY
    RESULTS_SUMMARY["RESULTS_SUMMARY<br/>results_summary (default true)"] --> Out(["00_summary/<br/>tables/, figures/, results_summary.xlsx,<br/>report/ (HTML site), results_summary.html,<br/>results_summary.pdf, README.md, LLM_GUIDE.md"])

    classDef on fill:#E8F4EC,stroke:#009E73,stroke-width:2px,color:#111
    class SOFTWARE_VERSIONS,RESULTS_SUMMARY on
```

The stage inputs are optional: a stage that did not run gives an empty list, and the summary
leaves its section out. The reads report, `software_versions.yml`, the ARG priority table, the
watchlist and `assets/report` are always given (the two tables default to files in `assets/`). The same script (`bin/results_summary.py`) also merges several finished
results directories outside the pipeline (manual, section 9, Merging Batches).

---

## Module reference

### Subworkflows
| Subworkflow | Description |
|-------------|-------------|
| `INPUT_CHECK` | Validate the samplesheet and build `[meta, reads]` |
| `PREPARE_DATABASES` | Download or format the databases the run needs (storeDir, keyed by registry key) |
| `QC` | fastp, read-count filter, single-pass phiX + host removal |
| `TAXONOMY` | Read-level profiling with sylph (default), Kraken2 + Bracken, sourmash or mOTUs |
| `ASSEMBLY` | MEGAHIT per sample or co-assembly, BBMap filter, reads → contigs alignment |
| `BINNING` | SemiBin2 / MetaBAT2 / COMEBin, Binette, CheckM2, GTDB-Tk, mode-specific reports |
| `MULTISAMPLE_COVERAGE` | Multi-sample depth columns for MetaBAT2: each sample aligned to its group's concatenated assemblies (`multisample_binning`) |
| `CONTIG_AMR_MOBILE` | AMRFinderPlus (+ argNorm), RGI, IntegronFinder, ISEScan and the metal / biocide gene search (PanRes) on the contigs or their genes, each with its flag (`amrfinderplus_prediction`, `rgi_contig_prediction`, `integronfinder_prediction`, `isescan_prediction`, `metal_biocide_contigs`, `metal_biocide_mags`) |
| `READ_METAL_BIOCIDE` | Metal and biocide resistance genes in the reads: ARGs-OAP on PanRes's metal / biocide proteins (`metal_biocide_reads`) |
| `FUNCTIONAL_ANNOTATION` | Contig branch (eggNOG-mapper v3, run_dbcan, featureCounts, TPM/CPGE tables) and MAG branch (Bakta per refined bin) |
| `READ_FUNCTIONAL` | Read-level functional profiling, one backend per run (Woltka, SUPER-FOCUS or HUMAnN) |
| `SOFTWARE_VERSIONS` | `pipeline_info/software_versions.yml` from `versions.yml` files and topic tuples |

### Databases (PREPARE_DATABASES)
| Module | Database |
|--------|----------|
| `BWAMEM3_BUILD_COMBINED` / `BOWTIE2_BUILD_COMBINED` | Combined phiX + host index for the selected `read_aligner` |
| `FORMAT_SYLPH_DB` / `FORMAT_SYLPH_TAXONOMY` | sylph database and sylph-tax metadata of the same release (`sylph_db`, default `gtdb_r232`) |
| `FORMAT_KRAKEN_DB` | Kraken2 database (`kraken2_db`, default `standard-8`) |
| `FORMAT_MOTUS_DB` | mOTUs marker gene database (`motus_db`, `v4.1`) |
| `SOURMASH_TAX_PREPARE` | sourmash lineages → `taxonomy.sqldb` |
| `RGI_LOAD` / `RGI_LOAD_WILDCARD` | CARD (+ WildCARD k-mers) for RGI on the reads; CARD alone for RGI on the contigs |
| `FORMAT_KMARVEL_DB` | CARD protein models and BLAST index for K-MARVEL |
| `FORMAT_CHECKM2_DB` / `DOWNLOAD_GTDBTK_DB` | CheckM2 and GTDB-Tk databases |
| `FORMAT_GUNC_DB` | GUNC reference (`gunc_db`, default `progenomes_2.1`) |
| `DOWNLOAD_DEEPARG_DB` | DeepARG database |
| `FORMAT_METABULI_DB` | Metabuli database (`metabuli_db`, default `refseq_standard`) with its taxdump |
| `FORMAT_GENOMAD_DB` | geNomad database v1.9 |
| `FORMAT_CHECKV_DB` | CheckV database v1.5 |
| `FORMAT_AMRFINDERPLUS_DB` | AMRFinderPlus database, a pinned NCBI version (`amrfinderplus_db`, default `2026-10-29.1`), indexed |
| `FORMAT_PANRES_DB` | PanRes 3.0.0 (`panres_db`, default `v3.0.0`): the sequence and annotation files of its Zenodo record, each checked by md5 |
| `PANRES_METAL_BIOCIDE` | The metal and biocide resistance proteins of PanRes (748 in 3.0.0) with their class and compounds, from the stored files or `custom_panres_db` |
| `FORMAT_EGGNOG_DB` / `FORMAT_DBCAN_DB` / `FORMAT_COG_DB` | eggNOG 7, dbCAN, NCBI COG definitions |
| `FORMAT_BAKTA_DB` | Bakta database |
| `FORMAT_WOLTKA_DB` / `FORMAT_SUPERFOCUS_DB` / `FORMAT_HUMANN_DB` | Read functional backends' databases |

### Quality control (QC)
| Module | Description |
|--------|-------------|
| `NFCORE_FASTP` / `NFCORE_FASTP_SINGLETON` | Quality filtering and adapter trimming (nf-core fastp; paired + singleton reads) |
| `QFILTER` | Read counts after fastp; samples below `min_read_sample` are dropped |
| `BWAMEM3_DECONTAMINATE` / `BOWTIE2_DECONTAMINATE` | Single-pass phiX + host removal (bwa-mem3 by default) |
| `COUNT_READS` | Read counting when `quality_control` is false |
| `READS_REPORT` | `Reads_report.csv` and the reads-per-step figure |
| `NONPAREIL` | Nonpareil k-mer coverage curve of R1 of the clean reads and its fit (coverage, diversity Nd, read pairs for 95 % coverage; `nonpareil`) |

### Taxonomic profiling (TAXONOMY)
| Module | Description |
|--------|-------------|
| `SYLPH_PROFILE` / `SYLPH_TAXPROF` | sylph containment-ANI profile (`-u`) and sylph-tax lineages |
| `KRAKEN2` / `BRACKEN` | Kraken2 classification and Bracken abundance (nf-core) |
| `SOURMASH` | sourmash gather + taxonomy |
| `MOTUS_PROFILE` | mOTUs 4.1 marker-gene profile (counts, relative abundance, marker gene cluster table) |
| `TAXONOMY_REPORT` | Classified fraction added to the read report |
| `TAXONOMY_PHYLOSEQ` / `PHYLOSEQ_CONVERTER` | Phyloseq-style tables and figures; optional R object (`create_phyloseq_rds`) |

### Read-level ARG
| Module | Description |
|--------|-------------|
| `ARGS_OAP` / `ARGS_OAP_REPORT` | ARGs-OAP stage one + two against SARG (copies per cell, per 16S, ppm) and run-level tables |
| `METAL_BIOCIDE_READ_DB` | PanRes's metal / biocide proteins as an ARGs-OAP custom database (`args_oap make_db`) with its structure file, once per run |
| `METAL_BIOCIDE_READS` | ARGs-OAP 4.0.0 stage one + two on a sample's clean reads against that database, defaults; with the SARG run's `metadata.txt` stage one runs with `--skip` |
| `METAL_BIOCIDE_READ_REPORT` | Run-level tables: reads, copies per cell and per 16S per sample and PanRes protein, and the per-sample read, 16S and cell estimates with the outcome |
| `ARGNORM_SARG` | argNorm: each ARGs-OAP hit's SARG sequence mapped to a CARD ARO (with the RGI cut-off and drug classes) |
| `RGI_BWT` / `RGI_KMER` / `RGI_REPORT` | RGI bwt (KMA) against CARD, pathogen-of-origin k-mers, summary report |
| `KMARVEL` / `KMARVEL_REPORT` | K-MARVEL read-level CARD ARG assembly and its matrices |

### Assembly (ASSEMBLY)
| Module | Description |
|--------|-------------|
| `BBNORM` | Optional normalization of MEGAHIT's input (`assembly_read_reduction normalize`) |
| `MEGAHIT` | De novo assembly (per sample or co-assembly) |
| `BBMAP` | Contig length filter (`bbmap_length`, 1000) and contig statistics |
| `BWAMEM3_INDEX` + `BWAMEM3_SAMTOOLS` / `BOWTIE2_SAMTOOLS` | Reads → contigs alignment, per sample (per `read_aligner`) |
| `NFCORE_SAMTOOLS_MERGE` | Pooled co-assembly BAM from the per-sample BAMs |
| `CONTIG_FILTER_SUMMARY` | Samples whose contigs were all filtered out |

### Binning (BINNING)
| Module | Condition | Description |
|--------|-----------|-------------|
| `SEMIBIN` | `semibin` in `binners` (default) | SemiBin2 (pre-trained `global` model under co-assembly) |
| `CALCULATE_DEPTH` | always | jgi contig depths (one column per sample under co-assembly): MetaBAT2's input and the MAG depth |
| `METABAT2` | `metabat2` in `binners` | MetaBAT2 |
| `COMEBIN` | `comebin` in `binners` | COMEBin, CPU only |
| `BINETTE` | ≥ 2 binners | Refinement, with CheckM2 of the raw and refined bins |
| `CHECKM2_BATCH` | 1 binner | CheckM2 of the binner's bins |
| `GTDB_TK_BATCH` | always | GTDB-Tk classification of every sample's bins in one run |
| `BIN_QUALITY_REPORT` / `BIN_TAX_REPORT` | `assembly` mode | Quality and taxonomy reports |
| `BIN_DEPTH` | always (a refined bin set) | MAG depth per sample: the length-weighted mean of its contigs' jgi depths |
| `BIN_SUMMARY` | `coassembly` mode | Bin summary (quality, taxonomy, depth per sample) |
| `GUNC_RUN` | `gunc_prediction` | GUNC chimerism check of each assembly's refined bins (called from `main.nf`) |
| `GALAH_CLUSTER` | `dereplicate_mags` | galah dereplication of every assembly's refined MAGs, representative by completeness − 5 × contamination (called from `main.nf`) |
| `COVERM_GENOME` | `dereplicate_mags` | CoverM genome abundance of the representatives in each sample (called from `main.nf`) |
| `MULTISAMPLE_CONCAT` | `multisample_binning` | A group's assemblies in one FASTA, contigs named `<sample>:<contig>` |
| `MULTISAMPLE_BWAMEM3_INDEX` / `MULTISAMPLE_BWAMEM3_SAMTOOLS` | `multisample_binning` | bwa-mem3 index of the concatenation; each sample of the group aligned to it (the per-sample alignment's filters) |
| `MULTISAMPLE_CALCULATE_DEPTH` | `multisample_binning` | jgi depths of the concatenation, one column per sample of the group |
| `MULTISAMPLE_SPLIT_DEPTH` | `multisample_binning` | The concatenation's depth table split per assembly: MetaBAT2's input |

### Contig taxonomy, contig and bin ARGs
| Module | Description |
|--------|-------------|
| `NFCORE_PYRODIGAL` | Shared gene calling on the contigs (nf-core; feeds DeepARG, AMRFinderPlus, RGI, the metal / biocide search, the bin-level split and the functional branch) |
| `DEEPARG_CONTIGS` | DeepARG on an assembly's proteins, one run per assembly |
| `ARGNORM_DEEPARG` | argNorm: each DeepARG hit's best hit mapped to a CARD ARO (with the RGI cut-off and drug classes) |
| `NFCORE_AMRFINDERPLUS_RUN` | AMRFinderPlus 4.2.7 on an assembly's contigs, proteins and GFF (nf-core, patched for combined mode; `--plus`) |
| `ARGNORM_AMRFINDERPLUS` | argNorm: each AMRFinderPlus row mapped to a CARD ARO |
| `RGI_MAIN` | RGI 6.0.8 (`rgi main`, protein mode, BLAST) on an assembly's Pyrodigal proteins against CARD: Perfect and Strict hits |
| `NFCORE_INTEGRONFINDER` | IntegronFinder 2.0.5 on an assembly's contigs (nf-core; default mode, one CPU) |
| `DIAMOND_PANRES` | DIAMOND 2.1.13 `blastp --very-sensitive` of an assembly's Pyrodigal proteins against PanRes's metal / biocide proteins |
| `METAL_BIOCIDE_GENES` | Per assembly: each gene's best PanRes hit at `metal_biocide_min_identity` / `metal_biocide_min_coverage`, joined with AMRFinderPlus's stress genes of subtype METAL or BIOCIDE; identity-band counts |
| `METAL_BIOCIDE_CONTIG_REPORT` | Run-level table of the metal / biocide genes with their bin, geNomad call, integron, nearest IS element and the ARG genes of the contig, from the tools that ran |
| `METAL_BIOCIDE_MAG_REPORT` | With `metal_biocide_mags`: the rows of that table whose contig is in a refined bin (`Mag_metal_biocide_genes.tsv`) and the genes per bin and class (`Mag_metal_biocide_counts.tsv`); no search |
| `ARG_CONTIG_SUBSET` | The contigs of an assembly with a DeepARG hit or an AMRFinderPlus AMR row (ISEScan's input without `metal_biocide_contigs`) |
| `ISESCAN_CONTIG_SUBSET` | With `metal_biocide_contigs`, in `ARG_CONTIG_SUBSET`'s place: those contigs plus the ones with a metal / biocide gene, and the list of why each was chosen (`<assembly>.isescan_contigs.tsv`) |
| `NFCORE_ISESCAN` | ISEScan 1.7.3 on an assembly's ARG-bearing contigs (and, with `metal_biocide_contigs`, those with a metal / biocide gene) (nf-core) |
| `METABULI_CLASSIFY` | Per-contig taxonomy with Metabuli |
| `NFCORE_SAMTOOLS_INDEX` | BAM index for BlobTools |
| `BLOBTOOLS_NODESDB` / `BLOBTOOLS` / `BLOBPLOT` | BlobTools nodesDB (once), tables from Metabuli's hits, phylum blob plot |
| `NFCORE_GENOMAD_ENDTOEND` | geNomad plasmid / virus / provirus calls |
| `CHECKV_ENDTOEND` | CheckV quality of geNomad's virus contigs and proviruses (`checkv_prediction`) |
| `BIN_CONTIG_LABELS` | Contig → refined bin (the report adds the bin's GTDB-Tk classification) |
| `ARG_CONTIG_LEVEL_REPORT` / `ARG_BLOBPLOT` | `Contig_tax_and_arg_prediction.tsv` and the ARG blob plot |
| `BIN_ARG_SPLIT` / `ARG_FASTA_FORMATTER` / `CLUSTERING` | DeepARG hits split by bin, ARG proteins per bin, MMseqs2 clusters |

### Functional annotation
| Module | Condition | Description |
|--------|-----------|-------------|
| `MICROBECENSUS` | `microbecensus` and a functional branch | Average genome size and genome equivalents (non-fatal) |
| `EGGNOG_MAPPER_SEARCH` / `EGGNOG_MAPPER_ANNOTATE` | `contig_level_functional` | eggNOG-mapper v3, two stages |
| `RUN_DBCAN` | `contig_level_functional` and `functional_cazy` | run_dbcan v5 CAZy annotation |
| `FEATURECOUNTS_GENES` | `contig_level_functional` | Per-gene read counts, per sample |
| `AGGREGATE_FUNCTIONS` | `contig_level_functional` | Study-level TPM / CPGE tables |
| `NFCORE_BAKTA_BAKTA` | `mag_level_functional` | Bakta per refined bin (nf-core) |
| `WOLTKA_ALIGN` / `WOLTKA_CLASSIFY` | `read_level_functional woltka` | Bowtie2 vs WoLr2, Woltka classification |
| `SUPERFOCUS` | `read_level_functional superfocus` | SUPER-FOCUS vs DB_90 |
| `HUMANN` | `read_level_functional humann` | HUMAnN 4 with MetaPhlAn prescreen |
| `AGGREGATE_READ_FUNCTIONS` | `read_level_functional != 'none'` | Study-level `read_*` tables |

### Run summary
| Module | Description |
|--------|-------------|
| `RESULTS_SUMMARY` | `00_summary/`: tables, Excel workbook, figures, multi-page HTML report, PDF, README and LLM guide |

---

## Output structure

Every stage publishes into a numbered folder of `--output` (`01_quality_control/` ...
`07_functional_annotation/`), next to `00_summary/` and `pipeline_info/`; databases go to
`--databases_dir`. The full tree, and what each file holds: the manual,
[section 7](manual.md#7-outputs-and-how-to-read-them).

---

## Execution modes

### Default run
QC (fastp + bwa-mem3 decontamination, Nonpareil coverage) → sylph taxonomy → per-sample assembly (MEGAHIT +
BBMap filter) → run summary. Binning, ARG prediction and functional annotation are off by
default; for the full pipeline add their flags, for example
`--include_binning true --binners semibin,metabat2 --args_oap_prediction true --rgi_prediction true --kmarvel_prediction true --contig_tax_and_arg true --contig_level_functional true`.

### QC + taxonomy only
```bash
--assembly_mode none
```

### Assembly + binning
```bash
--taxonomic_profiler none --include_binning true
```

### Co-assembly
```bash
--assembly_mode coassembly
```

### Binning with Binette refinement (≥ 2 binners)
```bash
--include_binning true --binners semibin,metabat2
# or all three (COMEBin is slow on CPU):
--include_binning true --binners semibin,metabat2,comebin
```
