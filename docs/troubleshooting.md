# Troubleshooting Guide

This guide covers common issues and solutions when running BugBuster.

## Table of Contents

- [Installation Issues](#installation-issues)
- [Input/Samplesheet Errors](#inputsamplesheet-errors)
- [Resource Errors](#resource-errors)
- [Container Issues](#container-issues)
- [ARG Prediction Issues](#arg-prediction-issues)
- [Functional Annotation Issues](#functional-annotation-issues)
- [Database Issues](#database-issues)
- [Taxonomy and Contig Classification Issues](#taxonomy-and-contig-classification-issues)
- [Decontamination Issues](#decontamination-issues)
- [Cloud Execution Issues](#cloud-execution-issues)
- [Output Issues](#output-issues)
- [Debug Mode](#debug-mode)
- [Quick Fixes Checklist](#quick-fixes-checklist)
- [Getting Help](#getting-help)

---

## Installation Issues

### Nextflow version too old

**Error** (shown here for Nextflow 25.04.8; the version in brackets is the one you run):
```
Failed requirement - Plugin nf-schema@2.7.3 requires Nextflow version >=25.10.0 (current 25.04.8)
```

**Solution:**
```bash
# Update Nextflow
nextflow self-update

# Or install specific version
curl -s https://get.nextflow.io | bash
./nextflow self-update
```

### Java not found

**Error:**
```
ERROR: Cannot find Java or it's a wrong version
```

**Solution:**
```bash
# Nextflow 25.10 needs Java 17 to 25, Nextflow 26.04 Java 17 to 26
sudo apt-get install openjdk-17-jdk

# Or use SDKMAN
curl -s "https://get.sdkman.io" | bash
sdk list java              # pick a Temurin build from 17 to 25 (26 with Nextflow 26.04)
sdk install java <version>
```

---

## Input/Samplesheet Errors

### Invalid samplesheet format

**Error** (one of):
```
Invalid samplesheet header in samplesheet.csv: no sample column (header: sample_id,r1,r2,s). The header must be sample,r1,r2,s (lower case): ...
Invalid samplesheet: 'sample' column is empty for row: [...]
Invalid samplesheet: 'r1' column is empty for sample: sample1
Invalid samplesheet: 'r2' column is empty for sample: sample1. The pipeline needs paired-end reads (r1 and r2); ...
Invalid samplesheet: r1 and r2 are the same file for sample 'sample1': /path/to/sample1_R1.fastq.gz
```

**Solution:**
1. Ensure CSV has header: `sample,r1,r2,s` (lower case)
2. Give every sample both mates (`r1`, `r2`): single-end data is not supported; `s` is
   only for the singleton reads of a paired library
3. Check for extra spaces or special characters
4. Check every path (the path rules: [Samplesheet Format](manual.md#samplesheet-format) and
   [Input Requirements](manual.md#input-requirements) in the manual)
5. Validate with:
   ```bash
   head -5 samplesheet.csv
   ```

### Files not found

**Error** (a path in the samplesheet does not exist; the run stops at launch):
```
ERROR ~ No such file or directory: /path/to/sample1_R1.fastq.gz
```
or, for a file with another extension:
```
Invalid R1 file extension for sample 'sample1': sample1_R1.fastq.bz2. Must be one of: .fastq, .fq, .fastq.gz, .fq.gz
```

**Solution:**
1. Check the path and its permissions: `ls -la /path/to/sample1_R1.fastq.gz`. A
   relative path is read from the directory you launch Nextflow in; the path rules are
   under [Samplesheet Format](manual.md#samplesheet-format) in the manual
2. Recompress other formats (`.bz2`, `.zst`) to `.gz`

### Invalid sample name

**Errors:**
```
Invalid sample name '...': use only letters, digits, underscore, dot or hyphen, starting with a letter or digit
Invalid sample name(s) in <samplesheet>: '001' (table readers take it for a number); 'NA' (table readers take it for a missing value); ...
--coassembly_group_by site: the value '1' gives the label '1', which cannot be the id of a co-assembly: table readers take it for a number. ...
```

**Cause:** sample names become file and directory names, and they are read
back from the pipeline's tables. Table readers (pandas, R) turn a name that
looks like a number or a missing value into something else (`001` becomes `1`,
`NA` an empty cell), so that sample would lose its rows in the merged tables;
`__` separates the sample from the bin name when GTDB-Tk classifies all bins
together (so a name may not hold `__` or end in `_`); `coassembly` and `multisample` name the pipeline's own pooled
co-assembly and multi-sample group. The second message lists every such name
with its reason; the third is the same rule for a `--coassembly_group_by` or
`--multisample_group_by` value, whose label is the id of its co-assembly or
group.

**Solution:**
- Use only `A-Za-z0-9`, `_`, `.` or `-`, starting with a letter or digit
- Replace spaces with underscores
- Give a number-like name a letter (`S001` for `001`, `site1` for `1`); rename
  `NA`, `NaN`, `null`, `None`, `N/A`, `inf`, `infinity`, `true`, `false` (any
  case), `coassembly` and `multisample`; replace `__` with `_` and drop a
  trailing `_`
- Rename the sample in `--sample_metadata` too, and the group value in the
  column you group by

### Unrecognised parameter

**Error:**
```
* --<name>: expected type: ... (unrecognised parameter)
```
or a validation error naming a parameter you passed.

**Solution:**
- Parameters are validated against `nextflow_schema.json` at startup; any parameter the pipeline does not declare aborts the run
- Check the spelling against [`parameters.md`](parameters.md)
- If you are following instructions written for an older release, the parameter may have been removed or renamed (e.g. `--kraken_db_used`, `--sourmash_db_name`, `--validationShowHiddenParams`, `--enable_work_cleanup`, and all `--mmseqs_*` parameters no longer exist; `--bbmap_lenght` is now `--bbmap_length`; `--custom_phiX_index` and `--custom_bowtie_host_index` were replaced by `--custom_decontamination_index` / `--custom_phiX_fasta` / `--custom_host_fasta`)

### `--<option> false` is ignored, or a launch check fires for an option you turned off

**Symptoms (older pipeline versions on Nextflow 26.04 or newer):** a branch runs although
you passed `--<option> false`, or the launch fails with a dependency check such as
`--include_binning requires an assembly` for an option you set to `false`; a numeric option
such as `--min_read_sample 1000` fails with `Cannot compare java.lang.Integer ... with
java.lang.String`.

**Cause:** since Nextflow 26.04 every command-line parameter reaches the pipeline as text
(`false` is the string `"false"`), and the parameter schema check does not convert it. Nextflow
25.10 still converted these values itself.

**Solution:** fixed in the current release, which reads every on/off option and numeric
comparison in a way that works on both Nextflow versions. On an older release, omit the flag
instead of passing `false` (all on/off options except `--quality_control`, `--nonpareil`, `--microbecensus`,
`--functional_cazy`, `--rgi_include_wildcard`, `--results_summary` and `--azure_delete_pools`
are off by default),
or set the values in a `-params-file` YAML, where `false` and numbers keep their types.

---

## Resource Errors

### Out of memory: a task fails with exit status 137

**Error** (Nextflow's message; the process name and tag are those of the failed task):
```
Process `QC:BWAMEM3_DECONTAMINATE (sample1)` terminated with an error exit status (137)
```
Exit status 137 means the task was killed, usually by the container engine or the
scheduler for using more memory than it requested.

**Solution:**
1. Increase memory limits:
   ```bash
   nextflow run main.nf --max_memory '256.GB' ...
   ```

   Co-assembly MEGAHIT already requests 6 GB per GB of gzipped pooled reads
   (at least 72 GB), but every request is capped by `--max_memory` (default
   128 GB): for a large co-assembly, raise it to the node's RAM first.
   `--megahit_min_count 3` lowers MEGAHIT's graph-build memory (17 % in the
   assembly benchmark, for 5 % less assembled sequence), and
   `--assembly_read_reduction normalize` shrinks the assembler input.

2. For specific processes, put the setting in a config file and pass it with
   `-c custom.config` (requests above `--max_memory` are still capped by it):
   ```groovy
   process {
       withName: 'MEGAHIT' {
           memory = '128.GB'
       }
   }
   ```

3. Use a larger instance type (cloud) or node (HPC)

A process that runs out of memory is retried twice with more memory each time
(exit statuses 130-145 and 104). MEGAHIT reports running out of memory as 137
too (`bin/megahit_run.sh`), and its graph build is held to 90% of the task
memory. MEGAHIT takes the minimum a step needs even above that budget, so a
deep co-assembly can still need a larger request: its log
(`<work dir>/coassembly_assembly/log`, or `<group>_assembly/log` with
`--coassembly_group_by`) gives each step's "Minimum memory
required" in bytes.

The heaviest functional-annotation steps are `EGGNOG_MAPPER_SEARCH` (~80 GB peak
on a real co-assembly; it requests 96 GB on the first attempt), `WOLTKA_ALIGN` (≥ 68 GB,
see below) and `HUMANN` (~23.5 GB per sample). Observed requirements per step are
listed under [Functional annotation branches](manual.md#functional-annotation-branches)
in the manual.

### KRAKEN2 is killed (exit 137), or runs for hours, with a large Kraken2 database

**Cause:** Kraken2 needs the database's `hash.k2d` in memory. `KRAKEN2` requests
1.1 × the size of `hash.k2d` + 2 GB (at least 72 GB): 116 GB for the 2026
standard database (`hash.k2d` 103 GB). Every request is capped by
`--max_memory` (128 GB by default), and the cap does not make a larger database
fit: below about 1.1 × `hash.k2d` the task is killed for memory, and with
memory mapping (below) it slows to a crawl instead, because the database is
read again from disk over and over.

Check the size with `ls -lh <database>/hash.k2d`.

**Solution** when `--max_memory` (or the machine) is smaller than that:
1. Use a database that fits: `--kraken2_db standard-8` (7.5 GB), or another
   size-capped Kraken2 index through `--custom_kraken_db`
2. Use another profiler: `--taxonomic_profiler sylph` (the default) or
   `sourmash`
3. Run on a node with more memory and raise `--max_memory` to match (see
   [the limits section](#process-requirement-exceeds-available-cpus-or-memory-or-raised-limits-seem-ignored))

`KRAKEN2` runs Kraken2 with `--memory-mapping`: it reads `hash.k2d` through the
page cache instead of loading it first, which on a 10 M read-pair sample took
3 min instead of 10 (2 min instead of 7 when the database was already cached),
with the same report. The page cache counts against the task's memory, so this
does not lower the memory a task needs. If the database sits on a network
filesystem and `KRAKEN2` is slower than expected, load it into memory instead
with a `-c` config:
```groovy
process {
    withName: '.*:KRAKEN2' {
        ext.args = { "--confidence ${params.kraken_confidence}" }
    }
}
```

### Out of disk space

**Error:**
```
No space left on device
```

The tasks that finished before the error are still in the work directory, and `-resume`
reuses them once there is space again. Do not run `nextflow clean -f` first: it deletes
exactly those tasks (see [the next entry](#resume-not-working-or-freeing-space-safely-nextflow-clean)).

**Solution:**
1. Free space without touching this run's work directory: delete the work directories of
   other runs whose results are final, or their tasks with
   `nextflow clean -f -before <this run's name>` (run names: `nextflow log`; see the next
   entry for what it keeps). Then re-run the same command with `-resume`.

2. If the filesystem is too small for the run, start it again with the work directory on a
   larger one:
   ```bash
   nextflow run main.nf -work-dir /scratch/work ...
   ```
   This run starts from scratch: a work directory copied to another place is not resumed
   (task directories refer to each other by absolute path).

3. Run fewer tasks at once (lower `--max_cpus` with the local executor) or split the
   samples into batches; see [`DISK_OPTIMIZATION.md`](DISK_OPTIMIZATION.md#running-with-limited-disk-space).

Note that `cleanup = true` (the `low_disk` profile) does not help with this error: it
deletes the work directory only after the run succeeds, so peak usage during the run is
unchanged.

### Resume not working, or freeing space safely (`nextflow clean`)

**What `-resume` needs.** A task is reused when its work directory is still there and its
inputs, parameters and script are unchanged (input files are matched by path and size).
So `-resume` needs:
- the same launch directory (it holds the run history and task cache in `.nextflow/`) and
  the same `-work-dir`;
- the work directories of the finished tasks. A completed `low_disk` run has deleted them
  (an interrupted or failed one has not), and a work directory copied to another place is
  not resumed.

`nextflow log` lists the runs; `nextflow log <run name> -f name,status` shows which tasks
of a run were taken from the cache (`CACHED`).

**What `nextflow clean` deletes.** Without a run name, `nextflow clean -f` deletes the work
directories of the tasks the **last run executed**. Tasks it took from the cache, and the
tasks of earlier runs, stay. After a failed or interrupted run, these are the finished
tasks that `-resume` would reuse, so the next run repeats them. Use it only for a run you
will not resume. Other forms:
- `nextflow clean -n ...` lists what the same command would delete, without deleting it;
- `nextflow clean -f <run name>` cleans one run, and `-before <run name>` or
  `-but <run name>` the runs before it or all others. Each keeps the tasks that a later
  run reused, so the work of a run you resumed survives the cleaning of the runs it came
  from;
- once a run's results are final and you will not resume or extend it, deleting its whole
  work directory frees everything, including task directories no run recorded (a task
  started just before an interruption). The `low_disk` profile does this after a
  successful run.

### Process timeout

**Error** (local executor; the time in brackets is the task's limit). On a cluster the
scheduler stops the job instead, and the task fails with the scheduler's exit status:
```
Process exceeded running time limit (<time>)
```

**Solution:**
1. Increase time limits:
   ```bash
   nextflow run main.nf --max_time '480.h' ...
   ```

2. For specific processes:
   ```groovy
   process {
       withName: 'GTDB_TK.*' {
           time = '168.h'
       }
   }
   ```

With the local executor, a task killed at its time limit can instead fail with
`process hasn't exited` (`java.lang.IllegalThreadStateException` in `.nextflow.log`), and its
`.exitcode` is 143 (written after the kill). Nextflow then has no exit status for the task, so
the error strategy stops the run instead of retrying it with more time. Compare the task's
start and end times with its `time` setting; if they match, raise `time` for that process as
above and `-resume`.

### SLURM: a job fails, or is killed at its time limit

**Symptom:** a task fails under `-profile slurm` with an exit status from the scheduler,
or waits in the queue for a long time.

**Solution:**
1. Find the task in `.nextflow.log` (`grep -A5 "Error executing process" .nextflow.log`)
   and look at its work directory: `.command.err`, `.command.log` and `.exitcode`. The
   SLURM job id is in the log; `sacct -j <job id> --format=JobID,State,Elapsed,MaxRSS,ReqMem`
   shows whether SLURM stopped it for time or memory, and `squeue -u $USER` what is still
   queued.
2. Each task asks for the time of its resource label, 4 h, 8 h, 24 h or 72 h (48 h for
   the large database downloads), times the attempt, capped by `--max_time` (240 h by default): a retried task gets more time. To
   give one process more from the start, set `time` in its
   `withName` block of a `-c` config (see [Process timeout](#process-timeout)).
3. **A job stays pending** (`squeue -u $USER`, last column). `PartitionTimeLimit`: it asks for
   more time than its partition allows, and will never start; set `--max_time` to the
   partition's limit or give a longer one with `--slurm_queue_long`, then stop the run and
   `-resume`. `PartitionConfig`, `ReqNodeNotAvail` or a refusal
   (`Requested node configuration is not available`): no node has the CPUs or memory; lower
   `--max_cpus` / `--max_memory`. `Priority` and `Resources` are the normal queue.
4. **`sbatch` refuses the job**: `invalid partition specified` means a `--slurm_queue*` name is
   wrong (`sinfo -s` lists them); `Invalid account or account/partition combination` needs
   `--slurm_account`; a site that asks for a QOS or another option takes it from
   `--slurm_cluster_options`.
5. **`terminated for an unknown reason`**: the job ended without an exit status, because its node
   failed or SLURM killed the whole job (preemption, memory). The task is retried up to two times;
   `sacct` shows the reason. A run that hits this again and again for one process needs more
   memory for it.
6. **`mktemp: failed to create ... No such file or directory`** in a container: the site's
   `TMPDIR` is not mounted. `-profile slurm` mounts it; a configuration of your own must add
   it to the engine's `runOptions`.
7. The `--slurm_*` parameters are listed in
   [Cloud & HPC Profile Parameters](parameters.md#cloud--hpc-profile-parameters), and the
   [deployment guide](deployment.md#hpc-clusters-slurm) goes through a cluster run step by step.

### Work directory not empty after a successful `low_disk` run

**Cause:** the run was resumed. The `low_disk` profile's cleanup deletes only the tasks
the final run executed; tasks reused from the cache, and tasks aborted by the earlier
interruption, remain.

**Solution:** delete the work directory once you no longer need to resume. A completed
`low_disk` run cannot be resumed anyway (its own tasks are gone), so re-running it with a
changed option recomputes everything; see
[`DISK_OPTIMIZATION.md`](DISK_OPTIMIZATION.md#the-low_disk-profile).

### "Process requirement exceeds available CPUs" (or memory), or raised limits seem ignored

**Error:**
```
Process requirement exceeds available CPUs -- req: 8; avail: 2
```
(`Task requirement exceeds ...` on Nextflow 26.10 or later.)

**Cause:** With the local executor, `--max_cpus`/`--max_memory` set two things: the cap on
every task, and the run's machine-wide CPU and memory pool. The pool is fixed before a `-c`
config file is read. A `-c` file that raises `max_*` in `params {}` lifts the per-task caps
but leaves the pool at the profile's values, so a task bigger than the pool cannot be
scheduled, and the run stops at the first such task. After `-profile test`, the pool is
2 CPUs / 6 GB.

**Solution:** either pass the limits on the command line or in a `-params-file` (these set
both), or add an `executor` block to the `-c` file:
```bash
nextflow run main.nf -profile test,docker --max_cpus 32 --max_memory 256.GB --max_time 48.h ...
```
```groovy
// my_config.config, passed with -c
params   { max_cpus = 32; max_memory = '256.GB'; max_time = '48.h' }
executor { $local { cpus = 32; memory = '256.GB' } }
```
The pool is set under `$local`. A file written for an earlier version, with
`executor { cpus = 32; memory = '256.GB' }`, no longer changes it: add `$local`.

### The assembly (MEGAHIT) starts hours after the run, while read-level steps run

**Symptom:** with the local executor, `MEGAHIT` sits in the queue (`nextflow log`, or
the console's process lines with 0 of 1 done) while ARGs-OAP, RGI, K-MARVEL, Woltka or
HUMAnN tasks run, and everything after the assembly (binning, contig and MAG steps)
starts late.

**Cause:** the local executor has no priorities. It starts any queued task that fits in
the free CPUs and memory, so a task asking for 16 CPUs (`MEGAHIT`, `WOLTKA_ALIGN`,
`HUMANN`, `EGGNOG_MAPPER_SEARCH`) starts only when 16 CPUs are free at once, while 2-8
CPU tasks take the CPUs freed in between. In a pool with room for one 16-CPU task, such
as 28 CPUs, the read-level 16-CPU tasks queued first run one after another ahead of
`MEGAHIT`: in a 28-CPU, 500 GB test run with Woltka on, the two co-assemblies started
about 2.5 h late. Nothing is wrong with the results; only the wall time grows.

**Solution:** give the pool room for two 16-CPU tasks (`--max_cpus 32` or more, 40 with
the 2-8 CPU read-level tasks beside them) on a machine that has them. Otherwise lower
the CPUs of a read-level 16-CPU step in a `-c` file, so `MEGAHIT` fits beside it, at
the cost of a longer step:

```groovy
process {
    withName: 'WOLTKA_ALIGN' { cpus = 8 }
}
```

Lowering memory does not help here: the CPUs are what a 16-CPU task waits for.

### A local run stops making progress: no task runs, none is submitted, no error

**Symptom:** with the local executor, the console and `.nextflow.log` show no new task for
a long time, no task process or container is running, tasks are still pending, and there
is no error.

**Cause:** a defect of Nextflow's local executor, seen on 25.10 and 26.04 and not on 26.10
(36 test runs): its count of free CPUs and memory can end up wrong, and a task that asks
for the whole pool then waits for ever.

**Solution:** stop the run (Ctrl-C, or `kill` the Nextflow process) and start the same
command again with `-resume`. Nothing is lost: finished tasks are taken from the cache.

A run in which other tasks are still running is not stuck: a large task may be waiting for
its CPUs (previous entry).

---

## Container Issues

### Docker permission denied

**Error:**
```
permission denied while trying to connect to the Docker daemon
```

**Solution:**
```bash
# Add user to docker group
sudo usermod -aG docker $USER

# Log out and back in, or run:
newgrp docker
```

### Singularity image pull failed

**Error:**
```
FATAL: Unable to pull docker://quay.io/biocontainers/...
```

**Solution:**
1. Check network connectivity
2. Set cache directory:
   ```bash
   export SINGULARITY_CACHEDIR=/path/to/cache
   export NXF_SINGULARITY_CACHEDIR=/path/to/cache
   ```

3. Increase pull timeout in config:
   ```groovy
   singularity {
       pullTimeout = '60 min'
   }
   ```

### "Cannot enable more than one container engine"

**Error:** the run stops at once, before the pipeline prints anything:
```
Cannot enable more than one container engine -- Choose either one of: docker, singularity
```

**Cause:** the profiles of the run turn on two engines:
- `-profile docker,slurm`, `podman,slurm` or `apptainer,slurm` on Nextflow 26.04 or later. The
  `slurm` profile turns singularity on, and these versions apply the profiles in the order you
  write them, so the engine named first is not turned off.
- A cloud profile (`aws`, `gcp`, `azure`) with `singularity`, `apptainer` or `podman`. The cloud
  batch services run the tasks in Docker containers, and these profiles turn docker on.

**Solution:** name `slurm` first (`-profile slurm,apptainer`); `-profile slurm` alone runs
singularity. On a cloud, use the cloud profile alone or with `docker` (`-profile aws,docker`).

### Container not found

**Error:**
```
Unable to find image 'container:tag' locally
```

**Solution:**
1. Check internet connectivity
2. Pull the image by hand to see the registry's own error. Copy the full image URI from
   the process's `container` line (`modules/local/<tool>/main.nf` or
   `modules/nf-core/<tool>/main.nf`; where the line holds two URIs, the first is used
   under singularity/apptainer and the second under docker/podman). A `container`
   setting in the process's `withName` block of `config/modules.config` takes precedence
   over the module's line. For fastp, for example:
   ```bash
   docker pull community.wave.seqera.io/library/fastp:1.4.0--df415eab5e33cb11
   ```

3. Behind a firewall or proxy, allow the registries the images come from: `quay.io`,
   `community.wave.seqera.io` and `community-cr-prod.seqera.io` (Seqera Containers),
   `depot.galaxyproject.org` (singularity images), `ghcr.io`, `docker.io` and
   `data.cgmlab.org` (the eggNOG-mapper image under singularity/apptainer)

### eggNOG-mapper image cannot be pulled under docker/podman

**Error:** `EGGNOG_MAPPER_SEARCH` or `EGGNOG_MAPPER_ANNOTATE` fails before
running, with `denied`, `unauthorized` or `manifest unknown` for
`ghcr.io/gene2dis/bugbuster-eggnog-mapper`.

**Cause:** eggNOG-mapper 3.0.0-beta6 has no official docker image, so under
docker/podman (and the docker-based cloud profiles) the contig branch uses an
image of the same version built by this pipeline and hosted on GitHub's
container registry. The pull fails if the machine cannot reach `ghcr.io`, or if
a registry login for another account is cached and rejected.

**Solution:** check that `docker pull ghcr.io/gene2dis/bugbuster-eggnog-mapper@<digest>`
(digest from `modules/local/eggnog_mapper_search/main.nf`) works on the machine
running the tasks; the image is public, so no login is needed (`docker logout ghcr.io`
clears a stale one). Offline hosts can load the image from a saved archive
(`docker save` / `docker load`). Alternatively run with `-profile apptainer` or
`-profile singularity`, which use the official eggNOG-mapper Apptainer image.

> Related: the official eggNOG-mapper Apptainer image ships without `procps`,
> which would normally abort Nextflow tasks with `Command 'ps' required by
> nextflow to collect task metrics cannot be found`. The pipeline works around
> this with a delegating `ps` shim in `bin/` — do not remove `bin/ps` while the
> singularity/apptainer path uses that image (the docker image includes `ps`).

### EGGNOG_MAPPER_ANNOTATE fails with "the installed eggNOG-mapper _parse_ogs_string is not the v3.0.0-beta6 method"

**Cause:** the annotate step runs eggNOG-mapper through `bin/emapper_ogs_fix.py`,
which corrects a bug in eggNOG-mapper 3.0.0-beta6 (upstream issue #620): OG
names whose family part contains `|` (about 2 % of eggNOG 7 OGs, e.g.
`ABC_tran|TL31Y9@131567|A-1`) were cut short, so those genes lost their COG
category or took it from another OG (about 1-4 % of annotated genes; KO, EC,
Pfam and CAZy were not affected). The wrapper replaces only that parsing
function, and only after checking that the installed code is exactly the
beta6 version it was written for. This error means the eggNOG-mapper image
was changed to a different version.

**Solution:** this only happens if the eggNOG-mapper container was changed
(e.g. a custom `process.container` override, or a pipeline update to a newer
eggNOG-mapper). Use the pinned image, or — when updating eggNOG-mapper —
check whether issue #620 is fixed in the new version and update or remove
`bin/emapper_ogs_fix.py` accordingly.

---

## ARG Prediction Issues

### RGI_LOAD_WILDCARD fails (`--custom_rgi_card_db` with `--custom_rgi_wildcard`)

**Error** (one of):
```
ERROR: WildCARD directory not found: <path>
ERROR: CARD annotation file (card_database_v*.fasta) not found in <path>: --custom_rgi_card_db must be a CARD directory loaded and annotated with 'rgi card_annotation'
ERROR: WildCARD annotation file not created; rgi wildcard_annotation's log:
```

**Solutions:**
1. Ensure the WildCARD files are decompressed (`gunzip *.gz`): this path passes the
   directory to `rgi wildcard_annotation` as is
2. Check that the CARD and WildCARD downloads are the same CARD release:
   ```bash
   # CARD version
   python3 -c "import json; print(json.load(open('/path/to/card_database/card.json'))['_version'])"
   # WildCARD version
   grep "version" /path/to/wildcard/index-for-model-sequences.txt
   ```
3. Verify that `index-for-model-sequences.txt` exists in the WildCARD directory
4. The task copies both directories into its work directory (tens of GB with a large
   WildCARD download): keep space there, or load the database once by hand and pass it
   with `--custom_rgi_card_db` alone ([`RGI_WILDCARD_USAGE.md`](RGI_WILDCARD_USAGE.md),
   "Manual CARD Database Preparation"), which is linked, not copied

### RGI_BWT fills the work directory, or takes hours

RGI writes every read the aligner reports, placed on a reference or not, to its SAM and builds its BAMs and
read table from it (RGI 6.0.3 then scanned that table once per reference sequence with reads; 6.0.8 loads it
into memory, ~1 KB per read). `RGI_BWT` runs rgi through `bin/rgi_bwt_kma_fix.py`, which keeps only the reads
placed on a reference (well under 1% of a metagenome), and with `--clean`, which removes the temporary files
when the task ends. With bowtie2 and bwa the tables are those of an unfiltered run. With KMA the kept reads
are also grouped by name, so that `samtools fixmate` (RGI 6.0.8) pairs every mate pair: the Mate Pair Linkage
columns are filled in, and an unmapped mate is not counted as a read "with flanking sequence" (as in RGI
6.0.3), where an unfiltered run would count some, in an order that changes between runs. Runs made before this fix (BugBuster 2.0.0dev, October 2026) needed about 400 bytes per clean
read on disk per running task and kept the files afterwards: delete the `*.temp.*` files of finished
`RGI_BWT` task directories, or the whole `work/` once the run is done.

### RGI_BWT fails: "KMA failed", "bowtie2 failed" or "not the 6.0.8 method"

`RGI_BWT` runs `rgi bwt` through `bin/rgi_bwt_kma_fix.py`, which keeps only the reads the aligner placed on
a reference, for KMA grouped by read name (RGI keeps every read: tens of GB of disk per deep sample and the
whole read table in memory), and checks that the aligner succeeded. Its messages:

- **"KMA failed (exit status N)":** the alignment failed (status 2: a missing or incomplete KMA index in
  `localDB/`; 137: killed, usually out of memory, retried with more memory). RGI itself ignored this and
  reported the sample as having no hits. KMA 1.4.9 (RGI 6.0.3's image) could exit 95 after a successful
  run, so 95 is still accepted when KMA has written its result table.
- **"bowtie2 failed" / "bwa failed (exit status N)"** (`--rgi_aligner bowtie2|bwa`): the alignment
  failed, usually a missing or incomplete index in the task's `localDB/`.
- **"filtering the KMA SAM failed"** (or the bowtie2/bwa SAM): the filter, or for KMA the sort that groups
  the reads by name, failed; awk exit status 137 means it was killed, usually out of memory, and the task is
  retried with more memory.
- **"the installed RGI BWT.<method> is not the 6.0.8 method this patch targets":** the RGI container was
  changed. Use the pinned image, or, when updating RGI, check whether the new version still writes every read
  to the SAM, then update or remove `bin/rgi_bwt_kma_fix.py`.

### RGI_KMER fails: "worker was killed", "did not finish within", or "not the 6.0.8 method"

`RGI_KMER` runs `rgi kmer_query` through `bin/rgi_kmer_kma_fix.py`. That wrapper
fixes an RGI bug that made the task hang forever: the run waited for a worker
that had died. (It also fixed RGI 6.0.3's reading of KMA BAMs, which RGI 6.0.8
does correctly.) It also stops a run that takes too long. Its messages:

- **"an rgi kmer_query worker was killed by signal 9 (out of memory?)" (exit 137):**
  a worker ran out of memory. Each worker is a copy of the process holding the
  ~17 GB k-mer database, so memory grows with the number of workers. Nextflow
  retries the task with more memory (36 GB, then 72 GB, then 108 GB) automatically.
  If every attempt fails, raise the memory, or keep the worker count low (the
  default is 2 CPUs = 2 workers):

  ```groovy
  // custom.config, used with -c custom.config
  process {
      withName: 'RGI_KMER' {
          memory = 96.GB
      }
  }
  ```

- **"rgi did not finish within 7200 s" (exit 124):** the run hit the 2 h limit
  (not retried). On the test data `kmer_query` takes about 3.5 minutes; a very
  large sample can take longer. Raise the limit in a config file:

  ```groovy
  process {
      withName: 'RGI_KMER' {
          ext.time_limit = 28800   // seconds (8 h)
      }
  }
  ```

- **"the installed RGI CARDkmers.<method> is not the 6.0.8 method this patch
  targets":** the RGI container was changed (a `process.container` override, or a
  pipeline update to a newer RGI). Use the pinned image, or, when updating RGI,
  check whether the new version still needs the fixes, then update or remove
  `bin/rgi_kmer_kma_fix.py`.

### KMARVEL fails: "protein BLAST step failed", "did not finish", or "has no CARD_protein_all.fasta"

`KMARVEL` runs K-MARVEL and then `bin/kmarvel_check_output.sh` on its log,
because K-MARVEL 1.0.0 exits 0 even when its blastp step fails.

- **"K-MARVEL found N ARGs but its protein BLAST step failed":** blastp could
  not run on the assembled ARGs, so the table would be unfiltered and lack the
  `blast_*` columns. The task fails instead of publishing it. See
  `{sample}_kmarvel.log` in the task work directory; out-of-memory or a broken
  BLAST index of `CARD_protein_all.fasta` are the usual causes.
- **"no 'Found N Antimicrobial Resistance Genes' line ... K-MARVEL did not
  finish":** K-MARVEL stopped before reporting its ARG count (a Rust panic, for
  example an unexpected character in the reads), or a different K-MARVEL
  version changed its log. Check `.command.log` in the task work directory.
- **"... has no CARD_protein_all.fasta (expected a FORMAT_KMARVEL_DB /
  --custom_kmarvel_db layout)":** `--custom_kmarvel_db` must point at the
  directory holding `CARD_protein_all.fasta`, `metadata.tsv` and `snps.txt`
  (for example `<databases_dir>/kmarvel/card_v4.0.1_blastdb/kmarvel_db` from an earlier run), not at its
  parent.
- **No ARGs for any sample:** K-MARVEL ignores reads shorter than
  `--kmarvel_min_read_length` (100 bp), so heavily trimmed short reads can leave
  little to assemble. Lowering `--kmarvel_min_coverage` / `--kmarvel_min_identity`
  (90 % each) admits partial or more divergent genes.

### RGI_MAIN fails: "rgi main logged an exception while reading the alignments"

**Symptom:** with `--rgi_contig_prediction`, `RGI_MAIN` fails with
`ERROR: rgi main logged an exception while reading the alignments; its table may lack hits`,
followed by the end of RGI's log.

**Cause:** the BLAST that `rgi main` starts was killed or cut short, for example for memory.
RGI ignores BLAST's exit status: it would finish normally and write a table without the
missing hits, so the pipeline stops the task instead.

**Solution:** run again with `-resume`. If it fails again, give the task more memory in a
`-c` file (it requests 8 GB; 1.7 GB was the peak on a 166 Mbp assembly) and check that the
disk of the work directory is not full:

```groovy
process {
    withName: 'RGI_MAIN' { memory = 16.GB }
}
```

### IntegronFinder or ISEScan finds nothing, or `--isescan_prediction` is rejected at launch

**Symptom (a):** `06_contig_taxonomy/integronfinder/<sample>/` holds an `.integrons` file
that says `No Integron found`, `contig_integrons.tsv` counts 0, or the files in
`06_contig_taxonomy/isescan/<sample>/` are empty. This is a result, not a failure: the
six test assemblies of 3.8-166 Mbp held no integron either. ISEScan reads only the contigs that carry
an ARG gene (with `--metal_biocide_contigs`, also a metal / biocide gene), and an assembly
without such a contig is skipped, so it has no ISEScan folder.

**Symptom (b):** the launch stops with *--isescan_prediction runs ISEScan on the contigs
that carry an ARG gene (or a metal / biocide gene), so it needs a gene tool on the contigs*.
Add one of `--contig_tax_and_arg`, `--arg_bin_clustering`, `--amrfinderplus_prediction` or
`--metal_biocide_contigs`. `--rgi_contig_prediction` alone is not enough: RGI's hits do not
select contigs for ISEScan.

### ARGs-OAP or metal / biocide read values are blank for a sample

**Symptom:** a sample has no value in the `sarg_*` columns of `samples_qc.tsv`, or in
`metal_copies_per_cell` and `biocide_copies_per_cell`, while other samples have one.

**Cause:** blank is not 0. ARGs-OAP divides by the number of cells it estimates from the
reads, and a sample in which it finds no 16S rRNA gene or no cell marker (few reads, or
almost no bacterial DNA) cannot be normalised. For `--metal_biocide_reads`,
`metal_biocide_read_status` says which case it is: `ok`, `no_hit` (the totals are 0),
`not_normalised` (blank), or blank when the stage did not run on the sample.

**Solution:** nothing to rerun. Look at the sample's clean read count; leave the sample out
of a comparison of copies per cell.

---

## Functional Annotation Issues

### AGGREGATE_FUNCTIONS fails with "annotations column header does not match the verified ... layout" or "not among the layouts this parser was verified against"

**Error:**
```
Error: ...emapper.annotations: annotations column header does not match the verified emapper-3.0.0-beta6 layout ...
Error: eggnog-mapper version '<X>' is not among the layouts this parser was verified against ...
```

**Cause:** this is a deliberate guard, not a bug. eggNOG-mapper v3 is a beta and
its output schema can change between releases, so the functional aggregation
step (`bin/aggregate_functions.py`) only parses annotations from eggNOG-mapper
versions whose column layout it was explicitly verified against, and checks the
file's column header against that layout. Silently misparsing a shifted column
into the wrong ontology would corrupt every downstream table, which is exactly
what this refuses to do.

**Solution:** this error appears when the pinned eggNOG-mapper version and the
aggregation script get out of sync (for example after re-pinning the eggNOG
modules to a newer release without updating the parser). Re-verify the new
version's column layout on real output, then update `KNOWN_EMAPPER_VERSIONS`
and, if the columns changed, `EXPECTED_ANNOTATION_COLUMNS` in
`bin/aggregate_functions.py` — and extend
`tests/bin/test_aggregate_functions.sh` for the new layout. Do not bypass the
check by editing the annotations file.

Two related guards protect the term parsing (design: never misparse silently):
`PFAMs value '<X>' is not '<pfam_name>_<start>_<end>'` and
`COG_category value '<X>' is neither category letters nor a COG id` mean the
eggNOG-mapper output format changed — re-verify before extending the parser.
`COG id '<X>' is not in the --cog-def table` means the COG definitions table
(`--cog_db` / `--custom_cog_db`) is older than the eggNOG database's COG ids:
use a COG release that covers them (the default `cog-24` covers all of eggNOG 7).

The Woltka read backend has the matching guard in `WOLTKA_CLASSIFY`:
`COG id '<X>' (<KO> in function/kegg/ko-to-cog.map) is not in the COG definitions
table ... and is not a known WoLr2 defect` means the WoL database and the COG
table do not match — the default `cog-24` covers every WoLr2 COG id except nine
known defects of that release, which are skipped with a `WARNING: ... known WoLr2
defects` line in the task log (expected, not an error). A different WoL release or
COG table must be re-checked together before extending the skip-list
(`WOLR2_UNMAPPABLE_COGS` in `bin/woltka_function_profile.py`). `Pfam accession
<X> ... has no entry in function/pfam/pfam_name.txt` and `Pfam name <X> is shared
by ...` mean the WoL Pfam maps are incomplete or from a mismatched release.

The same guard exists for the run_dbcan overview (`overview column header does
not match the verified run_dbcan v5 layout ...` / `run_dbcan version '<X>' is
not among the layouts ...`): after re-pinning the `RUN_DBCAN` module, re-verify
the overview columns on real output and update `KNOWN_DBCAN_VERSIONS` and, if
needed, `DBCAN_OVERVIEW_COLUMNS` in `bin/aggregate_functions.py`, plus the
harness tests.

---

### `--mag_level_functional` rejected at launch

**Error:**
```
--mag_level_functional requires --include_binning (Bakta annotates the refined bins)
--mag_level_functional requires at least two --binners: Binette refinement and its completeness/contamination quality filter only run with >= 2 binners ...
```

**Cause:** deliberate validation, not a bug. Bakta annotates the refined bins,
so binning must be enabled — and the pipeline's only bin quality filter is
Binette refinement (`--bin_min_completeness` / `--bin_max_contamination`,
defaults 50/10), which only runs when at least
two binners are selected. With a single binner the bins channel carries raw,
unfiltered binner output, and the MAG branch refuses to annotate unfiltered
bins.

**Solution:** enable binning with two or more binners:
```bash
nextflow run main.nf ... --include_binning --binners semibin,metabat2 --mag_level_functional
```
Note that Bakta annotates every Binette-refined bin; it does not further
filter on CheckM2 scores, and it does not detect or exclude
archaeal/eukaryotic/viral bins — check the GTDB-Tk bin taxonomy report before
interpreting annotations of non-bacterial bins.

### FORMAT_BAKTA_DB fails: schema major / amrfinderplus-db errors

**Error:**
```
ERROR: bakta_db/version.json reports schema major '<X>', expected 6 (required by Bakta 1.12.x)
ERROR: bakta_db/amrfinderplus-db missing or empty after extraction (corrupt or truncated download?)
```

**Cause:** the Bakta database download is hard-verified after extraction.
Bakta 1.12.x only accepts database schema 6 (the pinned Zenodo v6.0 release),
and the release tarball bundles its AMRFinderPlus database — a missing or
empty `amrfinderplus-db/` means a corrupt or truncated download, which must
fail rather than be silently "repaired".

**Solution:** for the schema error, check that `--custom_bakta_db` points at
an extracted v6.0 (schema 6) database, not an older release. For the
amrfinderplus-db error, delete the `<databases_dir>/bakta/<key>/` directory
(if a failed run left one) and re-run — the database is downloaded again from
the pinned Zenodo URL. The same checks
apply to a custom database directory.

### NFCORE_BAKTA_BAKTA fails mid-annotation with "amrfinder error! error code: 1"

**Error (after ~10 minutes of successful annotation, at the AMR expert step):**
```
Exception: amrfinder error! error code: 1. Please, try 'amrfinder_update --force_update --database .../amrfinderplus-db' ...
```
and the per-bin `<sample>_<bin>.log` shows
`Software requires database version at least <date>` when amrfinder is run by hand.

**Cause:** the official Bakta DB v6.0 tarball bundles a 2024-era AMRFinderPlus
database, but the AMRFinderPlus **program** inside the pinned bakta container
is newer and refuses databases older than its minimum. This bites
`--custom_bakta_db` directories extracted straight from the official tarball.
The pipeline's own download path (`FORMAT_BAKTA_DB`) refreshes the
AMRFinderPlus component during provisioning, so auto-downloaded databases are
not affected.

**Solution:** refresh the AMRFinderPlus component inside your custom database
once (~300 MB from NCBI; adds a new dated subdirectory and repoints the
`latest` symlink — the rest of the database is untouched):
```bash
docker run --rm -u $(id -u):$(id -g) \
    -v /path/to/bakta_db/amrfinderplus-db:/amrdb \
    quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0 \
    amrfinder_update --force_update --database /amrdb
```
Then re-run with `-resume` (the Bakta tasks re-run because their database
input changed; everything upstream stays cached).

### MICROBECENSUS task fails / `cpge` columns are empty / `ags_and_ge.tsv` says `unavailable`

**Symptom:** the run completes, but a `MICROBECENSUS` task shows as failed
(ignored) in the log, and in `07_functional_annotation/summary/` the affected
sample has empty `cpge` fields, a blank column in the
`function_wide_*_cpge.tsv` matrices, and `status = unavailable` in
`ags_and_ge.tsv`.

**Cause:** this is the designed behavior, not a crash. MicrobeCensus failure
is deliberately non-fatal: the sample falls back to TPM-only normalization and
the run continues. The common reasons it fails:

1. **Reads shorter than 50 bp** — MicrobeCensus has no model below 50 bp and
   exits with `Cannot compute AGS using reads shorter than 50 bp`.
2. **Too few marker-gene hits** — very small datasets (subsampled tests,
   shallow runs) exit with `No hits to marker proteins - cannot estimate
   genome size`. Estimates need a few hundred thousand reads to be
   meaningful.
3. **Implausible estimate rejected** — the module refuses an average genome
   size outside 0.5–20 Mb (the upstream tool can occasionally emit silent
   garbage estimates; see MicrobeCensus issue #36).

The exact reason is in the failed task's `.command.log` under the work
directory printed in the Nextflow log.

**Solution:** nothing to fix for the run itself — TPM tables are complete and
valid. If you need CPGE for that sample, address the cause (deeper
sequencing, reads ≥ 50 bp) and re-run; `--microbecensus false` turns the step
off entirely. The read-level branch (`--read_level_functional`) shares the same
MicrobeCensus output: there the affected sample has an empty
`abundance_cpge` in `read_function_abundance.tsv` and
`cpge_status = unavailable` in `read_sample_summary.tsv`, while its native read
counts are complete.

**Note:** MicrobeCensus is invoked through `bin/run_microbe_census_py3fix.py`.
Both published biocontainers of the unmaintained upstream tool are broken
(the Python-3 image lacks an unreleased upstream str/bytes fix — upstream
issue #32 — and the Python-2 image cannot load its bundled RAPsearch2
binary); the shim patches the one broken function in the pinned Python-3
image and delegates everything else to the stock tool. Do not remove the shim
while the pin is `microbecensus:1.1.1--pyhca03a8a_2`.

### WOLTKA_ALIGN runs out of memory / is killed

**Symptom:** `WOLTKA_ALIGN` fails with exit status 137/140 or a Bowtie2
"Out of memory" message while loading the index.

**Cause:** the Web of Life (WoLr2) Bowtie2 index is 93.6 GB on disk; loading it peaks
at 64.8-65.0 GB of RAM (measured with 16 threads, on every sample), so plan for **at
least 68 GB**. The task requests 80 GB × attempt (80, 160, then 240 GB when a failure
with a retried exit status, such as an out-of-memory kill, is retried), capped by
`--max_memory`; at the cap an out-of-memory kill is not retried.

**Solution:** run on a node with ≥ 68 GB available and set `--max_memory`
accordingly (e.g. `--max_memory 96.GB`). There is no smaller WoLr2 index for
this backend.

### AGGREGATE_READ_FUNCTIONS / WOLTKA_CLASSIFY fail with a layout or database message

**Errors:**
```
woltka version '<X>' is not among the versions this parser was verified against ...
... unexpected Woltka profile header ...
<N> profile ORF(s) have no entry in proteins/length.map.xz ...
Woltka database file missing: .../function/...
```

**Cause:** deliberate guards (design: silent misparsing is the failure mode
prevented). The first two mean the Woltka version or its output layout is not
the one the read-branch scripts were verified against (pinned: woltka 0.1.7) —
re-verify on real output before extending `KNOWN_WOLTKA_VERSIONS` in
`bin/aggregate_read_functions.py`, plus `tests/bin/test_aggregate_read_functions.sh`.
The last two mean `--custom_woltka_db` is incomplete or mixes releases: the
Bowtie2 index and `proteins/`/`function/` files must all come from the same
WoLr2 release, in the FTP layout.

**Solution:** for database errors, complete the mirror with the file list in
`docs/parameters.md` (`--custom_woltka_db`) or the download recipe in
`docs/manual.md`, and check the md5 files (`xz -dc <file>.xz | md5sum` against
`<file>.md5` — WoLr2 checksums cover the uncompressed content).

### SUPERFOCUS fails: not a SUPER-FOCUS database root / no DB_90 files for the aligner

**Errors:**
```
ERROR: <dir> looks like the db/ folder itself; point --custom_superfocus_db at its PARENT (the directory containing db/)
ERROR: <dir>/db/database_PKs.txt not found - not a SUPER-FOCUS database root
ERROR: <dir>/db/static/mmseqs2/90_clusters.db not found - the database has no mmseqs2 DB_90 files (--superfocus_aligner mmseqs2)
```

**Cause:** `--custom_superfocus_db` must be the database **root**, the directory
that contains `db/` (`db/database_PKs.txt` plus `db/static/<aligner>/`), not
`db/` itself. The database formats are aligner-specific, so the root must also
hold the DB_90 files of the selected `--superfocus_aligner`
(`db/static/diamond/90_clusters.db.dmnd` or `db/static/mmseqs2/90_clusters.db*`).

**Solution:** pass the parent of `db/`; if the aligner's files are missing,
either switch `--superfocus_aligner` to the one the database was built for or
add that aligner's DB_90 archive (download recipe in `docs/manual.md`, Manual
Database Download).

### AGGREGATE_READ_FUNCTIONS / SUPERFOCUS fail with a layout or version message

**Errors:**
```
superfocus version '<X>' is not among the versions this parser was verified against ...
... unexpected header ... the SUPER-FOCUS output layout changed or the query was not the single file '<sample>.fastq'
... total count <N> exceeds the <M> input reads - was the table produced with -n 0, or for a different query?
```

**Cause:** deliberate guards, as for Woltka. The first two mean the SUPER-FOCUS
version or its output layout is not the one the scripts were verified against
(pinned: SUPER-FOCUS 1.8) — re-verify on real output before extending
`KNOWN_SUPERFOCUS_VERSIONS` in `bin/aggregate_read_functions.py` (and the layout
checks in `bin/superfocus_function_profile.py`, plus
`tests/bin/test_superfocus_scripts.sh`). The last means a read was counted more
than once: the per-level composition relies on SUPER-FOCUS dividing each read
1/k (`-n 1`, fixed in the module); an `-n 0` added to the `SUPERFOCUS`
`ext.args` breaks that.

**Solution:** keep the pinned container and remove `-n` from any custom
`ext.args` for `SUPERFOCUS` (only the identity / alignment-length / e-value /
fast-mode thresholds belong there).

### HUMANN fails: database root, MetaPhlAn database version, or sample name

**Errors:**
```
ERROR: <dir>/metaphlan/ not found - not a HUMAnN database root (chocophlan/, uniref/, utility_mapping/, metaphlan/; see --custom_humann_db)
ERROR: <dir>/metaphlan/mpa_vOct22_CHOCOPhlAnSGB_202403.pkl not found - HUMAnN 4.0.0a2 accepts only the MetaPhlAn database mpa_vOct22_CHOCOPhlAnSGB_202403
ERROR: MetaPhlAn DB version check failed. Expected one of: ['vOct22_CHOCOPhlAnSGB_202403'] Detected tag-like strings: [...]
```

**Cause:** `--custom_humann_db` must be a database **root** with `chocophlan/`,
`uniref/`, `utility_mapping/` and `metaphlan/`. HUMAnN 4.0.0a2 (the pinned
alpha) accepts exactly one MetaPhlAn database, `mpa_vOct22_CHOCOPhlAnSGB_202403`,
and checks its tag at run time — a MetaPhlAn 4 database you already have (e.g.
`vJun23`, or the server's newer `mpa_latest`) is refused. The pipeline exposes
`<root>/metaphlan/` to that check through `METAPHLAN_DB_DIR`; the files must sit
directly in that folder. The sample-name rule works around a 4.0.0a2 defect: a
MetaPhlAn profile line holding both `s__` and `t__` — including the header line
that carries the sample name — is misread as a taxon row and crashes HUMAnN with
`IndexError: list index out of range`. Such names contain `__`, which the
pipeline rejects at launch for every run (see [Invalid sample name](#invalid-sample-name)).

**Solution:** let the pipeline download the database set (`--humann_db`), or
assemble the root as described for `--custom_humann_db` in `docs/parameters.md`
(the MetaPhlAn files come from
`https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/`:
`mpa_vOct22_CHOCOPhlAnSGB_202403.tar` and
`bowtie2_indexes/mpa_vOct22_CHOCOPhlAnSGB_202403_bt2.tar`, unpacked flat into
`metaphlan/`).

### AGGREGATE_READ_FUNCTIONS / HUMANN fail with a layout or version message

**Errors:**
```
... unexpected gene-family header '...' - not the HUMAnN layout this parser was verified against ...
... HUMAnN version '<X>' is not among the versions this parser was verified against ...
... unexpected gene-family feature / unexpected pathway feature ...
humann version '<X>' is not among the versions this parser was verified against ...
```

**Cause:** deliberate guards: HUMAnN 4 is an alpha whose output layout may change
between builds, and silent misparsing is the failure being prevented. The pinned build is HUMAnN 4.0.0a2, run with
`--count-normalization RPKs`; a header that names other units (e.g. `Adjusted
CPMs`) means `--count-normalization` was overridden in the `HUMANN` `ext.args`.

**Solution:** keep the pinned container and do not set `--count-normalization`
in `ext.args`. Moving to another HUMAnN build requires re-verifying its output
on real data and then extending `KNOWN_HUMANN_VERSIONS` in both
`bin/humann_function_profile.py` and `bin/aggregate_read_functions.py` (plus
`tests/bin/test_humann_scripts.sh`). Note also that HUMAnN 4.0.0a2's own
`humann_renorm_table` / `humann_regroup_table` mishandle the `READS_UNMAPPED`
row of its gene-family table (fixed upstream after 4.0.0a2): if you post-process
the raw `_2_genefamilies.tsv` yourself, drop that row first.

---

## Database Issues

### Database download failed

**Symptom:** a database task (`FORMAT_*_DB`, `DOWNLOAD_*`) fails. Its `.command.err`
shows the download tool's own error (wget's, for a URL that cannot be reached or returns
an HTTP error), or one of the pipeline's checks on what was downloaded, for example:
```
ERROR: dbcan_db/<file> is <N> bytes, the release has <M> - a truncated download, or the server now serves another file under this URL (...)
ERROR: md5 mismatch for <file> (got <md5>, expected <md5>) - corrupt or truncated download
ERROR: k2_ref_db/hash.k2d missing after extraction
```

**Cause and what the pipeline does:** a failed download task is retried up to three
times. A byte-count mismatch (exit status 65) is not retried: the server is serving a
different file under the pinned URL, and downloading it again would give the same file.

**Solution:**
1. Check that the machine running the task can reach the URL (on a cluster, the compute
   nodes may have no internet access; then download on a login node, see below)
2. Download the database yourself and pass it with its `--custom_*` option (recipes and
   the expected layout: [Manual Database Download](manual.md#manual-database-download)):
   ```bash
   nextflow run main.nf ... \
       --custom_sylph_db /path/to/gtdb-r232-c200-dbv2.syl2db \
       --custom_sylph_taxonomy /path/to/gtdb_r232_metadata.tsv.gz \
       --custom_checkm2_db /path/to/uniref100.KO.1.dmnd
   ```
3. For a byte-count mismatch, check the database's release page: if the file was
   replaced upstream, pass a copy you trust with the `--custom_*` option

### A stored database is incomplete, outdated or a placeholder

**Symptom:** the log shows `[skipping] Stored process > FORMAT_...` (or
`DOWNLOAD_...`, `RGI_LOAD`, `*_BUILD_COMBINED`), and the step that reads the
database then fails on missing or empty files, or uses an older release than
you expected.

**Cause:** downloads are stored in `<databases_dir>/<database>/<key>/` and a
run skips the download whenever the expected files or folder are there,
without checking their contents. A folder left incomplete (for example by a
copy to another filesystem that was interrupted while the database was being
stored, a second run started while the first was still storing it, or files
removed by hand) is taken as complete. RGI's default
`--rgi_card_version latest` is fixed at the first download in that
`--databases_dir`.

**Solution:** delete that database's `<databases_dir>/<database>/<key>/`
folder and re-run; only that database is downloaded again. For RGI, pin
`--rgi_card_version` instead to get a specific release in its own folder.
Placeholder files from `-stub` runs are kept apart under
`<databases_dir>/stub/` and are never used by a real run.

### Database checksum mismatch

**Symptom:** a database task fails with
`ERROR: md5 mismatch for <file> (...) - corrupt or truncated download`, or `md5sum -c`
reports the file as `FAILED` (geNomad, GUNC, PanRes, K-MARVEL's CARD tarball).

**Solution:**
1. Re-run with `-resume`: the task downloads the file again (a failed task stores nothing
   in `--databases_dir`)
2. If it fails again, download the file yourself, check its checksum against the
   database's release page, and pass it with the `--custom_*` option

### PanRes or AMRFinderPlus database: a launch or version error

These databases serve `--amrfinderplus_prediction`, `--metal_biocide_contigs` and
`--metal_biocide_reads`. The messages, and what to do:

- **"--custom_panres_db ... lacks ..."** (at launch): the directory must hold
  `panres_proteins.faa`, `PanGenes.tsv`, `PanProteins.tsv` and `version.txt`, with the names
  they have in the Zenodo record. Download the ones the message names
  ([Manual Database Download](manual.md#manual-database-download)).
- **"PanRes 3.0.0: N metal / biocide proteins, expected 748"** (`PANRES_METAL_BIOCIDE`): the
  tables are incomplete or belong to another release than `version.txt` says. Download the
  files again, all from one release.
- **"md5 mismatch for ..."** or **"PanRes version.txt says ..., expected version ..."**
  (`FORMAT_PANRES_DB`): the download was cut short or is another release. The task is
  retried; if it keeps failing, download the files yourself and pass `--custom_panres_db`.
- **"amrfinderplus_db/<file> is N bytes, the release has M"** (`FORMAT_AMRFINDERPLUS_DB`): a
  truncated download, or NCBI changed a file of that version. This one is not retried
  (exit status 65). Run again with `-resume`; if the numbers are the same, pass a copy with
  `--custom_amrfinderplus_db`.
- **"AMRFinderPlus database version ..., expected ..."** or **"amrfinder does not load the
  database as ..."** (`FORMAT_AMRFINDERPLUS_DB`): the downloaded folder is not the version
  of `--amrfinderplus_db`, or it cannot be read. Use one of the listed versions, or
  `--custom_amrfinderplus_db`.
- **An AMRFinderPlus task fails with your own `--custom_amrfinderplus_db`:** the directory
  must be the version folder itself, indexed (`AMRProt.fa` with its BLAST files, `AMR.LIB`
  with its HMMER files, `version.txt`), and of format 4.2, the one AMRFinderPlus 4.2.7
  reads (`database_format_version.txt`).

### GTDB-TK is killed or runs out of memory

**Symptom:** `GTDB_TK_BATCH` fails with exit status 137, or its log reports that a step
(usually pplacer) ran out of memory.

**Solution:**
1. `GTDB_TK_BATCH` already requests 256 GB, but the request is capped at
   `--max_memory` (default 128 GB). Measured use was 60-142 GB depending on
   the number of genomes and `--gtdbtk_pplacer_cpus` (see
   [`parameters.md`](parameters.md#binning-parameters)).
2. Raise `--max_memory` on a node that has the memory (with the local
   executor, also raise the pool: see "Process requirement exceeds available
   CPUs" above), then `-resume`. Lowering `--gtdbtk_pplacer_cpus` to 1 saves
   only about 7 % of the memory, at 1.5-2x the placement time.

### GTDB-TK rejects the reference data (wrong release)

**Symptom:** `GTDB_TK_BATCH` fails at startup complaining about the reference
data version or missing files under `GTDBTK_DATA_PATH`.

**Cause:** the pipeline pins GTDB-Tk 2.8.0, which accepts **only GTDB R232**
reference data. Older R220/R226 packages — for example a
`databases/gtdbtk/release220` directory left by a previous pipeline version and
passed with `--custom_gtdbtk_db` — require GTDB-Tk ≤ 2.6.1 and no longer work.

**Solution:** drop `--custom_gtdbtk_db` and let the pipeline download the R232
package (~61 GB, stored in `<databases_dir>/gtdbtk/release_232/`; delete
the old R220/R226 directory to free its space), or pass an R232 directory you
already have with `--custom_gtdbtk_db /path/to/release232` (the directory that
directly contains `markers/`, `skani/`, `taxonomy/`, ...).

---

## Taxonomy and Contig Classification Issues

### Sylph: Classified is 1.0, or TAXONOMY_PHYLOSEQ fails with "No sylph genomes in any sample"

**Symptom (a):** with `--taxonomic_profiler sylph`, the `Classified` column of
`02_taxonomy/tables/Reads_report_taxonomy.csv` is 1.0 (or close) for samples that surely hold organisms
missing from the database, and the estimated read pairs in
`sylph_<db>_read_counts.tsv` add up to every read pair.

**Cause:** the classified fraction is the sum of sylph's `Sequence_abundance`
under `-u`, which rests on sylph's estimate of the read accuracy. Reads from
genomes absent from the database can lower that estimate, so sylph
overestimates coverage and caps the explained fraction at 100% (seen on
simulated data; sylph itself warns that `-u` has caveats for complex
communities). The relative abundance table is not affected.

**Solution:** set the read identity explicitly with `--sylph_read_seq_id`
(Illumina: about 99.5) and rerun with `-resume`, which re-runs only the sylph
profiling and the steps after it.

**Symptom (b):** `TAXONOMY_PHYLOSEQ` fails with *No sylph genomes in any
sample*. No genome passed sylph's detection threshold in any sample (each
skipped sample is warned about first): very shallow samples, or a database that
does not cover the community. Check the per-sample `.tsv` profiles in
`02_taxonomy/sylph/` and the `Classified` column, and use a database that fits
the samples (`--sylph_db`, or `--custom_sylph_db` together with its
`--custom_sylph_taxonomy`), or rerun with `--taxonomic_profiler none`.

### mOTUs: launch stops on `--custom_motus_db`, few species and a large unassigned share, "No mOTU in any sample", or "Read headers do not match"

**Symptom (a):** the launch stops with *--custom_motus_db ... holds no db_mOTU/
directory* or *db_mOTU/ has no db_mOTU.downloaded file*. `motus profile` takes
the directory that contains `db_mOTU/`, not `db_mOTU/` itself, and refuses a
database without the empty marker file that `motus downloadMGDB` writes. Give
the parent directory; for a tarball extracted by hand,
`touch /path/to/motus/4.1/db_mOTU/db_mOTU.downloaded`. For the copy an earlier run stored
that is `<databases_dir>/motus/v4.1/motus_db`, not `motus/v4.1`; outputs then carry the
label `motus_db`.

**Symptom (b):** a sample has few species, 20 % or more "unassigned" in the
`motus_assigned_marker_inserts` plot, and a profile unlike another profiler's.
mOTUs uses only the reads on its marker genes (0.08 to 0.45 % of the reads when
measured), so a small or low-biomass sample leaves it few inserts: about 1,800
on 2 M read pairs. Read `Marker inserts` in
`02_taxonomy/tables/Reads_report_taxonomy*.csv` (`motus_marker_inserts` in the
summary) next to the profile: a profile on few inserts is low-confidence, and
the pipeline sets no threshold. `Classified` is the share of those inserts
assigned to a mOTU, not a share of reads. `--motus_min_marker_genes` lower than
3 calls more mOTUs at the cost of false positives.

**Symptom (c):** `TAXONOMY_PHYLOSEQ` fails with *No mOTU in any sample*. No
sample had a mOTU with enough marker genes (a sample with no read on a marker
gene gets header-only tables). Check the reads (host-removed reads of a sample
with almost no microbial DNA), or rerun without `motus` in
`--taxonomic_profiler`.

**Symptom (d):** `MOTUS_PROFILE` fails with *Read headers do not match between
paired files*. mOTUs pairs the two mates by read name and accepts names that
differ only by a `/1` and `/2` ending or by the Illumina comment (`1:N:0`,
`2:N:0`). Reads whose mates are named `<read>.1` and `<read>.2` (some SRA
exports) fail this check, with or without quality control, since fastp and the
decontamination keep the read names. The other profilers do not read the names.
Rename the reads so that both mates carry the same name, or run without `motus`.
The pipeline does not pass mOTUs' `--skip-pair-check`: with such names mOTUs
then counts each mate as an insert of its own and the profile changes.

### Contig taxonomy: "no nodes.dmp and names.dmp in the Metabuli database", removed BLAST parameters, or `undef` superkingdoms

**Symptom (a):** a `--contig_tax_and_arg` run stops with *no nodes.dmp and
names.dmp in the Metabuli database ... BlobTools needs the taxdump the database
was built with*. `--custom_metabuli_db` points at a directory whose taxdump is
neither in it nor one level down (`refseq_standard` keeps it in
`ncbi-taxdump/`). Point the parameter at the database directory itself (the one
with `db.parameters`), or copy the taxdump the database was built with next to
it. A taxdump from another date can leave Metabuli taxids unresolved in the
BlobTools tables, so do not substitute a newer one.

**Symptom (b):** *The following invalid input values have been detected:
--custom_blast_db* (or `--blast_db`, `--taxdump_files`,
`--custom_taxdump_files`). Contig taxonomy now uses Metabuli and these
parameters were removed; drop them and give `--custom_metabuli_db` instead.

**Symptom (c):** in results of earlier versions, every contig's
`superkingdom` in `Contig_tax_and_arg_prediction.tsv` is `undef`. BlobTools
1.1.1 looked for the `superkingdom` rank, which NCBI renamed `domain` in 2025.
The ranks now come from Metabuli, and BlobTools gets a copy of `nodes.dmp` with
the rank renamed back; rerun the contig step to fix old results.

### NFCORE_GENOMAD_ENDTOEND or FORMAT_GENOMAD_DB fails

`FORMAT_GENOMAD_DB` checks the downloaded file's md5 and that its `version.txt`
says 1.9; a mismatch means a corrupted or replaced Zenodo file. With
`--custom_genomad_db`, the directory must hold the unpacked database
(`genomad_db`, `genomad_marker_metadata.tsv`, `version.txt`, ...); geNomad
1.13.0 takes database 1.9. `NFCORE_GENOMAD_ENDTOEND` requests 8 CPUs and 36 GB (about
18 GB used per assembly in the
[contig classifiers benchmark](benchmarks/contig_classifiers_2026.md)); an out-of-memory failure is
retried with twice the memory.

---

## Decontamination Issues

The default aligner is bwa-mem3 (`BWAMEM3_*` tasks); `--read_aligner bowtie2`
runs the `BOWTIE2_*` tasks instead.

### A BWAMEM3_* task fails with "Illegal instruction" (exit status 132)

The bioconda bwa-mem3 build needs an x86-64 CPU with AVX2 (Haswell 2013 or
newer). Check a compute node with `grep -c avx2 /proc/cpuinfo` (0 = no AVX2)
and run with `--read_aligner bowtie2` on nodes without it.

### Process BWAMEM3_BUILD_COMBINED failed

**Exit status 3 / "needs more memory":** the human index build needs ~75 GB
RAM; the pipeline warns at launch when `--max_memory` is lower, for the built-in human
host only. With `--custom_host_fasta`, allow ~24 GB per Gbp of combined genome. Either:

- raise `--max_memory` (the build runs once per `--databases_dir`; later runs
  reuse the stored index),
- pass an index built elsewhere (`bwa-mem3 index -p contaminants_index/contaminants contaminants.fasta`,
  or a bwa-mem2 index), or
- use `--read_aligner bowtie2` (~6 GB to build, about an hour).

For other failures, check the FASTA files as for BOWTIE2_BUILD_COMBINED below.

### BWAMEM3_DECONTAMINATE fails with "no bwa-mem3/bwa-mem2 index", or a Bowtie2 index is rejected at launch

`--custom_decontamination_index` points to a Bowtie2 index (`*.bt2`), for
example one built by an earlier release, where bowtie2 was the default. Add
`--read_aligner bowtie2` to keep using it, or point the option at a bwa-mem3
index (`*.bwt.2bit.64`).

### Process BOWTIE2_BUILD_COMBINED failed

**Possible causes:** FASTA files not found, insufficient memory, or corrupted FASTA files.

**Solutions:**

1. Verify the phiX/host FASTA files exist and are valid:
   ```bash
   ls -lh /path/to/host.fasta
   zcat -f /path/to/host.fasta | head -n 5
   gunzip -t /path/to/host.fasta.gz   # for gzipped input
   ```
2. Increase memory for the index build:
   ```bash
   nextflow run main.nf ... --max_memory 64.GB
   ```

### Process BOWTIE2_DECONTAMINATE failed

**Possible causes:** index not built correctly, corrupted read files, or insufficient disk space.

**Solutions:**

1. Check the index files (under your databases directory, `<output>/../databases` by default):
   ```bash
   ls -lh <databases_dir>/bowtie_index/phiX174_human/contaminants_index/
   # Should list contaminants.1.bt2 ... contaminants.rev.2.bt2 (.bt2l for a large index)
   # (bowtie_index/contaminants_index/ for an index from --custom_host_fasta;
   #  the default bwa-mem3 index is in bwamem3_index/phiX174_human/contaminants_index/:
   #  contaminants.amb .ann .bwt.2bit.64 .pac)
   ```
2. Verify read files decompress cleanly: `zcat sample_R1.fastq.gz | head -n 4`
3. Check disk space: `df -h .`

### Multiple host genomes

`custom_host_fasta` takes a **comma-separated string**, not a YAML list; spaces
around the commas are ignored, and the paths themselves may not contain commas
or spaces. Earlier versions read the whole string as one path, so a list failed
with a missing-file error.

```yaml
# Correct - comma-separated string
custom_host_fasta: "/path/file1.fasta,/path/file2.fasta,/path/file3.fasta"
custom_host_fasta: "/path/file1.fasta, /path/file2.fasta"

# Incorrect - YAML list (not supported)
custom_host_fasta:
  - "/path/file1.fasta"
  - "/path/file2.fasta"
```

All the genomes go into one index; the bwa-mem3 build requests ~24 GB RAM per
Gbp of combined genome, so raise `--max_memory` accordingly. Examples for several hosts:
[Multiple Host Genomes in a Params File](DECONTAMINATION_QUICK_REFERENCE.md#multiple-host-genomes-in-a-params-file).

### Slow index building or decontamination

- Pre-build the index once and reuse it, or keep the same `--databases_dir`: the index
  the pipeline builds from the default genomes is stored there and later runs skip the
  build. The recipe for building one by hand is
  [Building Combined Index](DECONTAMINATION_QUICK_REFERENCE.md#building-combined-index).
- Under `--read_aligner bowtie2`, the human index build takes about an hour. bowtie2
  runs with `--local`, so `--bowtie_score_min` takes the local form `G,<a>,<b>`
  (default `G,15,6`)

---

## Cloud Execution Issues

### AWS: Access denied

**Error:**
```
Access Denied (Service: Amazon S3)
```

**Solution:**
1. Check AWS credentials:
   ```bash
   aws sts get-caller-identity
   ```

2. Verify S3 bucket permissions
3. Check IAM role attached to Batch compute environment

### AWS: Batch job failed

**Error:**
```
Essential container in task exited
```

**Solution:**
1. Check CloudWatch logs for the job
2. Verify compute environment has sufficient resources
3. Check container can access S3 paths

### Spot or preemptible instances: tasks are reclaimed

**Symptom:** on spot (AWS), preemptible/spot (Google Cloud) or low-priority (Azure)
instances, tasks fail when their instance is taken back.

**What the pipeline does:** a task that fails with exit status 130-145 or 104, or with
the preemption status of Google Batch (14) or Azure Batch (50001), is retried; the cloud
profiles allow 3 retries. If tasks keep being reclaimed, use on-demand instances for the
long ones (assembly, GTDB-Tk, eggNOG-mapper), or a queue with fewer interruptions.

### GCP: Quota exceeded

**Error:**
```
Quota exceeded for resource
```

**Solution:**
1. Request quota increase in GCP Console
2. Use smaller instance types
3. Reduce parallelism with `-queue-size`

### Azure: Authentication failed

**Symptom:** the run stops before any task starts, with an authentication or
authorization error from Azure Batch or Azure Storage.

**Solution:**
1. Verify environment variables:
   ```bash
   echo $AZURE_BATCH_ACCOUNT_NAME
   echo $AZURE_STORAGE_ACCOUNT_NAME
   ```

2. Check account keys are correct
3. Verify account is in correct region

---

## Output Issues

### Missing output files

**Symptom:** Expected output files not present

**Solution:**
1. Check if process completed:
   ```bash
   cat .nextflow.log | grep -i error
   ```

2. Check that you are looking in the right folder: every output and the option that
   produces it are in the manual,
   [Outputs and How to Read Them](manual.md#7-outputs-and-how-to-read-them). Clean reads
   are published only with `--store_clean_reads` (`clean_reads/<sample>/`), and a
   co-assembly's outputs are under `<stage>/coassembly/` instead of `per_sample/`
3. Check work directory for intermediate files

### No bins: empty bin tables, `SKIPPED.txt` instead of bins

**Symptom:** the run succeeds, but `04_binning/` has no bins. A bin folder holds
only `SKIPPED.txt`, and `pipeline_info/binners_without_bins.tsv` lists the binners
that gave none, with the reason. The bin tables (`Mag_quality_summary.csv`,
`MAGs_tax_summary.csv`, `Bin_summary.csv`) have a header and no rows, the plots
say "No bins were assessed" / "No MAGs were classified", and the log shows
warnings such as `all CheckM2 quality reports are empty` or
`No refined bins for coassembly: skipping bin depth`.

**Cause:** binning found nothing usable on this data. This is common for
host-dominated or shallow samples, where little microbial DNA is left after
host removal:

- `SemiBin found no bins`: SemiBin2 had no bin before reclustering.
- `All contigs < <N>bp - SemiBin skipped`: no contig is long enough for SemiBin2.
- `No bin reached <completeness>% completeness and <contamination>% contamination`:
  Binette ran, but no refined bin passed `--bin_min_completeness` /
  `--bin_max_contamination` (default 50 / 10).
- `No bins available for refinement`: no binner produced a bin for Binette.
- `No contig reaches MetaBAT2's minimum contig length (--metabat_minContig) - MetaBAT2 skipped`:
  the assembly has contigs, but none of `--metabat_minContig` bp (2500 by
  default), and MetaBAT2 cannot run without one.

An assembly with no contig at all after the length filter (every contig below
`--bbmap_length`) goes no further: the log warns `Assembly <id> (...) has no
contig of at least <N> bp after the length filter`, the assembly is listed in
`pipeline_info/empty_assemblies.tsv` (assembly, its samples, contigs before the
filter, the minimum length) and has no binning, contig taxonomy, contig ARG or
contig functional results. Its samples keep their QC, taxonomy and read-level
results, and the summary names it under Attention. Under co-assembly that
covers every sample of the co-assembly. The file is written only when a run
has such an assembly (a run removes the one an earlier run left in the same
`--output`).

The run finishes on purpose instead of failing. A report step still fails when
an input file is missing, which points to a real pipeline problem.

**What to try:** check the clean-read counts in `Reads_report.csv` and the
assembly size first. Co-assembling samples (`--assembly_mode coassembly`) or
sequencing deeper gives the binners more coverage. Lowering the refinement
thresholds keeps lower-quality bins, at the cost of more incomplete or
contaminated MAGs.

### Corrupted output files

**Symptom:** Output files have zero size or are truncated

**Solution:**
1. Check disk space during execution
2. Verify process exit status in trace file
3. Re-run with `-resume`

### `-resume` re-runs a summary or batch step that already finished

**Symptom (older pipeline versions):** a resumed run that changed nothing still re-runs a step
that combines many samples. The steps affected were the co-assembly (`MEGAHIT` / its read
alignment), `METAWRAP` (since replaced by Binette), `CHECKM2_BATCH`, `GTDB_TK_BATCH`, or one of the report steps (reads,
taxonomy, ARG, RGI and bin reports).

**Cause:** these steps received their inputs in the order the upstream tasks happened to
finish, which can differ between runs and changes the step's cache key.

**Solution:** fixed in the current release; inputs are now passed in a fixed order (by sample).
After upgrading, an existing run may re-run each of these steps once on its next `-resume`,
then stays fully cached. Note that MEGAHIT itself is not byte-reproducible with several
threads (a re-run can differ in a handful of contigs), so a co-assembly that re-runs is not
expected to be identical to the previous one.

---

## Debug Mode

### Enable verbose logging

```bash
nextflow run main.nf \
    -profile docker \
    --input samplesheet.csv \
    --output ./results \
    -with-trace \
    -with-report \
    -with-timeline \
    -with-dag \
    -dump-channels
```

For a `-resume` that re-runs tasks it should reuse, add the `debug` profile
(`-profile docker,debug`): it keeps the work directory, dumps each task's hash inputs to
`.nextflow.log` (compare two runs' hashes to see which input changed) and prints each
task's host name.

### Inspect failed process

```bash
# Find work directory of failed task
cat .nextflow.log | grep -A5 "Error executing process"

# Inspect work directory
ls -la work/xx/xxxxxxxx/
cat work/xx/xxxxxxxx/.command.log
cat work/xx/xxxxxxxx/.command.err
```

### Resource use of a finished run

Every run writes `pipeline_info/execution_report_<timestamp>.html` (resource use per
process), `execution_timeline_<timestamp>.html` and `execution_trace_<timestamp>.txt`
(one line per task: run time, %CPU, peak memory, I/O, the requested CPUs, memory and
time, the attempt and the work directory). Compare a task's peak memory and time with its
request before raising limits.

### Test with stub mode

```bash
# Dry run without executing actual commands (test profile supplies the input/output params)
nextflow run main.nf -profile test,docker -stub
```

### Preview the workflow graph

```bash
# Resolve parameters and wiring without executing any process
nextflow run main.nf -profile docker --input samplesheet.csv --output ./results -preview
```

---

## Quick Fixes Checklist

- [ ] Using the latest pipeline version
- [ ] Samplesheet exists and is formatted correctly (`sample,r1,r2,s` header)
- [ ] FASTA/FASTQ files exist and paths are absolute
- [ ] Sufficient disk space and memory allocated
- [ ] YAML syntax is correct (lists such as `custom_host_fasta` and `binners` are comma-separated strings)
- [ ] Work directory exists (for `-resume`)
- [ ] Container runtime works (Docker/Singularity)

---

## Getting Help

### Collect debug information

Before asking for help, gather:

1. **Nextflow version:** `nextflow -version`
2. **Error message:** Copy full error output
3. **Log file:** `.nextflow.log`
4. **Trace file:** `pipeline_info/execution_trace_*.txt`
5. **Command used:** Full nextflow command

### Resources

- **GitHub Issues:** https://github.com/gene2dis/BugBuster/issues
- **Nextflow Documentation:** https://nextflow.io/docs/latest/
- **Nextflow Slack:** https://www.nextflow.io/slack-invite.html
- **Contact:** ffuentessantander@gmail.com

### Reporting bugs

When reporting bugs, include:

1. Minimal reproducible example
2. Expected vs actual behavior
3. Environment details (OS, container runtime, cloud provider)
4. Relevant log snippets
