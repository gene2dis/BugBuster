# BugBuster Deployment Guide

This guide covers deploying BugBuster on different compute infrastructures.
The cloud/HPC profile parameters used below (`aws_*`, `gcp_*`, `azure_*`,
`slurm_*`) are formally documented in
[`parameters.md` § Cloud & HPC Profile Parameters](parameters.md#cloud--hpc-profile-parameters);
the chosen cloud profile needs a work directory in its cloud storage, given with its
`--*_workdir` parameter or with Nextflow's `-work-dir` (see that section).

## Table of Contents

- [Local Execution](#local-execution)
- [HPC Clusters (SLURM)](#hpc-clusters-slurm)
- [AWS Batch](#aws-batch)
- [Google Cloud](#google-cloud)
- [Azure Batch](#azure-batch)
- [Seqera Platform](#seqera-platform)

---

## Local Execution

### Docker (Recommended)

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker
```

### Singularity

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile singularity
```

### Sizing the local pool

With the local executor, `--max_cpus` and `--max_memory` are the run's whole pool as well
as each task's cap. The executor has no priorities: it starts any queued task that fits,
so a 16-CPU task (`MEGAHIT`, `WOLTKA_ALIGN`, `HUMANN`, `EGGNOG_MAPPER_SEARCH`) waits until
16 CPUs are free at once while smaller tasks take the CPUs freed in between. A run that
assembles and also runs read-level steps (ARGs-OAP, RGI, K-MARVEL, Woltka, HUMAnN) should
have room for two 16-CPU tasks, `--max_cpus 32` or more (40 with the 2-8 CPU tasks
beside them); in a 28-CPU pool the assembly can start hours late, behind the read-level
16-CPU tasks queued before it. See
[troubleshooting](troubleshooting.md#the-assembly-megahit-starts-hours-after-the-run-while-read-level-steps-run).

---

## HPC Clusters (SLURM)

Nextflow runs in one long, small job (or a `tmux` session on a login node, where the site
allows it) and submits every task as its own SLURM job with `sbatch`. The `slurm` profile
(`conf/slurm.config`) sets the executor, the partitions, the account and the image cache.

CI tests the profile on a one-node SLURM (23.11 and 25.11 were used) with stub tasks (submission, partitions,
retries of stopped jobs, `TMPDIR`). It has not been run on a production cluster since that
test was added: try a small samplesheet first.

### Step by step

1. **Check the node software**: Nextflow 25.10.0 or later with Java 17 or later where the run
   starts, and Singularity 3.6 or later, or Apptainer, on every compute node. The default
   aligner (bwa-mem3) needs CPUs with AVX2; in a mixed cluster select them
   (`--slurm_cluster_options='--constraint=avx2'`, with your site's feature name) or use
   `--read_aligner bowtie2`.
2. **Use a file system every node sees** for the launch directory, `--output`,
   `--databases_dir`, the image cache and Nextflow's work directory (`-work-dir`), for example
   the project's scratch space. A node's own `/tmp` does not work for these.
3. **Look up the partitions** and their limits: `sinfo -o "%P %l %c %m %a"` lists name, time
   limit, CPUs and memory (MB) per node.
4. **Write the site's settings once**, in a params file:

   ```yaml
   # site.yaml
   slurm_account: my_allocation        # if the site needs one
   slurm_queue: general                # up to 24 h; leave out for the cluster's default partition
   slurm_queue_short: short            # up to 8 h (optional)
   slurm_queue_long: long              # over 24 h (optional)
   singularity_cache: /shared/project/containers
   databases_dir: /shared/project/bugbuster_databases
   max_cpus: 32                        # the largest node a job may use
   max_memory: 250.GB
   max_time: 168.h                     # the longest limit of the partitions above
   ```

5. **Submit the run**:

   ```bash
   #!/bin/bash
   #SBATCH --job-name=bugbuster
   #SBATCH --partition=long
   #SBATCH --time=7-00:00:00
   #SBATCH --cpus-per-task=2
   #SBATCH --mem=8G
   #SBATCH --output=bugbuster_%j.log

   # module load nextflow apptainer     # as your site names them
   export NXF_OPTS='-Xms1g -Xmx6g'
   export NXF_ANSI_LOG=false

   exec nextflow run /path/to/BugBuster/main.nf \
       -profile slurm,singularity \
       -params-file site.yaml \
       --input samplesheet.csv \
       --output /scratch/project/results \
       -work-dir /scratch/project/work \
       -resume
   ```

   This job only submits and watches the others, but it must outlive them: give it the time of
   the whole run. If it ends early, submit the same script again from the same directory;
   `-resume` takes up the finished tasks. To stop a run, `scancel --signal=TERM --full <job id>`
   lets Nextflow cancel the jobs it submitted; check with `squeue -u $USER`.

### Partitions and time limits

Each task asks for the time of its resource label (4, 8, 24 or 72 h; 48 h for the large
database downloads), times the attempt, and goes to a partition by that time:

| Requested time | Partition |
|----------------|-----------|
| up to 8 h | `--slurm_queue_short`, or `--slurm_queue` without it |
| over 8 h, up to 24 h | `--slurm_queue` |
| over 24 h | `--slurm_queue_long`, or `--slurm_queue` without it |
| database downloads | `--slurm_queue_download`, or by time as above without it |

A retried task asks for more time, so it can move to the next partition. With none of these
set, no partition is named and SLURM uses the cluster's default one. Each option takes a list
too (`--slurm_queue general,shared`): SLURM then starts the job in the first one free.

**Set `--max_time` to the longest limit of your partitions.** SLURM does not refuse a job that
asks for more than its partition allows (unless the site sets `EnforcePartLimits`): the job
stays pending with the reason `PartitionTimeLimit` and the run waits for ever. In the same way
`--max_cpus` and `--max_memory` must fit the largest node; their defaults are 16 CPUs and
128 GB.

The download partition must allow 48 h. If its limit is shorter, lower the time of the downloads
to it in a file passed with `-c`:

```groovy
process {
    withLabel: 'process_download_extensive' { time = 24.h }
    withName:  'RGI_LOAD'                   { time = 24.h }
}
```

### Account, QOS and other sbatch options

`--slurm_account` gives the account. `--slurm_cluster_options` is passed to every `sbatch` as it
is; its value starts with dashes, so on the command line join it with `=`:

```bash
--slurm_cluster_options='--qos=long --constraint=avx2'
```

Settings for one process, and sites with rules of their own, go in a file passed with `-c`:

```groovy
// site.config
process {
    // a high-memory partition for the tasks that need one
    withName: 'GTDB_TK_BATCH|MEGAHIT' {
        queue = 'highmem'
    }
}
executor {
    // sites that refuse --mem and want --mem-per-cpu
    perCpuMemAllocation = true
}
```

### Containers

With Apptainer, use `-profile slurm,apptainer`, with `slurm` first: `conf/slurm.config` turns the
singularity engine on, and only an `apptainer` profile applied after it turns that off again
(on Nextflow 26.04 or later `apptainer,slurm` enables both engines and Nextflow
[refuses to start](troubleshooting.md#cannot-enable-more-than-one-container-engine); the same goes for `docker,slurm`). `--singularity_cache` and
`--singularity_run_options` apply to Apptainer too. Singularity needs version 3.6 or later (or any
Apptainer): the pipeline passes `--env` to some tasks.

Nextflow downloads each image once into `--singularity_cache` (default
`~/.singularity/cache`, often too small a quota: set a shared directory). It does so in the job
that runs Nextflow, not in the tasks, so that node needs internet access. Building an image
from Docker Hub or ghcr.io also uses the engine's own cache in your home directory; move it
with `SINGULARITY_CACHEDIR` or `APPTAINER_CACHEDIR`.

When the site gives jobs a `TMPDIR` of their own (`/scratch/job_123`), the profile mounts it in
the container. Other directories a task must see are added with
`--singularity_run_options='-B /data'`.

### Clusters whose compute nodes have no internet access

- **Databases**: name a partition with access (`--slurm_queue_download transfer`), or pass
  databases you already have with the `--custom_*` parameters
  ([manual, section 8](manual.md)). Databases are kept in `--databases_dir`, so only the first
  run downloads them.
- **Host and phiX genomes, and the sourmash database**: Nextflow downloads these itself, in the
  job that runs it, so `--slurm_queue_download` does not help. Run Nextflow on a node with access
  the first time, or give local copies: `--custom_decontamination_index`, or
  `--custom_host_fasta` with `--custom_phiX_fasta`, and `--custom_sourmash_db`.
- **Images and the nf-schema plugin**: run the same command once with `-stub` on a node with
  access, with the same `--singularity_cache` and another `--output`. It runs no analysis but
  downloads the plugin and every image that set of options uses. Then start the real run with
  `export NXF_OFFLINE=true`.

### When SLURM stops a job

A task killed for memory, for time, by a preemption or by a node failure is submitted again,
up to two times, with more memory and time each time (up to `--max_memory` and
`--max_time`). A few long tasks (GTDB-Tk, eggNOG-mapper, Woltka) are not repeated for memory once they
are at `--max_memory`, or only once when SLURM leaves no exit status. Any other error lets the running tasks end and stops the run; fix the cause and
`-resume`. See [troubleshooting](troubleshooting.md#slurm-a-job-fails-or-is-killed-at-its-time-limit).

### Creating an Institutional Profile

A params file with `-profile slurm,singularity` (above) is enough for most SLURM sites. A profile
of your own is for settings those parameters do not cover.

`conf/institutional.config` is a **template only** — no `institutional` profile is defined in `nextflow.config`, so it must be either registered as a profile (steps below) or passed directly with `-c conf/my_institution.config`. As a `-c` file it is for process, executor and engine settings: move its `params` block to a `-params-file` ([manual, section 11.1](manual.md#111-custom-configuration-file)).

1. Copy the template:
   ```bash
   cp conf/institutional.config conf/my_institution.config
   ```

2. Customize settings in the file

3. Add to `nextflow.config` profiles:
   ```groovy
   my_institution {
       includeConfig 'conf/my_institution.config'
   }
   ```

4. Run with your profile:
   ```bash
   nextflow run main.nf \
       --input samplesheet.csv \
       --output ./results \
       -profile my_institution
   ```

---

## AWS Batch

### Prerequisites

1. **AWS CLI configured** with credentials
2. **S3 bucket** for work directory and results
3. **AWS Batch** compute environment and job queue configured

The cloud batch services run tasks in Docker containers, so the `aws`, `gcp` and `azure` profiles
turn docker on: use them alone or with `docker`, in either order. `singularity`, `apptainer` and
`podman` do not work with them.

The `aws`, `gcp` and `azure` profiles submit up to 100 tasks at once (`executor.queueSize`).
To change it, pass a config file with `executor { queueSize = 500 }` with `-c`. `--max_cpus`
caps one task's CPUs and does not limit how many run together.

### Environment Variables

```bash
export AWS_ACCESS_KEY_ID="your_access_key"
export AWS_SECRET_ACCESS_KEY="your_secret_key"
export AWS_DEFAULT_REGION="us-east-1"
```

### Basic Execution

```bash
nextflow run main.nf \
    --input s3://bucket/samplesheet.csv \
    --output s3://bucket/results \
    -profile aws,docker \
    --aws_queue 'my-batch-queue' \
    --aws_region 'us-east-1' \
    --aws_workdir s3://bucket/work
```

### With Spot Instances

A task killed by a spot reclaim is retried under the pipeline-wide rule in `nextflow.config` (exit statuses 130–145 and 104, up to 2 retries). The `errorStrategy` and `maxRetries = 3` in `conf/aws.config` are currently overridden by that rule ([#31](https://github.com/gene2dis/BugBuster/issues/31)). Nextflow's own spot handling is set with `aws.batch.maxSpotAttempts` in a `-c` config.

### Fusion Filesystem (Recommended for Performance)

Enable Fusion for improved S3 performance:

```bash
nextflow run main.nf \
    --input s3://bucket/samplesheet.csv \
    --output s3://bucket/results \
    -profile aws,docker \
    --aws_workdir s3://bucket/work \
    -with-wave \
    -with-fusion
```

---

## Google Cloud

### Prerequisites

1. **Google Cloud SDK** authenticated
2. **GCS bucket** for work directory and results
3. **Google Cloud Batch** API enabled

### Authentication

```bash
gcloud auth application-default login
# Or set service account
export GOOGLE_APPLICATION_CREDENTIALS="/path/to/service-account.json"
```

### Basic Execution

```bash
nextflow run main.nf \
    --input gs://bucket/samplesheet.csv \
    --output gs://bucket/results \
    -profile gcp,docker \
    --gcp_project 'my-project-id' \
    --gcp_region 'us-central1' \
    --gcp_workdir gs://bucket/work
```

### With Preemptible/Spot Instances

```bash
nextflow run main.nf \
    --input gs://bucket/samplesheet.csv \
    --output gs://bucket/results \
    -profile gcp,docker \
    --gcp_project 'my-project-id' \
    --gcp_spot true \
    --gcp_workdir gs://bucket/work
```

---

## Azure Batch

### Prerequisites

1. **Azure Batch account** created
2. **Azure Storage account** for work directory
3. **Container registry** (optional, for custom images)

### Environment Variables

```bash
export AZURE_BATCH_ACCOUNT_NAME="mybatchaccount"
export AZURE_BATCH_ACCOUNT_KEY="batch_key"
export AZURE_STORAGE_ACCOUNT_NAME="mystorageaccount"
export AZURE_STORAGE_ACCOUNT_KEY="storage_key"
```

### Basic Execution

```bash
nextflow run main.nf \
    --input az://container/samplesheet.csv \
    --output az://container/results \
    -profile azure,docker \
    --azure_region 'eastus' \
    --azure_workdir az://container/work
```

The profile has not been run on Azure: its settings follow Nextflow's documentation and source, and
CI only checks that the pipeline launches with it. Try a small samplesheet first.

### Pool Size

The profile makes a pool of `--azure_vm_count` VMs (default 1) of type `--azure_vm_type`
(default `Standard_D4_v3`: 4 CPUs, 16 GB; many tasks ask for 8 or 16 CPUs and 36 GB or more, so a real run
needs a larger type). The pool keeps that size for the whole run: it does not grow with the queue. For more
tasks at once, ask for more VMs:

```bash
    --azure_vm_type 'Standard_E16_v3' --azure_vm_count 4
```

### With Spot Instances

```bash
nextflow run main.nf \
    --input az://container/samplesheet.csv \
    --output az://container/results \
    -profile azure,docker \
    --azure_spot true \
    --azure_workdir az://container/work
```

---

## Seqera Platform

[Seqera Platform](https://seqera.io/) (formerly Nextflow Tower) provides a web interface for launching and monitoring pipelines.

### Setup

1. Create account at [cloud.seqera.io](https://cloud.seqera.io)
2. Generate access token
3. Configure compute environment

### Launch via CLI

```bash
export TOWER_ACCESS_TOKEN="your_token"

nextflow run main.nf \
    --input samplesheet.csv \
    --output ./results \
    -profile docker \
    -with-tower
```

### Launch via Web Interface

1. Add pipeline to Launchpad
2. Configure compute environment
3. Set parameters
4. Launch run

---

## Resource Recommendations

### Machine Size and Databases

What each set of options asks of a node (memory, CPUs, database disk) is in the
manual's [hardware table](manual.md#hardware-requirements). On a cluster or in the
cloud, set `--max_memory` and `--max_cpus` to the largest node or instance type the
jobs can get: every request is capped by them. Decontamination and MEGAHIT request
72 GB each on the first attempt. The human decontamination index (~75 GB RAM with
bwa-mem3) is built once per `--databases_dir`, so put `--databases_dir` on storage
every node can read: the first run downloads and builds the databases there and
later runs reuse them. On small nodes or CPUs without AVX2, use
`--read_aligner bowtie2` (~6 GB, about an hour). To download databases by hand
instead (for compute nodes without internet access), see the manual,
[section 8](manual.md#manual-database-download).

> **Note — functional annotation branches on cloud executors:**
> `--contig_level_functional` runs under the docker-based `aws`, `gcp` and
> `azure` profiles using the pipeline-built eggNOG-mapper image
> (`ghcr.io/gene2dis/bugbuster-eggnog-mapper`; see the container note in
> [`manual.md`](manual.md)); its eggNOG-mapper search peaked at ~80 GB RAM on
> a real 5-sample co-assembly, so size the instance type / queue for it. The
> MAG branch (`--mag_level_functional`, Bakta) runs on any engine, and so
> is the read-level branch (`--read_level_functional woltka`) — but note its
> Bowtie2 alignment against WoLr2 needs ≥ 68 GB RAM per task, so size the
> cloud instance type / queue accordingly. The SUPER-FOCUS read backend
> (`--read_level_functional superfocus`) also runs on any engine; with
> `--superfocus_aligner mmseqs2` each task builds a ~13 GB k-mer index of the
> database in memory. The HUMAnN backend (`--read_level_functional humann`)
> runs on any engine too; its MetaPhlAn prescreen loads a ~20 GB Bowtie2
> index, so budget tens of GB of RAM per task (`process_high`).

---

## Troubleshooting

Cluster and cloud problems (SLURM jobs, access denied, quotas, spot instances,
authentication) are in [`troubleshooting.md`](troubleshooting.md#cloud-execution-issues),
with the rest of the troubleshooting. Questions:
[BugBuster GitHub Issues](https://github.com/gene2dis/BugBuster/issues),
[Nextflow documentation](https://nextflow.io/docs/latest/).
