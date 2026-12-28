#!/bin/bash
#
# -profile slurm on a real Slurm (roadmap Phase 38f): what the profile submits
# and what it does when Slurm stops a job. CI makes a one-node Slurm with
# tests/bin/setup_slurm_node.sh; the same in a container, from the repository
# root (Java and Nextflow must be in the image or mounted):
#   docker run --rm -h slurm -v "$PWD:/repo:ro" <image> bash -c \
#     '/repo/tests/bin/setup_slurm_node.sh && /repo/tests/bin/test_slurm_profile.sh'
#
#   1. A stub run of the pipeline with every --slurm_* option succeeds, and each
#      job has the account, the extra sbatch options and the partition its
#      requested time and label call for.
#   2. Without --slurm_queue no partition is named.
#   3. A job Slurm kills at its time limit, or one that is killed whole and leaves
#      no exit status (a failed node, a memory kill), is retried and succeeds; a retry whose time outgrows the
#      short partition leaves it; a job sbatch refuses stops the run.
#   4. A TMPDIR the site sets is mounted in the container; one the node lacks,
#      which Slurm replaces by /tmp, is not (checked with a stand-in for singularity
#      that prints its arguments: no container runs here).
#   5. Two 16-CPU jobs run side by side: the local pool (--max_cpus, --max_memory)
#      does not cap Slurm (Nextflow >= 26.10 applies executor.cpus / memory to it).
#
# No container engine is used, so this says nothing about the images
# (CONTRIBUTING.md, "Check a separate singularity image by hand").
#
# Requirements: nextflow, sbatch with the partitions main, short, long, download.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

command -v sbatch > /dev/null || { echo "no sbatch: run tests/bin/setup_slurm_node.sh on a CI runner or in a container first" >&2; exit 1; }

PASS=0
FAIL=0
pass() { echo "✓ $1"; PASS=$((PASS + 1)); }
fail() { echo "✗ $1"; FAIL=$((FAIL + 1)); }
export NXF_ANSI_LOG=false
cd "${TMP_DIR}"

echo "=== -profile slurm on $(sbatch --version), Nextflow $(nextflow -version 2>/dev/null | grep -o 'version [0-9.]*' | head -1) ==="

cat > fast.config <<'EOF'
singularity.enabled = false
executor { pollInterval = '2 sec'; queueStatInterval = '4 sec'; exitReadTimeout = '10 sec' }
EOF

# headers <work dir>: one line per job, "<name>|<partition>|<hours>|<account>|<comment>|<cpus>"
headers() {
    local f
    find "$1" -name .command.run | while read -r f; do
        awk '/^#SBATCH/ {
                 if ($2 == "-J") name = $3
                 if ($2 == "-p") part = $3
                 if ($2 == "-c") cpus = $3
                 if ($2 == "-t") { split($3, t, ":"); hours = t[1] + t[2] / 60 }
                 for (i = 2; i <= NF; i++) { if ($i ~ /^--account=/) acc = $i; if ($i ~ /^--comment=/) com = $i }
             }
             /^NXF_CHDIR|^# NEXTFLOW/ { exit }
             END { print name "|" part "|" hours "|" acc "|" com "|" (cpus ? cpus : 1) }' "${f}"
    done | sort
}

# --- 1. The pipeline, stub tasks, every option of the profile
printf 'sample,r1,r2,s\ntest_sample1,%s,%s,\n' "${REPO_DIR}/tests/data/reads/test_sample1_R1.fastq.gz" \
    "${REPO_DIR}/tests/data/reads/test_sample1_R2.fastq.gz" > samplesheet.csv
if nextflow run "${REPO_DIR}/main.nf" -stub -profile slurm -c fast.config --input samplesheet.csv --output out \
    --databases_dir "${TMP_DIR}/dbs" --taxonomic_profiler sylph,kraken2 --contig_tax_and_arg --include_binning --binners semibin,metabat2 \
    --contig_level_functional --rgi_prediction --integronfinder_prediction --genomad_prediction \
    --slurm_queue main --slurm_queue_short short --slurm_queue_long long --slurm_queue_download download \
    --slurm_account acc1 --slurm_cluster_options='--comment=bugbuster --nice=1' -w work_stub > stub.log 2>&1; then
    pass "stub run of the pipeline through sbatch"
else fail "stub run: $(grep -a -m3 -A3 ERROR stub.log || tail -5 stub.log)"; fi
headers work_stub > jobs.txt
n=$(wc -l < jobs.txt)
if [ "${n}" -ge 40 ]; then pass "${n} jobs submitted"; else fail "only ${n} jobs submitted"; fi
bad=$(grep -vF '|--account=acc1|--comment=bugbuster' jobs.txt || true)
if [ -z "${bad}" ]; then pass "every job has the account and the extra sbatch options"
else fail "jobs without the account or the extra options: ${bad}"; fi
bad=$(awk -F'|' '($2 == "short" && $3 > 8) || ($2 == "main" && $3 > 24) || $2 == ""' jobs.txt)
if [ -z "${bad}" ]; then pass "partitions fit the requested times (short up to 8 h, main up to 24 h)"
else fail "jobs on a partition too short for them: ${bad}"; fi
bad=$(grep -E 'FORMAT_|DOWNLOAD_|RGI_LOAD' jobs.txt | grep -vF '|download|' || true)
if [ -z "${bad}" ] && grep -qF '|download|' jobs.txt; then pass "database downloads on --slurm_queue_download"
else fail "downloads on another partition: ${bad:-no download job}"; fi
# hundreds of GB for some registry keys, one core (roadmap Phase 41b)
for job in FORMAT_KRAKEN_DB DOWNLOAD_GTDBTK_DB FORMAT_SYLPH_DB; do
    got=$(grep -F "${job}" jobs.txt | cut -d'|' -f3,6)
    if [ "${got}" = "48|1" ]; then pass "${job} asks for 48 h and one CPU"; else fail "${job}: hours|CPUs = ${got:-no job}"; fi
done
got=$(grep -E 'BRACKEN|RGI_REPORT|AGGREGATE_FUNCTIONS' jobs.txt | sed -E 's/.*(BRACKEN|RGI_REPORT|AGGREGATE_FUNCTIONS).*[|]/\1=/' | sort -u | tr '\n' ' ')
if [ "${got}" = "AGGREGATE_FUNCTIONS=2 BRACKEN=1 RGI_REPORT=2 " ]; then pass "small tasks ask for the CPUs they use"
else fail "CPUs of the small tasks: ${got}"; fi
for job in "RGI_BWT|long" "INTEGRONFINDER|main" "MEGAHIT|long"; do
    if grep -qE "${job%|*}[^|]*\\|${job#*|}\\|" jobs.txt; then pass "${job%|*} on ${job#*|}"
    else fail "${job%|*} not on ${job#*|}: $(grep "${job%|*}" jobs.txt)"; fi
done

# --- 2 and 3. Small processes under the pipeline's configuration
cat > probe.nf <<'EOF'
process OK {
    label 'process_medium'
    script: "true"
}
process GROWS {
    label 'process_low'
    script: "[ ${task.attempt} -gt 1 ] || exit 143"
}
process TIMEOUT {
    label 'process_low'
    script: "[ ${task.attempt} -gt 1 ] || sleep 300"
}
// kills the job's own shell, slurmstepd's child, before it can write .exitcode
process LOST {
    label 'process_low'
    script: """
    if [ ${task.attempt} -eq 1 ]; then
        p=\$\$
        while [ \$p -gt 1 ]; do
            up=\$(ps -o ppid= -p \$p | tr -d ' ')
            case "\$(ps -o args= -p \$up)" in slurmstepd*) kill -9 \$p ;; esac
            p=\$up
        done
        sleep 60
    fi
    """
}
process REFUSED {
    label 'process_low'
    script: "true"
}
workflow {
    if (params.probe == 'plain') { OK() }
    if (params.probe == 'refused') { REFUSED() }
    if (params.probe == 'stopped') { GROWS(); TIMEOUT(); LOST() }
}
EOF
cat > probe.config <<'EOF'
params.probe = 'stopped'
process {
    withName: 'TIMEOUT' { time = { 1.min * task.attempt } }
    withName: 'REFUSED' { queue = 'no_such_partition' }
}
EOF
# probe <name> [option]...: runs probe.nf; its trace and log are <name>.trace, <name>.log
probe() {
    local name="$1"; shift
    timeout 400 nextflow -log "${name}.nxf.log" run probe.nf -c "${REPO_DIR}/nextflow.config" -c fast.config -c probe.config \
        -profile slurm --output "out_${name}" -w "work_${name}" -with-trace "${name}.trace" "$@" > "${name}.log" 2>&1
}
if probe stopped --slurm_queue main --slurm_queue_short short --slurm_queue_long long; then pass "a run whose jobs Slurm stopped once succeeds"
else fail "run with stopped jobs: $(grep -a -m3 -E 'ERROR|Caused|terminated' stopped.log || tail -5 stopped.log)"; fi
got=$(headers work_stopped | awk -F'|' '$1 == "nf-GROWS" { print $2 ":" $3 }' | sort -t: -k2n | tr '\n' ' ')
if [ "${got}" = "short:8 main:16 " ]; then pass "a retry that asks for 16 h moves from the short partition to the default one"
else fail "partitions of a job retried with more time: ${got}"; fi
if probe plain --probe plain && [ -n "$(headers work_plain)" ] && [ -z "$(headers work_plain | awk -F'|' '$2 != ""')" ]; then
    pass "without --slurm_queue no partition is named"
else fail "run without --slurm_queue: $(headers work_plain; tail -3 plain.log)"; fi
for p in GROWS TIMEOUT LOST; do
    got=$(awk -F'\t' -v p="${p}" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["name"] ~ "^" p { printf "%s(%s) ", $c["status"], $c["exit"] }' stopped.trace)
    if [[ "${got}" =~ ^FAILED\(.*\)\ COMPLETED\(0\)\ $ ]]; then pass "${p}: retried, ${got}"
    else fail "${p}: ${got:-not in the trace}"; fi
done
if grep -qE '^FAILED\(-\)' <<< "${got}"; then pass "LOST: the first attempt left no exit status, the case the slurm rule retries"
else fail "LOST: an exit status where none was expected: ${got}"; fi
if probe refused --probe refused; then fail "a job sbatch refuses did not stop the run"
elif grep -qaiE 'invalid partition' refused.log; then pass "a job sbatch refuses stops the run with sbatch's message"
else fail "refused job: $(tail -5 refused.log)"; fi

# --- 4. TMPDIR in the container command
mkdir bin site_tmp
cat > bin/singularity <<'EOF'
#!/bin/bash
echo "ARGS $*"
EOF
chmod +x bin/singularity
touch image.sif
cat > tmp.nf <<'EOF'
process TMP {
    label 'process_low'
    container "${params.image}"
    script: "true"
}
process TMP_IN_TASK {
    label 'process_low'
    container "${params.image}"
    ext tmpdir_in_task: true
    script: "true"
}
workflow { TMP(); TMP_IN_TASK() }
EOF
printf "executor { pollInterval = '2 sec'; queueStatInterval = '4 sec' }\nparams.image = '%s'\n" "${TMP_DIR}/image.sif" > tmp.config
# container_args <name> <process>: what singularity was called with
container_args() { grep -lrE "^#SBATCH -J nf-$2$" "work_tmp_$1" --include=.command.run | sed 's/run$/log/' | xargs grep -h '^ARGS' || true; }
for c in "site:${TMP_DIR}/site_tmp" "missing:/nowhere/job1" "unset:"; do
    name="${c%%:*}"
    (
        if [ -n "${c#*:}" ]; then export TMPDIR="${c#*:}" NXF_TEMP=/tmp; else unset TMPDIR; fi
        export PATH="${TMP_DIR}/bin:${PATH}"
        nextflow -log "tmp_${name}.nxf.log" run tmp.nf -c "${REPO_DIR}/nextflow.config" -c tmp.config -profile slurm,singularity \
            --singularity_run_options='--cleanenv' --output "out_tmp_${name}" -w "work_tmp_${name}" > "tmp_${name}.log" 2>&1
    ) || fail "TMPDIR ${name}: $(tail -5 "tmp_${name}.log")"
done
args=$(container_args site TMP)
if [[ "${args}" == *"-B ${TMP_DIR}/site_tmp --cleanenv"* ]]; then pass "TMPDIR of the site is mounted, --singularity_run_options kept"
else fail "TMPDIR of the site: ${args}"; fi
args=$(container_args missing TMP)
if [[ -n "${args}" && "${args}" != */nowhere* && "${args}" == *--cleanenv* ]]; then pass "a TMPDIR the node lacks is not mounted"
else fail "missing TMPDIR: ${args}"; fi
args=$(container_args unset TMP)
if [[ -n "${args}" && "${args}" != *TMPDIR* && "${args}" == *--cleanenv* ]]; then pass "no TMPDIR, nothing added"
else fail "unset TMPDIR: ${args}"; fi
# the engine takes the last --env of a name
args=$(container_args missing TMP_IN_TASK)
if [ "$(grep -oE 'TMPDIR=\S+' <<< "${args}" | tail -1)" != "TMPDIR=/tmp" ] && [ -n "${args}" ]; then pass "ext.tmpdir_in_task still wins"
else fail "ext.tmpdir_in_task: ${args}"; fi

# --- 5. The local executor's pool (16 CPUs, 128 GB) is not Slurm's: each job waits for
# the other one's mark, which it only sees when both run at once
mkdir marks
cat > wide.nf <<'EOF'
process WIDE {
    label 'process_high'
    input:
    tuple val(name), val(other)
    script:
    """
    touch ${params.marks}/${name}
    for i in \$(seq 60); do
        if [ -e ${params.marks}/${other} ]; then break; fi
        sleep 1
    done
    # the first of two jobs run in turn never sees the second
    [ -e ${params.marks}/${other} ] && echo together > ${params.marks}/${name}.result || echo alone > ${params.marks}/${name}.result
    """
}
workflow { WIDE(channel.of(['a', 'b'], ['b', 'a'])) }
EOF
if timeout 400 nextflow -log wide.nxf.log run wide.nf -c "${REPO_DIR}/nextflow.config" -c fast.config -profile slurm \
    --marks "${TMP_DIR}/marks" --output out_wide -w work_wide > wide.log 2>&1; then
    got=$(cat marks/a.result marks/b.result | tr '\n' ' ')
    if [ "${got}" = "together together " ]; then pass "two 16-CPU jobs run side by side"
    else fail "two 16-CPU jobs ran one after the other: ${got}"; fi
else fail "two 16-CPU jobs: $(tail -5 wide.log)"; fi

echo ""
echo "Passed: ${PASS}, failed: ${FAIL}"
[ ${FAIL} -eq 0 ]
