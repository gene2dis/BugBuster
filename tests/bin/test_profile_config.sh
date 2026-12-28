#!/bin/bash
#
# The settings each profile makes are in force in the resolved config (roadmap
# Phase 22, RV15; review R2-02, R2-03, R2-13), checked with `nextflow config
# -profile <p> -flat` on the Nextflow the job installs (CI runs it on the
# minimum version and the latest: the legacy and the strict config parser
# order blocks differently).
#
# Before Phase 22 the process {} rules and conf/base.config came after the
# profiles {} block: under the strict parser (Nextflow >= 26.04) they replaced
# slurm's executor and queue size (16 instead of 100) and the cloud profiles'
# retries. Placing them before the profiles in turn let the legacy parser's
# profile withLabel blocks replace the whole label block (cpus, memory, time),
# so the labels must merge with slurm's queue routing: checked below.
#
# Also checked, from the resolved config of every profile:
#   - every errorStrategy starts with the terminate-on-unschedulable prefix, and
#     one that retries listed exit codes also retries the cloud preemption codes
#     (a withLabel / withName rule replaces the default under any profile);
#   - every database process stored with storeDir has a publishDir of its own,
#     so conf/base.config's default rule never copies a database into the
#     results directory (RV14; review R2-01);
#   - the cloud profiles launch, up to the missing work directory message;
# and, from the files, every errorStrategy in conf/ (the institutional template
# is not a profile) carries the prefix.
#
# `nextflow config` takes no parameters, so --slurm_queue_size given on the
# command line is not checked here; it is read when the config is parsed, like
# --max_cpus, whose command-line path tests/bin/test_resource_limits.sh covers.
#
# Requirements: nextflow (plugins for the cloud profiles are downloaded on
# first use).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

PASS=0
FAIL=0
pass() { echo "✓ $1"; PASS=$((PASS + 1)); }
fail() { echo "✗ $1"; FAIL=$((FAIL + 1)); }

PREFIX="task.exitStatus == Integer.MAX_VALUE && task.executor == 'local' ? 'terminate' :"
PREEMPT="task.exitStatus == ['google-batch': 14, 'azurebatch': 50001, 'slurm': Integer.MAX_VALUE][task.executor]"

resolve() {
    # resolve <profile|-> : the flat config, in ${TMP_DIR}/<name>.txt
    local name="${1//,/+}"
    local args=()
    [ "$1" != "-" ] && args=(-profile "$1")
    if ! (cd "${TMP_DIR}" && nextflow config "${args[@]}" -flat "${REPO_DIR}" > "${TMP_DIR}/${name}.txt" 2> "${TMP_DIR}/${name}.err"); then
        touch "${TMP_DIR}/${name}.failed"
    fi
}

expect() {
    # expect <profile> <exact flat line>...
    local profile="$1"; shift
    local file="${TMP_DIR}/${profile//,/+}.txt" line ok=1
    for line in "$@"; do
        if ! grep -qxF -- "${line}" "${file}"; then
            fail "${profile}: missing '${line}'"
            ok=0
        fi
    done
    [ ${ok} -eq 1 ] && pass "${profile}: $# settings in force"
    return 0
}

NXF_NUM=$(nextflow -version 2>/dev/null | grep -o 'version [0-9.]*' | head -1 | cut -d' ' -f2)
nxf_before() { [ "${NXF_NUM}" != "$1" ] && [ "$(sort -V <<< "$1"$'\n'"${NXF_NUM}" | head -1)" = "${NXF_NUM}" ]; }

ENGINES="conda docker singularity podman apptainer shifter charliecloud"
only_engine() {
    # only_engine <profile> <engine>: the one container engine the profile turns on
    local got
    got=$(grep -E "^(${ENGINES// /|})\.enabled = true$" "${TMP_DIR}/${1//,/+}.txt" | sed 's/\.enabled.*//' | tr '\n' ' ' || true)
    if [ "${got}" = "$2 " ]; then pass "$1: runs $2"; else fail "$1: engines turned on: ${got:-none} (expected $2)"; fi
}
engine_on() {
    # engine_on <engine>: the lines of a profile that enables <engine> only
    local e lines=()
    for e in ${ENGINES}; do
        if [ "${e}" = "$1" ]; then lines+=("${e}.enabled = true"); else lines+=("${e}.enabled = false"); fi
    done
    printf '%s\n' "${lines[@]}"
}

PROFILES="- debug docker singularity podman apptainer local_docker slurm_singularity test aws gcp azure slurm low_disk slurm,docker slurm,singularity slurm,podman slurm,apptainer singularity,slurm aws,docker gcp,docker azure,docker docker,aws docker,gcp docker,azure test,docker"

echo "=== Resolved profile config (version ${NXF_NUM}) ==="
# in parallel, eight at a time; a failure is reported from its .err file below
n=0
for p in ${PROFILES}; do
    resolve "${p}" &
    n=$((n + 1)); [ $((n % 8)) -ne 0 ] || wait
done
wait
for p in ${PROFILES}; do
    [ ! -f "${TMP_DIR}/${p//,/+}.failed" ] || fail "nextflow config -profile ${p} failed: $(head -3 "${TMP_DIR}/${p//,/+}.err")"
done

# --- No profile: the local pool from the max_* defaults, no database storage
expect - "executor.name = 'local'" "executor.\$local.cpus = 16" "executor.\$local.memory = '128.GB'" \
    "executor.queueSize = 16" "params.databases_dir = null"
# nf-test's config doubles that pool (tests/nextflow.config says why)
(cd "${TMP_DIR}" && nextflow -C "${REPO_DIR}/tests/nextflow.config" config -flat "${REPO_DIR}/tests" > nf-test.txt 2> nf-test.err) || true
expect nf-test "executor.\$local.cpus = 32" "executor.\$local.memory = '256 GB'" "executor.queueSize = 16"

# --- Container engines (local_docker is the docker profile)
for p in docker local_docker; do
    mapfile -t lines < <(engine_on docker)
    expect "${p}" "${lines[@]}" "docker.runOptions = '-u \$(id -u):\$(id -g)'"
done
for e in singularity podman apptainer; do
    mapfile -t lines < <(engine_on "${e}")
    expect "${e}" "${lines[@]}"
done
# No conda profile (removed before 2.0.0, roadmap Phase 41b): most modules have no
# conda package, so their tasks ran whatever the host had installed
if (cd "${TMP_DIR}" && nextflow config -profile conda -flat "${REPO_DIR}" > conda.txt 2>&1); then fail "-profile conda is accepted"
elif grep -qF "Unknown configuration profile: 'conda'" "${TMP_DIR}/conda.txt"; then pass "conda: no such profile"
else fail "-profile conda: $(tail -2 "${TMP_DIR}/conda.txt")"; fi

# --- --singularity_cache and --singularity_run_options reach both engines without
# slurm too (roadmap Phase 41b), and unset they leave Nextflow's defaults alone. A
# stand-in engine writes the "pulled" image and prints its arguments
mkdir "${TMP_DIR}/standin"
cat > "${TMP_DIR}/standin/singularity" <<'EOF'
#!/bin/bash
if [ "$1" = pull ]; then
    while [ $# -gt 1 ]; do [ "$1" != --name ] || name="$2"; shift; done
    echo image > "${name}"
else echo "ARGS $*"; fi
EOF
chmod +x "${TMP_DIR}/standin/singularity"
cp "${TMP_DIR}/standin/singularity" "${TMP_DIR}/standin/apptainer"
cat > "${TMP_DIR}/engine.nf" <<'EOF'
process ENGINE {
    container 'docker.io/fake/tool:1'
    script: "true"
}
workflow { ENGINE() }
EOF
engine_run() {
    # engine_run <engine> <case> [option]...: one task in ${TMP_DIR}/<engine>_<case>
    local dir="${TMP_DIR}/$1_$2" engine="$1"; shift 2
    mkdir "${dir}"
    (cd "${dir}" && unset NXF_SINGULARITY_CACHEDIR NXF_APPTAINER_CACHEDIR && PATH="${TMP_DIR}/standin:${PATH}" timeout 200 \
        nextflow run ../engine.nf -c "${REPO_DIR}/nextflow.config" -profile "${engine}" --output out "$@" > run.log 2>&1) || true
}
for e in singularity apptainer; do
    engine_run "${e}" set --singularity_cache "${TMP_DIR}/${e}_images" --singularity_run_options='-B /data' &
    engine_run "${e}" unset &
done
wait
for e in singularity apptainer; do
    args=$(cat "${TMP_DIR}/${e}_set"/work/*/*/.command.log 2>/dev/null | grep -a '^ARGS' || true)
    if [[ "${args}" == *" -B /data "* && "${args}" == *" ${TMP_DIR}/${e}_images/docker.io-fake-tool-1.img "* ]]; then
        pass "${e}: --singularity_cache and --singularity_run_options are used"
    else fail "${e}: --singularity_cache / --singularity_run_options: ${args:-$(tail -3 "${TMP_DIR}/${e}_set/run.log")}"; fi
    args=$(cat "${TMP_DIR}/${e}_unset"/work/*/*/.command.log 2>/dev/null | grep -a '^ARGS' || true)
    if [[ "${args}" == *" ${TMP_DIR}/${e}_unset/work/singularity/docker.io-fake-tool-1.img "* && "${args}" != *null* ]]; then
        pass "${e}: without them, Nextflow's own image folder and no extra option"
    else fail "${e} without the options: ${args:-$(tail -3 "${TMP_DIR}/${e}_unset/run.log")}"; fi
done

# Unset, neither key may be in the resolved config: a null there would replace the
# value of the user's own ~/.nextflow/config
for e in singularity apptainer; do
    if got=$(grep -E "^(singularity|apptainer)\.(cacheDir|runOptions) = " "${TMP_DIR}/${e}.txt"); then
        fail "${e}: set without the options, over the user's own config: ${got}"
    else pass "${e}: no image cache or run options of its own"; fi
done

# --- SLURM: executor and queue size of the profile, labels merged with its queues
SLURM_LINES=(
    "process.executor = 'slurm'"
    "executor.name = 'slurm'"
    "executor.queueSize = 100"
    "executor.submitRateLimit = '10 sec'"
    "process.maxRetries = 2"
    "process.'withLabel:process_single'.time = { 4.h * task.attempt }"
    "process.'withLabel:process_high'.cpus = 16"
    "process.'withLabel:process_high'.memory = { 72.GB * task.attempt }"
    "process.'withLabel:process_high'.time = { 72.h * task.attempt }"
)
for p in slurm slurm,singularity slurm,apptainer slurm_singularity; do
    expect "${p}" "${SLURM_LINES[@]}"
    # its image cache and TMPDIR mount, which an engine profile must not replace
    for e in singularity apptainer; do
        expect "${p}" "${e}.cacheDir = '${HOME}/.singularity/cache'" "${e}.pullTimeout = '60 min'" \
            "${e}.runOptions = '\$(if [ -d \"\$TMPDIR\" ] && [ \"\$TMPDIR\" != /tmp ]; then echo \"-B \$TMPDIR\"; fi)'"
    done
done
# The engine named after slurm is the one in force: 25.10 applies the profiles in
# the order of the config file, and ran singularity for slurm,apptainer
only_engine slurm singularity
for e in docker singularity podman apptainer; do only_engine "slurm,${e}" "${e}"; done
only_engine singularity,slurm singularity
mapfile -t lines < <(engine_on singularity)
expect slurm_singularity "${lines[@]}" "params.config_profile_name = 'SLURM HPC'"

# --- SLURM partitions by requested time (roadmap Phases 38b, RW11, and 38f): with a
# short partition, a process_low job goes there with its 8 h; IntegronFinder,
# process_low with 24 h, goes to the default one. What sbatch gets is checked by
# test_slurm_profile.sh. Read from task-less processes, since
# `nextflow config` takes no --slurm_queue_short
cat > "${TMP_DIR}/probe.nf" <<'EOF'
process NFCORE_INTEGRONFINDER {
    label 'process_low'
    input: val(meta)
    exec: println "PROBE ${task.process} ${task.queue} ${task.time}"
}
process SHORT_JOB {
    label 'process_low'
    input: val(meta)
    exec: println "PROBE ${task.process} ${task.queue} ${task.time}"
}
workflow { NFCORE_INTEGRONFINDER([id: 's1']); SHORT_JOB([id: 's1']) }
EOF
printf "process { withName: '.*' { executor = 'local'; cpus = 1; memory = '1.GB' } }\n" > "${TMP_DIR}/probe.config"
(cd "${TMP_DIR}" && timeout 200 nextflow -q run probe.nf -c "${REPO_DIR}/nextflow.config" -c probe.config -profile slurm \
    --slurm_queue main --slurm_queue_short short --output out > probe.log 2>&1) || true
got=$(grep -a '^PROBE' "${TMP_DIR}/probe.log" | sort | tr '\n' ';' || true)
if [ "${got}" = "PROBE NFCORE_INTEGRONFINDER main 1d;PROBE SHORT_JOB short 8h;" ]; then
    pass "slurm: IntegronFinder (24 h) on --slurm_queue, an 8 h process_low job on --slurm_queue_short"
else fail "slurm partitions: ${got:-$(tail -3 "${TMP_DIR}/probe.log")}"; fi

# --- Cloud executors: their executor, queue size and retries. The batch services
# run Docker images only: docker is on, whichever side of the cloud profile it is on
for c in aws gcp azure; do
    for p in "${c}" "${c},docker" "docker,${c}"; do only_engine "${p}" docker; done
done
for p in aws aws,docker docker,aws; do
    expect "${p}" "process.executor = 'awsbatch'" "executor.name = 'awsbatch'" "executor.queueSize = 100" "process.maxRetries = 3" "docker.enabled = true"
done
for p in gcp gcp,docker docker,gcp; do
    expect "${p}" "process.executor = 'google-batch'" "executor.name = 'google-batch'" "executor.queueSize = 100" "process.maxRetries = 3" "docker.enabled = true"
done
for p in azure azure,docker docker,azure; do
    expect "${p}" "process.executor = 'azurebatch'" "executor.name = 'azurebatch'" "executor.queueSize = 100" "process.maxRetries = 3" "docker.enabled = true"
done

# --- Retries: a process that sets its own maxRetries does not get the profile's (3 on
# the clouds, where a spot node can go away at any time) (roadmap Phase 41b)
for p in aws gcp azure; do
    expect "${p}" "process.maxRetries = 3"
    if got=$(grep -E "^process\.'withName:.*maxRetries = " "${TMP_DIR}/${p}.txt"); then
        fail "${p}: processes that do not follow its maxRetries: ${got}"
    else pass "${p}: every process follows its maxRetries"; fi
done

# --- Azure pool: a fixed size. Without autoScale Nextflow ignores a scale formula
# and a maximum, so neither may be there to promise otherwise (roadmap Phase 41b)
expect azure "azure.batch.pools.auto.vmCount = 1" "azure.batch.pools.auto.lowPriority = false"
if got=$(grep -E '^(azure\.batch\.pools\.auto\.(autoScale|scaleFormula|maxVmCount)|params\.azure_max_vms) =' "${TMP_DIR}/azure.txt"); then
    fail "azure: settings of an autoscaled pool in a fixed one: ${got}"
else pass "azure: no autoscale setting"; fi

# --- Cloud profiles launch: `nextflow config` does not build the executor's
# session, so a config the launch rejects resolves without an error above. With
# no work directory every launch must end in the pipeline's own message
printf 'sample,r1,r2,s\ntest_sample1,%s,%s,\n' "${REPO_DIR}/tests/data/reads/test_sample1_R1.fastq.gz" \
    "${REPO_DIR}/tests/data/reads/test_sample1_R2.fastq.gz" > "${TMP_DIR}/samplesheet.csv"
for p in aws gcp azure docker,slurm podman,slurm apptainer,slurm; do
    mkdir "${TMP_DIR}/launch_${p}"
    (cd "${TMP_DIR}/launch_${p}" && timeout 300 nextflow run "${REPO_DIR}/main.nf" -profile "${p}" -preview \
        --input ../samplesheet.csv --output out > launch.log 2>&1 || true) &
done
wait
# An Azure pool of no VMs would leave every task waiting: the schema refuses it
mkdir "${TMP_DIR}/launch_azure0"
(cd "${TMP_DIR}/launch_azure0" && timeout 300 nextflow run "${REPO_DIR}/main.nf" -profile azure -preview --azure_vm_count 0 \
    --input ../samplesheet.csv --output out > launch.log 2>&1 || true)
if grep -qE -- '--azure_vm_count .*: 0 is less than 1' "${TMP_DIR}/launch_azure0/launch.log"; then
    pass "azure: --azure_vm_count 0 stops the launch"
else fail "azure: --azure_vm_count 0 does not stop the launch with the schema's message: $(grep -a -m1 -A3 ERROR "${TMP_DIR}/launch_azure0/launch.log" || tail -3 "${TMP_DIR}/launch_azure0/launch.log")"; fi
for p in aws gcp azure; do
    if grep -qF -- "-profile ${p} requires an object-storage work directory: pass --${p}_workdir" "${TMP_DIR}/launch_${p}/launch.log"; then
        pass "${p}: the launch reaches the work directory check"
    else fail "${p}: the launch stops before the work directory check: $(grep -a -m1 ERROR "${TMP_DIR}/launch_${p}/launch.log" || tail -3 "${TMP_DIR}/launch_${p}/launch.log")"; fi
done

# An engine named before slurm (docs: name slurm first). Nextflow >= 26.04 applies
# the profiles in the command line's order, so slurm turns singularity on beside it:
# Nextflow itself stops, before any pipeline code runs. Older versions apply them
# in the order of nextflow.config and run the named engine
for e in docker podman apptainer; do
    log="${TMP_DIR}/launch_${e},slurm/launch.log"
    stop=$(grep -a -m1 -o 'Cannot enable more than one container engine.*' "${log}" || true)
    if nxf_before 26.04; then
        if [ -z "${stop}" ] && grep -qF 'Success      : true' "${log}"; then pass "${e},slurm: launches (before 26.04)"
        else fail "${e},slurm: ${stop:-$(tail -3 "${log}")}"; fi
    elif [[ "${stop}" == *"${e}"* && "${stop}" == *singularity* ]] && ! grep -qF 'Pipeline execution summary' "${log}"; then
        pass "${e},slurm: Nextflow stops on two engines"
    else fail "${e},slurm: expected Nextflow's stop on two engines: ${stop:-$(tail -3 "${log}")}"; fi
done

# --- Test profile: its own pool, and databases_dir from its output
for p in test test,docker; do
    expect "${p}" "executor.\$local.cpus = 2" "executor.\$local.memory = '6.GB'" "executor.queueSize = 2" \
        "params.output = 'test_results'" "params.databases_dir = 'test_results/../databases'"
done

# --- Every profile: error strategies and database publishing
for p in ${PROFILES}; do
    file="${TMP_DIR}/${p//,/+}.txt"
    [ -s "${file}" ] || continue
    bad=$(grep -E "errorStrategy = " "${file}" | grep -vF -- "${PREFIX}" || true)
    [ -z "${bad}" ] || fail "${p}: errorStrategy without the terminate prefix: ${bad}"
    bad=$(grep -E "errorStrategy = .*130\.\.145" "${file}" | grep -vF -- "${PREEMPT}" || true)
    [ -z "${bad}" ] || fail "${p}: errorStrategy retrying listed codes without the preemption codes: ${bad}"
    stored=$(grep -oE "^process\.'withName:[^']+'\.storeDir" "${file}" | sed -E "s/\.storeDir$//" || true)
    missing=""
    for sel in ${stored}; do
        grep -qF "${sel}.publishDir" "${file}" || missing="${missing} ${sel}"
    done
    [ -z "${missing}" ] || fail "${p}: stored without a publishDir of its own (base.config's default would copy them):${missing}"
    [ -z "${bad}${missing}" ] && pass "${p}: error strategies and database publishing"
    # the local pool is the local executor's alone: Nextflow >= 26.10 applies
    # executor.cpus / memory to the grid executors too (roadmap Phase 41b)
    bad=$(grep -E "^executor\.(cpus|memory) = " "${file}" | tr '\n' ' ' || true)
    if [ -z "${bad}" ]; then pass "${p}: no CPU or memory pool outside the local executor"; else fail "${p}: a pool for every executor: ${bad}"; fi
done

# --- conf/ files that are not profiles (templates included with -c)
for f in "${REPO_DIR}"/conf/*.config; do
    bad=$(grep -E "^\s*errorStrategy\s*=" "${f}" | grep -vF -- "${PREFIX}" || true)
    if [ -n "${bad}" ]; then fail "$(basename "${f}"): errorStrategy without the prefix: ${bad}"; fi
    bad=$(grep -E "^\s*errorStrategy\s*=.*130\.\.145" "${f}" | grep -vF -- "${PREEMPT}" || true)
    if [ -n "${bad}" ]; then fail "$(basename "${f}"): errorStrategy retrying listed codes without the preemption codes: ${bad}"; fi
done
pass "conf/*.config: every errorStrategy carries the prefix and, with listed codes, the preemption codes"

echo ""
echo "Passed: ${PASS}, failed: ${FAIL}"
[ ${FAIL} -eq 0 ]
