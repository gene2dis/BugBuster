#!/bin/bash
#
# Free-text and path params given as digits only (roadmap Phase 38b, RW12;
# review finding W1-01): --output 2024 or --summary_group_by 1 reads as a number,
# which the schema's "type": "string" used to stop at launch. One launch per
# case (-preview: nothing runs), on the Nextflow the job installs.
#   - the value passes, and a grouping param finds the column named 1
#   - a value the param's pattern refuses still stops (the schema applies no
#     pattern to a number; textParamsError() does)
#   - the number 0 stops with a message: it is false in Groovy, so the option
#     would be dropped silently
#
# Usage: test_text_params.sh          the cases below
#        test_text_params.sh --all    also one launch per widened param of the
#                                     schema: none may stop in the validation
#        JOBS=<n>                     launches at a time (default: 1 per 2 CPUs, at most 12)
#
# Requires nextflow and python3; no container runs.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="${REPO_DIR:-$( cd "${SCRIPT_DIR}/../.." && pwd )}"
TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT
CPUS=$(nproc)
JOBS="${JOBS:-$(( CPUS / 2 > 12 ? 12 : (CPUS / 2 > 1 ? CPUS / 2 : 1) ))}"

PASS=0
FAIL=0
pass() { echo "✓ $1"; PASS=$((PASS + 1)); }
fail() { echo "✗ $1"; FAIL=$((FAIL + 1)); }

READS="${REPO_DIR}/tests/data/reads"
printf "sample,r1,r2,s\ntest_sample1,%s,%s,\ntest_sample2,%s,%s,\n" \
    "${READS}/test_sample1_R1.fastq.gz" "${READS}/test_sample1_R2.fastq.gz" \
    "${READS}/test_sample2_R1.fastq.gz" "${READS}/test_sample2_R2.fastq.gz" > "${TMP_DIR}/ss.csv"
printf "sample\t1\t2\ntest_sample1\ta\t5\ntest_sample2\tb\t6\n" > "${TMP_DIR}/meta.tsv"
printf 'summary_depth_marks: "5000000"\nsummary_batch_label: "2024"\n' > "${TMP_DIR}/quoted.yaml"
printf 'summary_depth_marks: 5000000\nsummary_batch_label: 2024\n' > "${TMP_DIR}/unquoted.yaml"
# 0 is a number from the 25.10 command line and from a params file on any
# version; from the 26.04 command line it is the String "0", which counts as set
printf 'summary_batch_label: 0\n' > "${TMP_DIR}/zero.yaml"
META="--sample_metadata ${TMP_DIR}/meta.tsv"

NAMES=(); WANTS=(); ARGS=()
add() { NAMES+=("$1"); WANTS+=("$2"); ARGS+=("$3"); }   # <name> <ok | text of the error | valid> <options>
add "no extra param (control)"           ok "--output out"
add "--output 2024"                      ok "--output 2024"
add "--summary_depth_marks 5000000"      ok "--output out --summary_depth_marks 5000000"
add "--summary_batch_label 2024"         ok "--output out --summary_batch_label 2024"
add "--bowtie_mp 6"                      ok "--output out --bowtie_mp 6"
add "--slurm_account 12345"              ok "--output out --slurm_account 12345"
add "--slurm_queue 2024"                 ok "--output out --slurm_queue 2024"
add "--coassembly_group_by 1"            ok "--output out --assembly_mode coassembly --coassembly_group_by 1 ${META}"
add "--summary_group_by 1 --summary_order_by 2" ok "--output out --summary_group_by 1 --summary_order_by 2 ${META}"
add "params file, quoted digits"         ok "--output out -params-file ${TMP_DIR}/quoted.yaml"
add "params file, unquoted digits"       ok "--output out -params-file ${TMP_DIR}/unquoted.yaml"
add "--summary_depth_marks 4.1"          "does not match" "--output out --summary_depth_marks 4.1"
add "--summary_batch_label=-5"           "does not match" "--output out --summary_batch_label=-5"
add "params file, the number 0"          "counts as not set" "--output out -params-file ${TMP_DIR}/zero.yaml"
add "--summary_watchlist 2024, no such file" "the file or directory '2024' does not exist" "--output out --summary_watchlist 2024"
add "--max_time 24 (needs a unit)"       "Validation of pipeline parameters failed" "--output out --max_time 24"
# launch checks of the same phase (RW14)
cat > "${TMP_DIR}/mouse.config" <<'EOF'
params { host_ref_db { 'mouse' { title = "Mouse"; url = [ "https://example.org/mouse.fa.gz" ] } } }
EOF
add "--host_db mouse, a genome added in a -c file" ok "--output out --host_db mouse -c ${TMP_DIR}/mouse.config"
add "--host_db mouse without that file"  "--host_db mouse is not in the registry" "--output out --host_db mouse"
add "--metabat_minContig 1499"           "Validation of pipeline parameters failed" "--output out --metabat_minContig 1499"
if [ "${1:-}" = "--all" ]; then
    while read -r name; do
        add "--${name} 2024 passes the validation" valid "$([ "${name}" = output ] || echo '--output out') --${name} 2024 ${META}"
    done < <(python3 -I - "${REPO_DIR}/nextflow_schema.json" <<'EOF'
import json, sys
for g in json.load(open(sys.argv[1]))["$defs"].values():
    for n, p in g["properties"].items():
        if p.get("type") == ["string", "number"]: print(n)
EOF
)
fi

launch() {
    local dir="${TMP_DIR}/case_$1"; mkdir -p "${dir}"
    # shellcheck disable=SC2086
    (cd "${dir}" && timeout 300 nextflow run "${REPO_DIR}/main.nf" -profile test,docker -stub -preview \
        --input "${TMP_DIR}/ss.csv" $2 > run.log 2>&1; echo $? > rc) || true
}

echo "=== Digits-only text params ($(nextflow -version 2>/dev/null | grep -o 'version [0-9.]*' | head -1)) ==="
for i in "${!NAMES[@]}"; do
    while [ "$(jobs -rp | wc -l)" -ge "${JOBS}" ]; do wait -n || true; done
    launch "${i}" "${ARGS[$i]}" &
done
wait

for i in "${!NAMES[@]}"; do
    log="${TMP_DIR}/case_${i}/run.log"; rc=$(cat "${TMP_DIR}/case_${i}/rc")
    case "${WANTS[$i]}" in
        ok)    if [ "${rc}" -eq 0 ]; then pass "${NAMES[$i]}: launches"
               else fail "${NAMES[$i]}: $(tail -n 5 "${log}" | tr '\n' ' ' | cut -c1-300)"; fi ;;
        # it launches, or stops after the validation on the value itself (no such file 2024)
        valid) if [ "${rc}" -eq 0 ] || { ! grep -qaE "Validation of pipeline parameters failed|compilation failed|No signature of method|Cannot (cast|invoke)" "${log}" && tail -n 8 "${log}" | grep -qa 2024; }; then pass "${NAMES[$i]}"
               else fail "${NAMES[$i]}: $(tail -n 5 "${log}" | tr '\n' ' ' | cut -c1-300)"; fi ;;
        *)     if [ "${rc}" -ne 0 ] && grep -qaF -- "${WANTS[$i]}" "${log}"; then pass "${NAMES[$i]}: stops at launch"
               else fail "${NAMES[$i]}: exit ${rc}, expected '${WANTS[$i]}'"; fi ;;
    esac
done
echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
