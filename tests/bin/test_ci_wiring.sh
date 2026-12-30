#!/bin/bash
#
# Every shell test suite runs in CI (roadmap Phase 25, RV27; review finding
# R8-15): ci.yml has one step per tests/bin/test_*.sh, written by hand, so a
# new suite used to sit unused until someone added its step. Fails when
#   - a tests/bin/test_*.sh is not called in .github/workflows/ci.yml,
#   - it is called where its failure may not fail CI: "||", "&&" or a pipe
#     after the call on its logical line (GitHub's default shell is bash -e
#     without pipefail, and -e ignores a failure inside an && list), a "set +e"
#     before it in the same run block, continue-on-error on its step or job,
#     or an if: on its step or job, whatever the condition (roadmap Phase 38d,
#     RW22), or
#   - ci.yml calls a tests/bin/test_*.sh that does not exist.
# A suite that runs elsewhere on purpose would be listed in NOT_IN_CI with
# the reason (none today).
#
# Requires python3 with PyYAML (CI: apt python3-yaml).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
CI="${CI_WORKFLOW:-${REPO_DIR}/.github/workflows/ci.yml}"
NOT_IN_CI=()

PASS=0
FAIL=0
ok() { echo "✓ $1"; PASS=$((PASS + 1)); }
ko() { echo "✗ $1"; FAIL=$((FAIL + 1)); }
# has_line <list> <line>: <line> is a whole line of <list>. A here-string, not
# "printf | grep -q": grep -q closes the pipe at its match, and a printf still
# writing then ends with SIGPIPE, which pipefail turns into "not found"
# (at random on a loaded host; roadmap Phase 41c, RX34)
has_line() { grep -qxF -- "$2" <<< "$1"; }

echo "=== CI wiring of the tests/bin suites ==="

# The suites ci.yml runs, read from its steps (python3 with PyYAML, as on the
# CI runners): a call counts when a logical line of a step's run script starts
# with tests/bin/test_<name>.sh (after optional VAR=value assignments) and its
# failure fails the job (the header lists what makes it "quiet"). Quoted text
# after the call is ignored, so an argument may hold a | or an &&
calls=$(python3 -I - "${CI}" <<'PY'
import re, sys
import yaml

wf = yaml.safe_load(open(sys.argv[1]))
# continue-on-error may be an expression: only absent or false is safe
quiet_keys = lambda d: str(d.get("continue-on-error", False)).strip().lower() != "false" or "if" in d
for job_id, job in (wf.get("jobs") or {}).items():
    job_quiet = quiet_keys(job)
    for step in job.get("steps") or []:
        quiet = job_quiet or quiet_keys(step)
        errexit_off = False
        script = re.sub(r"\\\n", " ", step.get("run") or "")
        for line in script.splitlines():
            if re.match(r"\s*set\s+(\+[a-z]*e|\+o\s+errexit)", line):
                errexit_off = True
            elif re.match(r"\s*set\s+(-[a-z]*e|-o\s+errexit)", line):
                errexit_off = False
            m = re.match(r"\s*(?:[A-Za-z_][A-Za-z0-9_]*=(?:\"[^\"]*\"|'[^']*'|\S*)\s+)*(tests/bin/test_[A-Za-z0-9_]+\.sh)\b(.*)", line)
            if m:
                rest = re.sub(r"\"[^\"]*\"|'[^']*'", "", m.group(2))
                rest = re.sub(r"\d*>&\d+|&>>?|\s#.*", " ", rest)
                state = "quiet" if quiet or errexit_off or re.search(r"[|&]", rest) else "ok"
                print(f"{m.group(1)}\t{state}\t{job_id}")
PY
) || { ko "could not read ${CI#"${REPO_DIR}/"} as YAML"; calls=""; }
called=$(printf '%s\n' "${calls}" | awk -F'\t' '$2 == "ok" {print $1}' | sort -u)
quieted=$(printf '%s\n' "${calls}" | awk -F'\t' '$2 == "quiet" {print $1}' | sort -u)
not_in_ci=$(printf '%s\n' "${NOT_IN_CI[@]+"${NOT_IN_CI[@]}"}")
# longer than a pipe holds (64 KiB), so a lookup through a pipe always fails here
if has_line "$(seq 1 200000)" 1; then ok "a match on the first line of a long list is found"
else ko "a match on the first line of a long list is not found (SIGPIPE under pipefail)"; fi
n_suites=0
for f in "${REPO_DIR}"/tests/bin/test_*.sh; do
    rel="tests/bin/$(basename "${f}")"
    n_suites=$((n_suites + 1))
    if has_line "${not_in_ci}" "${rel}"; then
        ok "${rel} (not in CI on purpose)"
    elif has_line "${called}" "${rel}"; then
        ok "${rel} runs in ci.yml"
    elif has_line "${quieted}" "${rel}"; then
        ko "${rel} runs in ${CI#"${REPO_DIR}/"} but cannot fail it (||, &&, | or & after the call, set +e before it, continue-on-error or an if:)"
    else
        ko "${rel} is not run by ${CI#"${REPO_DIR}/"}: add a step for it"
    fi
done
while read -r rel; do
    [ -z "${rel}" ] && continue
    if [ -f "${REPO_DIR}/${rel}" ]; then
        :
    else
        ko "ci.yml runs ${rel}, which does not exist"
    fi
done <<< "$(printf '%s\n%s\n' "${called}" "${quieted}")"
[ "${n_suites}" -gt 0 ] && ok "${n_suites} suites found" || ko "no tests/bin/test_*.sh found"

echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
