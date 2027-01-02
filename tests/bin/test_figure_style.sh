#!/bin/bash
#
# The shared figure style, bin/figure_style.py (roadmap Phase 45d):
#   - the palettes: categories, ramps and ordered classes are told apart in
#     normal vision, under simulated colour blindness and in greyscale, and no
#     script has colours of its own (tests/bin/figure_palette.py)
#
# Python runs inside the image pinned in modules/local/results_summary/main.nf.
# BB_REPO=<checkout>: test that checkout's bin/ and assets/ instead of this
# one's (to see a check fail on an older version).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
CODE_DIR="$( cd "${BB_REPO:-${REPO_DIR}}" && pwd )"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" \
    "${REPO_DIR}/modules/local/results_summary/main.nf" | tr -d "'" | head -1)
py() {
    docker run --rm -i -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -e PYTHONPATH="${CODE_DIR}/bin:${SCRIPT_DIR}" -e CODE_DIR="${CODE_DIR}" \
        -v "${REPO_DIR}:${REPO_DIR}:ro" -v "${CODE_DIR}:${CODE_DIR}:ro" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" \
        "${IMG}" python3 "$@"
}

PASS=0
FAIL=0
# The checks do not depend on each other and run side by side, each in its own container:
#   start <description> <command>   a command, started in the background
#   join                            wait for them and report them, in order
DESC=() PID=() N=0
start() {
    DESC[N]="$1"
    shift
    "$@" > "check${N}.log" 2>&1 &
    PID[N]=$!
    N=$((N + 1))
}
join() {
    local i
    for i in "${!PID[@]}"; do
        if wait "${PID[i]}"; then
            echo "✓ ${DESC[i]}"
            PASS=$((PASS + 1))
        else
            sed 's/^/  | /' "check${i}.log"
            echo "✗ ${DESC[i]}"
            FAIL=$((FAIL + 1))
        fi
    done
    PID=()
}

echo "=== figure style ==="
echo "image: ${IMG}"
cd "${TMP_DIR}"

PALETTE="${SCRIPT_DIR}/figure_palette.py"
start "categories: told apart by every sight, 3:1 on white, none black, a marker each" py "${PALETTE}" categories
start "ramps, ARG tiers and MAG quality: even steps, ordered in greyscale, clear of an empty cell" py "${PALETTE}" ramps
start "one source of colours: no script has its own; the report pages use the same accent" py "${PALETTE}" one_source
start "widths of 89, 120 and 183 mm; no sample label under 6 pt" py "${PALETTE}" sizes
join

echo
echo "passed: ${PASS}, failed: ${FAIL}"
[ "${FAIL}" -eq 0 ]
