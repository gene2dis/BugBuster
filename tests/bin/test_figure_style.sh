#!/bin/bash
#
# The shared figure style, bin/figure_style.py (roadmap Phase 45d):
#   - the palettes: categories, ramps and ordered classes are told apart in
#     normal vision, under simulated colour blindness and in greyscale, and no
#     script has colours of its own (tests/bin/figure_palette.py)
#   - every per-sample figure of the summary with 100 samples and with one, and
#     heatmaps of edge cases (tests/bin/figure_cases.py), through the figure check
#   - the figure check itself: it reports each fault of a figure drawn with one
#   - the same data give the same PDF and SVG, byte for byte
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
start "log axes: two to six ticks, inside the axis, in a narrow range too" py "${PALETTE}" ticks
join

CASES="${SCRIPT_DIR}/figure_cases.py"
start "100 samples: every per-sample figure is drawn" py "${CASES}" samples_100 "${TMP_DIR}/100"
start "one sample: every per-sample figure is drawn" py "${CASES}" samples_1 "${TMP_DIR}/1"
start "heatmaps of edge cases are drawn, and none without a value" py "${CASES}" odd "${TMP_DIR}/odd"
start "the same figures a second time" py "${CASES}" samples_1 "${TMP_DIR}/again"
start "figures with one fault each are drawn" py "${CASES}" wrong "${TMP_DIR}/wrong"
join

# shellcheck disable=SC2329
captions() {
    # above 80 samples no sample is labelled: the captions name the low-depth ones; a row limit is stated
    grep -q '"qc_read_fate": .*the low-depth samples are sample_008, sample_041, sample_042\.' 100/captions.json &&
        grep -q '"taxonomy_species_heatmap": .*Only the 60 rows with the highest values are drawn; the source data hold all' 100/captions.json &&
        grep -q '"arg_priority_heatmap": .*Only the first 60 rows are drawn; the source data hold all 70\.' 100/captions.json &&
        [ "$(cut -d, -f1 100/figures/arg_priority_heatmap.csv | sort -u | wc -l)" -eq 71 ] &&
        ! grep -q 'log10' 100/captions.json 1/captions.json
}
# shellcheck disable=SC2329
faults() {
    # each figure of 'wrong' has the one problem it is named after
    ! "${SCRIPT_DIR}/figure_check.sh" wrong > wrong.txt || return 1
    cat wrong.txt
    grep -q "/small_text.pdf: text under 6 pt: 'depth' (5)" wrong.txt &&
        grep -q '/other_font.pdf: font not Inter' wrong.txt &&
        grep -q '/wrong_width.pdf: width 100.0 mm' wrong.txt &&
        grep -q '/ascii_operator.pdf: ASCII operator' wrong.txt &&
        grep -q '/log10_label.pdf: log10 in place' wrong.txt &&
        grep -q '/raw_column.pdf: column name as a label' wrong.txt &&
        grep -Eq '/cut_label.pdf: (text over the edge|letters of the labels missing)' wrong.txt &&
        [ "$(grep -c '\.pdf: ' wrong.txt)" -eq 7 ]
}
# shellcheck disable=SC2329
same() {
    diff -r 1 again
}
start "the figures pass the figure check (100 samples, one sample, edge cases)" \
    "${SCRIPT_DIR}/figure_check.sh" 100 1 odd
start "captions: low-depth samples named above 80 samples, row limit stated, CSV complete" captions
start "the figure check reports each fault, and only it" faults
start "the same data give the same files" same
join

echo
echo "passed: ${PASS}, failed: ${FAIL}"
[ "${FAIL}" -eq 0 ]
