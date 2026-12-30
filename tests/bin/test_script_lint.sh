#!/bin/bash
#
# Static checks of the repository's shell and Python scripts (roadmap Phase
# 41c, RX19), errors only:
#   - shellcheck at severity "error" on every file with a sh or bash first
#     line (bin/ps has no .sh name) and every *.sh;
#   - ruff on every *.py, rules E9, F63, F7 and F82: syntax errors,
#     comparisons that are always true, misplaced statements, undefined names.
# Style and warnings are left out on purpose: a fix in a bin/ script makes
# -resume rerun the tasks that call it. Code inside module script blocks is
# not covered.
#
# Each tool is first run on a file with an error, so a check that finds
# nothing is one that can.
#
# Requirements: docker, git.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
SHELLCHECK_IMG="koalaman/shellcheck:v0.11.0"
RUFF_IMG="ghcr.io/astral-sh/ruff:0.17.8"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

PASS=0
FAIL=0
ok() { echo "✓ $1"; PASS=$((PASS + 1)); }
ko() { echo "✗ $1"; FAIL=$((FAIL + 1)); }

in_img() {
    # in_img <dir> <image> <args...>: the tool on <dir>, read only
    local dir="$1" img="$2"
    shift 2
    docker run --rm -u "$(id -u):$(id -g)" -v "${dir}:/src:ro" -w /src "${img}" "$@"
}
shell_errors() { local dir="$1"; shift; in_img "${dir}" "${SHELLCHECK_IMG}" -S error -f gcc -- "$@"; }
python_errors() { local dir="$1"; shift; in_img "${dir}" "${RUFF_IMG}" check --no-cache --isolated --select E9,F63,F7,F82 --output-format concise -- "$@"; }

echo "=== Script lint (${SHELLCHECK_IMG}, ${RUFF_IMG}) ==="

# Files with an error each tool must report, which 'bash -n' and Python's own
# compiler accept
printf '#!/bin/bash\nshow() { ls $@; }\nshow a\n' > "${TMP_DIR}/bad.sh"
printf 'def total(values):\n    return sum(valeus)\n' > "${TMP_DIR}/bad.py"
chmod 755 "${TMP_DIR}"
if out=$(shell_errors "${TMP_DIR}" bad.sh 2>&1); then ko "shellcheck passes a script with an error"
elif grep -q 'SC2068' <<< "${out}"; then ok "shellcheck reports an error"
else ko "shellcheck did not run: ${out}"; fi
if out=$(python_errors "${TMP_DIR}" bad.py 2>&1); then ko "ruff passes a script with an undefined name"
elif grep -q 'F821' <<< "${out}"; then ok "ruff reports an undefined name"
else ko "ruff did not run: ${out}"; fi

# Tracked files and new ones not yet added
cd "${REPO_DIR}"
shell_files=()
python_files=()
while IFS= read -r f; do
    [ -f "${f}" ] || continue
    case "${f}" in
        *.sh) shell_files+=("${f}") ;;
        *.py) python_files+=("${f}") ;;
        *)
            first=""
            IFS= read -r first 2> /dev/null < <(head -c 100 "${f}" | tr -d '\000') || true
            if [[ "${first}" =~ ^\#!.*[/\ ](ba|da)?sh([[:space:]]|$) ]]; then shell_files+=("${f}"); fi
            if [[ "${first}" =~ ^\#!.*python ]]; then python_files+=("${f}"); fi ;;
    esac
done < <(git ls-files --cached --others --exclude-standard)

if [[ " ${shell_files[*]} " == *" bin/ps "* ]]; then ok "a shell script without a .sh name is checked (bin/ps)"
else ko "bin/ps is not among the shell scripts"; fi
if shell_errors "${REPO_DIR}" "${shell_files[@]}"; then ok "shellcheck: no error in ${#shell_files[@]} shell scripts"
else ko "shellcheck: errors in the shell scripts"; fi
if python_errors "${REPO_DIR}" "${python_files[@]}"; then ok "ruff: no error in ${#python_files[@]} Python scripts"
else ko "ruff: errors in the Python scripts"; fi

echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
