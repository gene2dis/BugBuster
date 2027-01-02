#!/bin/bash
#
# figure_check.sh <directory>...: checks every figure below the directories (each
# <key>.pdf with a <key>.svg beside it, as bin/figure_style.py writes them) for
# what a journal or a reader would send back (roadmap Phase 45d, RX46):
#   - width 89, 120 or 183 mm, height at most 247 mm
#   - no text under 6 pt
#   - every font embedded, as TrueType, and Inter
#   - no text cut off at the edge of the page
#   - no ASCII operator (>=, <=, +/-, ->) and no "log10" where the unit belongs
#   - no column name of the tables (underscores) as a label
# Prints one line per problem and fails when there is one. The PDFs are read with
# the pinned poppler image, the rest is tests/bin/figure_check.py (standard library).
#
# The suites that draw figures call it on them; test_figure_style.sh tests it.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
POPPLER_IMG=community.wave.seqera.io/library/poppler:26.10.0--96c1e0f2336a684e

[ $# -gt 0 ] || { echo "usage: figure_check.sh <directory>..." >&2; exit 2; }
READ_DIR=$(mktemp -d)
trap 'rm -rf "${READ_DIR}"' EXIT

mounts=() n=0
for d in "$@"; do
    d="$( cd "$d" && pwd )"
    mounts+=(-v "${d}:${d}:ro")
    while IFS= read -r pdf; do
        # a report PDF has no SVG beside it
        [ -e "${pdf%.pdf}.svg" ] || continue
        n=$((n + 1))
        printf '%s\t%s\n' "$n" "$pdf" >> "${READ_DIR}/figures.tsv"
    done < <(find "$d" -name '*.pdf' | sort)
done
[ "$n" -gt 0 ] || { echo "no figure below: $*" >&2; exit 1; }

# one container for all the figures
# shellcheck disable=SC2016
docker run --rm -u "$(id -u):$(id -g)" "${mounts[@]}" -v "${READ_DIR}:/read" -w /read "${POPPLER_IMG}" bash -euc '
    tr "\t\n" "\0\0" < figures.tsv | xargs -0 -n 2 -P 4 bash -euc "
        pdffonts \"\$1\" > \"\$0.fonts\"
        pdftotext -bbox \"\$1\" \"\$0.bbox\""'
python3 -I "${SCRIPT_DIR}/figure_check.py" "${READ_DIR}"
