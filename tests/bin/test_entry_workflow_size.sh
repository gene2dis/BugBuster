#!/bin/bash
#
# The entry workflow{} block of main.nf stays below the source limit of
# Nextflow 25.10 (roadmap Phase 38b, RW15; review finding W3-06). That version
# compiles the block's source into one string constant; above the limit every
# launch stops with "String too long" (or "UTF8 string too large"). Later
# versions have no such limit, so a run on 26.x does not show it.
#
# What is measured: the text between the braces of the block, comments
# included, without the line break after "{" and before "}", in UTF-8 bytes.
# Found with generated scripts on 25.10.7 (2026-12-22): a block of 65,600 ASCII
# characters is reported as "65588 Unicode code units long, but only a maximum
# of 65535 is allowed", which is that text within one character; and a block of
# 40,000 two-byte characters stops as well, so the limit holds for bytes too,
# and bytes are never fewer than characters.
#
# Prints the size on every run and fails above LIMIT, which leaves room to act
# (move wiring to a subworkflow, launch checks to subworkflows/local/utils_*.nf)
# before the compiler stops.
#
# Usage: test_entry_workflow_size.sh [main.nf]     Requires python3.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
MAIN_NF="${1:-${SCRIPT_DIR}/../../main.nf}"

echo "=== Entry workflow size ==="
python3 -I - "${MAIN_NF}" <<'EOF'
import re, sys

LIMIT, COMPILER = 63000, 65535

def body(source):
    # the unnamed workflow block starts and ends at column 1
    found = re.findall(r"^workflow \{\n(.*?)\n\}$", source, re.S | re.M)
    if len(found) != 1:
        sys.exit(f"✗ expected one entry workflow block starting and ending at column 1, found {len(found)}")
    return found[0]

def verdict(text):
    return len(text.encode("utf-8")) <= LIMIT

# the check itself: a block just below and just above, in ASCII and in two-byte text
wrap = lambda text: f"def f() {{\n}}\n\nworkflow {{\n{text}\n}}\n"
for text, want in [("a" * LIMIT, True), ("a" * (LIMIT + 1), False), ("é" * (LIMIT // 2), True), ("é" * (LIMIT // 2 + 1), False)]:
    if verdict(body(wrap(text))) != want:
        sys.exit("✗ self-check failed")
print("✓ self-check: the limit is applied in bytes")

size = len(body(open(sys.argv[1], encoding="utf-8").read()).encode("utf-8"))
print(f"  entry workflow: {size:,} of {COMPILER:,} bytes ({100 * size / COMPILER:.1f} %); this check fails above {LIMIT:,}, {LIMIT - size:,} left")
if size > LIMIT:
    sys.exit("✗ too close to the limit of Nextflow 25.10: move wiring to a subworkflow or launch checks to a function (CONTRIBUTING.md)")
print("✓ below the limit")
EOF
