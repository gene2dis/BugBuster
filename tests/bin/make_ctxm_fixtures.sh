#!/bin/bash
#
# Generate the committed fixtures of the AMRFinderPlus test with the real
# database (roadmap Phase 38d, RW21) under tests/data/isecp1_ctxm/, from the
# public ISEcp1-blaCTX-M-15 element there (GenBank LC335829.1, 4,147 bp):
#
#   ctxm_pair.fa                 the sequence twice: contig ctxm15 as it is, and
#                                contig ctxm3 with base 2469 changed from G to A
#                                (glycine 242 of the gene product to aspartate,
#                                position 240 in Ambler numbering), which makes
#                                the gene blaCTX-M-3
#   ctxm_pair.faa.gz, .gff.gz    Pyrodigal's proteins and genes of it (-p meta)
#   ctxm_pair.amrfinderplus.tsv  AMRFinderPlus's table of it, made as the
#                                pipeline does (combined mode, --plus)
#
# Usage: make_ctxm_fixtures.sh <AMRFinderPlus database directory>
# Nothing is downloaded. Requirements: docker, python3.
#
set -euo pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <AMRFinderPlus database directory>" >&2
    exit 1
fi
AMRDB="$( cd "$1" && pwd )"
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
OUT_DIR="${REPO_DIR}/tests/data/isecp1_ctxm"
PYRODIGAL_IMG=$(grep -o "community.wave.seqera.io/library/pyrodigal_pigz:[0-9a-f]*" "${REPO_DIR}/modules/nf-core/pyrodigal/main.nf" | tail -1)
AMRFINDER_IMG=$(grep -o "community.wave.seqera.io/library/ncbi-amrfinderplus:[^']*" "${REPO_DIR}/modules/nf-core/amrfinderplus/run/main.nf" | tail -1)

WORK=$(mktemp -d)
trap 'rm -rf "${WORK}"' EXIT

python3 -I - "${OUT_DIR}/LC335829.1.fa" "${OUT_DIR}/ctxm_pair.fa" <<'PYEOF'
import sys
source, out = sys.argv[1:3]
seq = "".join(line.strip() for line in open(source) if not line.startswith(">"))
at = 2469 - 1
assert len(seq) == 4147 and seq[at - 1:at + 2] == "GGC", "not LC335829.1"
with open(out, "w") as handle:
    for name, s in (("ctxm15", seq), ("ctxm3", seq[:at] + "A" + seq[at + 1:])):
        handle.write(f">{name}\n")
        handle.writelines(s[i:i + 70] + "\n" for i in range(0, len(s), 70))
PYEOF
cp "${OUT_DIR}/ctxm_pair.fa" "${WORK}/"

docker run --rm -u "$(id -u):$(id -g)" -v "${WORK}:/w" -w /w "${PYRODIGAL_IMG}" \
    pyrodigal -p meta -i ctxm_pair.fa -a ctxm_pair.faa -o ctxm_pair.gff -f gff > /dev/null
gzip -9 -n -c "${WORK}/ctxm_pair.faa" > "${OUT_DIR}/ctxm_pair.faa.gz"
gzip -9 -n -c "${WORK}/ctxm_pair.gff" > "${OUT_DIR}/ctxm_pair.gff.gz"

# as NFCORE_AMRFINDERPLUS_RUN: combined mode, the args of config/modules.config
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "${WORK}:/w" -v "${AMRDB}:/amrfinderdb:ro" -w /w "${AMRFINDER_IMG}" \
    amrfinder -n ctxm_pair.fa -p ctxm_pair.faa -g ctxm_pair.gff --plus --annotation_format prokka \
    --database /amrfinderdb --threads 2 > "${OUT_DIR}/ctxm_pair.amrfinderplus.tsv" 2> "${WORK}/amrfinder.log"
echo "Wrote ${OUT_DIR} (AMRFinderPlus database $(head -n 1 "${AMRDB}/version.txt"))"
