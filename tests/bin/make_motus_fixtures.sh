#!/bin/bash
#
# Regenerate the mOTUs module fixtures in tests/data/motus/ (used by
# tests/modules/motus.nf.test):
#   toy_db/db_mOTU/           the mOTUs 4.1-toy marker gene database (12 mOTUs
#                             of the OMM12 mouse gut community; Zenodo record
#                             20322003, db_mOTU.tar.gz, 3,432,038 bytes, CC BY
#                             4.0), extracted, with the empty marker file
#                             db_mOTU.downloaded that "motus profile" needs
#                             (6.6 MB). "motus profile -db" takes toy_db/
#   motus_test_R{1,2}.fastq.gz  the first 1,000 read pairs of ERR4507416 as
#                             the mOTUs repository ships them for its own tests
#                             (tests/data/input/ERR4507416/, tag 4.1.0; reads of
#                             the same community, so 11 mOTUs are called)
#
# tests/data/taxonomy/sample{A,B}_motus_4.1.motus{,.relab,.mgc} are NOT made
# here: they are captures of mOTUs 4.1.0 on the same public run against the 9.1 GB
# database 4.1 (see tests/data/README.md), kept as committed data.
#
# Sources are downloaded (3.4 MB + 8.5 MB) unless given as local files:
#   MOTUS_TOY_TARBALL=<db_mOTU.tar.gz>  MOTUS_TEST_READS_DIR=<dir with
#   ERR4507416_{1,2}.motus.fastq.gz>
# Every source is checked against its md5. Byte-stable (gzip mtime 0).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
OUT_DIR="${REPO_DIR}/tests/data/motus"

TOY_URL="https://zenodo.org/records/20322003/files/db_mOTU.tar.gz"
TOY_MD5="745bb840a036e63ba822f717394d236d"
READS_URL="https://github.com/motu-tool/mOTUs/raw/refs/tags/4.1.0/tests/data/input/ERR4507416"
R1_MD5="a66b145edbb5c01494bb0778bb9eeaf4"
R2_MD5="b60d6fd7e9f3273fc881031330a30024"
PAIRS=1000

WORK=$(mktemp -d)
trap 'rm -rf "${WORK}"' EXIT

fetch() {  # fetch <local file or ''> <url> <md5> <destination>
    if [ -n "$1" ]; then
        cp "$1" "$4"
    else
        curl -sSL --fail -o "$4" "$2"
    fi
    echo "$3  $4" | md5sum -c - > /dev/null
}

fetch "${MOTUS_TOY_TARBALL:-}" "${TOY_URL}" "${TOY_MD5}" "${WORK}/db_mOTU.tar.gz"
reads_dir="${MOTUS_TEST_READS_DIR:-}"
fetch "${reads_dir:+${reads_dir}/ERR4507416_1.motus.fastq.gz}" "${READS_URL}/ERR4507416_1.motus.fastq.gz" "${R1_MD5}" "${WORK}/R1.fastq.gz"
fetch "${reads_dir:+${reads_dir}/ERR4507416_2.motus.fastq.gz}" "${READS_URL}/ERR4507416_2.motus.fastq.gz" "${R2_MD5}" "${WORK}/R2.fastq.gz"

rm -rf "${OUT_DIR}/toy_db"
mkdir -p "${OUT_DIR}/toy_db"
tar -xzf "${WORK}/db_mOTU.tar.gz" -C "${OUT_DIR}/toy_db"
find "${OUT_DIR}/toy_db" -type d -exec chmod 755 {} +
find "${OUT_DIR}/toy_db" -type f -exec chmod 644 {} +
touch "${OUT_DIR}/toy_db/db_mOTU/db_mOTU.downloaded"

for mate in 1 2; do
    # head closes the pipe early: zcat's SIGPIPE is expected
    (zcat "${WORK}/R${mate}.fastq.gz" || true) | head -n $((PAIRS * 4)) | gzip -n -9 > "${OUT_DIR}/motus_test_R${mate}.fastq.gz"
done

echo "mOTUs fixtures written to ${OUT_DIR}"
