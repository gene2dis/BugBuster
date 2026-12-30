#!/bin/bash
#
# Download, verify and unpack a mOTUs marker gene database (4.1: a 5.55 GB
# download, 9.1 GB unpacked), the tarball "motus downloadMGDB" fetches. The
# download's byte count and md5 are checked, then the database version its
# own .db file records. "motus profile -db" takes the parent of db_mOTU/ and
# refuses a database without the empty marker file db_mOTU/db_mOTU.downloaded,
# which downloadMGDB writes and the tarball does not hold.
# Usage: motus_db_reformat.sh <database-tarball-url> <bytes> <md5> <version>
#
set -euo pipefail

usage="usage: motus_db_reformat.sh <database-tarball-url> <bytes> <md5> <version>"
db_url="${1:?${usage}}"
db_bytes="${2:?${usage}}"
db_md5="${3:?${usage}}"
db_version="${4:?${usage}}"

wget --tries=5 --continue --waitretry=10 --no-verbose -O db_mOTU.tar.gz "${db_url}"
found_bytes=$(stat -c %s db_mOTU.tar.gz)
if [ "${found_bytes}" != "${db_bytes}" ]; then
    echo "ERROR: mOTUs database download is ${found_bytes} bytes, expected ${db_bytes}" >&2
    # 65: not retried by the download labels (nextflow.config)
    exit 65
fi
echo "${db_md5}  db_mOTU.tar.gz" | md5sum -c -

mkdir motus_extract
tar -xzf db_mOTU.tar.gz -C motus_extract
rm -f db_mOTU.tar.gz
# The tarball holds one db_mOTU/ directory
if [ ! -d motus_extract/db_mOTU ]; then
    echo "ERROR: no db_mOTU/ directory after extracting the mOTUs database" >&2
    exit 1
fi
mkdir motus_db
mv motus_extract/db_mOTU motus_db/db_mOTU
rm -rf motus_extract

# mOTUsv<version>.db opens with 'database_version: <version>'
db_file=$(find motus_db/db_mOTU -maxdepth 1 -type f -name 'mOTUsv*.db' | head -n 1)
if [ -z "${db_file}" ]; then
    echo "ERROR: no mOTUsv*.db file in the mOTUs database" >&2
    exit 1
fi
found_version=$(sed -n 's/^database_version:[[:space:]]*//p' "${db_file}" | head -n 1)
if [ "${found_version}" != "${db_version}" ]; then
    echo "ERROR: mOTUs database version ${found_version}, expected ${db_version}" >&2
    exit 1
fi
# the files motus profile reads: the marker gene sequences with their bwa
# index, and the mOTU / taxonomy tables
for suffix in db.fna.gz db.fna.gz.amb db.fna.gz.ann db.fna.gz.bwt db.fna.gz.pac db.fna.gz.sa \
              db.blocklist.gz map.tsv.gz genomes.tsv.gz gtdb.taxonomy.rep.tsv.gz gtdb.taxonomy.80mv.tsv.gz; do
    if [ ! -s "${db_file%.db}.${suffix}" ]; then
        echo "ERROR: mOTUs database file $(basename "${db_file%.db}").${suffix} missing or empty" >&2
        exit 1
    fi
done
touch motus_db/db_mOTU/db_mOTU.downloaded
