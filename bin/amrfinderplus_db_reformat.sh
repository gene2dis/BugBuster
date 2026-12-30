#!/bin/bash
#
# Download and index a pinned AMRFinderPlus database version (2026-10-29.1:
# about 127 MB of files, 245 MB after indexing). amrfinder_update always
# fetches the latest version, so the registry pins NCBI's versioned folder
# (database/<format>/<version>/) instead: every file listed there is fetched
# (not the allele_counts_by_year/ and changelogs/ subfolders), then
# amrfinder_index builds the BLAST and HMMER indexes, as amrfinder_update does.
# Runs in the AMRFinderPlus image, so the indexes match the amrfinder binary.
# Every file named in the optional "<file>:<bytes> ..." list (the registry's
# bytes) must be there with that size: the files are plain text, so a cut
# download or a proxy page has no format to fail on, and amrfinder_index would
# index whatever part arrived.
# Usage: amrfinderplus_db_reformat.sh <version-folder-url> <version> ["<file>:<bytes> ..."]
#
set -euo pipefail

usage='usage: amrfinderplus_db_reformat.sh <version-folder-url> <version> ["<file>:<bytes> ..."]'
db_url="${1:?${usage}}"
db_version="${2:?${usage}}"
bytes="${3:-}"
db_url="${db_url%/}/"

mkdir amrfinderplus_db
wget --tries=5 --waitretry=10 --no-verbose -O listing.html "${db_url}"
# files only: hrefs without a slash, query or scheme (subfolders, sort links and
# the parent link all have one)
grep -oE 'href="[^"/?:#]+"' listing.html | sed -E 's/^href="(.*)"$/\1/' | sort -u > files.txt
rm -f listing.html
if ! grep -qx 'version.txt' files.txt || ! grep -qx 'AMRProt.fa' files.txt; then
    echo "ERROR: ${db_url} lists no version.txt / AMRProt.fa: not an AMRFinderPlus database folder" >&2
    exit 1
fi
while read -r f; do
    wget --tries=5 --continue --waitretry=10 --no-verbose -O "amrfinderplus_db/${f}" "${db_url}${f}"
done < files.txt
echo "Downloaded $(wc -l < files.txt) files from ${db_url}"
rm -f files.txt

for pair in ${bytes}; do
    f="${pair%:*}"
    want="${pair##*:}"
    got=$(stat -c %s "amrfinderplus_db/${f}" 2>/dev/null || echo missing)
    if [ "${got}" != "${want}" ]; then
        echo "ERROR: amrfinderplus_db/${f} is ${got} bytes, the release has ${want} - a truncated download, or the server now serves another file under this URL (the registry entry pins this release: pass a copy you trust with --custom_amrfinderplus_db, or update config/databases.config with a new key)" >&2
        # 65: not retried by the download labels (nextflow.config)
        exit 65
    fi
done

found_version=$(head -n 1 amrfinderplus_db/version.txt | tr -d '[:space:]')
if [ "${found_version}" != "${db_version}" ]; then
    echo "ERROR: AMRFinderPlus database version ${found_version}, expected ${db_version}" >&2
    exit 1
fi

amrfinder_index amrfinderplus_db

# the database must load in this amrfinder and report the pinned version
loaded=$(amrfinder --database amrfinderplus_db --database_version 2>&1 \
    | grep -oE '[0-9]{4}-[0-9]{2}-[0-9]{2}\.[0-9]+' | tail -n 1 || true)
if [ "${loaded}" != "${db_version}" ]; then
    echo "ERROR: amrfinder does not load the database as ${db_version} (got '${loaded}')" >&2
    exit 1
fi
