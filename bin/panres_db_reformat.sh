#!/bin/bash
#
# Download and verify the files of a pinned PanRes release (v3.0.0: five
# files, about 20 MB) into panres_db/. Zenodo serves each file of a record at
# <files-url>/<name>/content; the registry gives one md5 per file. The
# structures, alignments, HMMs and the ontology of the record are not fetched.
# The metal / biocide subset is written from this folder in the run
# (bin/panres_metal_biocide.py), as from a --custom_panres_db directory.
# Usage: panres_db_reformat.sh <files-url> "<name>:<md5> ..." <version>
#
set -euo pipefail

usage='usage: panres_db_reformat.sh <files-url> "<name>:<md5> ..." <version>'
files_url="${1:?${usage}}"
files="${2:?${usage}}"
db_version="${3:?${usage}}"

rm -rf panres_dl
mkdir panres_dl
for pair in ${files}; do
    name="${pair%:*}"
    md5="${pair##*:}"
    wget --tries=5 --waitretry=10 --no-verbose -O "panres_dl/${name}" "${files_url%/}/${name}/content"
    actual="$(md5sum "panres_dl/${name}" | cut -d' ' -f1)"
    if [ "${actual}" != "${md5}" ]; then
        echo "ERROR: md5 mismatch for ${name} (got ${actual}, expected ${md5}) - corrupt or truncated download" >&2
        exit 1
    fi
done

for f in panres_proteins.faa PanGenes.tsv PanProteins.tsv version.txt; do
    if [ ! -s "panres_dl/${f}" ]; then
        echo "ERROR: PanRes file ${f} missing or empty (not in the registry's file list?)" >&2
        exit 1
    fi
done
# version.txt starts with "# PanRes – version 3.0.0"
if ! head -n 1 panres_dl/version.txt | grep -qF "version ${db_version#v}"; then
    echo "ERROR: PanRes version.txt says '$(head -n 1 panres_dl/version.txt)', expected version ${db_version#v}" >&2
    exit 1
fi
mv panres_dl panres_db
