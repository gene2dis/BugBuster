#!/bin/bash
#
# Regression tests for audit items #3 and #10 (plus the reformat scripts
# added since, e.g. sylph_db_reformat.sh):
#   - the pinned download container must contain every tool the bin/ DB
#     reformat scripts need (item #3), and
#   - the reformat scripts must fail loudly on partial/corrupt downloads
#     instead of caching a broken database with exit 0 (item #10).
#
# Each reformat script is run inside the same pinned image the format_db
# processes use, against tiny fixtures served over a local HTTP server.
#
# Requirements: docker, python3 (both present on GitHub ubuntu-latest runners).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"

# Use the exact images pinned in the modules so the test cannot drift from them
DOWNLOAD_IMG=$(grep -o "'[^']*community.wave.seqera.io/library/wget:[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | grep -v '^oras://' | head -1)
# FORMAT_BAKTA_DB runs in the pinned bakta container (it needs
# amrfinder_update; the real binary is shadowed by a mock in these tests so
# no NCBI download happens - see MOCK_BIN below)
BAKTA_IMG=$(grep -o "'quay.io/biocontainers/bakta:[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | head -1)
# FORMAT_WOLTKA_DB runs in the pinned woltka container (it needs xz for the
# md5-of-uncompressed checks; its wget is busybox)
WOLTKA_IMG=$(grep -o "'quay.io/biocontainers/woltka:[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | head -1)
REPORT_IMG=$(grep -o "'[^']*community.wave.seqera.io/library/python_pandas[^']*'" "${REPO_DIR}/modules/local/taxonomy_report/main.nf" \
    | tr -d "'" | grep -v '^oras://' | head -1)
# FORMAT_SUPERFOCUS_DB runs in the pinned SUPER-FOCUS image (GNU wget + unzip)
SF_IMG=$(grep -o "'community.wave.seqera.io/library/super-focus[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | head -1)
# FORMAT_KMARVEL_DB runs in the pipeline-built K-MARVEL image (GNU wget +
# bzip2 for the CARD .tar.bz2)
KMARVEL_IMG=$(grep -o "'ghcr.io/gene2dis/bugbuster-kmarvel[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | head -1)

# FORMAT_CHECKV_DB runs in the pinned CheckV image (wget + DIAMOND for the index)
CHECKV_IMG=$(grep -o "'quay.io/biocontainers/checkv:[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | head -1)
# FORMAT_AMRFINDERPLUS_DB runs in the AMRFinderPlus image (wget + amrfinder_index)
AMRFINDERPLUS_IMG=$(grep -o "'community.wave.seqera.io/library/ncbi-amrfinderplus:[^']*'" "${REPO_DIR}/modules/local/format_db/main.nf" \
    | tr -d "'" | head -1)

if [ -z "${DOWNLOAD_IMG}" ] || [ -z "${BAKTA_IMG}" ] || [ -z "${WOLTKA_IMG}" ] || [ -z "${REPORT_IMG}" ] || [ -z "${SF_IMG}" ] || [ -z "${KMARVEL_IMG}" ] || [ -z "${CHECKV_IMG}" ] || [ -z "${AMRFINDERPLUS_IMG}" ]; then
    echo "ERROR: could not extract pinned container images from the modules"
    exit 1
fi

echo "=== DB reformat script test suite ==="
echo "Download image: ${DOWNLOAD_IMG}"
echo "Bakta image:    ${BAKTA_IMG}"
echo "Woltka image:   ${WOLTKA_IMG}"
echo "Report image:   ${REPORT_IMG}"
echo "SUPER-FOCUS image: ${SF_IMG}"
echo "K-MARVEL image: ${KMARVEL_IMG}"
echo "CheckV image:   ${CHECKV_IMG}"
echo "AMRFinderPlus image: ${AMRFINDERPLUS_IMG}"
echo ""

TMP_DIR=$(mktemp -d)
SERVER_PID=""
cleanup() {
    [ -n "${SERVER_PID}" ] && kill "${SERVER_PID}" 2>/dev/null || true
    rm -rf "${TMP_DIR}"
}
trap cleanup EXIT

FIXTURES="${TMP_DIR}/fixtures"
WORK="${TMP_DIR}/work"
mkdir -p "${FIXTURES}" "${WORK}"

#
# Build fixtures
#
build_fixtures() {
    local f="${FIXTURES}"
    local staging="${TMP_DIR}/staging"

    # Kraken2 DB tarball
    mkdir -p "${staging}/kraken"
    ( cd "${staging}/kraken" \
        && echo k > hash.k2d && echo k > opts.k2d && echo k > taxo.k2d \
        && tar -czf "${f}/k2_mini.tar.gz" hash.k2d opts.k2d taxo.k2d )

    # NCBI taxdump tarball
    mkdir -p "${staging}/taxdump"
    ( cd "${staging}/taxdump" \
        && echo n > nodes.dmp && echo n > names.dmp && echo n > division.dmp \
        && echo g > gc.prt && echo r > readme.txt \
        && tar -czf "${f}/taxdump.tar.gz" ./*.dmp gc.prt readme.txt )

    # CheckM2 DB tarball
    mkdir -p "${staging}/checkm2/CheckM2_database"
    ( cd "${staging}/checkm2" \
        && echo d > CheckM2_database/uniref100.KO.1.dmnd && echo c > CONTENTS.json \
        && tar -czf "${f}/checkm2_database.tar.gz" CheckM2_database CONTENTS.json )

    # GTDB-Tk data tarball (and an empty variant for the failure case)
    mkdir -p "${staging}/gtdbtk/release232/markers"
    ( cd "${staging}/gtdbtk" \
        && echo m > release232/markers/marker.txt \
        && tar -czf "${f}/gtdbtk_r232_data.tar.gz" release232 \
        && tar -czf "${f}/gtdbtk_dotslash.tar.gz" ./release232 )
    mkdir -p "${staging}/gtdbtk_empty/release232"
    ( cd "${staging}/gtdbtk_empty" && tar -czf "${f}/gtdbtk_empty.tar.gz" release232 )

    # Metabuli database tarball (refseq_standard layout: one directory with
    # the index files and the taxdump in ncbi-taxdump/), a variant without
    # the taxdump and one without db.parameters
    mkdir -p "${staging}/metabuli/refseq_standard/ncbi-taxdump"
    ( cd "${staging}/metabuli" \
        && for mf in db.parameters diffIdx info taxonomyDB; do echo m > "refseq_standard/${mf}"; done \
        && echo n > refseq_standard/ncbi-taxdump/nodes.dmp && echo n > refseq_standard/ncbi-taxdump/names.dmp \
        && tar -czf "${f}/metabuli_mini.tar.gz" refseq_standard \
        && rm -r refseq_standard/ncbi-taxdump \
        && tar -czf "${f}/metabuli_notaxdump.tar.gz" refseq_standard \
        && rm refseq_standard/db.parameters \
        && tar -czf "${f}/metabuli_noparams.tar.gz" refseq_standard )

    # geNomad database release tarball (one genomad_db/ directory) and one
    # whose version.txt names another release
    mkdir -p "${staging}/genomad/genomad_db"
    ( cd "${staging}/genomad" \
        && for gf in genomad_db genomad_db.dbtype genomad_marker_metadata.tsv; do echo g > "genomad_db/${gf}"; done \
        && echo 1.9 > genomad_db/version.txt \
        && tar -czf "${f}/genomad_db_v1.9.tar.gz" genomad_db \
        && echo 1.8 > genomad_db/version.txt \
        && tar -czf "${f}/genomad_db_v1.8.tar.gz" genomad_db )

    # PanRes: each file of the Zenodo record is served at <files-url>/<name>/content
    # (ok: the five files of a release 3.0.0; old: version.txt of another release)
    local pf
    for pf in panres_proteins.faa panres_genes.fa PanGenes.tsv PanProteins.tsv; do
        mkdir -p "${f}/panres/ok/${pf}" "${f}/panres/old/${pf}"
        echo "fixture ${pf}" > "${f}/panres/ok/${pf}/content"
        cp "${f}/panres/ok/${pf}/content" "${f}/panres/old/${pf}/content"
    done
    mkdir -p "${f}/panres/ok/version.txt" "${f}/panres/old/version.txt"
    printf '# PanRes – version 3.0.0\n\nRelease date: 04-12-2026\n' > "${f}/panres/ok/version.txt/content"
    printf '# PanRes – version 2.1.0\n' > "${f}/panres/old/version.txt/content"

    # Mock eggNOG emapper-3.0 data repository: the seven uncompressed data
    # files the reformat script fetches from the base URL
    mkdir -p "${f}/eggnogdb"
    for egf in eggnog.db eggnog.db.fieldpresence.bin eggnog.db.taxids.bin \
               eggnog.taxa.db eggnog.taxa.db.traverse.pkl eggnog_proteins.dmnd \
               go-basic.obo; do
        echo e > "${f}/eggnogdb/${egf}"
    done

    # Same eggNOG repo but with an empty eggnog.db (files are uncompressed, so
    # zero length is the detectable download corruption)
    cp -r "${f}/eggnogdb" "${f}/eggnogdb_empty"
    : > "${f}/eggnogdb_empty/eggnog.db"

    # Mock dbCAN release repository: the four CAZyme-annotation files the
    # reformat script fetches (note the remote dbCAN_sub.hmm underscore name)
    mkdir -p "${f}/dbcandb"
    for dbf in CAZy.dmnd dbCAN.hmm dbCAN_sub.hmm fam-substrate-mapping.tsv; do
        echo d > "${f}/dbcandb/${dbf}"
    done

    # Same dbCAN repo but with an empty CAZy.dmnd (uncompressed files, so
    # zero length is the detectable download corruption)
    cp -r "${f}/dbcandb" "${f}/dbcandb_empty"
    : > "${f}/dbcandb_empty/CAZy.dmnd"

    # Mock Bakta DB tarballs (.tar.xz, extracted with --strip-components=1):
    # full (db/) and light (db-light/) flavors, a wrong-schema variant, and
    # one whose bundled AMRFinderPlus DB is missing (truncated download)
    mkdir -p "${staging}/bakta_full/db/amrfinderplus-db"
    ( cd "${staging}/bakta_full" \
        && printf '{"date": "2025-02-24", "major": 6, "minor": 0, "type": "full"}\n' > db/version.json \
        && echo a > db/amrfinderplus-db/AMR.LIB && echo b > db/bakta.db \
        && tar -cJf "${f}/bakta_db_full.tar.xz" db )
    mkdir -p "${staging}/bakta_light/db-light/amrfinderplus-db"
    ( cd "${staging}/bakta_light" \
        && printf '{"date": "2025-02-24", "major": 6, "minor": 0, "type": "light"}\n' > db-light/version.json \
        && echo a > db-light/amrfinderplus-db/AMR.LIB && echo b > db-light/bakta.db \
        && tar -cJf "${f}/bakta_db_light.tar.xz" db-light )
    mkdir -p "${staging}/bakta_v5/db/amrfinderplus-db"
    ( cd "${staging}/bakta_v5" \
        && printf '{"date": "2023-02-20", "major": 5, "minor": 1, "type": "full"}\n' > db/version.json \
        && echo a > db/amrfinderplus-db/AMR.LIB && echo b > db/bakta.db \
        && tar -cJf "${f}/bakta_db_v5.tar.xz" db )
    mkdir -p "${staging}/bakta_noamr/db"
    ( cd "${staging}/bakta_noamr" \
        && printf '{"date": "2025-02-24", "major": 6, "minor": 0, "type": "full"}\n' > db/version.json \
        && echo b > db/bakta.db \
        && tar -cJf "${f}/bakta_db_noamr.tar.xz" db )

    # A corrupt (truncated) gzip tarball, and an xz twin for the Bakta script
    head -c 100 /dev/urandom > "${f}/corrupt.tar.gz"
    head -c 100 /dev/urandom > "${f}/corrupt.tar.xz"

    # sylph: the committed two-genome module fixture database and its
    # sylph-tax metadata, an empty database, a corrupt gzip metadata file and
    # a valid gzip that is not sylph-tax metadata
    cp "${REPO_DIR}/tests/data/sylph/sylph_test_db.syldb" "${f}/mini-c200.syldb"
    : > "${f}/empty-c200.syldb"
    cp "${REPO_DIR}/tests/data/sylph/sylph_tax_fixture.tsv.gz" "${f}/mini_metadata.tsv.gz"
    head -c 100 /dev/urandom > "${f}/corrupt_metadata.tsv.gz"
    printf 'just some text\n' | gzip -n > "${f}/plain_metadata.tsv.gz"
    # an HTML error page saved under each database name, a two-stage
    # database stand-in with the SY2D magic, and binary data without it
    printf '<!DOCTYPE html><html><body>503 Service Unavailable</body></html>\n' > "${f}/html-c200.syldb"
    cp "${f}/html-c200.syldb" "${f}/html-c200.syl2db"
    { printf 'SY2D'; head -c 2048 /dev/zero; } > "${f}/mini-c200.syl2db"
    { printf 'XXXX'; head -c 2048 /dev/zero; } > "${f}/nomagic-c200.syl2db"
}
build_fixtures

# Woltka WoLr2-layout fixtures, copied from the committed read-branch fixture
# (tests/data/woltka/db, made by tests/bin/make_woltka_fixtures.sh)
build_wol_fixture() {
    local dest="${FIXTURES}/$1"
    mkdir -p "${dest}"
    cp -r "${REPO_DIR}/tests/data/woltka/db/databases" "${REPO_DIR}/tests/data/woltka/db/proteins" \
        "${REPO_DIR}/tests/data/woltka/db/function" "${dest}/"
}
# NCBI COG definitions table fixtures (cog-24.def.tab layout + the release's
# checksums.md5 next to it), plus a bad-md5 and a wrong-layout variant
for v in cog cog_badmd5 cog_badlayout; do mkdir -p "${FIXTURES}/${v}"; done
cp "${REPO_DIR}/tests/data/functional/cog-fixture.def.tab" "${FIXTURES}/cog/cog-24.def.tab"
cp "${FIXTURES}/cog/cog-24.def.tab" "${FIXTURES}/cog_badmd5/cog-24.def.tab"
printf 'not a cog table\n' > "${FIXTURES}/cog_badlayout/cog-24.def.tab"
for v in cog cog_badlayout; do
    (cd "${FIXTURES}/${v}" && md5sum cog-24.def.tab > checksums.md5)
done
echo "00000000000000000000000000000000  cog-24.def.tab" > "${FIXTURES}/cog_badmd5/checksums.md5"

build_wol_fixture wol2
build_wol_fixture wol2_badmd5
echo "00000000000000000000000000000000" > "${FIXTURES}/wol2_badmd5/proteins/coords.txt.md5"
build_wol_fixture wol2_emptyindex
: > "${FIXTURES}/wol2_emptyindex/databases/bowtie2/WoLr2.3.bt2l"
build_wol_fixture wol2_missing
rm "${FIXTURES}/wol2_missing/function/metacyc/pathway_name.txt"

# SUPER-FOCUS DB_90 archives as figshare serves them, zipped from the
# committed read-branch fixture (tests/data/superfocus/sf_db, made by
# tests/bin/make_superfocus_fixtures.sh): diamond .dmnd at the archive root,
# mmseqs2 files inside a folder (the script unpacks with -j), plus broken
# variants, and the database_PKs.txt table
mkdir -p "${FIXTURES}/sf"
python3 - "${REPO_DIR}/tests/data/superfocus/sf_db/db" "${FIXTURES}/sf" <<'PY'
import pathlib, sys, zipfile
db, out = map(pathlib.Path, sys.argv[1:])
mmseqs = sorted((db / 'static' / 'mmseqs2').iterdir())
with zipfile.ZipFile(out / 'diamond90.zip', 'w') as z:
    z.write(db / 'static' / 'diamond' / '90_clusters.db.dmnd', '90_clusters.db.dmnd')
with zipfile.ZipFile(out / 'mmseqs90.zip', 'w') as z:
    for f in mmseqs:
        z.write(f, f'mmseqs_90/{f.name}')
with zipfile.ZipFile(out / 'mmseqs90_nodbtype.zip', 'w') as z:
    for f in mmseqs:
        if f.name != '90_clusters.db.dbtype':
            z.write(f, f'mmseqs_90/{f.name}')
with zipfile.ZipFile(out / 'wrong.zip', 'w') as z:
    z.writestr('README.txt', 'not a SUPER-FOCUS database\n')
PY
cp "${REPO_DIR}/tests/data/superfocus/sf_db/db/database_PKs.txt" "${FIXTURES}/sf/database_PKs.txt"
printf 'not\tthe\tsubsystem table\n' > "${FIXTURES}/sf/bad_PKs.txt"

# HUMAnN database archives as huttenhower.sph.harvard.edu / the MetaPhlAn
# server publish them, built from the committed read-branch fixture database
# (tests/data/humann/db, made by tests/bin/make_humann_fixtures.sh): flat
# tar.gz archives (one ChocoPhlAn variant wrapped in a folder), plain MetaPhlAn
# tars with their published-style .md5 files (the Bowtie2 index inside a
# folder), plus broken variants
HU="${FIXTURES}/hu"
HDB="${REPO_DIR}/tests/data/humann/db"
mkdir -p "${HU}/wrap/chocophlan_v4" "${HU}/mpa" "${HU}/bt2/bowtie2_indexes"
tar -czf "${HU}/chocophlan.tar.gz" -C "${HDB}/chocophlan" .
cp "${HDB}"/chocophlan/* "${HU}/wrap/chocophlan_v4/"
tar -czf "${HU}/chocophlan_wrapped.tar.gz" -C "${HU}/wrap" chocophlan_v4
tar -czf "${HU}/uniref.tar.gz" -C "${HDB}/uniref" .
tar -czf "${HU}/utility.tar.gz" -C "${HDB}/utility_mapping" .
tar -czf "${HU}/utility_noko.tar.gz" -C "${HDB}/utility_mapping" --exclude map_ko_uniref90.txt.gz .
tar -czf "${HU}/empty.tar.gz" -C "${HU}/wrap" --files-from /dev/null
head -c 2000 "${HU}/chocophlan.tar.gz" > "${HU}/truncated.tar.gz"
IDX=mpa_vOct22_CHOCOPhlAnSGB_202403
printf 'pkl fixture\n' > "${HU}/mpa/${IDX}.pkl"
tar -cf "${HU}/${IDX}.tar" -C "${HU}/mpa" "${IDX}.pkl"
for ext in 1 2 3 4 rev.1 rev.2; do printf 'bt2l %s\n' "${ext}" > "${HU}/bt2/bowtie2_indexes/${IDX}.${ext}.bt2l"; done
tar -cf "${HU}/${IDX}_bt2.tar" -C "${HU}/bt2" bowtie2_indexes
rm "${HU}/bt2/bowtie2_indexes/${IDX}.rev.2.bt2l"
tar -cf "${HU}/bt2_incomplete.tar" -C "${HU}/bt2" bowtie2_indexes
( cd "${HU}" && md5sum "${IDX}.tar" > "${IDX}.md5" && md5sum "${IDX}_bt2.tar" > "${IDX}_bt2.md5" )
printf '%s  %s\n' "$(md5sum "${HU}/bt2_incomplete.tar" | cut -d' ' -f1)" "${IDX}_bt2.tar" > "${HU}/bt2_incomplete.md5"
printf '00000000000000000000000000000000  %s\n' "${IDX}_bt2.tar" > "${HU}/bad_bt2.md5"

# Mock CARD data tarballs (.tar.bz2, files at the archive root with a
# leading ./ as CARD ships them): complete, and one without the protein
# variant model FASTA
KM="${FIXTURES}/km"
mkdir -p "${KM}/card" "${KM}/card_novar"
printf '>gb|A|ARO:1|blaX\nMKLV\n' > "${KM}/card/protein_fasta_protein_homolog_model.fasta"
printf '>gb|B|ARO:2|ompX\nMQQA\n' > "${KM}/card/protein_fasta_protein_overexpression_model.fasta"
printf '>gb|C|ARO:3|gyrA\nMSDL\n' > "${KM}/card/protein_fasta_protein_variant_model.fasta"
printf 'ARO Accession\tCVTERM ID\nARO:1\t1\n' > "${KM}/card/aro_index.tsv"
printf 'Accession\tName\tModel Type\n3\tgyrA\tprotein variant model\n' > "${KM}/card/snps.txt"
printf 'nucleotide\n' > "${KM}/card/nucleotide_fasta_protein_homolog_model.fasta"
tar -cjf "${KM}/card.tar.bz2" -C "${KM}/card" .
cp "${KM}"/card/* "${KM}/card_novar/"
rm "${KM}/card_novar/protein_fasta_protein_variant_model.fasta"
tar -cjf "${KM}/card_novar.tar.bz2" -C "${KM}/card_novar" .

# CheckV database release tarballs (roadmap Phase 25, RV25; review R8-03): one
# checkv-db-v1.5/ directory with the README whose first release line the
# script reads ('## Verion 1.5', CheckV's spelling), two proteins for the
# DIAMOND index, and the tables CheckV checks; variants with another release,
# without checkv_reps.tsv and without a README
CV="${TMP_DIR}/staging/checkv"
mkdir -p "${CV}/ok/checkv-db-v1.5/genome_db" "${CV}/ok/checkv-db-v1.5/hmm_db/checkv_hmms"
printf '## Verion 1.5 (Jan 10, 2023)\n- test release\n\n## Version 1.4\n' > "${CV}/ok/checkv-db-v1.5/README.txt"
printf '>rep1\nMKVLITGAGSGIGLAIAKELAKRGHEVTVIDRNEEALKAVAEELGG\n>rep2\nMSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGV\n' \
    > "${CV}/ok/checkv-db-v1.5/genome_db/checkv_reps.faa"
printf 'checkv_id\tlength\nrep1\t46\n' > "${CV}/ok/checkv-db-v1.5/genome_db/checkv_reps.tsv"
printf 'type\tcount\nhigh\t1\n' > "${CV}/ok/checkv-db-v1.5/genome_db/checkv_error.tsv"
printf 'hmm\tcount\nVOG1\t1\n' > "${CV}/ok/checkv-db-v1.5/hmm_db/checkv_hmms.tsv"
echo h > "${CV}/ok/checkv-db-v1.5/hmm_db/checkv_hmms/1.hmm"
tar -czf "${FIXTURES}/checkv-db-v1.5.tar.gz" -C "${CV}/ok" checkv-db-v1.5
cp -r "${CV}/ok" "${CV}/old"
sed -i '1s/1\.5/1.4/' "${CV}/old/checkv-db-v1.5/README.txt"
tar -czf "${FIXTURES}/checkv-db-old.tar.gz" -C "${CV}/old" checkv-db-v1.5
cp -r "${CV}/ok" "${CV}/notsv"
rm "${CV}/notsv/checkv-db-v1.5/genome_db/checkv_reps.tsv"
tar -czf "${FIXTURES}/checkv-db-notsv.tar.gz" -C "${CV}/notsv" checkv-db-v1.5
cp -r "${CV}/ok" "${CV}/noreadme"
rm "${CV}/noreadme/checkv-db-v1.5/README.txt"
tar -czf "${FIXTURES}/checkv-db-noreadme.tar.gz" -C "${CV}/noreadme" checkv-db-v1.5
CHECKV_BYTES=$(stat -c %s "${FIXTURES}/checkv-db-v1.5.tar.gz")
CHECKV_OLD_BYTES=$(stat -c %s "${FIXTURES}/checkv-db-old.tar.gz")
CHECKV_NOTSV_BYTES=$(stat -c %s "${FIXTURES}/checkv-db-notsv.tar.gz")
CHECKV_NOREADME_BYTES=$(stat -c %s "${FIXTURES}/checkv-db-noreadme.tar.gz")

# AMRFinderPlus database version folders (NCBI's layout, served as a directory
# listing): ok/ with its files and a subfolder that must not be fetched, old/
# with another version in version.txt, nodb/ without AMRProt.fa
AF="${FIXTURES}/amrfinderplus"
mkdir -p "${AF}/ok/changelogs" "${AF}/old" "${AF}/nodb"
printf '2026-10-29.1\n' > "${AF}/ok/version.txt"
printf '>WP_000027057.1|1|1|blaTEM-1|blaTEM|hydrolase|2|BETA-LACTAM|BETA-LACTAM|class A beta-lactamase TEM-1\nMSIQHFRVALIPFFAAFCLPVFA\n' > "${AF}/ok/AMRProt.fa"
printf 'HMMER3/f [3.1b2 | February 2015]\nNAME  test\n//\n' > "${AF}/ok/AMR.LIB"
printf '4.2.0\n' > "${AF}/ok/database_format_version.txt"
printf 'change\n' > "${AF}/ok/changelogs/2026-10-29.1.txt"
cp "${AF}/ok/AMRProt.fa" "${AF}/ok/AMR.LIB" "${AF}/old/"
printf '2026-08-07.1\n' > "${AF}/old/version.txt"
printf '2026-10-29.1\n' > "${AF}/nodb/version.txt"
# amrfinder_index and amrfinder are mocked (the real ones would index and load
# a real database): the index mock writes AMRProt.fa.pin, the amrfinder mock
# reports the version.txt of the --database folder, or nothing (load failure)
AF_MOCK_OK="${TMP_DIR}/amrfinderplus_mock_ok"
AF_MOCK_NOLOAD="${TMP_DIR}/amrfinderplus_mock_noload"
mkdir -p "${AF_MOCK_OK}" "${AF_MOCK_NOLOAD}"
printf '#!/bin/bash\ntouch "$1/AMRProt.fa.pin"\n' > "${AF_MOCK_OK}/amrfinder_index"
printf '#!/bin/bash\n[ "$1" = --database ] && echo "Database version: $(cat "$2/version.txt")"\n' > "${AF_MOCK_OK}/amrfinder"
cp "${AF_MOCK_OK}/amrfinder_index" "${AF_MOCK_NOLOAD}/"
printf '#!/bin/bash\necho "ERROR: database cannot be loaded" >&2\n' > "${AF_MOCK_NOLOAD}/amrfinder"
chmod +x "${AF_MOCK_OK}"/* "${AF_MOCK_NOLOAD}"/*

# GUNC DIAMOND reference: a .dmnd.gz and the md5s of both forms, as the
# registry records them (the content is not read by the script)
printf 'gunc test reference\n' | gzip -n > "${FIXTURES}/gunc_db_test.dmnd.gz"
GUNC_GZ_MD5=$(md5sum "${FIXTURES}/gunc_db_test.dmnd.gz" | cut -d' ' -f1)
GUNC_MD5=$(printf 'gunc test reference\n' | md5sum | cut -d' ' -f1)
head -c 60 /dev/urandom > "${FIXTURES}/gunc_corrupt.dmnd.gz"
GUNC_CORRUPT_MD5=$(md5sum "${FIXTURES}/gunc_corrupt.dmnd.gz" | cut -d' ' -f1)

#
# Local HTTP server for the fixtures
#
PORT=$(python3 -c 'import socket; s=socket.socket(); s.bind(("127.0.0.1",0)); print(s.getsockname()[1]); s.close()')
python3 -m http.server --bind 127.0.0.1 --directory "${FIXTURES}" "${PORT}" > /dev/null 2>&1 &
SERVER_PID=$!
for _ in $(seq 1 50); do
    curl -sf "http://127.0.0.1:${PORT}/" > /dev/null && break
    sleep 0.1
done
BASE_URL="http://127.0.0.1:${PORT}"

#
# Helpers
#
PASS=0
FAIL=0

run_script() {
    # run_script <workdir> <script-name> [args...] — inside the download image
    # (or RUN_IMG when set, for scripts pinned to a different container).
    # When MOCK_BIN is set, each executable in it is bind-mounted OVER the
    # container's real /usr/local/bin/<name> (used to stub out
    # amrfinder_update's NCBI download in the bakta tests; a PATH override
    # does not survive the biocontainer entrypoint's PATH rewriting).
    # MOCK_TARGET is the image's tool folder (default /usr/local/bin; the
    # Seqera Wave images keep theirs in /opt/wave/.pixi/envs/default/bin).
    local workdir="$1" script="$2"
    shift 2
    local mock_args=()
    if [ -n "${MOCK_BIN:-}" ]; then
        local mock_file
        for mock_file in "${MOCK_BIN}"/*; do
            mock_args+=(-v "${mock_file}:${MOCK_TARGET:-/usr/local/bin}/$(basename "${mock_file}"):ro")
        done
    fi
    docker run --rm --network host -u "$(id -u):$(id -g)" -e HOME=/tmp \
        -e WOLTKA_DB_RETRIES=1 -e WOLTKA_DB_RETRY_WAIT=0 \
        -e HUMANN_DB_RETRIES=1 -e HUMANN_DB_RETRY_WAIT=0 \
        "${mock_args[@]}" \
        -v "${REPO_DIR}/bin:/pipeline_bin:ro" \
        -v "${workdir}:/dbwork" -w /dbwork \
        "${RUN_IMG:-${DOWNLOAD_IMG}}" bash "/pipeline_bin/${script}" "$@"
}

expect_pass() {
    local desc="$1"; shift
    local workdir="${WORK}/$(echo "${desc}" | tr ' /:' '___')"
    mkdir -p "${workdir}"
    if run_script "${workdir}" "$@" > "${workdir}.log" 2>&1; then
        echo "✓ ${desc}"
        PASS=$((PASS + 1))
        LAST_WORKDIR="${workdir}"
    else
        echo "✗ ${desc} — expected success, got failure:"
        tail -5 "${workdir}.log" | sed 's/^/    /'
        FAIL=$((FAIL + 1))
        LAST_WORKDIR="${workdir}"
    fi
}

expect_err() {
    # expect_err <desc> <message> <args...>: the command must fail and its log
    # must hold <message> (a fixed string). A Python traceback passes only when
    # <message> names the exception the script raises on purpose
    # ("ValueError: ..."), so a guard that stops working cannot pass through
    # an unrelated crash (roadmap Phase 25, RV26; review R8-04)
    local desc="$1" msg="$2"; shift 2
    local workdir="${WORK}/$(echo "${desc}" | tr ' /:' '___')"
    mkdir -p "${workdir}"
    if run_script "${workdir}" "$@" > "${workdir}.log" 2>&1; then
        echo "✗ ${desc} — expected nonzero exit, script succeeded"
        FAIL=$((FAIL + 1))
    elif ! grep -qF -- "${msg}" "${workdir}.log"; then
        echo "✗ ${desc} — failed, but without '${msg}':"
        tail -3 "${workdir}.log" | sed 's/^/    /'
        FAIL=$((FAIL + 1))
    elif grep -q 'Traceback (most recent call last)' "${workdir}.log" \
            && ! [[ "${msg}" =~ ^[A-Za-z]+(Error|Exception):\  ]]; then
        echo "✗ ${desc} — failed with a Python traceback, not its own error:"
        tail -3 "${workdir}.log" | sed 's/^/    /'
        FAIL=$((FAIL + 1))
    else
        echo "✓ ${desc}"
        PASS=$((PASS + 1))
    fi
}

expect_code() {
    # expect_code <desc> <exit code> <script> <args...>: fails with that code
    # (65: a byte-count mismatch, which the download labels do not retry)
    local desc="$1" want="$2"; shift 2
    local workdir="${WORK}/$(echo "${desc}" | tr ' /:' '___')" got=0
    mkdir -p "${workdir}"
    run_script "${workdir}" "$@" > "${workdir}.log" 2>&1 || got=$?
    if [ "${got}" -eq "${want}" ]; then
        echo "✓ ${desc}"
        PASS=$((PASS + 1))
    else
        echo "✗ ${desc} — expected exit ${want}, got ${got}"
        tail -5 "${workdir}.log" | sed 's/^/    /'
        FAIL=$((FAIL + 1))
    fi
}

check_file() {
    # check_file <desc> <path-relative-to-last-workdir>
    if [ -e "${LAST_WORKDIR}/$2" ]; then
        echo "✓ $1"
        PASS=$((PASS + 1))
    else
        echo "✗ $1 — missing: $2"
        FAIL=$((FAIL + 1))
    fi
}

#
# kraken_db_reformat.sh
#
echo "--- kraken_db_reformat.sh ---"
expect_pass "kraken: valid tarball" kraken_db_reformat.sh "${BASE_URL}/k2_mini.tar.gz"
check_file "kraken: hash.k2d extracted" "k2_ref_db/hash.k2d"
check_file "kraken: taxo.k2d extracted" "k2_ref_db/taxo.k2d"
expect_err "kraken: corrupt tarball fails" "gzip: stdin: not in gzip format" kraken_db_reformat.sh "${BASE_URL}/corrupt.tar.gz"
expect_err "kraken: 404 URL fails" "ERROR 404: File not found." kraken_db_reformat.sh "${BASE_URL}/no_such_file.tar.gz"
expect_err "kraken: tarball without k2d files fails" "ERROR: k2_ref_db/hash.k2d missing after extraction" kraken_db_reformat.sh "${BASE_URL}/taxdump.tar.gz"

#
# sylph_db_reformat.sh
#
echo "--- sylph_db_reformat.sh ---"
expect_pass "sylph: valid database" sylph_db_reformat.sh db "${BASE_URL}/mini-c200.syldb"
check_file "sylph: database saved under its URL name" "sylph_db/mini-c200.syldb"
expect_pass "sylph: valid taxonomy metadata" sylph_db_reformat.sh taxonomy "${BASE_URL}/mini_metadata.tsv.gz"
check_file "sylph: metadata saved under its URL name" "sylph_db/mini_metadata.tsv.gz"
expect_err "sylph: empty database fails" "ERROR: sylph_db/empty-c200.syldb is empty after download" sylph_db_reformat.sh db "${BASE_URL}/empty-c200.syldb"
expect_pass "sylph: two-stage database with SY2D magic" sylph_db_reformat.sh db "${BASE_URL}/mini-c200.syl2db"
expect_err "sylph: HTML page saved as .syldb fails" "ERROR: sylph_db/html-c200.syldb is text, not a sylph database" sylph_db_reformat.sh db "${BASE_URL}/html-c200.syldb"
expect_err "sylph: HTML page saved as .syl2db fails" "ERROR: sylph_db/html-c200.syl2db is text, not a sylph database" sylph_db_reformat.sh db "${BASE_URL}/html-c200.syl2db"
expect_err "sylph: .syl2db without SY2D magic fails" "does not start with the SY2D magic of a two-stage sylph database" sylph_db_reformat.sh db "${BASE_URL}/nomagic-c200.syl2db"
expect_err "sylph: 404 database URL fails" "ERROR 404: File not found." sylph_db_reformat.sh db "${BASE_URL}/no_such.syl2db"
expect_err "sylph: non-sylph database name fails" "ERROR: k2_mini.tar.gz is not a sylph database (.syldb or .syl2db)" sylph_db_reformat.sh db "${BASE_URL}/k2_mini.tar.gz"
expect_err "sylph: corrupt metadata gzip fails" "ERROR: sylph_db/corrupt_metadata.tsv.gz is not a valid gzip file" sylph_db_reformat.sh taxonomy "${BASE_URL}/corrupt_metadata.tsv.gz"
expect_err "sylph: gzip without accession/lineage layout fails" "ERROR: sylph_db/plain_metadata.tsv.gz is not a sylph-tax metadata file" sylph_db_reformat.sh taxonomy "${BASE_URL}/plain_metadata.tsv.gz"
expect_err "sylph: unknown mode fails" "usage: sylph_db_reformat.sh <db|taxonomy> <url>" sylph_db_reformat.sh index "${BASE_URL}/mini-c200.syldb"
# byte count from the registry (roadmap Phase 22, review R6-13)
SYLPH_BYTES=$(stat -c %s "${FIXTURES}/mini-c200.syldb")
expect_pass "sylph: database of the registry's byte count" sylph_db_reformat.sh db "${BASE_URL}/mini-c200.syldb" "${SYLPH_BYTES}"
expect_code "sylph: database of another byte count fails with exit 65 (cut download)" 65 sylph_db_reformat.sh db "${BASE_URL}/mini-c200.syldb" "$((SYLPH_BYTES + 1))"

#
# checkm2_db_reformat.sh
#
echo "--- checkm2_db_reformat.sh ---"
expect_pass "checkm2: valid tarball" checkm2_db_reformat.sh "${BASE_URL}/checkm2_database.tar.gz"
check_file "checkm2: dmnd file extracted" "uniref100.KO.1.dmnd"
expect_err "checkm2: corrupt tarball fails" "gzip: stdin: not in gzip format" checkm2_db_reformat.sh "${BASE_URL}/corrupt.tar.gz"
expect_err "checkm2: tarball without dmnd fails" "ERROR: no .dmnd file found after extracting checkm2_database.tar.gz" checkm2_db_reformat.sh "${BASE_URL}/taxdump.tar.gz"

#
# gtdb-tk_db_reformat.sh
#
echo "--- gtdb-tk_db_reformat.sh ---"
expect_pass "gtdbtk: valid tarball" gtdb-tk_db_reformat.sh "${BASE_URL}/gtdbtk_r232_data.tar.gz"
check_file "gtdbtk: release files extracted" "gtdbtk_db/markers/marker.txt"
expect_err "gtdbtk: corrupt tarball fails" "gzip: stdin: not in gzip format" gtdb-tk_db_reformat.sh "${BASE_URL}/corrupt.tar.gz"
expect_err "gtdbtk: empty package fails" "ERROR: no markers/ with files in gtdbtk_data.tar.gz" gtdb-tk_db_reformat.sh "${BASE_URL}/gtdbtk_empty.tar.gz"
expect_pass "gtdbtk: ./release232 entries" gtdb-tk_db_reformat.sh "${BASE_URL}/gtdbtk_dotslash.tar.gz"
check_file "gtdbtk: ./ prefix still gives gtdbtk_db/markers" "gtdbtk_db/markers/marker.txt"

#
# metabuli_db_reformat.sh
#
echo "--- metabuli_db_reformat.sh ---"
expect_pass "metabuli: valid tarball" metabuli_db_reformat.sh "${BASE_URL}/metabuli_mini.tar.gz"
check_file "metabuli: index files in metabuli_db" "metabuli_db/diffIdx"
check_file "metabuli: taxdump kept in metabuli_db" "metabuli_db/ncbi-taxdump/nodes.dmp"
expect_err "metabuli: corrupt tarball fails" "gzip: stdin: not in gzip format" metabuli_db_reformat.sh "${BASE_URL}/corrupt.tar.gz"
expect_err "metabuli: tarball without db.parameters fails" "ERROR: no db.parameters found after extracting the Metabuli database" metabuli_db_reformat.sh "${BASE_URL}/metabuli_noparams.tar.gz"
expect_err "metabuli: database without a taxdump fails" "ERROR: the Metabuli database has no nodes.dmp" metabuli_db_reformat.sh "${BASE_URL}/metabuli_notaxdump.tar.gz"
expect_err "metabuli: 404 URL fails" "ERROR 404: File not found." metabuli_db_reformat.sh "${BASE_URL}/no_such_file.tar.gz"

#
# genomad_db_reformat.sh
#
echo "--- genomad_db_reformat.sh ---"
GENOMAD_MD5=$(md5sum "${FIXTURES}/genomad_db_v1.9.tar.gz" | cut -d' ' -f1)
GENOMAD_OLD_MD5=$(md5sum "${FIXTURES}/genomad_db_v1.8.tar.gz" | cut -d' ' -f1)
expect_pass "genomad: valid release" genomad_db_reformat.sh "${BASE_URL}/genomad_db_v1.9.tar.gz" "${GENOMAD_MD5}" 1.9
check_file "genomad: database files in genomad_db" "genomad_db/genomad_db"
check_file "genomad: version.txt kept" "genomad_db/version.txt"
expect_err "genomad: wrong md5 fails" "md5sum: WARNING: 1 computed checksum did NOT match" genomad_db_reformat.sh "${BASE_URL}/genomad_db_v1.9.tar.gz" \
    00000000000000000000000000000000 1.9
expect_err "genomad: another release than the registry's fails" "ERROR: geNomad database version 1.8, expected 1.9" genomad_db_reformat.sh \
    "${BASE_URL}/genomad_db_v1.8.tar.gz" "${GENOMAD_OLD_MD5}" 1.9
expect_err "genomad: 404 URL fails" "ERROR 404: File not found." genomad_db_reformat.sh "${BASE_URL}/no_such_file.tar.gz" "${GENOMAD_MD5}" 1.9

#
# panres_db_reformat.sh
#
echo "--- panres_db_reformat.sh ---"
panres_files() {  # panres_files <ok|old> [file whose md5 is wrong]: the registry's "<name>:<md5> ..." list
    local set="$1" bad="${2:-}" pf out=""
    for pf in panres_proteins.faa panres_genes.fa PanGenes.tsv PanProteins.tsv version.txt; do
        if [ "${pf}" = "${bad}" ]; then
            out+="${pf}:00000000000000000000000000000000 "
        else
            out+="${pf}:$(md5sum "${FIXTURES}/panres/${set}/${pf}/content" | cut -d' ' -f1) "
        fi
    done
    echo "${out% }"
}
expect_pass "panres: the five files downloaded and verified" panres_db_reformat.sh "${BASE_URL}/panres/ok" "$(panres_files ok)" 3.0.0
for pf in panres_proteins.faa panres_genes.fa PanGenes.tsv PanProteins.tsv version.txt; do
    check_file "panres: ${pf} in panres_db" "panres_db/${pf}"
done
if [ "$(ls "${LAST_WORKDIR}")" = "panres_db" ]; then
    echo "✓ panres: no leftover files"
    PASS=$((PASS + 1))
else
    echo "✗ panres: leftover files: $(ls "${LAST_WORKDIR}" | tr '\n' ' ')"
    FAIL=$((FAIL + 1))
fi
expect_pass "panres: a trailing slash on the URL and a v-prefixed version are accepted" panres_db_reformat.sh "${BASE_URL}/panres/ok/" "$(panres_files ok)" v3.0.0
expect_err "panres: wrong md5 fails and names the file" "ERROR: md5 mismatch for PanGenes.tsv" panres_db_reformat.sh "${BASE_URL}/panres/ok" "$(panres_files ok PanGenes.tsv)" 3.0.0
expect_err "panres: another release than the registry's fails" "expected version 3.0.0" panres_db_reformat.sh "${BASE_URL}/panres/old" "$(panres_files old)" 3.0.0
expect_err "panres: 404 URL fails" "ERROR 404: File not found." panres_db_reformat.sh "${BASE_URL}/panres/no_such" "$(panres_files ok)" 3.0.0
expect_err "panres: a file list without the tables fails" "ERROR: PanRes file panres_proteins.faa missing or empty" panres_db_reformat.sh "${BASE_URL}/panres/ok" \
    "version.txt:$(md5sum "${FIXTURES}/panres/ok/version.txt/content" | cut -d' ' -f1)" 3.0.0

#
# eggnog_db_reformat.sh
#
echo "--- eggnog_db_reformat.sh ---"
expect_pass "eggnog: valid data files" eggnog_db_reformat.sh "${BASE_URL}/eggnogdb"
check_file "eggnog: eggnog.db in eggnog_db" "eggnog_db/eggnog.db"
check_file "eggnog: taxid cache in eggnog_db" "eggnog_db/eggnog.db.taxids.bin"
check_file "eggnog: eggnog.taxa.db in eggnog_db" "eggnog_db/eggnog.taxa.db"
check_file "eggnog: diamond db in eggnog_db" "eggnog_db/eggnog_proteins.dmnd"
check_file "eggnog: go-basic.obo in eggnog_db" "eggnog_db/go-basic.obo"
expect_err "eggnog: empty eggnog.db fails" "ERROR: expected file 'eggnog_db/eggnog.db' missing or empty after download" eggnog_db_reformat.sh "${BASE_URL}/eggnogdb_empty"
expect_err "eggnog: missing files fail" "ERROR 404: File not found." eggnog_db_reformat.sh "${BASE_URL}/no_such_dir"
# byte counts from the registry (roadmap Phase 22, review R6-13)
EGG_BYTES=$(cd "${FIXTURES}/eggnogdb" && for f in *; do printf '%s:%s ' "${f}" "$(stat -c %s "${f}")"; done)
expect_pass "eggnog: files of the registry's byte counts" eggnog_db_reformat.sh "${BASE_URL}/eggnogdb" "${EGG_BYTES}"
expect_code "eggnog: a file of another byte count fails with exit 65 (cut download)" 65 eggnog_db_reformat.sh "${BASE_URL}/eggnogdb" "${EGG_BYTES} eggnog.db:1"

#
# dbcan_db_reformat.sh
#
echo "--- dbcan_db_reformat.sh ---"
expect_pass "dbcan: valid data files" dbcan_db_reformat.sh "${BASE_URL}/dbcandb"
check_file "dbcan: CAZy.dmnd in dbcan_db" "dbcan_db/CAZy.dmnd"
check_file "dbcan: dbCAN.hmm in dbcan_db" "dbcan_db/dbCAN.hmm"
check_file "dbcan: dbCAN_sub.hmm saved as dbCAN-sub.hmm" "dbcan_db/dbCAN-sub.hmm"
check_file "dbcan: substrate mapping in dbcan_db" "dbcan_db/fam-substrate-mapping.tsv"
check_file "dbcan: DB_VERSION provenance file written" "dbcan_db/DB_VERSION"
expect_err "dbcan: empty CAZy.dmnd fails" "ERROR: expected file 'dbcan_db/CAZy.dmnd' missing or empty after download" dbcan_db_reformat.sh "${BASE_URL}/dbcandb_empty"
expect_err "dbcan: missing files fail" "ERROR 404: File not found." dbcan_db_reformat.sh "${BASE_URL}/no_such_dir"
# byte counts under the local names (roadmap Phase 22, review R6-13)
DBCAN_BYTES="CAZy.dmnd:$(stat -c %s "${FIXTURES}/dbcandb/CAZy.dmnd") dbCAN-sub.hmm:$(stat -c %s "${FIXTURES}/dbcandb/dbCAN_sub.hmm")"
expect_pass "dbcan: files of the registry's byte counts" dbcan_db_reformat.sh "${BASE_URL}/dbcandb" "${DBCAN_BYTES}"
expect_code "dbcan: a file of another byte count fails with exit 65 (cut download)" 65 dbcan_db_reformat.sh "${BASE_URL}/dbcandb" "CAZy.dmnd:1"

#
# bakta_db_reformat.sh (runs in the bakta image FORMAT_BAKTA_DB pins; the
# real amrfinder_update is shadowed by a mock so the test never hits NCBI,
# while the script's update invocation and post-update verification still run)
#
echo "--- bakta_db_reformat.sh ---"
RUN_IMG="${BAKTA_IMG}"
MOCK_OK="${TMP_DIR}/mock_ok"
MOCK_FAIL="${TMP_DIR}/mock_fail"
mkdir -p "${MOCK_OK}" "${MOCK_FAIL}"
cat > "${MOCK_OK}/amrfinder_update" <<'EOF'
#!/bin/bash
# Mock: emulate a successful AMRFinderPlus DB refresh without the NCBI download
db=""
while [ $# -gt 0 ]; do
    case "$1" in
        --database) db="$2"; shift 2 ;;
        *) shift ;;
    esac
done
[ -n "$db" ] || { echo "mock amrfinder_update: no --database" >&2; exit 2; }
mkdir -p "$db/2099-01-01.1"
echo "2099-01-01.1" > "$db/2099-01-01.1/version.txt"
ln -sfn 2099-01-01.1 "$db/latest"
EOF
printf '#!/bin/bash\necho "mock amrfinder_update: simulated download failure" >&2\nexit 1\n' > "${MOCK_FAIL}/amrfinder_update"
chmod +x "${MOCK_OK}/amrfinder_update" "${MOCK_FAIL}/amrfinder_update"

MOCK_BIN="${MOCK_OK}"
expect_pass "bakta: valid full tarball" bakta_db_reformat.sh "${BASE_URL}/bakta_db_full.tar.xz"
check_file "bakta: version.json extracted (top dir stripped)" "bakta_db/version.json"
check_file "bakta: bundled amrfinderplus-db present" "bakta_db/amrfinderplus-db/AMR.LIB"
check_file "bakta: DB_VERSION provenance file written" "bakta_db/DB_VERSION"
if grep -q '^db-full ' "${LAST_WORKDIR}/bakta_db/DB_VERSION" 2>/dev/null; then
    echo "✓ bakta: DB_VERSION records the full flavor"
    PASS=$((PASS + 1))
else
    echo "✗ bakta: DB_VERSION does not record the full flavor"
    FAIL=$((FAIL + 1))
fi
if grep -q 'amrfinderplus-db 2099-01-01.1' "${LAST_WORKDIR}/bakta_db/DB_VERSION" 2>/dev/null \
    && [ "$(wc -l < "${LAST_WORKDIR}/bakta_db/DB_VERSION")" -eq 1 ]; then
    echo "✓ bakta: DB_VERSION records the refreshed AMRFinderPlus version on one line"
    PASS=$((PASS + 1))
else
    echo "✗ bakta: DB_VERSION missing the AMRFinderPlus version or not single-line"
    FAIL=$((FAIL + 1))
fi
check_file "bakta: refreshed amrfinderplus-db latest present" "bakta_db/amrfinderplus-db/latest/version.txt"
expect_pass "bakta: valid light tarball (db-light/ top dir)" bakta_db_reformat.sh "${BASE_URL}/bakta_db_light.tar.xz"
if grep -q '^db-light ' "${LAST_WORKDIR}/bakta_db/DB_VERSION" 2>/dev/null; then
    echo "✓ bakta: DB_VERSION records the light flavor"
    PASS=$((PASS + 1))
else
    echo "✗ bakta: DB_VERSION does not record the light flavor"
    FAIL=$((FAIL + 1))
fi
expect_err "bakta: schema-5 version.json fails" "ERROR: bakta_db/version.json reports schema major '5', expected 6" bakta_db_reformat.sh "${BASE_URL}/bakta_db_v5.tar.xz"
expect_err "bakta: missing amrfinderplus-db fails" "ERROR: bakta_db/amrfinderplus-db missing or empty after extraction" bakta_db_reformat.sh "${BASE_URL}/bakta_db_noamr.tar.xz"
expect_err "bakta: corrupt tarball fails" "tar: short read" bakta_db_reformat.sh "${BASE_URL}/corrupt.tar.xz"
expect_err "bakta: 404 URL fails" "ERROR 404: File not found." bakta_db_reformat.sh "${BASE_URL}/no_such_file.tar.xz"
MOCK_BIN="${MOCK_FAIL}"
expect_err "bakta: amrfinder_update failure fails the provisioning" "mock amrfinder_update: simulated download failure" bakta_db_reformat.sh "${BASE_URL}/bakta_db_full.tar.xz"
MOCK_BIN=""
RUN_IMG=""

#
# cog_db_reformat.sh (shared download image, FORMAT_COG_DB)
#
echo "--- cog_db_reformat.sh ---"
expect_pass "cog: valid table + matching checksums.md5" cog_db_reformat.sh "${BASE_URL}/cog/cog-24.def.tab"
check_file "cog: table kept under its release name" "cog-24.def.tab"
if [ ! -e "${LAST_WORKDIR}/checksums.md5" ]; then
    echo "✓ cog: checksums.md5 removed after verification"; PASS=$((PASS + 1))
else
    echo "✗ cog: checksums.md5 left in the output dir"; FAIL=$((FAIL + 1))
fi
expect_err "cog: md5 mismatch fails" "ERROR: md5 mismatch for cog-24.def.tab" cog_db_reformat.sh "${BASE_URL}/cog_badmd5/cog-24.def.tab"
expect_err "cog: non-COG layout fails" "ERROR: cog-24.def.tab is not an NCBI COG definitions table" cog_db_reformat.sh "${BASE_URL}/cog_badlayout/cog-24.def.tab"
expect_err "cog: 404 URL fails" "ERROR 404: File not found." cog_db_reformat.sh "${BASE_URL}/no_such_dir/cog-24.def.tab"

#
# woltka_db_reformat.sh (runs in the woltka image FORMAT_WOLTKA_DB pins)
#
echo "--- woltka_db_reformat.sh ---"
RUN_IMG="${WOLTKA_IMG}"
expect_pass "woltka: valid WoLr2-layout files" woltka_db_reformat.sh "${BASE_URL}/wol2"
check_file "woltka: Bowtie2 index in the WoLr2 layout" "woltka_db/databases/bowtie2/WoLr2.rev.1.bt2l"
check_file "woltka: ORF coordinates" "woltka_db/proteins/coords.txt.xz"
check_file "woltka: ORF lengths" "woltka_db/proteins/length.map.xz"
check_file "woltka: KEGG ORF map" "woltka_db/function/kegg/orf-to-ko.map.xz"
check_file "woltka: KEGG KO-to-EC map" "woltka_db/function/kegg/ko-to-ec.map"
check_file "woltka: MetaCyc reaction-to-pathway map" "woltka_db/function/metacyc/reaction-to-pathway.map"
check_file "woltka: Pfam ORF map" "woltka_db/function/pfam/orf-to-pfam.map.xz"
if grep -q '^WoLr2 (' "${LAST_WORKDIR}/woltka_db/DB_VERSION" 2>/dev/null; then
    echo "✓ woltka: DB_VERSION records the WoLr2 release"
    PASS=$((PASS + 1))
else
    echo "✗ woltka: DB_VERSION missing or does not record the release"
    FAIL=$((FAIL + 1))
fi
expect_err "woltka: md5 mismatch (uncompressed content) fails" "ERROR: md5 mismatch for woltka_db/proteins/coords.txt.xz" woltka_db_reformat.sh "${BASE_URL}/wol2_badmd5"
expect_err "woltka: empty index file fails" "ERROR: expected index file 'woltka_db/databases/bowtie2/WoLr2.3.bt2l' missing or empty after download" woltka_db_reformat.sh "${BASE_URL}/wol2_emptyindex"
expect_err "woltka: missing map file fails" "ERROR: could not download" woltka_db_reformat.sh "${BASE_URL}/wol2_missing"
expect_err "woltka: 404 base URL fails" "ERROR: could not download" woltka_db_reformat.sh "${BASE_URL}/no_such_dir"
# byte counts of the files without an md5 (roadmap Phase 22, review R6-13)
WOL_IDX="databases/bowtie2/WoLr2.rev.1.bt2l"
WOL_BYTES="${WOL_IDX}:$(stat -c %s "${FIXTURES}/wol2/${WOL_IDX}")"
expect_pass "woltka: index of the registry's byte count" woltka_db_reformat.sh "${BASE_URL}/wol2" "${WOL_BYTES}"
expect_code "woltka: index of another byte count fails with exit 65 (cut download)" 65 woltka_db_reformat.sh "${BASE_URL}/wol2" "${WOL_IDX}:1"
RUN_IMG=""

#
# superfocus_db_reformat.sh
#
echo "--- superfocus_db_reformat.sh ---"
RUN_IMG="${SF_IMG}"
sf_md5() { md5sum "${FIXTURES}/sf/$1" | cut -d' ' -f1; }
SF_PKS=("${BASE_URL}/sf/database_PKs.txt" "$(sf_md5 database_PKs.txt)")
expect_pass "superfocus: diamond DB_90 archive" superfocus_db_reformat.sh diamond \
    "${BASE_URL}/sf/diamond90.zip" "$(sf_md5 diamond90.zip)" "${SF_PKS[@]}" "SUPER-FOCUS test"
check_file "superfocus: database_PKs.txt in the root's db/" "superfocus_db/db/database_PKs.txt"
check_file "superfocus: diamond .dmnd in db/static/diamond/" "superfocus_db/db/static/diamond/90_clusters.db.dmnd"
if grep -q '^SUPER-FOCUS test; diamond DB_90 (' "${LAST_WORKDIR}/superfocus_db/DB_VERSION" 2>/dev/null \
        && [ "$(wc -l < "${LAST_WORKDIR}/superfocus_db/DB_VERSION")" -eq 1 ]; then
    echo "✓ superfocus: single-line DB_VERSION records release, aligner and archive"
    PASS=$((PASS + 1))
else
    echo "✗ superfocus: DB_VERSION missing, multi-line or incomplete"
    FAIL=$((FAIL + 1))
fi
if [ -z "$(ls "${LAST_WORKDIR}" | grep -v '^superfocus_db$')" ]; then
    echo "✓ superfocus: downloaded archive removed after unpacking"
    PASS=$((PASS + 1))
else
    echo "✗ superfocus: leftover files next to superfocus_db/"
    FAIL=$((FAIL + 1))
fi
expect_pass "superfocus: mmseqs2 DB_90 archive (folder inside the zip)" superfocus_db_reformat.sh mmseqs2 \
    "${BASE_URL}/sf/mmseqs90.zip" "$(sf_md5 mmseqs90.zip)" "${SF_PKS[@]}" "SUPER-FOCUS test"
check_file "superfocus: mmseqs2 database unpacked flat" "superfocus_db/db/static/mmseqs2/90_clusters.db"
check_file "superfocus: mmseqs2 .dbtype present" "superfocus_db/db/static/mmseqs2/90_clusters.db.dbtype"
expect_err "superfocus: archive md5 mismatch fails" "ERROR: md5 mismatch for the diamond DB_90 archive" superfocus_db_reformat.sh diamond \
    "${BASE_URL}/sf/diamond90.zip" 00000000000000000000000000000000 "${SF_PKS[@]}" "SUPER-FOCUS test"
expect_err "superfocus: database_PKs.txt md5 mismatch fails" "ERROR: md5 mismatch for database_PKs.txt" superfocus_db_reformat.sh diamond \
    "${BASE_URL}/sf/diamond90.zip" "$(sf_md5 diamond90.zip)" "${BASE_URL}/sf/database_PKs.txt" 00000000000000000000000000000000 "SUPER-FOCUS test"
expect_err "superfocus: database_PKs.txt without the subsystem header fails" "ERROR: database_PKs.txt does not have the SUPER-FOCUS subsystem table header" superfocus_db_reformat.sh diamond \
    "${BASE_URL}/sf/diamond90.zip" "$(sf_md5 diamond90.zip)" "${BASE_URL}/sf/bad_PKs.txt" "$(sf_md5 bad_PKs.txt)" "SUPER-FOCUS test"
expect_err "superfocus: archive without the aligner's database fails" "superfocus_db/db/static/diamond/90_clusters.db.dmnd missing or empty after unpacking" superfocus_db_reformat.sh diamond \
    "${BASE_URL}/sf/wrong.zip" "$(sf_md5 wrong.zip)" "${SF_PKS[@]}" "SUPER-FOCUS test"
expect_err "superfocus: diamond archive given for mmseqs2 fails" "superfocus_db/db/static/mmseqs2/90_clusters.db missing or empty after unpacking" superfocus_db_reformat.sh mmseqs2 \
    "${BASE_URL}/sf/diamond90.zip" "$(sf_md5 diamond90.zip)" "${SF_PKS[@]}" "SUPER-FOCUS test"
expect_err "superfocus: incomplete mmseqs2 database (no .dbtype) fails" "90_clusters.db.dbtype missing - incomplete MMseqs2 database" superfocus_db_reformat.sh mmseqs2 \
    "${BASE_URL}/sf/mmseqs90_nodbtype.zip" "$(sf_md5 mmseqs90_nodbtype.zip)" "${SF_PKS[@]}" "SUPER-FOCUS test"
expect_err "superfocus: unknown aligner fails" "ERROR: unknown aligner 'rapsearch' (expected diamond or mmseqs2)" superfocus_db_reformat.sh rapsearch \
    "${BASE_URL}/sf/diamond90.zip" "$(sf_md5 diamond90.zip)" "${SF_PKS[@]}" "SUPER-FOCUS test"
expect_err "superfocus: 404 archive URL fails" "ERROR 404: File not found." superfocus_db_reformat.sh diamond \
    "${BASE_URL}/sf/no_such.zip" 00000000000000000000000000000000 "${SF_PKS[@]}" "SUPER-FOCUS test"
RUN_IMG=""

#
# kmarvel_db_reformat.sh
#
echo "--- kmarvel_db_reformat.sh ---"
RUN_IMG="${KMARVEL_IMG}"
km_md5() { md5sum "${FIXTURES}/km/$1" | cut -d' ' -f1; }
expect_pass "kmarvel: CARD data tarball" kmarvel_db_reformat.sh \
    "${BASE_URL}/km/card.tar.bz2" "$(km_md5 card.tar.bz2)" "CARD test"
check_file "kmarvel: metadata.tsv (aro_index.tsv) in kmarvel_db" "kmarvel_db/metadata.tsv"
check_file "kmarvel: snps.txt in kmarvel_db" "kmarvel_db/snps.txt"
if [ "$(grep -c '^>' "${LAST_WORKDIR}/kmarvel_db/CARD_protein_all.fasta" 2>/dev/null)" = "3" ] \
        && [ "$(cat "${LAST_WORKDIR}/kmarvel_db/DB_VERSION" 2>/dev/null)" = "CARD test" ]; then
    echo "✓ kmarvel: homolog + overexpression + variant FASTAs concatenated, DB_VERSION written"
    PASS=$((PASS + 1))
else
    echo "✗ kmarvel: CARD_protein_all.fasta lacks the 3 model FASTAs, or DB_VERSION is wrong"
    FAIL=$((FAIL + 1))
fi
if [ -z "$(ls "${LAST_WORKDIR}" | grep -v '^kmarvel_db$')" ] \
        && [ "$(LC_ALL=C ls "${LAST_WORKDIR}/kmarvel_db" | tr '\n' ' ')" = "CARD_protein_all.fasta CARD_protein_all.fasta.pdb CARD_protein_all.fasta.phr CARD_protein_all.fasta.pin CARD_protein_all.fasta.pjs CARD_protein_all.fasta.pot CARD_protein_all.fasta.psq CARD_protein_all.fasta.ptf CARD_protein_all.fasta.pto DB_VERSION metadata.tsv snps.txt " ]; then
    echo "✓ kmarvel: only the four database files and the FASTA's BLAST index are left"
    PASS=$((PASS + 1))
else
    echo "✗ kmarvel: leftover files next to or inside kmarvel_db/"
    FAIL=$((FAIL + 1))
fi
expect_err "kmarvel: tarball md5 mismatch fails" "md5sum: WARNING: 1 computed checksum did NOT match" kmarvel_db_reformat.sh \
    "${BASE_URL}/km/card.tar.bz2" 00000000000000000000000000000000 "CARD test"
expect_err "kmarvel: tarball without the variant model FASTA fails" "'protein_fasta_protein_variant_model.fasta' missing or empty in the CARD data tarball" kmarvel_db_reformat.sh \
    "${BASE_URL}/km/card_novar.tar.bz2" "$(km_md5 card_novar.tar.bz2)" "CARD test"
expect_err "kmarvel: 404 tarball URL fails" "ERROR 404: File not found." kmarvel_db_reformat.sh \
    "${BASE_URL}/km/no_such.tar.bz2" 00000000000000000000000000000000 "CARD test"
RUN_IMG=""

#
# humann_db_reformat.sh
#
echo "--- humann_db_reformat.sh ---"
H="${BASE_URL}/hu"
IDX=mpa_vOct22_CHOCOPhlAnSGB_202403
# hu_args <chocophlan> <uniref> <utility> <bt2-tar-url> <bt2-md5-url>
hu_args() {
    echo v4_alpha-test "${H}/$1" "${H}/$2" "${H}/$3" "${IDX}" "${H}/${IDX}.tar" "${H}/${IDX}.md5" "${H}/$4" "${H}/$5" "HUMAnN-test"
}
expect_pass "humann: full database set" humann_db_reformat.sh \
    $(hu_args chocophlan.tar.gz uniref.tar.gz utility.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")
check_file "humann: ChocoPhlAn pangenomes in chocophlan/" "humann_db/chocophlan/SGB1871_pangenome90.fna.gz"
check_file "humann: DIAMOND database in uniref/" "humann_db/uniref/demo_proteins_uniref90_uniref50_like_v2019_06.dmnd"
check_file "humann: KO map in utility_mapping/" "humann_db/utility_mapping/map_ko_uniref90.txt.gz"
check_file "humann: MetaPhlAn .pkl in metaphlan/" "humann_db/metaphlan/${IDX}.pkl"
check_file "humann: Bowtie2 index brought up from the tar's folder" "humann_db/metaphlan/${IDX}.rev.2.bt2l"
if [ "$(cat "${LAST_WORKDIR}/humann_db/DB_VERSION" 2>/dev/null)" = "v4_alpha-test: HUMAnN-test" ]; then
    echo "✓ humann: single-line DB_VERSION records the registry key (ChocoPhlAn flavour) and release"
    PASS=$((PASS + 1))
else
    echo "✗ humann: DB_VERSION missing or wrong"
    FAIL=$((FAIL + 1))
fi
if [ -z "$(ls "${LAST_WORKDIR}" | grep -v '^humann_db$')" ]; then
    echo "✓ humann: downloaded archives removed after unpacking"
    PASS=$((PASS + 1))
else
    echo "✗ humann: leftover files next to humann_db/"
    FAIL=$((FAIL + 1))
fi
expect_pass "humann: ChocoPhlAn archive wrapped in a folder is flattened" humann_db_reformat.sh \
    $(hu_args chocophlan_wrapped.tar.gz uniref.tar.gz utility.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")
check_file "humann: wrapped ChocoPhlAn flattened into chocophlan/" "humann_db/chocophlan/SGB2091_pangenome90.fna.gz"
expect_err "humann: Bowtie2 index md5 mismatch fails" "ERROR: md5 mismatch for mpa_vOct22_CHOCOPhlAnSGB_202403_bt2.tar" humann_db_reformat.sh \
    $(hu_args chocophlan.tar.gz uniref.tar.gz utility.tar.gz "${IDX}_bt2.tar" bad_bt2.md5)
expect_err "humann: incomplete Bowtie2 index fails" "rev.2.bt2l missing or empty - incomplete MetaPhlAn Bowtie2 index" humann_db_reformat.sh \
    $(hu_args chocophlan.tar.gz uniref.tar.gz utility.tar.gz bt2_incomplete.tar bt2_incomplete.md5)
expect_err "humann: utility mapping without the KO map fails" "map_ko_uniref90.txt.gz missing or empty - not the full_mapping_v4_alpha archive" humann_db_reformat.sh \
    $(hu_args chocophlan.tar.gz uniref.tar.gz utility_noko.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")
expect_err "humann: ChocoPhlAn archive without pangenomes fails" "humann_db/chocophlan holds no non-empty pangenome" humann_db_reformat.sh \
    $(hu_args empty.tar.gz uniref.tar.gz utility.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")
expect_err "humann: UniRef archive without a .dmnd fails" "humann_db/uniref holds no non-empty DIAMOND" humann_db_reformat.sh \
    $(hu_args chocophlan.tar.gz chocophlan.tar.gz utility.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")
expect_err "humann: truncated archive fails" "ERROR: could not extract the ChocoPhlAn archive" humann_db_reformat.sh \
    $(hu_args truncated.tar.gz uniref.tar.gz utility.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")
expect_err "humann: 404 archive URL fails" "ERROR 404: File not found." humann_db_reformat.sh \
    $(hu_args no_such.tar.gz uniref.tar.gz utility.tar.gz "${IDX}_bt2.tar" "${IDX}_bt2.md5")

#
# checkv_db_reformat.sh (FORMAT_CHECKV_DB, in the CheckV image; roadmap
# Phase 25, RV25; review R8-03)
#
echo "--- checkv_db_reformat.sh ---"
RUN_IMG="${CHECKV_IMG}"
expect_pass "checkv: valid release tarball" checkv_db_reformat.sh "${BASE_URL}/checkv-db-v1.5.tar.gz" "${CHECKV_BYTES}" 1.5
check_file "checkv: DIAMOND index built" "checkv_db/genome_db/checkv_reps.dmnd"
check_file "checkv: README kept" "checkv_db/README.txt"
check_file "checkv: HMM folder kept" "checkv_db/hmm_db/checkv_hmms/1.hmm"
if [ ! -e "${LAST_WORKDIR}/checkv_db.tar.gz" ] && [ ! -e "${LAST_WORKDIR}/checkv_extract" ]; then
    echo "✓ checkv: tarball and extract folder removed"
    PASS=$((PASS + 1))
else
    echo "✗ checkv: leftover tarball or extract folder"
    FAIL=$((FAIL + 1))
fi
expect_code "checkv: wrong byte count fails with 65 (not retried)" 65 checkv_db_reformat.sh "${BASE_URL}/checkv-db-v1.5.tar.gz" 12345 1.5
expect_err "checkv: corrupt tarball fails" "tar: invalid magic" checkv_db_reformat.sh "${BASE_URL}/corrupt.tar.gz" 100 1.5
expect_err "checkv: 404 URL fails" "ERROR 404: File not found." checkv_db_reformat.sh "${BASE_URL}/no_such_checkv.tar.gz" 100 1.5
expect_err "checkv: another release in README.txt fails" "ERROR: CheckV database version 1.4, expected 1.5" checkv_db_reformat.sh "${BASE_URL}/checkv-db-old.tar.gz" "${CHECKV_OLD_BYTES}" 1.5
expect_err "checkv: missing checkv_reps.tsv fails" "ERROR: CheckV database file genome_db/checkv_reps.tsv missing or empty" checkv_db_reformat.sh "${BASE_URL}/checkv-db-notsv.tar.gz" "${CHECKV_NOTSV_BYTES}" 1.5
expect_err "checkv: tarball without README.txt fails" "ERROR: no README.txt found after extracting the CheckV database" checkv_db_reformat.sh "${BASE_URL}/checkv-db-noreadme.tar.gz" "${CHECKV_NOREADME_BYTES}" 1.5
RUN_IMG=""

#
# amrfinderplus_db_reformat.sh (FORMAT_AMRFINDERPLUS_DB, in the AMRFinderPlus
# image, amrfinder_index and amrfinder mocked; roadmap Phase 32b, CT1)
#
echo "--- amrfinderplus_db_reformat.sh ---"
RUN_IMG="${AMRFINDERPLUS_IMG}"
MOCK_TARGET="/opt/wave/.pixi/envs/default/bin"
MOCK_BIN="${AF_MOCK_OK}"
expect_pass "amrfinderplus: version folder downloaded and indexed" amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/ok/" 2026-10-29.1
check_file "amrfinderplus: version.txt" "amrfinderplus_db/version.txt"
check_file "amrfinderplus: AMRProt.fa" "amrfinderplus_db/AMRProt.fa"
check_file "amrfinderplus: index built" "amrfinderplus_db/AMRProt.fa.pin"
if [ ! -e "${LAST_WORKDIR}/amrfinderplus_db/changelogs" ] && [ ! -e "${LAST_WORKDIR}/amrfinderplus_db/2026-10-29.1.txt" ] \
        && [ ! -e "${LAST_WORKDIR}/listing.html" ] && [ ! -e "${LAST_WORKDIR}/files.txt" ]; then
    echo "✓ amrfinderplus: subfolders not fetched, listing removed"
    PASS=$((PASS + 1))
else
    echo "✗ amrfinderplus: a subfolder was fetched or the listing was left"
    FAIL=$((FAIL + 1))
fi
AF_BYTES=$(cd "${FIXTURES}/amrfinderplus/ok" && for f in version.txt AMRProt.fa; do printf '%s:%s ' "${f}" "$(stat -c %s "${f}")"; done)
expect_pass "amrfinderplus: files of the registry's byte counts" amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/ok/" 2026-10-29.1 "${AF_BYTES}"
expect_code "amrfinderplus: a file of another byte count fails with exit 65 (cut download)" 65 amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/ok/" 2026-10-29.1 "${AF_BYTES} AMRProt.fa:1"
expect_code "amrfinderplus: a listed file the folder no longer has fails with exit 65" 65 amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/ok/" 2026-10-29.1 "AMR.LIB.gone:10"
expect_pass "amrfinderplus: URL without the trailing slash" amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/ok" 2026-10-29.1
expect_err "amrfinderplus: another version in version.txt fails" "ERROR: AMRFinderPlus database version 2026-08-07.1, expected 2026-10-29.1" amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/old/" 2026-10-29.1
expect_err "amrfinderplus: a folder without AMRProt.fa fails" "lists no version.txt / AMRProt.fa: not an AMRFinderPlus database folder" amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/nodb/" 2026-10-29.1
expect_err "amrfinderplus: 404 URL fails" "ERROR 404: File not found." amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/no_such/" 2026-10-29.1
MOCK_BIN="${AF_MOCK_NOLOAD}"
expect_err "amrfinderplus: a database amrfinder cannot load fails" "ERROR: amrfinder does not load the database as 2026-10-29.1" amrfinderplus_db_reformat.sh "${BASE_URL}/amrfinderplus/ok/" 2026-10-29.1
MOCK_BIN=""
MOCK_TARGET=""
RUN_IMG=""

#
# gunc_db_reformat.sh (FORMAT_GUNC_DB, in the download image; roadmap
# Phase 25, RV25; review R8-03)
#
echo "--- gunc_db_reformat.sh ---"
expect_pass "gunc: valid reference with both md5s" gunc_db_reformat.sh "${BASE_URL}/gunc_db_test.dmnd.gz" "${GUNC_GZ_MD5}" gunc_db_test.dmnd "${GUNC_MD5}"
check_file "gunc: reference unpacked under its file name" "gunc_db_test.dmnd"
if [ ! -e "${LAST_WORKDIR}/gunc_db_test.dmnd.gz" ]; then
    echo "✓ gunc: download removed after gunzip"
    PASS=$((PASS + 1))
else
    echo "✗ gunc: gzipped download left beside the reference"
    FAIL=$((FAIL + 1))
fi
expect_err "gunc: wrong md5 of the download fails" "gunc_db_test.dmnd.gz: FAILED" gunc_db_reformat.sh "${BASE_URL}/gunc_db_test.dmnd.gz" 00000000000000000000000000000000 gunc_db_test.dmnd "${GUNC_MD5}"
expect_err "gunc: wrong md5 of the unpacked reference fails" "gunc_db_test.dmnd: FAILED" gunc_db_reformat.sh "${BASE_URL}/gunc_db_test.dmnd.gz" "${GUNC_GZ_MD5}" gunc_db_test.dmnd 00000000000000000000000000000000
expect_err "gunc: corrupt gzip with a matching md5 fails" "gzip: gunc_corrupt.dmnd.gz: not in gzip format" gunc_db_reformat.sh "${BASE_URL}/gunc_corrupt.dmnd.gz" "${GUNC_CORRUPT_MD5}" gunc_corrupt.dmnd "${GUNC_MD5}"
expect_err "gunc: 404 URL fails" "ERROR 404: File not found." gunc_db_reformat.sh "${BASE_URL}/no_such_gunc.dmnd.gz" "${GUNC_GZ_MD5}" gunc_db_test.dmnd "${GUNC_MD5}"

#
# bin/db_tool_version.sh (roadmap Phase 29, CL1): the tool versions each
# database process writes to its stored versions file, in the image it runs
# in. GNU tools give their version, BusyBox applets "busybox <version>" (the
# woltka image's wget, the biocontainers' tar), a missing tool "not found";
# the script never fails
#
echo "--- db_tool_version.sh in the format_db images ---"
dtv() {
    # dtv <image> <tool>: the version the script prints in the image
    docker run --rm -v "${REPO_DIR}/bin/db_tool_version.sh:/usr/local/bin/db_tool_version.sh:ro" \
        "$1" sh -c "db_tool_version.sh $2"
}
check_dtv() {
    # check_dtv <description> <image> <tool> <extended regex for the whole output>
    local got
    got=$(dtv "$2" "$3" 2>&1) || got="exit $?: ${got}"
    if printf '%s\n' "${got}" | grep -qxE "$4"; then
        echo "✓ $1 (${got})"
        PASS=$((PASS + 1))
    else
        echo "✗ $1: got '${got}'"
        FAIL=$((FAIL + 1))
    fi
}
check_dtv "wget image: GNU wget version" "${DOWNLOAD_IMG}" wget '[0-9]+\.[0-9]+(\.[0-9]+)?'
check_dtv "wget image: GNU tar version" "${DOWNLOAD_IMG}" tar '[0-9]+\.[0-9]+'
check_dtv "wget image: gzip version" "${DOWNLOAD_IMG}" gzip '[0-9]+\.[0-9]+'
check_dtv "woltka image: busybox wget" "${WOLTKA_IMG}" wget 'busybox [0-9]+(\.[0-9]+)+'
check_dtv "woltka image: xz version" "${WOLTKA_IMG}" xz '[0-9]+(\.[0-9]+)+'
check_dtv "bakta image: busybox tar" "${BAKTA_IMG}" tar 'busybox [0-9]+(\.[0-9]+)+'
check_dtv "bakta image: amrfinder version" "${BAKTA_IMG}" amrfinder '[0-9]+(\.[0-9]+)+'
check_dtv "checkv image: diamond version" "${CHECKV_IMG}" diamond '[0-9]+(\.[0-9]+)+'
check_dtv "superfocus image: unzip version" "${SF_IMG}" unzip '[0-9]+\.[0-9]+'
check_dtv "kmarvel image: makeblastdb version" "${KMARVEL_IMG}" makeblastdb '[0-9]+(\.[0-9]+)+\+?'
check_dtv "kmarvel image: bzip2 version" "${KMARVEL_IMG}" bzip2 '[0-9]+(\.[0-9]+)+'
check_dtv "a missing tool: 'not found', exit 0" "${DOWNLOAD_IMG}" makeblastdb 'not found'

#
# Report image smoke test (audit #21): all libraries importable, no runtime pip
#
echo "--- report container image ---"
if docker run --rm "${REPORT_IMG}" python3 -c "import pandas, numpy, matplotlib, seaborn, h5py, openpyxl, Bio" > /dev/null 2>&1; then
    echo "✓ report image: pandas/numpy/matplotlib/seaborn/h5py/openpyxl/biopython importable"
    PASS=$((PASS + 1))
else
    echo "✗ report image: python imports failed"
    FAIL=$((FAIL + 1))
fi

#
# motus_db_reformat.sh (FORMAT_MOTUS_DB, in the download image; roadmap Phase
# 34d): tarballs made here from the committed toy database
# (tests/data/motus/toy_db, version 4.1-toy), as Zenodo ships it: db_mOTU/
# without the db_mOTU.downloaded marker file
#
echo "--- motus_db_reformat.sh ---"
MO="${TMP_DIR}/motus_src"
mkdir -p "${MO}/ok" "${MO}/nobwt"
cp -r "${REPO_DIR}/tests/data/motus/toy_db/db_mOTU" "${MO}/ok/db_mOTU"
rm -f "${MO}/ok/db_mOTU/db_mOTU.downloaded"
tar -czf "${FIXTURES}/motus_ok.tar.gz" -C "${MO}/ok" db_mOTU
cp -r "${MO}/ok/db_mOTU" "${MO}/nobwt/db_mOTU"
rm "${MO}/nobwt/db_mOTU/mOTUsv4.1-toy.db.fna.gz.bwt"
tar -czf "${FIXTURES}/motus_nobwt.tar.gz" -C "${MO}/nobwt" db_mOTU
MOTUS_BYTES=$(stat -c %s "${FIXTURES}/motus_ok.tar.gz")
MOTUS_MD5=$(md5sum "${FIXTURES}/motus_ok.tar.gz" | cut -d' ' -f1)
MOTUS_NOBWT_BYTES=$(stat -c %s "${FIXTURES}/motus_nobwt.tar.gz")
MOTUS_NOBWT_MD5=$(md5sum "${FIXTURES}/motus_nobwt.tar.gz" | cut -d' ' -f1)
expect_pass "motus: valid database tarball" motus_db_reformat.sh "${BASE_URL}/motus_ok.tar.gz" "${MOTUS_BYTES}" "${MOTUS_MD5}" 4.1-toy
check_file "motus: db_mOTU under motus_db/ (what motus profile -db takes)" "motus_db/db_mOTU/mOTUsv4.1-toy.db"
check_file "motus: the marker file motus profile asks for is written" "motus_db/db_mOTU/db_mOTU.downloaded"
if [ -z "$(ls "${LAST_WORKDIR}" | grep -v '^motus_db$')" ]; then
    echo "✓ motus: tarball and extract folder removed"
    PASS=$((PASS + 1))
else
    echo "✗ motus: leftover files next to motus_db/"
    FAIL=$((FAIL + 1))
fi
expect_code "motus: wrong byte count fails with 65 (not retried)" 65 motus_db_reformat.sh "${BASE_URL}/motus_ok.tar.gz" 12345 "${MOTUS_MD5}" 4.1-toy
expect_err "motus: md5 mismatch fails" "db_mOTU.tar.gz: FAILED" motus_db_reformat.sh "${BASE_URL}/motus_ok.tar.gz" "${MOTUS_BYTES}" 00000000000000000000000000000000 4.1-toy
expect_err "motus: another database version fails" "ERROR: mOTUs database version 4.1-toy, expected 4.1" motus_db_reformat.sh "${BASE_URL}/motus_ok.tar.gz" "${MOTUS_BYTES}" "${MOTUS_MD5}" 4.1
expect_err "motus: a database without its bwa index fails" "ERROR: mOTUs database file mOTUsv4.1-toy.db.fna.gz.bwt missing or empty" motus_db_reformat.sh "${BASE_URL}/motus_nobwt.tar.gz" "${MOTUS_NOBWT_BYTES}" "${MOTUS_NOBWT_MD5}" 4.1-toy
expect_err "motus: 404 URL fails" "ERROR 404: File not found." motus_db_reformat.sh "${BASE_URL}/no_such_motus.tar.gz" 100 x 4.1

echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
