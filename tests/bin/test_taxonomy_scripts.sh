#!/bin/bash
#
# Regression tests for audit items #4 and #12:
#   - bin/taxonomy_report.py must parse the raw headerless 6-column kraken2
#     reports the nf-core KRAKEN2 module actually produces (#4),
#   - bin/taxonomy_phyloseq.py must parse the kraken-style bracken reports
#     (BRACKEN.out.txt) fed to it, merging samples on the union of taxa with
#     zeros (not NaN) and a taxonomy table covering every sample (#4), and
#   - the sourmash branch must strip module filename decorations from sample
#     ids, skip a no-match sample (the SOURMASH module's header-only fallback
#     CSV), and fail loudly when no sample has any match (#12).
#   - mOTUs (Phase 34d): classified fraction and marker inserts from the .relab
#     and .mgc tables, OTU table among the assigned mOTUs, keyed by mOTU id
#   - the sylph branch must merge only the four standard report columns into
#     Reads_report.csv, build the relative-abundance OTU table from the t__
#     genome rows of the .sylphmpa profiles, the estimated read pairs table
#     from sequence_abundance x the report's Read pairs, skip a no-hit sample
#     (SYLPH_TAXPROF's header-only fallback) and fail loudly otherwise.
#   - the abundance plots add an Other bar only when some taxa are left out,
#     and give a sample with nothing classified at a rank 0s, not NaN.
#
# The scripts run inside the same pinned image the report processes use,
# against the committed fixtures in tests/data/taxonomy/.
#
# Requirements: docker (present on GitHub ubuntu-latest runners).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
FIXTURES="${REPO_DIR}/tests/data/taxonomy"

# Use the exact image pinned in the module so the test cannot drift from it
REPORT_IMG=$(grep -o "'[^']*community.wave.seqera.io/library/python_pandas[^']*'" "${REPO_DIR}/modules/local/taxonomy_report/main.nf" \
    | tr -d "'" | grep -v '^oras://' | head -1)
# REPORT_TEST_IMG=<image>: run the scripts in that image instead of the pinned one (to try an image before pinning it)
REPORT_IMG=${REPORT_TEST_IMG:-${REPORT_IMG}}

if [ -z "${REPORT_IMG}" ]; then
    echo "ERROR: could not extract pinned container image from modules/local/taxonomy_report/main.nf"
    exit 1
fi

echo "=== Taxonomy script test suite ==="
echo "Report image: ${REPORT_IMG}"
echo ""

TMP_DIR=$(mktemp -d)
cleanup() {
    rm -rf "${TMP_DIR}"
}
trap cleanup EXIT

WORK="${TMP_DIR}/work"
mkdir -p "${WORK}"

#
# Helpers
#
PASS=0
FAIL=0
LAST_WORKDIR=""

run_script() {
    # run_script <workdir> <script-name> [args...] — inside the report image
    local workdir="$1" script="$2"
    shift 2
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
        -v "${REPO_DIR}/bin:/pipeline_bin:ro" \
        -v "${workdir}:/taxwork" -w /taxwork \
        "${REPORT_IMG}" python3 "/pipeline_bin/${script}" "$@"
}

expect_pass() {
    # honors NEXT_WORKDIR when the caller pre-seeded a directory with fixtures
    local desc="$1"; shift
    local workdir="${NEXT_WORKDIR:-${WORK}/$(echo "${desc}" | tr ' /:' '___')}"
    NEXT_WORKDIR=""
    mkdir -p "${workdir}"
    LAST_WORKDIR="${workdir}"
    if run_script "${workdir}" "$@" > "${workdir}.log" 2>&1; then
        echo "✓ ${desc}"
        PASS=$((PASS + 1))
    else
        echo "✗ ${desc} — expected success, got failure:"
        tail -5 "${workdir}.log" | sed 's/^/    /'
        FAIL=$((FAIL + 1))
    fi
}

expect_err() {
    # expect_err <desc> <message> <args...>: the command must fail and its log
    # must hold <message> (a fixed string). A Python traceback passes only when
    # <message> names the exception the script raises on purpose
    # ("ValueError: ..."), so a guard that stops working cannot pass through
    # an unrelated crash (roadmap Phase 25, RV26; review R8-04)
    local desc="$1" msg="$2"; shift 2
    local workdir="${NEXT_WORKDIR:-${WORK}/$(echo "${desc}" | tr ' /:' '___')}"
    NEXT_WORKDIR=""
    mkdir -p "${workdir}"
    LAST_WORKDIR="${workdir}"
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

check_grep() {
    # check_grep <desc> <path-relative-to-last-workdir> <pattern>
    if grep -q "$3" "${LAST_WORKDIR}/$2" 2>/dev/null; then
        echo "✓ $1"
        PASS=$((PASS + 1))
    else
        echo "✗ $1 — pattern '$3' not found in $2"
        FAIL=$((FAIL + 1))
    fi
}

check_no_grep() {
    # check_no_grep <desc> <path-relative-to-last-workdir> <pattern>; the file must exist
    if [ -e "${LAST_WORKDIR}/$2" ] && ! grep -q "$3" "${LAST_WORKDIR}/$2"; then
        echo "✓ $1"
        PASS=$((PASS + 1))
    else
        echo "✗ $1 — pattern '$3' found in $2 (or file missing)"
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
# taxonomy_report.py — kraken2 branch (audit #4)
#
echo "--- taxonomy_report.py (kraken2) ---"
KR_WORK="${WORK}/taxonomy_report_kraken2"
mkdir -p "${KR_WORK}"
cp "${FIXTURES}/sample1.kraken2.report.txt" "${FIXTURES}/sample2.kraken2.report.txt" "${KR_WORK}/"
cp "${FIXTURES}/Reads_report_fixture.csv" "${KR_WORK}/input_reads_report.csv"
LAST_WORKDIR="${KR_WORK}"
if run_script "${KR_WORK}" taxonomy_report.py --profiler kraken2 \
    --reports sample1.kraken2.report.txt sample2.kraken2.report.txt \
    --reads-report input_reads_report.csv --db-name standard-8 --output-dir . \
    > "${KR_WORK}.log" 2>&1; then
    echo "✓ kraken2 report: raw nf-core reports parsed"
    PASS=$((PASS + 1))
else
    echo "✗ kraken2 report: raw nf-core reports parsed — failed:"
    tail -5 "${KR_WORK}.log" | sed 's/^/    /'
    FAIL=$((FAIL + 1))
fi
check_grep "kraken2 report: merged header keeps QC columns" "Reads_report.csv" \
    "Id,Raw reads,Fastp,Clean reads (contaminants removed),Kraken DB,Unclassified,Classified"
check_grep "kraken2 report: sample1 classified fractions" "Reads_report.csv" "^sample1,.*,standard-8,12.5,87.5$"
check_grep "kraken2 report: sample2 (no U row) fully classified" "Reads_report.csv" "^sample2,.*,standard-8,0.0,100.0$"
check_file "kraken2 report: classification plot created" "Kraken_plot.png"

# Regression (symlink-corruption fix): the staged input reads report must
# not be modified by the run
if cmp -s "${KR_WORK}/input_reads_report.csv" "${FIXTURES}/Reads_report_fixture.csv"; then
    echo "✓ kraken2 report: input reads report untouched"
    PASS=$((PASS + 1))
else
    echo "✗ kraken2 report: input reads report was modified by the script"
    FAIL=$((FAIL + 1))
fi

# Garbled report (not 6 tab-separated columns) must fail loudly
GARBLED="${WORK}/garbled"
mkdir -p "${GARBLED}"
printf 'just\tthree\tcolumns\n' > "${GARBLED}/bad.kraken2.report.txt"
cp "${FIXTURES}/Reads_report_fixture.csv" "${GARBLED}/input_reads_report.csv"
NEXT_WORKDIR="${GARBLED}"
expect_err "kraken2 report: garbled report fails" "does not look like a kraken2 report (expected 6 tab-separated columns" taxonomy_report.py --profiler kraken2 \
    --reports bad.kraken2.report.txt \
    --reads-report input_reads_report.csv --db-name standard-8 --output-dir .

#
# taxonomy_report.py — sourmash branch non-regression (format unchanged)
#
echo "--- taxonomy_report.py (sourmash) ---"
SM_WORK="${WORK}/taxonomy_report_sourmash"
mkdir -p "${SM_WORK}"
cp "${FIXTURES}/sample1_species_gtdb_report.tsv" "${SM_WORK}/"
cp "${FIXTURES}/Reads_report_fixture.csv" "${SM_WORK}/input_reads_report.csv"
NEXT_WORKDIR="${SM_WORK}"
expect_pass "sourmash report: headered TSV still parsed" taxonomy_report.py --profiler sourmash \
    --reports sample1_species_gtdb_report.tsv \
    --reads-report input_reads_report.csv --db-name gtdb --output-dir .
check_grep "sourmash report: classified fraction merged" "Reads_report.csv" "^sample1,.*,gtdb,0.25,0.75$"
check_file "sourmash report: classification plot created" "sourmash_tax_classified_reads.png"

#
# taxonomy_report.py — sample ids and database labels read as text (roadmap
# Phase 20, RV2, R6-01): READS_REPORT writes 001 as text, and reading it back
# with type inference gave 1 (blank profiler columns for that sample) or, with
# every id numeric, an int64-vs-str merge error
#
echo "--- taxonomy_report.py (numeric ids) ---"
tr_numeric() {
    # tr_numeric <dir> <db label> <id>...: a reads report and one sourmash report per id
    local dir="$1" db="$2"; shift 2
    mkdir -p "${dir}"
    printf 'Id,Raw reads,Fastp\n' > "${dir}/input_reads_report.csv"
    local id
    for id in "$@"; do
        printf '%s,1000,900\n' "${id}" >> "${dir}/input_reads_report.csv"
        printf 'Id\tSourmash DB\tUnclassified\tClassified\n%s\t%s\t0.25\t0.75\n' "${id}" "${db}" \
            > "${dir}/${id}_species_gtdb_report.tsv"
    done
}
TRN_MIX="${WORK}/taxonomy_report_numeric_mixed"
tr_numeric "${TRN_MIX}" gtdb 001 S2
NEXT_WORKDIR="${TRN_MIX}"
expect_pass "taxonomy report: ids 001 and S2" taxonomy_report.py --profiler sourmash \
    --reports 001_species_gtdb_report.tsv S2_species_gtdb_report.tsv \
    --reads-report input_reads_report.csv --db-name gtdb --output-dir .
check_grep "taxonomy report: 001 keeps its id and classified fraction" "Reads_report.csv" "^001,1000,900,gtdb,0.25,0.75$"
TRN_ALL="${WORK}/taxonomy_report_numeric_all"
tr_numeric "${TRN_ALL}" 2024 001 12
NEXT_WORKDIR="${TRN_ALL}"
expect_pass "taxonomy report: all-numeric ids and a digit-only DB label" taxonomy_report.py --profiler sourmash \
    --reports 001_species_gtdb_report.tsv 12_species_gtdb_report.tsv \
    --reads-report input_reads_report.csv --db-name 2024 --output-dir .
check_grep "taxonomy report: all-numeric 001 row" "Reads_report.csv" "^001,1000,900,2024,0.25,0.75$"
check_grep "taxonomy report: all-numeric 12 row" "Reads_report.csv" "^12,1000,900,2024,0.25,0.75$"

#
# taxonomy_phyloseq.py — kraken2 branch (audit #4; merge bugs were #12)
#
echo "--- taxonomy_phyloseq.py (kraken2) ---"
PH_WORK="${WORK}/taxonomy_phyloseq_kraken2"
mkdir -p "${PH_WORK}"
cp "${FIXTURES}/sample1.kraken2.report_bracken.txt" "${FIXTURES}/sample2.kraken2.report_bracken.txt" "${PH_WORK}/"
NEXT_WORKDIR="${PH_WORK}"
expect_pass "kraken2 phyloseq: bracken kraken-style reports parsed" taxonomy_phyloseq.py --profiler kraken2 \
    --input-files sample1.kraken2.report_bracken.txt sample2.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --format both \
    --plot-levels Phylum,Family,Genus,Species --top-n 10
check_grep "kraken2 phyloseq: both sample columns in OTU table" "kraken2_standard-8_otu_table.tsv" \
    "sample1	sample2"
check_grep "kraken2 phyloseq: shared species counted in both samples" "kraken2_standard-8_otu_table.tsv" \
    "^562	610.0	380.0$"
check_grep "kraken2 phyloseq: sample1-only species is 0.0 (not NaN) in sample2" "kraken2_standard-8_otu_table.tsv" \
    "^1423	265.0	0.0$"
check_grep "kraken2 phyloseq: sample2-only species is 0.0 (not NaN) in sample1" "kraken2_standard-8_otu_table.tsv" \
    "^1280	0.0	420.0$"
check_grep "kraken2 phyloseq: tax table has full lineage for sample1 taxon" "kraken2_standard-8_tax_table.tsv" \
    "^1423	Bacteria	Bacillota	Bacilli	Bacillales	Bacillaceae	Bacillus	Bacillus subtilis$"
check_grep "kraken2 phyloseq: tax table covers sample2-only taxon (union)" "kraken2_standard-8_tax_table.tsv" \
    "^1280	Bacteria	Bacillota	Bacilli	Bacillales	Staphylococcaceae	Staphylococcus	Staphylococcus aureus$"
check_file "kraken2 phyloseq: sample metadata written" "kraken2_standard-8_sample_metadata.tsv"
check_file "kraken2 phyloseq: HDF5 written" "kraken2_standard-8_phyloseq_data.h5"
check_file "kraken2 phyloseq: species plot in output root" "kraken2_standard-8_species_bar.png"
check_file "kraken2 phyloseq: phylum plot in output root" "kraken2_standard-8_phylum_bar.png"
check_no_grep "kraken2 phyloseq: no Other bar when every phylum is shown" "kraken2_standard-8_phylum_bar.csv" \
    "^Other,"

# Fewer slots than species: the rest is pooled into Other
PH_TOP1="${WORK}/taxonomy_phyloseq_kraken2_top1"
mkdir -p "${PH_TOP1}"
cp "${FIXTURES}/sample1.kraken2.report_bracken.txt" "${FIXTURES}/sample2.kraken2.report_bracken.txt" "${PH_TOP1}/"
NEXT_WORKDIR="${PH_TOP1}"
expect_pass "kraken2 phyloseq: top-n 1 plot" taxonomy_phyloseq.py --profiler kraken2 \
    --input-files sample1.kraken2.report_bracken.txt sample2.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --format tables \
    --plot-levels Species --top-n 1
check_grep "kraken2 phyloseq: species left out of the plot pooled into Other" "kraken2_standard-8_species_bar.csv" \
    "^Other,sample1,[1-9]"

# Roadmap Phase 41a, RX11: the kraken2 sample columns, and the taxa's rows of
# both profilers' taxonomy table, followed the order the files were given in,
# which is their work directories' in the pipeline and so differed between two
# fresh runs. They follow the file names now
same_tables() {
    # same_tables <desc> <dir1> <dir2> <file...>: byte-identical in both
    local desc="$1" d1="$2" d2="$3" f
    shift 3
    for f in "$@"; do
        if ! cmp -s "${d1}/${f}" "${d2}/${f}"; then
            echo "✗ ${desc} — ${f} differs or is missing"; FAIL=$((FAIL + 1)); return
        fi
    done
    echo "✓ ${desc}"; PASS=$((PASS + 1))
}
for order in fwd rev; do
    PH_ORD="${WORK}/taxonomy_phyloseq_order_${order}"
    mkdir -p "${PH_ORD}"
    cp "${FIXTURES}/sample1.kraken2.report_bracken.txt" "${FIXTURES}/sample2.kraken2.report_bracken.txt" "${PH_ORD}/"
    # one genome each: the taxonomy table's rows followed the file order
    sed 2d "${FIXTURES}/sampleA_smgather_gtdb.with-lineages.csv" > "${PH_ORD}/s1_smgather_gtdb.with-lineages.csv"
    sed 3d "${FIXTURES}/sampleA_smgather_gtdb.with-lineages.csv" > "${PH_ORD}/s2_smgather_gtdb.with-lineages.csv"
    if [ "${order}" = fwd ]; then first=1 second=2; else first=2 second=1; fi
    NEXT_WORKDIR="${PH_ORD}"
    expect_pass "kraken2 phyloseq: files given in ${order} order" taxonomy_phyloseq.py --profiler kraken2 \
        --input-files "sample${first}.kraken2.report_bracken.txt" "sample${second}.kraken2.report_bracken.txt" \
        --db-name standard-8 --output-dir . --format tables
    NEXT_WORKDIR="${PH_ORD}"
    expect_pass "sourmash phyloseq: files given in ${order} order" taxonomy_phyloseq.py --profiler sourmash \
        --input-files "s${first}_smgather_gtdb.with-lineages.csv" "s${second}_smgather_gtdb.with-lineages.csv" \
        --db-name gtdb --output-dir . --format tables
done
same_tables "kraken2 phyloseq: the same tables whatever the file order" "${WORK}/taxonomy_phyloseq_order_fwd" \
    "${WORK}/taxonomy_phyloseq_order_rev" kraken2_standard-8_otu_table.tsv kraken2_standard-8_tax_table.tsv
same_tables "sourmash phyloseq: the same tables whatever the file order" "${WORK}/taxonomy_phyloseq_order_fwd" \
    "${WORK}/taxonomy_phyloseq_order_rev" sourmash_gtdb_otu_table.tsv sourmash_gtdb_tax_table.tsv

# Roadmap Phase 41a, RX4: the parser kept only species rows, so a report of
# Bracken at --bracken_tax_level G (no row below genus) stopped the task
PH_GENUS="${WORK}/taxonomy_phyloseq_kraken2_genus"
mkdir -p "${PH_GENUS}"
for s in 1 2; do
    awk -F '\t' -v OFS='\t' '$4 == "S" { next } $4 == "G" { $3 = $2 } { print }' \
        "${FIXTURES}/sample${s}.kraken2.report_bracken.txt" > "${PH_GENUS}/sample${s}.kraken2.report_bracken.txt"
done
NEXT_WORKDIR="${PH_GENUS}"
expect_pass "kraken2 phyloseq: bracken reports at genus level" taxonomy_phyloseq.py --profiler kraken2 \
    --input-files sample1.kraken2.report_bracken.txt sample2.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --format tables --bracken-level G
check_grep "kraken2 phyloseq: genus counts" "kraken2_standard-8_otu_table.tsv" "^561"$'\t'"610.0"$'\t'"380.0$"
check_grep "kraken2 phyloseq: genus lineage, no species" "kraken2_standard-8_tax_table.tsv" \
    "Enterobacteriaceae"$'\t'"Escherichia"$'\t'"$"
check_file "kraken2 phyloseq: genus plot" "kraken2_standard-8_genus_bar.png"
# a level above genus: the ranks below it are empty
PH_FAMILY="${WORK}/taxonomy_phyloseq_kraken2_family"
mkdir -p "${PH_FAMILY}"
for s in 1 2; do
    awk -F '\t' -v OFS='\t' '$4 == "S" || $4 == "G" { next } $4 == "F" { $3 = $2 } { print }' \
        "${FIXTURES}/sample${s}.kraken2.report_bracken.txt" > "${PH_FAMILY}/sample${s}.kraken2.report_bracken.txt"
done
NEXT_WORKDIR="${PH_FAMILY}"
expect_pass "kraken2 phyloseq: bracken reports at family level" taxonomy_phyloseq.py --profiler kraken2 \
    --input-files sample1.kraken2.report_bracken.txt sample2.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --bracken-level F
check_grep "kraken2 phyloseq: family counts" "kraken2_standard-8_otu_table.tsv" "^543"$'\t'"610.0"$'\t'
check_grep "kraken2 phyloseq: family lineage, no genus" "kraken2_standard-8_tax_table.tsv" \
    "^543"$'\t'".*"$'\t'"Enterobacteriaceae"$'\t'$'\t'"$"
NEXT_WORKDIR="${PH_GENUS}"
expect_err "kraken2 phyloseq: a genus-level report read as species names the option" \
    "ValueError: No species-level rows (rank code S) found in any kraken/bracken report; phyloseq tables cannot be built. Check the kraken2 database and bracken settings (--bracken_tax_level)." \
    taxonomy_phyloseq.py --profiler kraken2 \
    --input-files sample1.kraken2.report_bracken.txt sample2.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --format tables

# Roadmap Phase 20, RV6 (R6-03): an NCBI lineage holds a domain (D) and, below
# it, a kingdom (K); K overwrote D, so Kingdom said Bacillati where the sylph
# and sourmash paths say Bacteria. The first (the domain) is kept now
PH_KROW="${WORK}/taxonomy_phyloseq_kraken2_krank"
mkdir -p "${PH_KROW}"
printf '%s\n' \
    $'100.00\t100\t0\tR\t1\troot' \
    $'100.00\t100\t0\tD\t2\t  Bacteria' \
    $'100.00\t100\t0\tK\t1783272\t    Bacillati' \
    $'100.00\t100\t0\tP\t1239\t      Bacillota' \
    $'100.00\t100\t0\tG\t1386\t        Bacillus' \
    $'100.00\t100\t100\tS\t1423\t          Bacillus subtilis' \
    > "${PH_KROW}/sampleK.kraken2.report_bracken.txt"
NEXT_WORKDIR="${PH_KROW}"
expect_pass "kraken2 phyloseq: report with D and K rows parsed" taxonomy_phyloseq.py --profiler kraken2 \
    --input-files sampleK.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --format tables \
    --plot-levels Species --top-n 10
check_grep "kraken2 phyloseq: Kingdom holds the domain (D), not the K row" "kraken2_standard-8_tax_table.tsv" \
    "^1423	Bacteria	Bacillota				Bacillus	Bacillus subtilis$"

# Garbled input must fail loudly
GARBLED_PH="${WORK}/garbled_phyloseq"
mkdir -p "${GARBLED_PH}"
printf 'not\ta\tkraken\treport\n' > "${GARBLED_PH}/bad.kraken2.report_bracken.txt"
NEXT_WORKDIR="${GARBLED_PH}"
expect_err "kraken2 phyloseq: garbled report fails" "ValueError: bad.kraken2.report_bracken.txt:1: expected 6 tab-separated kraken-report columns, got 4" taxonomy_phyloseq.py --profiler kraken2 \
    --input-files bad.kraken2.report_bracken.txt \
    --db-name standard-8 --output-dir . --format tables \
    --plot-levels Species --top-n 10

#
# taxonomy_phyloseq.py — sourmash branch (audit #12)
#
echo "--- taxonomy_phyloseq.py (sourmash) ---"

# The no-match fallback CSV is generated from the module itself so this test
# cannot drift from what the pipeline really produces
FALLBACK_HEADER=$(grep -o '"intersect_bp,[^"]*"' "${REPO_DIR}/modules/local/sourmash/main.nf" | tr -d '"' | head -1)
if [ -z "${FALLBACK_HEADER}" ]; then
    echo "✗ sourmash phyloseq: could not extract fallback CSV header from modules/local/sourmash/main.nf"
    FAIL=$((FAIL + 1))
else
    echo "✓ sourmash phyloseq: fallback CSV header extracted from module"
    PASS=$((PASS + 1))
fi

# The committed header-only fixture (used by the nf-test suite) must match
# the module's fallback header
if [ "$(head -1 "${FIXTURES}/sampleB_smgather_gtdb.with-lineages.csv")" = "${FALLBACK_HEADER}" ]; then
    echo "✓ sourmash phyloseq: committed no-match fixture matches module fallback"
    PASS=$((PASS + 1))
else
    echo "✗ sourmash phyloseq: sampleB fixture header drifted from module fallback"
    FAIL=$((FAIL + 1))
fi

SMPH_WORK="${WORK}/taxonomy_phyloseq_sourmash"
mkdir -p "${SMPH_WORK}"
cp "${FIXTURES}/sampleA_smgather_gtdb.with-lineages.csv" "${SMPH_WORK}/"
echo "${FALLBACK_HEADER}" > "${SMPH_WORK}/sampleB_smgather_gtdb.with-lineages.csv"
NEXT_WORKDIR="${SMPH_WORK}"
expect_pass "sourmash phyloseq: match + no-match samples parsed" taxonomy_phyloseq.py --profiler sourmash \
    --input-files sampleA_smgather_gtdb.with-lineages.csv sampleB_smgather_gtdb.with-lineages.csv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Phylum,Species --top-n 10
check_grep "sourmash phyloseq: sample id has no .with-lineages suffix" "sourmash_gtdb_otu_table.tsv" \
    "^name	sampleA$"
check_grep "sourmash phyloseq: abundance computed from scaled column" "sourmash_gtdb_otu_table.tsv" \
    "^GCA_000000001.1	200\(\.0\)\{0,1\}$"
check_grep "sourmash phyloseq: lineage split into ranks" "sourmash_gtdb_tax_table.tsv" \
    "^GCA_000000002.1	Bacteria	Bacillota	Bacilli	Bacillales	Bacillaceae	Bacillus	Bacillus subtilis$"
check_grep "sourmash phyloseq: no-match sample warned and skipped" "../taxonomy_phyloseq_sourmash.log" \
    "no sourmash matches for sample sampleB"

# A sample with no genus-level lineage: empty bar (0, not NaN) and a warning
SMPH_NOGENUS="${WORK}/taxonomy_phyloseq_sourmash_nogenus"
mkdir -p "${SMPH_NOGENUS}"
cp "${FIXTURES}/sampleA_smgather_gtdb.with-lineages.csv" "${SMPH_NOGENUS}/"
sed -e 's/sampleA/sampleC/g' -e 's/GCA_000000002/GCA_000000003/' -e 's/;c__Bacilli;.*$/;c__;o__;f__;g__;s__/' \
    "${FIXTURES}/sampleA_smgather_gtdb.with-lineages.csv" | sed -n '1p;3p' \
    > "${SMPH_NOGENUS}/sampleC_smgather_gtdb.with-lineages.csv"
NEXT_WORKDIR="${SMPH_NOGENUS}"
expect_pass "sourmash phyloseq: sample without genus ranks plotted" taxonomy_phyloseq.py --profiler sourmash \
    --input-files sampleA_smgather_gtdb.with-lineages.csv sampleC_smgather_gtdb.with-lineages.csv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Phylum,Genus --top-n 10
check_grep "sourmash phyloseq: unclassified sample's genus bar is 0" "sourmash_gtdb_genus_bar.csv" \
    "^Bacillus,sampleC,0.0$"
check_no_grep "sourmash phyloseq: no NaN in the genus plot data" "sourmash_gtdb_genus_bar.csv" \
    ",$"
check_grep "sourmash phyloseq: sample without genus ranks warned" "../taxonomy_phyloseq_sourmash_nogenus.log" \
    "no classified taxa at Genus level in sampleC"

# Roadmap Phase 20, RV2 (R6-10): a genome with an empty lineage (a custom
# lineages file that misses it) raised "'float' object has no attribute
# 'split'"; now the error names the file and the genome
SMPH_NOLIN="${WORK}/taxonomy_phyloseq_sourmash_nolineage"
mkdir -p "${SMPH_NOLIN}"
sed -e '3s/,d__Bacteria;[^,]*$/,/' "${FIXTURES}/sampleA_smgather_gtdb.with-lineages.csv" \
    > "${SMPH_NOLIN}/sampleA_smgather_gtdb.with-lineages.csv"
NEXT_WORKDIR="${SMPH_NOLIN}"
expect_err "sourmash phyloseq: genome without a lineage fails" "ValueError: sampleA_smgather_gtdb.with-lineages.csv: no lineage for 1 genome(s): GCA_000000002.1" taxonomy_phyloseq.py --profiler sourmash \
    --input-files sampleA_smgather_gtdb.with-lineages.csv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10
check_grep "sourmash phyloseq: missing-lineage failure names the genome" "../taxonomy_phyloseq_sourmash_nolineage.log" \
    "no lineage for 1 genome(s): GCA_000000002.1 Bacillus subtilis"

# All samples empty (the audit-requested no-matches unit test): loud failure
SMPH_EMPTY="${WORK}/taxonomy_phyloseq_sourmash_empty"
mkdir -p "${SMPH_EMPTY}"
echo "${FALLBACK_HEADER}" > "${SMPH_EMPTY}/sampleB_smgather_gtdb.with-lineages.csv"
NEXT_WORKDIR="${SMPH_EMPTY}"
expect_err "sourmash phyloseq: all-samples-no-match fails" "ValueError: No sourmash matches in any sample" taxonomy_phyloseq.py --profiler sourmash \
    --input-files sampleB_smgather_gtdb.with-lineages.csv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10
check_grep "sourmash phyloseq: no-match failure message is actionable" "../taxonomy_phyloseq_sourmash_empty.log" \
    "No sourmash matches in any sample"

# A gather CSV missing expected columns (e.g. the old fallback header with
# match_name and no scaled) must fail loudly, not be silently skipped
SMPH_BADHDR="${WORK}/taxonomy_phyloseq_sourmash_badhdr"
mkdir -p "${SMPH_BADHDR}"
printf 'query_filename,match_name,average_abund,lineage\nx.fq,GCA_1 Test,1.0,d__Bacteria\n' \
    > "${SMPH_BADHDR}/sampleC_smgather_gtdb.with-lineages.csv"
NEXT_WORKDIR="${SMPH_BADHDR}"
expect_err "sourmash phyloseq: malformed gather CSV fails" "ValueError: sampleC_smgather_gtdb.with-lineages.csv is missing expected gather columns" taxonomy_phyloseq.py --profiler sourmash \
    --input-files sampleC_smgather_gtdb.with-lineages.csv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10

#
# taxonomy_report.py — sylph branch
#
echo "--- taxonomy_report.py (sylph) ---"
SY_WORK="${WORK}/taxonomy_report_sylph"
mkdir -p "${SY_WORK}"
cp "${FIXTURES}/sample1_sylph_gtdb_report.tsv" "${SY_WORK}/"
cp "${FIXTURES}/Reads_report_fixture.csv" "${SY_WORK}/input_reads_report.csv"
NEXT_WORKDIR="${SY_WORK}"
expect_pass "sylph report: SYLPH_PROFILE report parsed" taxonomy_report.py --profiler sylph \
    --reports sample1_sylph_gtdb_report.tsv \
    --reads-report input_reads_report.csv --db-name gtdb --output-dir .
check_grep "sylph report: Sylph DB column in header" "Reads_report.csv" ",Sylph DB,Unclassified,Classified$"
check_grep "sylph report: classified fraction merged, Read pairs dropped" "Reads_report.csv" "^sample1,.*,gtdb,0.2404,0.7596$"
check_file "sylph report: classification plot created" "sylph_tax_classified_reads.png"

# A per-sample report missing a standard column must fail, not leave the
# sample's classification blank in Reads_report.csv
SY_BADREP="${WORK}/taxonomy_report_sylph_badcols"
mkdir -p "${SY_BADREP}"
printf 'Id\tSylph DB\tClassified\nsample1\tgtdb\t0.75\n' > "${SY_BADREP}/sample1_sylph_gtdb_report.tsv"
cp "${FIXTURES}/Reads_report_fixture.csv" "${SY_BADREP}/input_reads_report.csv"
NEXT_WORKDIR="${SY_BADREP}"
expect_err "sylph report: report missing a column fails" "Error: sample1_sylph_gtdb_report.tsv is missing report columns ['Unclassified']" taxonomy_report.py --profiler sylph \
    --reports sample1_sylph_gtdb_report.tsv \
    --reads-report input_reads_report.csv --db-name gtdb --output-dir .
check_grep "sylph report: missing-column failure names the column" "../taxonomy_report_sylph_badcols.log" \
    "missing report columns \['Unclassified'\]"

# A per-sample report pandas cannot parse (a non-numeric Classified value) was
# skipped with a warning and exit 0, leaving the sample's classification blank
# (roadmap Phase 21, RV12; review R6-11): it fails now, naming the file
SY_BADVAL="${WORK}/taxonomy_report_sylph_badvalue"
mkdir -p "${SY_BADVAL}"
cp "${FIXTURES}/sample1_sylph_gtdb_report.tsv" "${SY_BADVAL}/"
printf 'Id\tSylph DB\tUnclassified\tClassified\nsample2\tgtdb\t0.25\thigh\n' > "${SY_BADVAL}/sample2_sylph_gtdb_report.tsv"
cp "${FIXTURES}/Reads_report_fixture.csv" "${SY_BADVAL}/input_reads_report.csv"
NEXT_WORKDIR="${SY_BADVAL}"
expect_err "sylph report: an unparsable report next to a good one fails" "Error: sample2_sylph_gtdb_report.tsv cannot be parsed as a Sylph report" taxonomy_report.py --profiler sylph \
    --reports sample1_sylph_gtdb_report.tsv sample2_sylph_gtdb_report.tsv \
    --reads-report input_reads_report.csv --db-name gtdb --output-dir .
check_grep "sylph report: unparsable-report failure names the file" "../taxonomy_report_sylph_badvalue.log" \
    "sample2_sylph_gtdb_report.tsv cannot be parsed as a"

#
# taxonomy_phyloseq.py — sylph branch
#
echo "--- taxonomy_phyloseq.py (sylph) ---"

# The no-hit fallback header comes from the module, so the committed
# header-only fixture cannot drift from what SYLPH_TAXPROF writes
SY_HEADER=$(grep -o "def header = '[^']*'" "${REPO_DIR}/modules/local/sylph_taxprof/main.nf" \
    | sed "s/^def header = '//; s/'\$//; s/\\\\\\\\t/\t/g")
if [ "$(sed -n 2p "${FIXTURES}/sampleB_sylph_gtdb.sylphmpa")" = "${SY_HEADER}" ] \
    && [ "$(sed -n 2p "${FIXTURES}/sampleA_sylph_gtdb.sylphmpa")" = "${SY_HEADER}" ]; then
    echo "✓ sylph phyloseq: fixture headers match the SYLPH_TAXPROF fallback header"
    PASS=$((PASS + 1))
else
    echo "✗ sylph phyloseq: .sylphmpa fixture header drifted from modules/local/sylph_taxprof/main.nf"
    FAIL=$((FAIL + 1))
fi

SYPH_WORK="${WORK}/taxonomy_phyloseq_sylph"
mkdir -p "${SYPH_WORK}"
cp "${FIXTURES}"/sample[AB]_sylph_gtdb.sylphmpa "${FIXTURES}"/sample[AB]_sylph_gtdb_report.tsv "${SYPH_WORK}/"
NEXT_WORKDIR="${SYPH_WORK}"
expect_pass "sylph phyloseq: hit + no-hit samples parsed" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleA_sylph_gtdb.sylphmpa sampleA_sylph_gtdb_report.tsv \
        sampleB_sylph_gtdb.sylphmpa sampleB_sylph_gtdb_report.tsv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Phylum,Species --top-n 10
check_grep "sylph phyloseq: OTU table keyed by t__ accession, sample id from file name" "sylph_gtdb_otu_table.tsv" \
    "^taxon_id	sampleA$"
check_grep "sylph phyloseq: OTU table holds relative_abundance" "sylph_gtdb_otu_table.tsv" \
    "^GCF_000009045.1	22.3376$"
check_grep "sylph phyloseq: only genome rows (3 genomes + header)" "sylph_gtdb_otu_table.tsv" \
    "^GCA_047199095.1	37.8619$"
if [ "$(wc -l < "${SYPH_WORK}/sylph_gtdb_otu_table.tsv" 2>/dev/null)" = "4" ]; then
    echo "✓ sylph phyloseq: higher-rank rows not counted as taxa"
    PASS=$((PASS + 1))
else
    echo "✗ sylph phyloseq: OTU table should have 3 genome rows"
    FAIL=$((FAIL + 1))
fi
check_grep "sylph phyloseq: read pairs = sequence_abundance x Read pairs" "sylph_gtdb_read_counts.tsv" \
    "^GCA_047199115.1	24465$"
check_grep "sylph phyloseq: read pairs for B. subtilis" "sylph_gtdb_read_counts.tsv" \
    "^GCF_000009045.1	12507$"
check_grep "sylph phyloseq: lineage split by rank prefix" "sylph_gtdb_tax_table.tsv" \
    "^GCF_000009045.1	Bacteria	Bacillota	Bacilli	Bacillales	Bacillaceae	Bacillus	Bacillus subtilis$"
check_grep "sylph phyloseq: no-hit sample warned and skipped" "../taxonomy_phyloseq_sylph.log" \
    "no sylph genomes for sample sampleB"

# A custom database label (its file name) may itself contain 'sylph': the
# sample id is the file name minus the exact _sylph_<db>.sylphmpa suffix
SYPH_LABEL="${WORK}/taxonomy_phyloseq_sylph_label"
mkdir -p "${SYPH_LABEL}"
cp "${FIXTURES}/sampleA_sylph_gtdb.sylphmpa" "${SYPH_LABEL}/sampleA_sylph_my_sylph_db.sylphmpa"
cp "${FIXTURES}/sampleA_sylph_gtdb_report.tsv" "${SYPH_LABEL}/sampleA_sylph_my_sylph_db_report.tsv"
NEXT_WORKDIR="${SYPH_LABEL}"
expect_pass "sylph phyloseq: database label containing 'sylph' parsed" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleA_sylph_my_sylph_db.sylphmpa sampleA_sylph_my_sylph_db_report.tsv \
    --db-name my_sylph_db --output-dir . --format tables \
    --plot-levels Species --top-n 10
check_grep "sylph phyloseq: sample id is the name minus the exact suffix" "sylph_my_sylph_db_otu_table.tsv" \
    "^taxon_id	sampleA$"

# A profile not named for the --db-name database must fail, not be mislabelled
NEXT_WORKDIR="${SYPH_LABEL}"
expect_err "sylph phyloseq: profile of another database label fails" "ValueError: sampleA_sylph_my_sylph_db.sylphmpa is not named <sample>_sylph_gtdb.sylphmpa" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleA_sylph_my_sylph_db.sylphmpa sampleA_sylph_my_sylph_db_report.tsv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10

# A non-integer Read pairs value (e.g. awk's 1.23457e+07) must fail, not be
# truncated into a wrong count
SYPH_BADPAIRS="${WORK}/taxonomy_phyloseq_sylph_badpairs"
mkdir -p "${SYPH_BADPAIRS}"
cp "${FIXTURES}/sampleA_sylph_gtdb.sylphmpa" "${SYPH_BADPAIRS}/"
printf 'Id\tSylph DB\tUnclassified\tClassified\tRead pairs\nsampleA\tgtdb\t0.000000\t1.000000\t1.23457e+07\n' \
    > "${SYPH_BADPAIRS}/sampleA_sylph_gtdb_report.tsv"
NEXT_WORKDIR="${SYPH_BADPAIRS}"
expect_err "sylph phyloseq: non-integer Read pairs fails" "ValueError: sampleA_sylph_gtdb_report.tsv: Read pairs '1.23457e+07' for sampleA is not a whole number" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleA_sylph_gtdb.sylphmpa sampleA_sylph_gtdb_report.tsv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10

# All samples without hits: loud failure
SYPH_EMPTY="${WORK}/taxonomy_phyloseq_sylph_empty"
mkdir -p "${SYPH_EMPTY}"
cp "${FIXTURES}/sampleB_sylph_gtdb.sylphmpa" "${FIXTURES}/sampleB_sylph_gtdb_report.tsv" "${SYPH_EMPTY}/"
NEXT_WORKDIR="${SYPH_EMPTY}"
expect_err "sylph phyloseq: all-samples-no-hit fails" "ValueError: No sylph genomes in any sample" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleB_sylph_gtdb.sylphmpa sampleB_sylph_gtdb_report.tsv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10
check_grep "sylph phyloseq: no-hit failure message is actionable" "../taxonomy_phyloseq_sylph_empty.log" \
    "No sylph genomes in any sample"

# A profile with hits but no matching report (no Read pairs) must fail
SYPH_NOREP="${WORK}/taxonomy_phyloseq_sylph_noreport"
mkdir -p "${SYPH_NOREP}"
cp "${FIXTURES}/sampleA_sylph_gtdb.sylphmpa" "${SYPH_NOREP}/"
NEXT_WORKDIR="${SYPH_NOREP}"
expect_err "sylph phyloseq: profile without its report fails" "ValueError: No SYLPH_PROFILE report (Read pairs) for sample sampleA" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleA_sylph_gtdb.sylphmpa \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10

# Not a sylph-tax profile (no #SampleID line) must fail
SYPH_BAD="${WORK}/taxonomy_phyloseq_sylph_bad"
mkdir -p "${SYPH_BAD}"
printf 'clade_name\trelative_abundance\nd__Bacteria\t100\n' > "${SYPH_BAD}/sampleC_sylph_gtdb.sylphmpa"
cp "${FIXTURES}/sampleA_sylph_gtdb_report.tsv" "${SYPH_BAD}/sampleC_sylph_gtdb_report.tsv"
NEXT_WORKDIR="${SYPH_BAD}"
expect_err "sylph phyloseq: malformed profile fails" "ValueError: sampleC_sylph_gtdb.sylphmpa is not a sylph-tax profile (no #SampleID line)" taxonomy_phyloseq.py --profiler sylph \
    --input-files sampleC_sylph_gtdb.sylphmpa sampleC_sylph_gtdb_report.tsv \
    --db-name gtdb --output-dir . --format tables \
    --plot-levels Species --top-n 10

#
# tables_to_phyloseq_simple.R (PHYLOSEQ_CONVERTER, --create_phyloseq_rds) in the
# module's pinned phyloseq image. Roadmap Phase 20, RV6 (R6-02): the tables are
# written by pandas (double quotes only around a field that holds one), and
# read.table's default quote and comment characters merged the rows after a
# name with one apostrophe and cut a name at '#', with no error
#
echo "--- tables_to_phyloseq_simple.R ---"
PHYLOSEQ_IMG=$(grep -o "'quay.io/biocontainers/bioconductor-phyloseq:[^']*'" \
    "${REPO_DIR}/modules/local/phyloseq_converter/main.nf" | tr -d "'" | head -1)
RDS_WORK="${WORK}/phyloseq_rds_quotes"
mkdir -p "${RDS_WORK}"
printf 'taxon_id\tsampleA\tsampleB\n11\t10.0\t0.0\n12\t5.0\t1.0\n13\t1.0\t2.0\n14\t3.0\t3.0\n15\t1.0\t1.0\n' \
    > "${RDS_WORK}/otu.tsv"
printf '%s\n' $'taxon_id\tKingdom\tGenus\tSpecies' \
    $'11\tViruses\tAlphavirus\tO\'nyong-nyong virus' \
    $'12\tBacteria\tEscherichia\tEscherichia coli' \
    $'13\tBacteria\tBacillus\tBacillus sp. #12' \
    $'14\tBacteria\t\t' \
    $'15\tViruses\tKayvirus\t"phage ""N4"""' > "${RDS_WORK}/tax.tsv"
printf 'sample\tsite\nsampleA\ta\nsampleB\tb\n' > "${RDS_WORK}/samples.tsv"
if docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "${REPO_DIR}/bin:/pipeline_bin:ro" \
        -v "${RDS_WORK}:/repwork" -w /repwork "${PHYLOSEQ_IMG}" bash -c \
        'Rscript /pipeline_bin/tables_to_phyloseq_simple.R otu.tsv tax.tsv samples.tsv out.RDS &&
         Rscript -e "suppressMessages(library(phyloseq)); p <- readRDS(\"out.RDS\"); t <- as.data.frame(tax_table(p));
                     cat(ntaxa(p), t[\"11\", \"Species\"], t[\"13\", \"Species\"], paste0(\"[\", t[\"14\", \"Genus\"], \"]\"), t[\"15\", \"Species\"], sep = \"|\")" > check.txt' \
        > "${RDS_WORK}.log" 2>&1; then
    echo "✓ phyloseq RDS: built from tables with an apostrophe and a '#'"
    PASS=$((PASS + 1))
else
    echo "✗ phyloseq RDS: build failed:"
    tail -5 "${RDS_WORK}.log" | sed 's/^/    /'
    FAIL=$((FAIL + 1))
fi
if [ "$(cat "${RDS_WORK}/check.txt" 2>/dev/null)" = "5|O'nyong-nyong virus|Bacillus sp. #12|[]|phage \"N4\"" ]; then
    echo "✓ phyloseq RDS: every taxon kept, names whole, blank ranks blank"
    PASS=$((PASS + 1))
else
    echo "✗ phyloseq RDS: got '$(cat "${RDS_WORK}/check.txt" 2>/dev/null)', expected 5 taxa with whole names"
    FAIL=$((FAIL + 1))
fi

#
# mOTUs (roadmap Phase 34d): two captures of mOTUs 4.1.0 on public reads against
# database 4.1 (tests/data/README.md), a header-only sample (sampleC) and a
# hand-written one whose two mOTUs carry one species name (sampleD)
#
echo "--- taxonomy_report.py (motus) ---"
MO_WORK="${WORK}/taxonomy_report_motus"
mkdir -p "${MO_WORK}"
cp "${FIXTURES}"/sample[AB]_motus_4.1.motus* "${MO_WORK}/"
printf '#tool_version=4.1.0\nmOTU\tTaxonomy\tsampleC\n' > "${MO_WORK}/sampleC_motus_4.1.motus"
cp "${MO_WORK}/sampleC_motus_4.1.motus" "${MO_WORK}/sampleC_motus_4.1.motus.relab"
printf '#tool_version=4.1.0\nMGC\tINSERT_RAW\tINSERT_NORM\tINSERT_SCALED\tBASE_RAW\tBASE_NORM\n' > "${MO_WORK}/sampleC_motus_4.1.motus.mgc"
MO_LINEAGE='d__Bacteria;p__Bacillota;c__Clostridia;o__Oscillospirales;f__Butyricicoccaceae;g__Pseudobutyricicoccus;s__Pseudobutyricicoccus sp003477405'
printf '#tool_version=4.1.0\nmOTU\tTaxonomy\tsampleD\nmOTUv4.0_001268\t%s\t5\nmOTUv4.0_011558\t%s\t4\nmOTUv4.0_unassigned\td__;p___A;c__;o__;f__;g__;s__\t1\n' \
    "${MO_LINEAGE}" "${MO_LINEAGE}" > "${MO_WORK}/sampleD_motus_4.1.motus"
printf '#tool_version=4.1.0\nmOTU\tTaxonomy\tsampleD\nmOTUv4.0_001268\t%s\t0.5\nmOTUv4.0_011558\t%s\t0.4\nmOTUv4.0_unassigned\td__;p___A;c__;o__;f__;g__;s__\t0.1\n' \
    "${MO_LINEAGE}" "${MO_LINEAGE}" > "${MO_WORK}/sampleD_motus_4.1.motus.relab"
printf 'Id,Raw reads,Fastp,Host removed\nsampleA,4100000,4000000,3782180\nsampleB,30000000,29000000,28602358\nsampleC,100,90,80\n' > "${MO_WORK}/input_reads_report.csv"
NEXT_WORKDIR="${MO_WORK}"
expect_pass "motus report: .relab and .mgc tables parsed" taxonomy_report.py --profiler motus \
    --reports sampleA_motus_4.1.motus.relab sampleA_motus_4.1.motus.mgc \
        sampleB_motus_4.1.motus.relab sampleB_motus_4.1.motus.mgc \
        sampleC_motus_4.1.motus.relab sampleC_motus_4.1.motus.mgc \
    --reads-report input_reads_report.csv --db-name 4.1 --output-dir .
check_grep "motus report: mOTUs DB and Marker inserts columns" "Reads_report.csv" \
    ",mOTUs DB,Unclassified,Classified,Marker inserts$"
check_grep "motus report: classified = 1 - the unassigned row, inserts = sum of INSERT_RAW (rounded)" "Reads_report.csv" \
    "^sampleA,.*,4.1,0.01414,0.98586,50690$"
check_grep "motus report: the second sample" "Reads_report.csv" "^sampleB,.*,4.1,0.035034,0.964966,10427$"
check_grep "motus report: a header-only sample has nothing assigned and no insert" "Reads_report.csv" \
    "^sampleC,.*,4.1,1.0,0.0,0$"
check_file "motus report: its plot is named after marker inserts" "motus_assigned_marker_inserts.png"
check_grep "motus report: plot data says inserts, not reads" "motus_assigned_marker_inserts.csv" \
    "^sample,pct_inserts_assigned,pct_inserts_unassigned,marker_inserts,database$"

echo "--- taxonomy_phyloseq.py (motus) ---"
MOPH_WORK="${WORK}/taxonomy_phyloseq_motus"
mkdir -p "${MOPH_WORK}"
cp "${MO_WORK}"/sample[ABCD]_motus_4.1.motus "${MO_WORK}"/sample[ABCD]_motus_4.1.motus.relab "${MOPH_WORK}/"
NEXT_WORKDIR="${MOPH_WORK}"
expect_pass "motus phyloseq: three samples and a header-only one parsed" taxonomy_phyloseq.py --profiler motus \
    --input-files sampleA_motus_4.1.motus sampleA_motus_4.1.motus.relab \
        sampleB_motus_4.1.motus sampleB_motus_4.1.motus.relab \
        sampleC_motus_4.1.motus sampleC_motus_4.1.motus.relab \
        sampleD_motus_4.1.motus sampleD_motus_4.1.motus.relab \
    --db-name 4.1 --output-dir . --format tables
check_grep "motus phyloseq: OTU table keyed by mOTU id, sample id from the file name" "motus_4.1_otu_table.tsv" \
    "^taxon_id	sampleA	sampleB	sampleD$"
check_no_grep "motus phyloseq: the unassigned row is not a taxon" "motus_4.1_otu_table.tsv" "unassigned"
if [ "$(awk -F'\t' 'NR > 1 { a += $2; b += $3; d += $4 } END { printf "%.4f %.4f %.4f", a, b, d }' "${MOPH_WORK}/motus_4.1_otu_table.tsv" 2>/dev/null)" = "100.0000 100.0000 100.0000" ]; then
    echo "✓ motus phyloseq: abundance is % among the assigned mOTUs (each sample sums to 100)"
    PASS=$((PASS + 1))
else
    echo "✗ motus phyloseq: OTU table columns should each sum to 100"
    FAIL=$((FAIL + 1))
fi
if [ "$(grep -c 'Pseudobutyricicoccus sp003477405$' "${MOPH_WORK}/motus_4.1_tax_table.tsv" 2>/dev/null)" = "2" ]; then
    echo "✓ motus phyloseq: two mOTUs with one species name stay two taxa"
    PASS=$((PASS + 1))
else
    echo "✗ motus phyloseq: expected two mOTUs named Pseudobutyricicoccus sp003477405"
    FAIL=$((FAIL + 1))
fi
check_grep "motus phyloseq: GTDB lineage split by rank prefix" "motus_4.1_tax_table.tsv" \
    "^mOTUv4.0_008519	Bacteria	Bacteroidota	Bacteroidia	Bacteroidales	Bacteroidaceae	Bacteroides	Bacteroides caecimuris$"
check_grep "motus phyloseq: the hand-written sample's 5:4 becomes 55.6 % among the assigned" "motus_4.1_otu_table.tsv" \
    "^mOTUv4.0_001268	0.0	0.0	55.5555"
check_grep "motus phyloseq: read_counts holds mOTUs' own counts" "motus_4.1_read_counts.tsv" \
    "^mOTUv4.0_008519	1828	390	0$"

# the usage texts name mOTUs as a profiler and its _read_counts.tsv (roadmap Phase 38a, RW6; review W6-07)
HELP_WORK="${WORK}/help"; mkdir -p "${HELP_WORK}"
NEXT_WORKDIR="${HELP_WORK}"
expect_pass "taxonomy_phyloseq --help" taxonomy_phyloseq.py --help
check_grep "taxonomy_phyloseq --help: a mOTUs example" "../help.log" "profiler motus --input-files"
NEXT_WORKDIR="${HELP_WORK}"
expect_pass "taxonomy_report --help" taxonomy_report.py --help
check_grep "taxonomy_report --help: a mOTUs example" "../help.log" "profiler motus --reports"
if sed -n '1,20p' "${REPO_DIR}/bin/taxonomy_phyloseq.py" | grep -q 'Sylph and mOTUs: <prefix>_read_counts.tsv'; then
    echo "✓ taxonomy_phyloseq: the docstring says _read_counts.tsv is written for sylph and mOTUs"; PASS=$((PASS + 1))
else
    echo "✗ taxonomy_phyloseq: the docstring says _read_counts.tsv is written for sylph and mOTUs"; FAIL=$((FAIL + 1))
fi

# every figure the suite drew (roadmap Phase 45d): width, text size, font, cut text, operators, column names
if "${SCRIPT_DIR}/figure_check.sh" "${WORK}"; then
    echo "✓ every figure passes the figure check"; PASS=$((PASS + 1))
else
    echo "✗ every figure passes the figure check"; FAIL=$((FAIL + 1))
fi

echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
