#!/bin/bash
#
# Regression tests for audit item #13 (report steps must not mask failures):
#   - bin/report_unify.py exits non-zero when no fastp reports are present
#     (previously exit 0 with no output, hidden by the module's path("*")),
#   - bin/bin_quality_report.py, bin/bin_tax_report.py and bin/bin_summary.py
#     warn and write empty outputs when every input is header-only (SemiBin
#     and Binette finish with empty bin sets, so a run without bins
#     finishes), but still fail when no input file is staged,
#   - bin/taxonomy_report.py exits non-zero on a missing reads report
#     (previously it silently rebuilt a QC-column-less Reads_report.csv),
#   - and the happy paths still produce their real outputs,
#   - bin/arg_contig_level_report.py writes a real TSV, and bin/arg_blobplot.py
#     plots only the ARG-carrying contigs (contigs without an ARG were "Other"),
#   - bin/blobplot.py and bin/arg_blobplot.py write one figure per assembly
#     (an assembly with no contigs gets a placeholder, the others still plot).
#
# The scripts run inside the same pinned images the report processes use.
#
# Requirements: docker (present on GitHub ubuntu-latest runners).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
FIXTURES="${REPO_DIR}/tests/data/taxonomy"

# Use the exact image pinned in the modules so the test cannot drift from it (every
# report process pins the same Python image; checked below)
REPORT_IMG=$(grep -o "'[^']*community.wave.seqera.io/library/python_pandas[^']*'" "${REPO_DIR}/modules/local/taxonomy_report/main.nf" \
    | tr -d "'" | grep -v '^oras://' | head -1)
# REPORT_TEST_IMG=<image>: run the scripts in that image instead of the pinned one (to try an image before pinning it)
REPORT_IMG=${REPORT_TEST_IMG:-${REPORT_IMG}}

if [ -z "${REPORT_IMG}" ]; then
    echo "ERROR: could not extract pinned container images from the modules"
    exit 1
fi

echo "=== Report script test suite ==="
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
NEXT_WORKDIR=""
RUN_IMG="${REPORT_IMG}"

run_script() {
    # run_script <workdir> <script-name> [args...] — inside ${RUN_IMG}
    local workdir="$1" script="$2"
    shift 2
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
        -v "${REPO_DIR}/bin:/pipeline_bin:ro" \
        -v "${workdir}:/repwork" -w /repwork \
        "${RUN_IMG}" python3 "/pipeline_bin/${script}" "$@"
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
    # check_no_grep <desc> <path-relative-to-last-workdir> <pattern>: the file exists and holds no match
    if [ -e "${LAST_WORKDIR}/$2" ] && ! grep -q "$3" "${LAST_WORKDIR}/$2"; then
        echo "✓ $1"
        PASS=$((PASS + 1))
    else
        echo "✗ $1 — '$3' found in $2 (or no such file)"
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
# One Python image for every report process (U6): the pins must not drift apart.
# Every local module that pins a Seqera pandas image is compared, so a new
# module is covered without editing this list; the list only names the
# modules that must carry the pin
#
echo "--- report image pins ---"
REPORT_MODULES="aggregate_functions aggregate_read_functions arg_blobplot arg_contig_level_report arg_fasta_formatter args_oap_report
    bin_arg_split bin_contig_labels bin_quality_report bin_summary bin_tax_report blobplot kmarvel_report
    reads_report results_summary rgi_report taxonomy_phyloseq taxonomy_report"
missing=""
for m in ${REPORT_MODULES}; do
    grep -q "community.wave.seqera.io/library/python_pandas" "${REPO_DIR}/modules/local/${m}/main.nf" \
        || missing="${missing} ${m}"
done
pins=$(for f in "${REPO_DIR}"/modules/local/*/main.nf; do
    p=$(grep -o "'[^']*community.wave.seqera.io/library/python_pandas[^']*'" "${f}" | tr -d "'" | sort | tr '\n' ' ')
    if [ -n "${p}" ]; then echo "${p}"; fi
done | sort -u)
n_pinned=$(grep -l "community.wave.seqera.io/library/python_pandas" "${REPO_DIR}"/modules/local/*/main.nf | wc -l)
if [ -z "${missing}" ] && [ "$(printf '%s\n' "${pins}" | wc -l)" -eq 1 ] && [ "$(printf '%s\n' "${pins}" | wc -w)" -eq 2 ]; then
    echo "✓ report image pins: ${n_pinned} modules pin the same docker and oras images"
    PASS=$((PASS + 1))
else
    echo "✗ report image pins differ between modules (or missing in:${missing:- none}):"; printf '%s\n' "${pins}"
    FAIL=$((FAIL + 1))
fi

#
# report_unify.py (fixture formats match modules/local/qfilter,
# bowtie2_decontaminate, and count_reads report outputs)
#
echo "--- report_unify.py ---"
RU_WORK="${WORK}/report_unify_filtered"
mkdir -p "${RU_WORK}"
printf 'Id\tRaw reads\tFastp\ns1\t1000\t900\n' > "${RU_WORK}/s1_fastp_report.tsv"
printf 'Id\tClean reads (contaminants removed)\ns1\t850\n' > "${RU_WORK}/s1_contaminants_decontamination_report.tsv"
NEXT_WORKDIR="${RU_WORK}"
expect_pass "report_unify: filtered mode with fastp + bowtie reports" report_unify.py contaminants
check_grep "report_unify: merged report header" "Reads_report.csv" \
    "Id,Raw reads,Fastp,Clean reads (contaminants removed)"
check_grep "report_unify: merged report row" "Reads_report.csv" "^s1,1000,900,850$"
check_file "report_unify: boxplot created" "Box_plot_reads.png"
check_file "report_unify: boxplot source data" "Box_plot_reads.csv"

RU_NONE="${WORK}/report_unify_none"
mkdir -p "${RU_NONE}"
printf 'Id\tRaw reads\ns1\t1000\n' > "${RU_NONE}/s1_fastp_report.tsv"
NEXT_WORKDIR="${RU_NONE}"
expect_pass "report_unify: none mode with count report" report_unify.py none
check_grep "report_unify: none-mode report row" "Reads_report.csv" "^s1,1000$"

# an unreadable per-sample report stops the task (roadmap Phase 38a, RW7; review W6-02): it was skipped with a
# warning and exit 0, which dropped the sample (fastp report) or wrote 0 reads for its step (decontamination report)
for bad in fastp contaminants_decontamination; do
    RU_BAD="${WORK}/report_unify_bad_${bad}"
    mkdir -p "${RU_BAD}"
    for s in s1 s2; do
        printf 'Id\tRaw reads\tFastp\n%s\t1000\t900\n' "$s" > "${RU_BAD}/${s}_fastp_report.tsv"
        printf 'Id\tClean reads (contaminants removed)\n%s\t850\n' "$s" > "${RU_BAD}/${s}_contaminants_decontamination_report.tsv"
    done
    : > "${RU_BAD}/s2_${bad}_report.tsv"
    NEXT_WORKDIR="${RU_BAD}"
    expect_err "report_unify: a zero-byte ${bad} report fails" "ERROR: s2_${bad}_report.tsv cannot be read as a per-sample read report" \
        report_unify.py contaminants
done
RU_HDR="${WORK}/report_unify_header_only"
mkdir -p "${RU_HDR}"
printf 'Id\tRaw reads\ns1\t1000\n' > "${RU_HDR}/s1_fastp_report.tsv"
printf 'Id\tRaw reads\n' > "${RU_HDR}/s2_fastp_report.tsv"
NEXT_WORKDIR="${RU_HDR}"
expect_err "report_unify: a report without its sample row fails" "ERROR: s2_fastp_report.tsv has no Id column or no sample row" report_unify.py none

# Roadmap Phase 20, RV2 (R6-01): one report per sample, so pandas inferred each
# file's Id on its own: 001 was written as 1, NA as 0, and an all-numeric run
# stopped in melt. Ids are read as text now
ru_sample() {
    # ru_sample <dir> <id>: the fastp and decontamination reports of one sample
    printf 'Id\tRaw reads\tFastp\n%s\t1000\t900\n' "$2" > "$1/$2_fastp_report.tsv"
    printf 'Id\tClean reads (contaminants removed)\n%s\t850\n' "$2" > "$1/$2_contaminants_decontamination_report.tsv"
}
RU_NUM="${WORK}/report_unify_numeric_mixed"
mkdir -p "${RU_NUM}"
ru_sample "${RU_NUM}" 001; ru_sample "${RU_NUM}" S2
NEXT_WORKDIR="${RU_NUM}"
expect_pass "report_unify: ids 001 and S2" report_unify.py contaminants
check_grep "report_unify: 001 kept as text" "Reads_report.csv" "^001,1000,900,850$"
check_grep "report_unify: S2 row" "Reads_report.csv" "^S2,1000,900,850$"
RU_ALLNUM="${WORK}/report_unify_numeric_all"
mkdir -p "${RU_ALLNUM}"
ru_sample "${RU_ALLNUM}" 001; ru_sample "${RU_ALLNUM}" 12
NEXT_WORKDIR="${RU_ALLNUM}"
expect_pass "report_unify: all-numeric ids 001 and 12" report_unify.py contaminants
check_grep "report_unify: all-numeric 001 kept" "Reads_report.csv" "^001,1000,900,850$"
check_grep "report_unify: all-numeric 12 kept" "Reads_report.csv" "^12,1000,900,850$"
RU_NA="${WORK}/report_unify_na"
mkdir -p "${RU_NA}"
ru_sample "${RU_NA}" NA; ru_sample "${RU_NA}" S2
NEXT_WORKDIR="${RU_NA}"
expect_pass "report_unify: id NA" report_unify.py contaminants
check_grep "report_unify: NA kept as text" "Reads_report.csv" "^NA,1000,900,850$"
RU_NUMNONE="${WORK}/report_unify_numeric_none"
mkdir -p "${RU_NUMNONE}"
printf 'Id\tRaw reads\n001\t1000\n' > "${RU_NUMNONE}/001_fastp_report.tsv"
NEXT_WORKDIR="${RU_NUMNONE}"
expect_pass "report_unify: none mode with id 001" report_unify.py none
check_grep "report_unify: none-mode 001 kept" "Reads_report.csv" "^001,1000$"
# Roadmap Phase 21, RV12 (R6-08): the reports were read in directory-listing
# order, so the rows of Reads_report.csv (and of the other run-level stage
# tables built from per-sample files) could change between runs and file
# systems. They follow the sorted file names now
RU_ORDER="${WORK}/report_unify_order"
mkdir -p "${RU_ORDER}"
for id in s07 s12 s01 s09 s03 s11 s05 s02 s10 s04 s08 s06; do ru_sample "${RU_ORDER}" "${id}"; done
NEXT_WORKDIR="${RU_ORDER}"
expect_pass "report_unify: twelve samples" report_unify.py contaminants
check_order() {
    local got
    got=$(tail -n +2 "${RU_ORDER}/Reads_report.csv" | cut -d, -f1 | tr '\n' ' ')
    [ "${got}" = "s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s11 s12 " ] || { echo "    rows: ${got}"; return 1; }
}
if check_order; then
    echo "✓ report_unify: rows in sample-file order"; PASS=$((PASS + 1))
else
    echo "✗ report_unify: rows in sample-file order"; FAIL=$((FAIL + 1))
fi
# R6-09: a sample named after the alias (contaminants_ctrl) had its fastp report
# read as a decontamination report too, which duplicated its row
RU_ALIAS="${WORK}/report_unify_alias_name"
mkdir -p "${RU_ALIAS}"
ru_sample "${RU_ALIAS}" contaminants_ctrl; ru_sample "${RU_ALIAS}" S2
NEXT_WORKDIR="${RU_ALIAS}"
expect_pass "report_unify: sample named contaminants_ctrl" report_unify.py contaminants
RU_ALIAS_ROWS=$(grep -c '^contaminants_ctrl,' "${RU_ALIAS}/Reads_report.csv" 2>/dev/null || true)
if [ "${RU_ALIAS_ROWS}" = "1" ]; then
    echo "✓ report_unify: contaminants_ctrl has one row"
    PASS=$((PASS + 1))
else
    echo "✗ report_unify: contaminants_ctrl has ${RU_ALIAS_ROWS} rows (expected 1)"
    FAIL=$((FAIL + 1))
fi
check_grep "report_unify: contaminants_ctrl row" "Reads_report.csv" "^contaminants_ctrl,1000,900,850$"

# Roadmap Phase 41a, RX7: a sample --min_read_sample dropped after fastp has no decontamination report. It was
# written with 0 clean reads; its clean reads are blank now, and a Status column says why
RU_DROP="${WORK}/report_unify_dropped"
mkdir -p "${RU_DROP}"
ru_sample "${RU_DROP}" S1; ru_sample "${RU_DROP}" S2
rm "${RU_DROP}/S2_contaminants_decontamination_report.tsv"
NEXT_WORKDIR="${RU_DROP}"
expect_pass "report_unify: a sample dropped by --min_read_sample" report_unify.py contaminants
check_grep "report_unify: Status column" "Reads_report.csv" "^Id,Raw reads,Fastp,Clean reads (contaminants removed),Status$"
check_grep "report_unify: the kept sample's row" "Reads_report.csv" "^S1,1000,900,850,kept$"
check_grep "report_unify: the dropped sample has blank clean reads" "Reads_report.csv" "^S2,1000,900,,dropped (--min_read_sample)$"
check_no_grep "report_unify: the boxplot has no 0 for the dropped sample" "Box_plot_reads.csv" ",0\(\.0\)\?$"
RU_ALLDROP="${WORK}/report_unify_all_dropped"
mkdir -p "${RU_ALLDROP}"
ru_sample "${RU_ALLDROP}" S1
rm "${RU_ALLDROP}/S1_contaminants_decontamination_report.tsv"
NEXT_WORKDIR="${RU_ALLDROP}"
expect_pass "report_unify: every sample dropped" report_unify.py contaminants
check_grep "report_unify: every sample dropped, the column stays" "Reads_report.csv" "^S1,1000,900,,dropped (--min_read_sample)$"
# taxonomy_report.py merges that table: whole numbers and the Status column stay
TR_DROP="${WORK}/taxonomy_report_dropped"
mkdir -p "${TR_DROP}"
cp "${FIXTURES}/sample1.kraken2.report.txt" "${TR_DROP}/"
printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed),Status\nsample1,1000,900,850,kept\nS2,1000,900,,dropped (--min_read_sample)\n' > "${TR_DROP}/reads.csv"
NEXT_WORKDIR="${TR_DROP}"
expect_pass "taxonomy_report: reads report with a dropped sample" taxonomy_report.py --profiler kraken2 \
    --reports sample1.kraken2.report.txt --reads-report reads.csv --db-name standard-8 --output-dir .
check_grep "taxonomy_report: counts stay whole numbers" "Reads_report.csv" "^sample1,1000,900,850,kept,standard-8,"
check_grep "taxonomy_report: the dropped sample stays blank" "Reads_report.csv" "^S2,1000,900,,dropped (--min_read_sample),"

# No fastp reports staged: both modes must exit non-zero (the masking bug)
RU_EMPTY="${WORK}/report_unify_empty_filtered"
mkdir -p "${RU_EMPTY}"
printf 'Id\tClean reads (contaminants removed)\ns1\t850\n' > "${RU_EMPTY}/s1_contaminants_decontamination_report.tsv"
NEXT_WORKDIR="${RU_EMPTY}"
expect_err "report_unify: filtered mode without fastp reports fails" "Error: No fastp reports found" report_unify.py contaminants
expect_err "report_unify: none mode without fastp reports fails" "Error: No fastp reports found" report_unify.py none

#
# taxonomy_report.py — missing required reads report must fail (previously it
# silently rebuilt a QC-column-less Reads_report.csv). Runs in the report image.
#
echo "--- taxonomy_report.py ---"
RUN_IMG="${REPORT_IMG}"
TR_WORK="${WORK}/taxonomy_report_missing_reads"
mkdir -p "${TR_WORK}"
cp "${FIXTURES}/sample1.kraken2.report.txt" "${TR_WORK}/"
NEXT_WORKDIR="${TR_WORK}"
expect_err "taxonomy_report: missing reads report fails" "Error: Required reads report nonexistent_reads_report.csv is missing or unreadable" taxonomy_report.py --profiler kraken2 \
    --reports sample1.kraken2.report.txt \
    --reads-report nonexistent_reads_report.csv --db-name standard-8 --output-dir .
check_grep "taxonomy_report: failure names the missing input" "../taxonomy_report_missing_reads.log" \
    "Required reads report"
RUN_IMG="${REPORT_IMG}"

#
# bin_quality_report.py (CheckM2 batch report format)
#
echo "--- bin_quality_report.py ---"
BQ_WORK="${WORK}/bin_quality_happy"
mkdir -p "${BQ_WORK}"
printf 'Name\tCompleteness\tContamination\nbin.1\t95.0\t2.0\nbin.2\t60.0\t4.0\n' \
    > "${BQ_WORK}/sampleA_semibin_quality_report.tsv"
printf 'Name\tCompleteness\tContamination\nbin.1\t96.0\t1.0\n' \
    > "${BQ_WORK}/sampleA_binette_quality_report.tsv"
NEXT_WORKDIR="${BQ_WORK}"
expect_pass "bin_quality: real CheckM2 reports summarized" bin_quality_report.py
check_grep "bin_quality: summary counts High semibin MAG" "Mag_quality_summary.csv" "^Semibin,High,1$"
check_grep "bin_quality: all-MAGs table row" "All_Mag_quality_table.csv" "^sampleA,Semibin,bin.1,High,95.0,2.0$"
check_grep "bin_quality: refined table has Binette MAG" "Refined_Mag_quality_table.csv" "^sampleA,Binette,bin.1,High,96.0,1.0$"
check_file "bin_quality: quality plot created" "Total_bins_quality_plot.png"
check_file "bin_quality: quality plot as PDF" "Total_bins_quality_plot.pdf"

# Roadmap Phase 41a, RX6: Mid has the limits of the summary's medium tier (contamination below 10 %, it was 5 %), and
# a bin named like a number keeps its name
BQ_CLASS="${WORK}/bin_quality_classes"
mkdir -p "${BQ_CLASS}"
printf 'Name\tCompleteness\tContamination\nb1\t95.0\t5.0\nb2\t95.0\t7.5\nb3\t50.0\t9.99\nb4\t99.0\t10.0\nb5\t49.9\t0.0\n' \
    > "${BQ_CLASS}/s1_binette_quality_report.tsv"
printf 'Name\tCompleteness\tContamination\n007\t60.0\t6.0\n' > "${BQ_CLASS}/s2_metabat_quality_report.tsv"
NEXT_WORKDIR="${BQ_CLASS}"
expect_pass "bin_quality: classes at their limits" bin_quality_report.py
check_grep "bin_quality: 95 % / 5 % is High" "All_Mag_quality_table.csv" "^s1,Binette,b1,High,"
check_grep "bin_quality: 95 % / 7.5 % is Mid" "All_Mag_quality_table.csv" "^s1,Binette,b2,Mid,"
check_grep "bin_quality: 50 % / 9.99 % is Mid" "All_Mag_quality_table.csv" "^s1,Binette,b3,Mid,"
check_grep "bin_quality: 99 % / 10 % is Low" "All_Mag_quality_table.csv" "^s1,Binette,b4,Low,"
check_grep "bin_quality: 49.9 % is Low" "All_Mag_quality_table.csv" "^s1,Binette,b5,Low,"
check_grep "bin_quality: a bin named 007 keeps its name" "All_Mag_quality_table.csv" "^s2,Metabat,007,Mid,"
check_grep "bin_quality: the figure's legend states the limits" "Total_bins_quality_plot.svg" "contamination &lt; 10 %"

BQ_EMPTY="${WORK}/bin_quality_empty"
mkdir -p "${BQ_EMPTY}"
printf 'Name\tCompleteness\tContamination\n' > "${BQ_EMPTY}/sampleA_semibin_quality_report.tsv"
NEXT_WORKDIR="${BQ_EMPTY}"
# No sample with a bin: warn and write empty outputs
expect_pass "bin_quality: all-header-only input warns and succeeds" bin_quality_report.py
check_grep "bin_quality: warning names the empty input" "../bin_quality_empty.log" "WARNING: all CheckM2 quality reports are empty"
check_grep "bin_quality: header-only summary written" "Mag_quality_summary.csv" "^Binner,Quality classify,Total MAGs$"
check_grep "bin_quality: header-only all-MAGs table written" "All_Mag_quality_table.csv" \
    "^Sample,Binner,Bin name,Quality classify,Completeness,Contamination$"
check_grep "bin_quality: header-only refined table written" "Refined_Mag_quality_table.csv" \
    "^Sample,Binner,Bin name,Quality classify,Completeness,Contamination$"
check_file "bin_quality: placeholder plot written" "Total_bins_quality_plot.png"

BQ_NONE="${WORK}/bin_quality_none"
mkdir -p "${BQ_NONE}"
NEXT_WORKDIR="${BQ_NONE}"
expect_err "bin_quality: no CheckM2 file still fails" "ERROR: No quality report files found (*_quality_report.tsv)" bin_quality_report.py

#
# bin_tax_report.py (GTDB-Tk batch summary format)
#
echo "--- bin_tax_report.py ---"
# GTDB-Tk >= 2.7 (the pinned 2.8.0) names the reference column
# closest_genome_reference; the script's fallback also accepts the legacy
# fastani_reference name (<= 2.6-era summaries). Both branches are pinned.
BT_WORK="${WORK}/bin_tax_happy"
mkdir -p "${BT_WORK}"
printf 'user_genome\tclassification\tclosest_genome_reference\nbin.1\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis\tGCF_000009045.1\n' \
    > "${BT_WORK}/sampleA_gtdbtk_bac120.tsv"
NEXT_WORKDIR="${BT_WORK}"
expect_pass "bin_tax: real GTDB-Tk 2.7 summary parsed" bin_tax_report.py
check_grep "bin_tax: MAG row with parsed ranks" "MAGs_tax_summary.csv" \
    "^sampleA,bin.1,GCF_000009045.1,Bacteria,Bacillota,Bacilli,Bacillales,Bacillaceae,Bacillus,Bacillus subtilis$"
check_file "bin_tax: taxonomy plot created" "MAGs_tax_plot.png"
check_file "bin_tax: taxonomy plot source data" "MAGs_tax_plot.csv"

# Roadmap Phase 41a, RX6: a sample id that holds _gtdbtk_, and a bin named like a number
BT_ID="${WORK}/bin_tax_ids"
mkdir -p "${BT_ID}"
printf 'user_genome\tclassification\tclosest_genome_reference\n007\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis\tGCF_000009045.1\n' \
    > "${BT_ID}/lake_gtdbtk_2_gtdbtk_bac120.tsv"
NEXT_WORKDIR="${BT_ID}"
expect_pass "bin_tax: sample id holding _gtdbtk_, bin named 007" bin_tax_report.py
check_grep "bin_tax: both names whole" "MAGs_tax_summary.csv" "^lake_gtdbtk_2,007,GCF_000009045.1,Bacteria,"

BT_LEGACY="${WORK}/bin_tax_legacy"
mkdir -p "${BT_LEGACY}"
printf 'user_genome\tclassification\tfastani_reference\nbin.1\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis\tGCF_000009045.1\n' \
    > "${BT_LEGACY}/sampleA_gtdbtk_bac120.tsv"
NEXT_WORKDIR="${BT_LEGACY}"
expect_pass "bin_tax: legacy fastani_reference column still parsed" bin_tax_report.py
check_grep "bin_tax: legacy summary MAG row" "MAGs_tax_summary.csv" \
    "^sampleA,bin.1,GCF_000009045.1,Bacteria,"

BT_EMPTY="${WORK}/bin_tax_empty"
mkdir -p "${BT_EMPTY}"
printf 'user_genome\tclassification\tclosest_genome_reference\n' > "${BT_EMPTY}/sampleA_gtdbtk_bac120.tsv"
NEXT_WORKDIR="${BT_EMPTY}"
# No sample with a classified bin: warn and write empty outputs (SemiBin and
# Binette finish with empty bin sets, so a binless run must finish too)
expect_pass "bin_tax: all-header-only input warns and succeeds" bin_tax_report.py
check_grep "bin_tax: warning names the empty input" "../bin_tax_empty.log" "WARNING: all GTDB-Tk summaries are empty"
check_grep "bin_tax: header-only summary written" "MAGs_tax_summary.csv" \
    "^sample,bin_name,closest_genome_reference,Domain,Phylum,Class,Order,Family,Genus,Species$"
check_file "bin_tax: placeholder plot written" "MAGs_tax_plot.png"

BT_NONE="${WORK}/bin_tax_none"
mkdir -p "${BT_NONE}"
NEXT_WORKDIR="${BT_NONE}"
expect_err "bin_tax: no GTDB-Tk file still fails" "ERROR: No GTDB-Tk taxonomy files found" bin_tax_report.py

#
# bin_summary.py — audit item #11: ALL staged quality and taxonomy files must be
# read (previously glob(...)[0] kept one arbitrary file of each, silently
# dropping other binners' bins and whole domains such as archaea from ar53).
#
echo "--- bin_summary.py ---"
BS_WORK="${WORK}/bin_summary_happy"
mkdir -p "${BS_WORK}"
# Depth files as produced by BIN_DEPTH (one per read sample in co-assembly mode)
printf 'sample\tbin_id\tTotal_contigs\taverage_cov\ns1\tbin.1\t10\t12.5\ns1\tbin.2\t8\t3.0\ns1\tbin.3\t5\t7.5\n' \
    > "${BS_WORK}/s1_bin_depth.tsv"
printf 'sample\tbin_id\tTotal_contigs\taverage_cov\ns2\tbin.1\t10\t2.5\ns2\tbin.2\t8\t9.0\ns2\tbin.3\t5\t1.5\n' \
    > "${BS_WORK}/s2_bin_depth.tsv"
# TWO quality reports: bin.3 lives only in the second one
printf 'Name\tCompleteness\tContamination\tContig_N50\tGenome_Size\tTotal_Coding_Sequences\nbin.1\t95.0\t2.0\t50000\t3000000\t2900\nbin.2\t90.0\t1.0\t40000\t2000000\t2100\n' \
    > "${BS_WORK}/coassembly_semibin_quality_report.tsv"
printf 'Name\tCompleteness\tContamination\tContig_N50\tGenome_Size\tTotal_Coding_Sequences\nbin.3\t85.0\t3.0\t30000\t2500000\t2400\n' \
    > "${BS_WORK}/coassembly_metabat_quality_report.tsv"
# bac120 + ar53 summaries: the archaeal bin lives only in ar53; plus a zero-byte
# ar53 file (what GTDB_TK_BATCH stubs/no-archaea samples produce) that must be skipped
printf 'user_genome\tclassification\nbin.1\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis\nbin.3\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli\n' \
    > "${BS_WORK}/coassembly_gtdbtk_bac120.tsv"
printf 'user_genome\tclassification\nbin.2\td__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanobrevibacter;s__Methanobrevibacter smithii\n' \
    > "${BS_WORK}/coassembly_gtdbtk_ar53.tsv"
: > "${BS_WORK}/empty_gtdbtk_ar53.tsv"
NEXT_WORKDIR="${BS_WORK}"
expect_pass "bin_summary: all quality and taxonomy files combined" bin_summary.py
check_grep "bin_summary: bin from second quality report present" "Bin_summary.csv" "^bin.3,85.0,3.0"
check_grep "bin_summary: archaeal bin from ar53 present" "Bin_summary.csv" "^bin.2,.*Archaea,Methanobacteriota"
check_grep "bin_summary: per-sample coverage columns pivoted" "Bin_summary.csv" "s1_avgcov,s2_avgcov"
BS_ROWS=$(tail -n +2 "${BS_WORK}/Bin_summary.csv" 2>/dev/null | wc -l)
if [ "${BS_ROWS}" -eq 3 ]; then
    echo "✓ bin_summary: summary has all 3 bins"
    PASS=$((PASS + 1))
else
    echo "✗ bin_summary: expected 3 rows, got ${BS_ROWS}"
    FAIL=$((FAIL + 1))
fi

# Roadmap Phase 20, RV2 (R6-01): BIN_DEPTH writes one depth file per sample, so
# an all-numeric sample id was an int to pandas and '+ _avgcov' failed
BS_NUM="${WORK}/bin_summary_numeric_ids"
mkdir -p "${BS_NUM}"
cp "${BS_WORK}"/*quality_report.tsv "${BS_WORK}"/*gtdbtk*.tsv "${BS_NUM}/"
printf 'sample\tbin_id\tTotal_contigs\taverage_cov\n001\tbin.1\t10\t12.5\n001\tbin.2\t8\t3.0\n001\tbin.3\t5\t7.5\n' \
    > "${BS_NUM}/001_bin_depth.tsv"
printf 'sample\tbin_id\tTotal_contigs\taverage_cov\n12\tbin.1\t10\t2.5\n12\tbin.2\t8\t9.0\n12\tbin.3\t5\t1.5\n' \
    > "${BS_NUM}/12_bin_depth.tsv"
NEXT_WORKDIR="${BS_NUM}"
expect_pass "bin_summary: all-numeric sample ids 001 and 12" bin_summary.py
check_grep "bin_summary: numeric ids keep their text in the coverage columns" "Bin_summary.csv" "001_avgcov,12_avgcov"

# Quality reports header-only but classified bins present: CheckM2 lost
# bins, so it must exit non-zero, not write an empty summary
BS_EMPTY="${WORK}/bin_summary_empty"
mkdir -p "${BS_EMPTY}"
cp "${BS_WORK}/s1_bin_depth.tsv" "${BS_WORK}/coassembly_gtdbtk_bac120.tsv" "${BS_EMPTY}/"
printf 'Name\tCompleteness\tContamination\tContig_N50\tGenome_Size\tTotal_Coding_Sequences\n' \
    > "${BS_EMPTY}/coassembly_semibin_quality_report.tsv"
NEXT_WORKDIR="${BS_EMPTY}"
expect_err "bin_summary: header-only quality with classified bins fails" "ERROR: all quality reports are empty - no bins were assessed" bin_summary.py

# No refined bin at all: header-only quality and taxonomy, no depth files
# (the bin depth step is skipped). Warn and write a header-only summary
BS_NOBINS="${WORK}/bin_summary_nobins"
mkdir -p "${BS_NOBINS}"
printf 'Name\tCompleteness\tContamination\tContig_N50\tGenome_Size\tTotal_Coding_Sequences\n' \
    > "${BS_NOBINS}/coassembly_binette_quality_report.tsv"
printf 'user_genome\tclassification\n' > "${BS_NOBINS}/coassembly_gtdbtk_bac120.tsv"
: > "${BS_NOBINS}/coassembly_gtdbtk_ar53.tsv"
NEXT_WORKDIR="${BS_NOBINS}"
expect_pass "bin_summary: no refined bins warns and succeeds" bin_summary.py
check_grep "bin_summary: warning names the empty input" "../bin_summary_nobins.log" "WARNING: all quality reports and GTDB-Tk summaries are empty"
check_grep "bin_summary: header-only summary written" "Bin_summary.csv" \
    "^Name,Completeness,Contamination,Contig_N50,Genome_Size,Total_Coding_Sequences,Total_contigs,Domain,Phylum,Class,Order,Family,Genus,Species$"

BS_NONE="${WORK}/bin_summary_none"
mkdir -p "${BS_NONE}"
printf 'user_genome\tclassification\n' > "${BS_NONE}/coassembly_gtdbtk_bac120.tsv"
NEXT_WORKDIR="${BS_NONE}"
expect_err "bin_summary: no quality file still fails" "ERROR: No quality report files found (*quality_report.tsv)" bin_summary.py

#
# rgi_report.py (RGI_REPORT; roadmap Phase 41a, RX9): classes separated by ';' and by '; ' are one category each; a
# table that cannot be read, or is not an rgi bwt table, stops the script (it was skipped with exit 0). The summary
# CSV, the cutoffs and the placeholder tables are covered by tests/modules/rgi_report.nf.test
#
echo "--- rgi_report.py ---"
RGR_WORK="${WORK}/rgi_report"
mkdir -p "${RGR_WORK}"
printf 'ARO Term\tARO Accession\tPercent Coverage\nA\t3000001\t100\nB\t3000002\t99\nC\t3000003\t98\nD\t3000004\t10\n' \
    > "${RGR_WORK}/lake_rgi_bwt.allele_mapping_data.txt"
printf 'ARO Term\tARO Accession\tAll Mapped Reads\tAMR Gene Family\tDrug Class\tResistance Mechanism\nA\t3000001\t5\tfam1\tpenam; cephalosporin\tefflux; inactivation\nB\t3000002\t4\tfam1\tcephalosporin;penam\tinactivation\nC\t3000003\t3\tfam2\tpenam\tefflux\nD\t3000004\t2\tfam3\tmacrolide\tefflux\n' \
    > "${RGR_WORK}/lake_rgi_bwt.gene_mapping_data.txt"
NEXT_WORKDIR="${RGR_WORK}"
expect_pass "rgi_report: a table with '; ' and ';' lists" rgi_report.py 80
check_grep "rgi_report: summary row" "RGI_summary_report.csv" "^lake,4,14,4,3,3,12,3,2$"
check_grep "rgi_report: each drug class is one category" "../rgi_report.log" "^Drug classes: penam (3), cephalosporin (2)$"
check_grep "rgi_report: each mechanism is one category" "../rgi_report.log" \
    "^Resistance mechanisms: \(efflux (2), inactivation (2)\|inactivation (2), efflux (2)\)$"
check_file "rgi_report: drug class figure" "RGI_drug_class_profile.png"
for f in allele gene; do
    RGR_BAD="${WORK}/rgi_report_unreadable_${f}"
    mkdir -p "${RGR_BAD}"
    cp "${RGR_WORK}"/*.txt "${RGR_BAD}/"
    : > "${RGR_BAD}/pond_rgi_bwt.${f}_mapping_data.txt"
    NEXT_WORKDIR="${RGR_BAD}"
    expect_err "rgi_report: an empty ${f} table stops it" \
        "ERROR: pond_rgi_bwt.${f}_mapping_data.txt cannot be read as an rgi bwt table" rgi_report.py 80
    printf 'a\tb\n1\t2\n' > "${RGR_BAD}/pond_rgi_bwt.${f}_mapping_data.txt"
    NEXT_WORKDIR="${RGR_BAD}"
    expect_err "rgi_report: a ${f} table without the ARO columns stops it" "(not an rgi bwt table?)" rgi_report.py 80
done

#
# kmarvel_report.py — real K-MARVEL tables (tests/data/kmarvel: sampleA with
# two ARGs, sampleB header-only); the zero-ARG sample must stay as an
# all-zero column.
#
echo "--- kmarvel_report.py ---"
KM_WORK="${WORK}/kmarvel_report"
mkdir -p "${KM_WORK}"
cp "${REPO_DIR}"/tests/data/kmarvel/sample{A,B}_kmarvel.tsv "${KM_WORK}/"
NEXT_WORKDIR="${KM_WORK}"
expect_pass "kmarvel_report: ARG and zero-ARG samples merged" kmarvel_report.py \
    sampleA_kmarvel.tsv sampleB_kmarvel.tsv
check_grep "kmarvel_report: matrix keeps the zero-ARG sample column" \
    "KMARVEL_supporting_reads_matrix.tsv" "^aro_id	aro_full_name	sampleA	sampleB$"
check_grep "kmarvel_report: supporting reads per ARG and sample" \
    "KMARVEL_supporting_reads_matrix.tsv" "^ARO:3000980	TEM-117	60	0$"
check_grep "kmarvel_report: read pairs summed per AMR gene family" \
    "KMARVEL_gene_family_matrix.tsv" "^TEM beta-lactamase	60	0$"
check_grep "kmarvel_report: multi-class ARG counted once per drug class" \
    "KMARVEL_drug_class_matrix.tsv" "^cephalosporin	2	0$"
check_file "kmarvel_report: long table created" "KMARVEL_summary_long.tsv"
NEXT_WORKDIR="${KM_WORK}"
expect_pass "kmarvel_report: only zero-ARG samples still reports" kmarvel_report.py sampleB_kmarvel.tsv
check_grep "kmarvel_report: empty matrix keeps the sample header" \
    "KMARVEL_supporting_reads_matrix.tsv" "^aro_id	aro_full_name	sampleB$"
check_grep "kmarvel_report: empty gene-family matrix keeps the sample header" \
    "KMARVEL_gene_family_matrix.tsv" "^gene_family	sampleB$"
expect_err "kmarvel_report: no input tables fails" "ERROR: no K-MARVEL tables given" kmarvel_report.py
KM_BAD="${WORK}/kmarvel_report_bad"
mkdir -p "${KM_BAD}"
cut -f1-5 "${REPO_DIR}/tests/data/kmarvel/sampleA_kmarvel.tsv" > "${KM_BAD}/s1_kmarvel.tsv"
NEXT_WORKDIR="${KM_BAD}"
expect_err "kmarvel_report: table without the K-MARVEL columns fails" "ERROR: s1_kmarvel.tsv lacks columns: model" kmarvel_report.py s1_kmarvel.tsv

#
# args_oap_report.py — ARGs-OAP 4.0.0 stage two rows (tests/data/args_oap:
# sampleA with 12 SARG hits, two from its singletons; sampleB metadata.txt
# only). A sample is its pairs plus singletons, normalised over both: tetA(48)
# 4 reads, 0.548105 copies / 16 cells.
#
echo "--- args_oap_report.py ---"
AO_WORK="${WORK}/args_oap_report"
mkdir -p "${AO_WORK}"
cp -r "${REPO_DIR}"/tests/data/args_oap/sample{A,B}_args_oap "${AO_WORK}/"
mkdir -p "${AO_WORK}/sampleC_args_oap"
# stage two stops without tables when a sample has no 16S or cells
printf 'sample\tnRead\tn16S\tnCell\nsampleC_tmp_reads\t2000\t0.0\t0.0\n' > "${AO_WORK}/sampleC_args_oap/metadata.txt"
NEXT_WORKDIR="${AO_WORK}"
expect_pass "args_oap_report: samples with, without and with unnormalisable SARG hits" args_oap_report.py \
    sampleA_args_oap sampleB_args_oap sampleC_args_oap
check_grep "args_oap_report: pairs and singletons summed per sample" \
    "args_oap_cells.tsv" "^sampleA	120000	32.0	16.0	9.0	ok$"
check_grep "args_oap_report: no SARG hit" "args_oap_cells.tsv" "^sampleB	4000	1.0	0.5	0.0	no_sarg_hit$"
check_grep "args_oap_report: no 16S or cells" "args_oap_cells.tsv" "^sampleC	2000	0.0	0.0	0.0	not_normalised$"
check_grep "args_oap_report: type level over pairs and singletons" \
    "args_oap_long.tsv" "^sampleA	type	tetracycline			4.0	0.548104956268221[0-9]*	0.03425655976676[0-9]*	0.0171282798833[0-9]*	33.33333"
check_grep "args_oap_report: 1/3-weighted reads of a multi-component reference" \
    "args_oap_long.tsv" "^sampleA	subtype	multidrug	multidrug__adeF		1.0	"
check_grep "args_oap_report: gene level keeps type and subtype" \
    "args_oap_long.tsv" "^sampleA	gene	polymyxin	polymyxin__rosB	ZP_04612557	0.5	"
if grep -q "^sample[BC]	" "${AO_WORK}/args_oap_long.tsv"; then
    echo "✗ args_oap_report: samples without hits have no SARG rows"; FAIL=$((FAIL + 1))
else
    echo "✓ args_oap_report: samples without hits have no SARG rows"; PASS=$((PASS + 1))
fi
# ARGS_OAP's stage_two_status.txt decides, not the summed counts: summed pairs + singletons can be non-zero
# while no single ARGs-OAP row had reads, 16S and cells (stage two skipped)
AO_MARK="${WORK}/args_oap_report_marker"
mkdir -p "${AO_MARK}/sampleF_args_oap"
printf 'sample\tnRead\tn16S\tnCell\nsampleF_tmp_reads\t2000\t0.0\t0.4\nsampleF_tmp_reads_S\t100\t0.1\t0.0\n' \
    > "${AO_MARK}/sampleF_args_oap/metadata.txt"
echo not_normalised > "${AO_MARK}/sampleF_args_oap/stage_two_status.txt"
NEXT_WORKDIR="${AO_MARK}"
expect_pass "args_oap_report: stage two status taken from ARGS_OAP" args_oap_report.py sampleF_args_oap
check_grep "args_oap_report: marker overrides the summed counts" "args_oap_cells.tsv" "^sampleF	2100	0.1	0.4	0.0	not_normalised$"
echo maybe > "${AO_MARK}/sampleF_args_oap/stage_two_status.txt"
NEXT_WORKDIR="${AO_MARK}"
expect_err "args_oap_report: an unknown stage two status fails" "stage_two_status.txt: unknown status 'maybe'" args_oap_report.py sampleF_args_oap
# a zero-byte blastout.filtered.txt is no hits, as a missing one: no traceback (roadmap Phase 38a, RW7; review W6-03)
AO_ZERO="${WORK}/args_oap_report_zero"
mkdir -p "${AO_ZERO}/sampleG_args_oap"
cp "${REPO_DIR}/tests/data/args_oap/sampleB_args_oap/metadata.txt" "${AO_ZERO}/sampleG_args_oap/"
sed -i 's/^sampleB/sampleG/' "${AO_ZERO}/sampleG_args_oap/metadata.txt"
: > "${AO_ZERO}/sampleG_args_oap/blastout.filtered.txt"
echo no_sarg_hit > "${AO_ZERO}/sampleG_args_oap/stage_two_status.txt"
NEXT_WORKDIR="${AO_ZERO}"
expect_pass "args_oap_report: a zero-byte hits file is no hits" args_oap_report.py sampleG_args_oap
check_grep "args_oap_report: zero-byte hits file, sample no_sarg_hit" "args_oap_cells.tsv" "	no_sarg_hit$"
if [ "$(wc -l < "${AO_ZERO}/args_oap_long.tsv")" -eq 1 ]; then
    echo "✓ args_oap_report: zero-byte hits file, header-only long table"; PASS=$((PASS + 1))
else
    echo "✗ args_oap_report: zero-byte hits file, header-only long table"; FAIL=$((FAIL + 1))
fi
AO_BAD="${WORK}/args_oap_report_bad"
mkdir -p "${AO_BAD}/sampleD_args_oap" "${AO_BAD}/sampleE_out"
NEXT_WORKDIR="${AO_BAD}"
expect_err "args_oap_report: a directory without metadata.txt fails" "ERROR: sampleD_args_oap/metadata.txt not found" args_oap_report.py sampleD_args_oap
NEXT_WORKDIR="${AO_BAD}"
expect_err "args_oap_report: a directory not named <sample>_args_oap fails" "ERROR: sampleE_out is not a <sample>_args_oap directory" args_oap_report.py sampleE_out

#
# blobplot.py / arg_blobplot.py: one figure per assembly in the shared style (roadmap Phase 11d), each as PDF, SVG
# and PNG with its plotted values as CSV. Fixtures are cut from a real T9 run (BlobTools 1.1.1 table,
# ARG_CONTIG_LEVEL_REPORT output).
#
echo "--- blobplot.py / arg_blobplot.py ---"
RUN_IMG="${REPORT_IMG}"
BP_WORK="${WORK}/blobplot"
mkdir -p "${BP_WORK}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" "${BP_WORK}/"
# an assembly whose table has its header and no contig
head -n 11 "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
    > "${BP_WORK}/empty_asm_Blob_table.empty_asm.blobDB.table.txt"
NEXT_WORKDIR="${BP_WORK}"
expect_pass "blobplot: real BlobTools table plotted" blobplot.py
check_grep "blobplot: an assembly with no contigs gets a placeholder" "../blobplot.log" "empty_asm_Phylum_blob_plot: no contigs"
check_file "blobplot: empty_asm_Phylum_blob_plot.pdf written" "empty_asm_Phylum_blob_plot.pdf"
for ext in pdf svg png csv; do
    check_file "blobplot: test_sample2_Phylum_blob_plot.${ext} written" "test_sample2_Phylum_blob_plot.${ext}"
done
check_grep "blobplot: every contig of the table (28) plotted" "../blobplot.log" "test_sample2_Phylum_blob_plot: 28 contigs"
ABP_WORK="${WORK}/arg_blobplot"
mkdir -p "${ABP_WORK}"
cp "${REPO_DIR}/tests/data/reports/Contig_tax_and_arg_prediction.tsv" "${ABP_WORK}/"
# a second ARG hit on k141_29 (beta-lactam) in another class: the contig is one point, 'multiple classes'
awk -F'\t' 'BEGIN{OFS="\t"} {print} $2 == "k141_29" {$15 = "MEXF"; $16 = "MLS"; print}' \
    "${REPO_DIR}/tests/data/reports/Contig_tax_and_arg_prediction.tsv" > "${ABP_WORK}/Contig_tax_and_arg_prediction.tsv"
NEXT_WORKDIR="${ABP_WORK}"
expect_pass "arg_blobplot: contig ARG table plotted" arg_blobplot.py
for ext in pdf svg png csv; do
    check_file "arg_blobplot: test_sample1_ARG_blob_plot.${ext} written" "test_sample1_ARG_blob_plot.${ext}"
done
# 8 ARG rows on 7 contigs (the 33 contigs without an ARG are left out); classes ranked by contigs, names as
# DeepARG writes them (MLS, not Mls)
check_grep "arg_blobplot: one point per ARG-carrying contig, a two-class contig is 'multiple classes'" \
    "../arg_blobplot.log" \
    "test_sample1_ARG_blob_plot: 7 ARG-carrying contigs, classes shown: multidrug, aminoglycoside, beta-lactam, fosmidomycin, tetracycline, multiple classes$"
check_grep "arg_blobplot: the two classes of the contig in the source data" "test_sample1_ARG_blob_plot.csv" \
    "^k141_29,.*,MLS;beta-lactam,multiple classes,test_sample1$"
# a contig with an AMRFinderPlus AMR call and no DeepARG hit is ARG-carrying too, as in the ARG-bearing contig set;
# one only RGI calls is not (roadmap Phase 38a, RW5; review W6-10; Phase 34b decision)
ABP_AMR="${WORK}/arg_blobplot_amr"
mkdir -p "${ABP_AMR}"
python3 - "${REPO_DIR}/tests/data/reports/Contig_tax_and_arg_prediction.tsv" "${ABP_AMR}/Contig_tax_and_arg_prediction.tsv" <<'PYEOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
cols = list(rows[0]) + ["amrfinderplus_symbol", "amrfinderplus_class", "rgi_best_hit_aro"]
for r in rows:
    r.update(amrfinderplus_symbol="", amrfinderplus_class="", rgi_best_hit_aro="")
    if (r["Sample"], r["contig_name"]) == ("test_sample2", "k141_0"):  # AMRFinderPlus only
        r.update(amrfinderplus_symbol="blaTEM-1", amrfinderplus_class="BETA-LACTAM")
    if (r["Sample"], r["contig_name"]) == ("test_sample2", "k141_820"):  # RGI only: not drawn
        r.update(rgi_best_hit_aro="TEM-1")
    if (r["Sample"], r["contig_name"]) == ("test_sample1", "k141_29"):  # both: DeepARG's class
        r.update(amrfinderplus_symbol="blaTEM-1", amrfinderplus_class="BETA-LACTAM")
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
PYEOF
NEXT_WORKDIR="${ABP_AMR}"
expect_pass "arg_blobplot: a table with AMRFinderPlus and RGI columns" arg_blobplot.py
check_grep "arg_blobplot: DeepARG's contigs and classes as without AMRFinderPlus" "../arg_blobplot_amr.log" \
    "test_sample1_ARG_blob_plot: 7 ARG-carrying contigs, classes shown: beta-lactam, multidrug, aminoglycoside, fosmidomycin, tetracycline$"
check_grep "arg_blobplot: an AMRFinderPlus-only contig is drawn, an RGI-only one is not" "../arg_blobplot_amr.log" \
    "test_sample2_ARG_blob_plot: 1 ARG-carrying contigs, classes shown: AMRFinderPlus call only$"
check_grep "arg_blobplot: the AMRFinderPlus gene and class in the source data" "test_sample2_ARG_blob_plot.csv" \
    "^k141_0,.*,blaTEM-1,BETA-LACTAM,AMRFinderPlus call only,test_sample2$"

#
# arg_contig_level_report.py: the contig table is written tab-separated, as
# its .tsv name says (it was comma-separated). Inputs: the real BlobTools
# table above (length, GC, coverage), a Metabuli classifications file for its
# contigs (lines in Metabuli 1.2.0's --lineage 1 format, trailing tab
# included: species, genus, a virus and an unclassified contig) and a
# synthetic DeepARG mapping file (DeepARG 1.0.4 header, one acrA hit on
# contig k141_0, values taken from a real test_sample1 hit).
#
echo "--- arg_contig_level_report.py ---"
ACR_WORK="${WORK}/arg_contig_level_report"
mkdir -p "${ACR_WORK}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
   "${REPO_DIR}/tests/data/reports/test_sample2_classifications.tsv" \
   "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" "${ACR_WORK}/"
NEXT_WORKDIR="${ACR_WORK}"
expect_pass "arg_contig_level_report: BlobTools, Metabuli and DeepARG tables joined" arg_contig_level_report.py
check_grep "arg_contig_level_report: tab-separated header with Metabuli's seven ranks" "Contig_tax_and_arg_prediction.tsv" \
    "^Sample	contig_name	gene_id	contig_length	GC	coverage	superkingdom	phylum	class	order	family	genus	species	taxonomy_rank	taxonomy_score	ARG_gene	.*	counts$"
check_grep "arg_contig_level_report: ARG joined to its contig, ranks from the lineage" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	1196	0.4005	3.7229	Bacteria	Pseudomonadota	Gammaproteobacteria	Moraxellales	Moraxellaceae	Acinetobacter	Acinetobacter baumannii	species	0.95811	ACRA	multidrug	"
check_grep "arg_contig_level_report: genus-level call leaves species empty" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_820		1015	0.4138	1.9009	Bacteria	.*	Acinetobacter		genus	0.412783							$"
check_grep "arg_contig_level_report: Viruses (acellular root) is the superkingdom" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_231	[^	]*	[^	]*	[^	]*	[^	]*	Viruses	Uroviricota	Caudoviricetes	Crassvirales	Suoliviridae	Cohcovirus		genus	"
check_grep "arg_contig_level_report: unclassified contig kept with empty ranks" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_456		[^	]*	[^	]*	[^	]*								unclassified	0.0	"
# Roadmap Phase 41a, RX10: DeepARG's names were read with pandas' own types, so an ARG called 0123 came out as 123
# and a class called NA came out blank
ACR_TXT="${WORK}/arg_contig_level_report_text_names"
mkdir -p "${ACR_TXT}"
cp "${ACR_WORK}"/*.blobDB.table.txt "${ACR_WORK}"/*_classifications.tsv "${ACR_TXT}/"
awk -F '\t' -v OFS='\t' 'NR > 1 { $1 = "0123"; $5 = "NA" } { print }' \
    "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" \
    > "${ACR_TXT}/test_sample2_contigs_deep_arg.out.mapping.ARG"
NEXT_WORKDIR="${ACR_TXT}"
expect_pass "arg_contig_level_report: DeepARG names that read as a number or a missing value" arg_contig_level_report.py
check_grep "arg_contig_level_report: they stay text" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	.*	0123	NA	YP_002269113"
ACR_NOTAX="${WORK}/arg_contig_level_report_notax"
mkdir -p "${ACR_NOTAX}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
   "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" "${ACR_NOTAX}/"
NEXT_WORKDIR="${ACR_NOTAX}"
expect_err "arg_contig_level_report: no Metabuli file fails" "ERROR: No Metabuli files found (*_classifications.tsv)" arg_contig_level_report.py
# An assembly whose contigs give Pyrodigal no gene (roadmap Phase 29, CL5;
# design doc Q24): DEEPARG_CONTIGS writes DeepARG's header row alone, and the
# report still lists the contigs, with empty ARG columns
ACR_NOARG="${WORK}/arg_contig_level_report_noarg"
mkdir -p "${ACR_NOARG}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
   "${REPO_DIR}/tests/data/reports/test_sample2_classifications.tsv" "${ACR_NOARG}/"
head -1 "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" \
    > "${ACR_NOARG}/test_sample2_contigs_deep_arg.out.mapping.ARG"
NEXT_WORKDIR="${ACR_NOARG}"
expect_pass "arg_contig_level_report: header-only DeepARG table (no gene called)" arg_contig_level_report.py
check_grep "arg_contig_level_report: header-only DeepARG table keeps the header" "Contig_tax_and_arg_prediction.tsv" \
    "^Sample	contig_name	gene_id	contig_length	GC	coverage	superkingdom	.*	ARG_gene	.*	counts$"
check_grep "arg_contig_level_report: header-only DeepARG table keeps the contigs, ARG columns empty" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0		1196	0.4005	3.7229	Bacteria	.*	species	0.95811							$"

#
# bin_contig_labels.py + the report's bin columns (Phase 9b, L5 a): contig ->
# refined bin (from the bins alone); a contig in two bins counts once (first
# bin, warning); a bins dir with only a marker gives a header. The report adds
# the bin's GTDB-Tk string, untouched, from <sample>_gtdbtk_*.tsv; a bin
# GTDB-Tk has no row for keeps an empty classification.
#
echo "--- bin_contig_labels.py ---"
BCL_WORK="${WORK}/bin_contig_labels"
mkdir -p "${BCL_WORK}/test_sample2_binette_bins" "${BCL_WORK}/empty_bins"
printf ">k141_0 flag=1\nACGT\n>k141_820\nACGT\n" > "${BCL_WORK}/test_sample2_binette_bins/binette_bin1.fa"
printf ">k141_231\nACGT\n>k141_0\nACGT\n" > "${BCL_WORK}/test_sample2_binette_bins/binette_bin2.fa"
touch "${BCL_WORK}/empty_bins/SKIPPED.txt"
printf "user_genome\tclassification\tclosest_genome_reference\nbinette_bin1\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Moraxellaceae;g__Acinetobacter;s__Acinetobacter baumannii\tGCF_009035845.1\n" \
    > "${BCL_WORK}/test_sample2_gtdbtk_bac120.tsv"
printf "user_genome\tclassification\n" > "${BCL_WORK}/test_sample2_gtdbtk_ar53.tsv"
NEXT_WORKDIR="${BCL_WORK}"
expect_pass "bin_contig_labels: contig to bin table" bin_contig_labels.py test_sample2 test_sample2_binette_bins
check_grep "bin_contig_labels: header" "test_sample2_contig_bins.tsv" "^contig	bin$"
check_grep "bin_contig_labels: contig in its bin" "test_sample2_contig_bins.tsv" "^k141_0	binette_bin1$"
check_grep "bin_contig_labels: second bin" "test_sample2_contig_bins.tsv" "^k141_231	binette_bin2$"
check_grep "bin_contig_labels: contig in two bins warned" "../bin_contig_labels.log" "contig k141_0 of bin binette_bin2 is already in bin binette_bin1"
if [ "$(grep -c '^k141_0	' "${BCL_WORK}/test_sample2_contig_bins.tsv")" = "1" ]; then
    echo "✓ bin_contig_labels: a shared contig counts once"; PASS=$((PASS + 1))
else
    echo "✗ bin_contig_labels: a shared contig counts once"; FAIL=$((FAIL + 1))
fi
NEXT_WORKDIR="${BCL_WORK}"
expect_pass "bin_contig_labels: marker-only bins dir" bin_contig_labels.py sampleempty empty_bins
if [ "$(cat "${BCL_WORK}/sampleempty_contig_bins.tsv")" = "contig	bin" ]; then
    echo "✓ bin_contig_labels: marker-only bins dir gives a header-only table"; PASS=$((PASS + 1))
else
    echo "✗ bin_contig_labels: marker-only bins dir gives a header-only table"; FAIL=$((FAIL + 1))
fi
NEXT_WORKDIR="${BCL_WORK}"
expect_err "bin_contig_labels: missing bins dir argument fails" "usage: bin_contig_labels.py <sample> <bins dir>" bin_contig_labels.py test_sample2
ACB_WORK="${WORK}/arg_contig_level_report_bins"
mkdir -p "${ACB_WORK}"
cp "${ACR_WORK}"/test_sample2_* "${BCL_WORK}/test_sample2_contig_bins.tsv" "${BCL_WORK}"/test_sample2_gtdbtk_*.tsv "${ACB_WORK}/"
rm -f "${ACB_WORK}/Contig_tax_and_arg_prediction.tsv"
NEXT_WORKDIR="${ACB_WORK}"
expect_pass "arg_contig_level_report: with bin tables" arg_contig_level_report.py
check_grep "arg_contig_level_report: bin columns after the NCBI ranks" "Contig_tax_and_arg_prediction.tsv" \
    "^Sample	contig_name	gene_id	contig_length	GC	coverage	superkingdom	phylum	class	order	family	genus	species	taxonomy_rank	taxonomy_score	bin	bin_gtdb_classification	ARG_gene	"
check_grep "arg_contig_level_report: binned contig keeps its Metabuli ranks and gets the GTDB string" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	Acinetobacter baumannii	species	0.95811	binette_bin1	d__Bacteria;.*;s__Acinetobacter baumannii	ACRA	"
check_grep "arg_contig_level_report: unbinned contig has empty bin columns" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_456	.*	unclassified	0.0			"
check_grep "arg_contig_level_report: bin without a GTDB-Tk row keeps an empty classification" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_231	.*	genus	0.334152	binette_bin2		"

#
# bin_arg_split.py (Phase 9b, M8): DEEPARG_CONTIGS' hits and the assembly's
# Pyrodigal proteins split by bin (the contig table of bin_contig_labels.py
# above) into ARG_FASTA_FORMATTER's per-bin layout; a bin without hits gets a
# header-only .mapping.ARG; genes of unbinned contigs are dropped.
#
echo "--- bin_arg_split.py ---"
BAS_WORK="${WORK}/bin_arg_split"
mkdir -p "${BAS_WORK}"
cp "${BCL_WORK}/test_sample2_contig_bins.tsv" "${BAS_WORK}/"
printf ">k141_0_1 # 1 # 397 # 1 # ID=k141_0_1\nMKAA\n>k141_0_2 # 1000 # 1150 # 1\nMKCC\n>k141_820_1 # 10 # 300 # 1\nMKDD\n>k141_231_1 # 10 # 300 # -1\nMKEE\n>k141_456_1 # 5 # 200 # 1\nMKFF\n" \
    | gzip > "${BAS_WORK}/test_sample2.faa.gz"
{
    cat "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG"
    printf "TETM\t1\t50\tk141_456_1\ttetracycline\tX|FEATURES|tetM|tetracycline|tetM\t0.99\t99.0\t50\t100.0\t1e-20\t1\n"
} > "${BAS_WORK}/test_sample2_contigs_deep_arg.out.mapping.ARG"
NEXT_WORKDIR="${BAS_WORK}"
expect_pass "bin_arg_split: hits and proteins split by bin" bin_arg_split.py test_sample2 test_sample2_contig_bins.tsv \
    test_sample2.faa.gz test_sample2_contigs_deep_arg.out.mapping.ARG
check_file "bin_arg_split: bin1 proteins" "test_sample2_bins_proteins/test_sample2_binette_bin1_proteins.faa"
check_file "bin_arg_split: bin2 proteins" "test_sample2_bins_proteins/test_sample2_binette_bin2_proteins.faa"
check_grep "bin_arg_split: bin1 holds its contigs' proteins with Pyrodigal's headers" \
    "test_sample2_bins_proteins/test_sample2_binette_bin1_proteins.faa" "^>k141_820_1 # 10 # 300 # 1$"
check_grep "bin_arg_split: bin1's ACRA hit with DeepARG's header" \
    "test_sample2_deeparg_results/test_sample2_binette_bin1_deep_arg.out.mapping.ARG" "^ACRA	1	397	k141_0_1	multidrug	"
if [ "$(cat "${BAS_WORK}/test_sample2_deeparg_results/test_sample2_binette_bin2_deep_arg.out.mapping.ARG")" = \
     "$(head -1 "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG")" ]; then
    echo "✓ bin_arg_split: a bin without hits gets the header only"; PASS=$((PASS + 1))
else
    echo "✗ bin_arg_split: a bin without hits gets the header only"; FAIL=$((FAIL + 1))
fi
if ! grep -rq "k141_456" "${BAS_WORK}/test_sample2_bins_proteins" "${BAS_WORK}/test_sample2_deeparg_results"; then
    echo "✓ bin_arg_split: genes of unbinned contigs are dropped"; PASS=$((PASS + 1))
else
    echo "✗ bin_arg_split: genes of unbinned contigs are dropped"; FAIL=$((FAIL + 1))
fi
NEXT_WORKDIR="${BAS_WORK}"
expect_err "bin_arg_split: a file that is not a DeepARG table fails" "has no read_id column (not a DeepARG .mapping.ARG file)" bin_arg_split.py test_sampleX \
    test_sample2_contig_bins.tsv test_sample2.faa.gz test_sample2_contig_bins.tsv
# Roadmap Phase 41a, RX8: a blank line in DeepARG's table is skipped (IndexError before)
BAS_BLANK="${WORK}/bin_arg_split_blank"
mkdir -p "${BAS_BLANK}"
cp "${BAS_WORK}/test_sample2_contig_bins.tsv" "${BAS_WORK}/test_sample2.faa.gz" "${BAS_BLANK}/"
{
    cat "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG"
    printf '\n'
} > "${BAS_BLANK}/test_sample2_contigs_deep_arg.out.mapping.ARG"
NEXT_WORKDIR="${BAS_BLANK}"
expect_pass "bin_arg_split: a blank line in the DeepARG table is skipped" bin_arg_split.py test_sample2 \
    test_sample2_contig_bins.tsv test_sample2.faa.gz test_sample2_contigs_deep_arg.out.mapping.ARG
check_grep "bin_arg_split: the hit before the blank line is kept" \
    "test_sample2_deeparg_results/test_sample2_binette_bin1_deep_arg.out.mapping.ARG" "^ACRA	1	397	k141_0_1	multidrug	"

#
# extract_sequences.py (ARG_FASTA_FORMATTER; roadmap Phase 41a, RX8): one record per hit protein, columns split on tabs
# only, the header of a protein with two hits names the first, a rerun writes the same file, inputs stay as they are
#
echo "--- extract_sequences.py ---"
XS_WORK="${WORK}/extract_sequences"
mkdir -p "${XS_WORK}/in"
printf '>g_1 # 1 # 9 # 1\nMK\nAA\n>g_2 # 1 # 9 # 1\nMKCC\n>g_3\nMKDD\n>g_4\nMKEE\n' > "${XS_WORK}/in/s_bin1_proteins.faa"
printf '#ARG\tquery-start\tquery-end\tread_id\tpredicted_ARG-class\tbest-hit\nNA\t1\t4\tg_1\tmulti drug\tx y\n\nTETM\t1\t4\tg_3\ttetracycline\tz\nTETO\t1\t4\tg_3\tother\tz\nVANB\t1\t4\tg_2\tglycopeptide\tw\n' \
    > "${XS_WORK}/in/s_bin1_deep_arg.out.mapping.ARG"
XS_SUM=$(cat "${XS_WORK}"/in/* | md5sum)
for run in first second; do
    NEXT_WORKDIR="${XS_WORK}"
    expect_pass "extract_sequences: ${run} run" extract_sequences.py in/s_bin1_proteins.faa in/s_bin1_deep_arg.out.mapping.ARG
done
if [ "$(cat "${XS_WORK}/s_bin1_ARGs.faa")" = ">g_1_from_s_bin1_gene_NA_ARG_class_multi_drug
MKAA
>g_2_from_s_bin1_gene_VANB_ARG_class_glycopeptide
MKCC
>g_3_from_s_bin1_gene_TETM_ARG_class_tetracycline
MKDD" ] && [ "$(cat "${XS_WORK}"/in/* | md5sum)" = "${XS_SUM}" ]; then
    echo "✓ extract_sequences: records, headers and unchanged inputs"; PASS=$((PASS + 1))
else
    echo "✗ extract_sequences: records, headers and unchanged inputs"; cat "${XS_WORK}/s_bin1_ARGs.faa" || true; FAIL=$((FAIL + 1))
fi
head -1 "${XS_WORK}/in/s_bin1_deep_arg.out.mapping.ARG" > "${XS_WORK}/in/s_bin2_deep_arg.out.mapping.ARG"
cp "${XS_WORK}/in/s_bin1_proteins.faa" "${XS_WORK}/in/s_bin2_proteins.faa"
NEXT_WORKDIR="${XS_WORK}"
expect_pass "extract_sequences: a bin without hits" extract_sequences.py in/s_bin2_proteins.faa in/s_bin2_deep_arg.out.mapping.ARG
if [ ! -e "${XS_WORK}/s_bin2_ARGs.faa" ]; then
    echo "✓ extract_sequences: a bin without hits writes no file"; PASS=$((PASS + 1))
else
    echo "✗ extract_sequences: a bin without hits writes no file"; FAIL=$((FAIL + 1))
fi
NEXT_WORKDIR="${XS_WORK}"
expect_err "extract_sequences: a file that is not a DeepARG table fails" "(not a DeepARG .mapping.ARG file)" \
    extract_sequences.py in/s_bin1_proteins.faa in/s_bin1_proteins.faa

# An assembly whose contigs give Pyrodigal no gene (roadmap Phase 29, CL5;
# design doc Q24): an empty FAA and DeepARG's header row alone give every bin
# an empty protein file and a header-only table
BAS_NOGENE="${WORK}/bin_arg_split_nogene"
mkdir -p "${BAS_NOGENE}"
cp "${BCL_WORK}/test_sample2_contig_bins.tsv" "${BAS_NOGENE}/"
printf "" | gzip > "${BAS_NOGENE}/test_sample2.faa.gz"
head -1 "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" \
    > "${BAS_NOGENE}/test_sample2_contigs_deep_arg.out.mapping.ARG"
NEXT_WORKDIR="${BAS_NOGENE}"
expect_pass "bin_arg_split: empty FAA and header-only DeepARG table" bin_arg_split.py test_sample2 test_sample2_contig_bins.tsv \
    test_sample2.faa.gz test_sample2_contigs_deep_arg.out.mapping.ARG
if [ ! -s "${BAS_NOGENE}/test_sample2_bins_proteins/test_sample2_binette_bin1_proteins.faa" ] && \
   [ "$(cat "${BAS_NOGENE}/test_sample2_deeparg_results/test_sample2_binette_bin1_deep_arg.out.mapping.ARG")" = \
     "$(head -1 "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG")" ]; then
    echo "✓ bin_arg_split: no gene: empty bin proteins, header-only bin tables"; PASS=$((PASS + 1))
else
    echo "✗ bin_arg_split: no gene: empty bin proteins, header-only bin tables"; FAIL=$((FAIL + 1))
fi

#
# arg_contig_level_report.py with geNomad (Phase 9b, L6 d): synthetic geNomad
# 1.13.0 summaries (real column layout) for three contigs: k141_820 a plasmid
# (MOBQ), k141_231 a virus, k141_0 a chromosome contig with a provirus at
# 200-900 that overlaps its gene k141_0_1 (1-397) but not k141_0_2
# (1000-1150); gene coordinates from a Pyrodigal-style GFF. Empty geNomad
# files (stub outputs) still give the columns.
#
echo "--- arg_contig_level_report.py (geNomad) ---"
ACG_WORK="${WORK}/arg_contig_level_report_genomad"
mkdir -p "${ACG_WORK}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
   "${REPO_DIR}/tests/data/reports/test_sample2_classifications.tsv" "${ACG_WORK}/"
{
    cat "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG"
    printf "TETM\t1\t50\tk141_0_2\ttetracycline\tX|FEATURES|tetM|tetracycline|tetM\t0.99\t99.0\t50\t100.0\t1e-20\t1\n"
    printf "MEFA\t1\t50\tk141_820_1\tmacrolide-lincosamide-streptogramin\tX|FEATURES|mefA|MLS|mefA\t0.98\t98.0\t50\t100.0\t1e-20\t1\n"
    printf "BCRA\t1\t50\tk141_231_1\tbacitracin\tX|FEATURES|bcrA|bacitracin|bcrA\t0.97\t97.0\t50\t100.0\t1e-20\t1\n"
} > "${ACG_WORK}/test_sample2_contigs_deep_arg.out.mapping.ARG"
printf "seq_name\tchromosome_score\tplasmid_score\tvirus_score\nk141_0\t0.9500\t0.0300\t0.0200\nk141_820\t0.0100\t0.9800\t0.0100\nk141_231\t0.0100\t0.0100\t0.9800\n" \
    > "${ACG_WORK}/test_sample2_filtered_contigs_aggregated_classification.tsv"
printf "seq_name\tlength\ttopology\tn_genes\tgenetic_code\tplasmid_score\tfdr\tn_hallmarks\tmarker_enrichment\tconjugation_genes\tamr_genes\nk141_820\t1015\tNo terminal repeats\t2\t11\t0.9800\tNA\t1\t5.0\tMOBQ\tNA\n" \
    > "${ACG_WORK}/test_sample2_filtered_contigs_plasmid_summary.tsv"
printf "seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\tmarker_enrichment\ttaxonomy\nk141_231\t1018\tNo terminal repeats\tNA\t2\t11\t0.9800\tNA\t2\t6.4\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\nk141_0|provirus_200_900\t701\tProvirus\t200-900\t1\t11\t0.9000\tNA\t1\t3.0\tViruses;Duplodnaviria;;;;;\n" \
    > "${ACG_WORK}/test_sample2_filtered_contigs_virus_summary.tsv"
printf "##gff-version  3\nk141_0\tpyrodigal_v3.7.1\tCDS\t1\t397\t50.0\t+\t0\tID=k141_0_1;partial=10;\nk141_0\tpyrodigal_v3.7.1\tCDS\t1000\t1150\t50.0\t+\t0\tID=k141_0_2;partial=00;\nk141_820\tpyrodigal_v3.7.1\tCDS\t10\t300\t50.0\t+\t0\tID=k141_820_1;\nk141_231\tpyrodigal_v3.7.1\tCDS\t10\t300\t50.0\t-\t0\tID=k141_231_1;\n" \
    | gzip > "${ACG_WORK}/test_sample2.gff.gz"
NEXT_WORKDIR="${ACG_WORK}"
expect_pass "arg_contig_level_report: with geNomad tables" arg_contig_level_report.py
check_grep "arg_contig_level_report: geNomad columns before the ARG columns" "Contig_tax_and_arg_prediction.tsv" \
    "	taxonomy_score	mobile_class	plasmid_score	virus_score	provirus	virus_taxonomy	plasmid_conjugation_genes	ARG_gene	"
check_grep "arg_contig_level_report: ARG gene overlapping a provirus" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	chromosome	0.0300	0.0200	200-900	Viruses;Duplodnaviria;;;;;		ACRA	"
check_grep "arg_contig_level_report: ARG gene outside the provirus" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	chromosome	0.0300	0.0200				TETM	"
check_grep "arg_contig_level_report: plasmid contig with its conjugation genes" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_820	.*	plasmid	0.9800	0.0100			MOBQ	MEFA	"
check_grep "arg_contig_level_report: virus contig with its taxonomy" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_231	.*	virus	0.0100	0.9800		Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;		BCRA	"
check_grep "arg_contig_level_report: contig without a geNomad call is chromosome" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_456	.*	chromosome						"
# An ARG gene on a provirus contig with no GFF row (review R6-07): the run
# goes on, the gene's provirus column stays empty, and stderr names it
ACGM_WORK="${WORK}/arg_contig_level_report_genomad_gff_missing"
mkdir -p "${ACGM_WORK}"
cp "${ACG_WORK}"/test_sample2_* "${ACGM_WORK}/"
rm -f "${ACGM_WORK}/Contig_tax_and_arg_prediction.tsv"
printf "##gff-version  3\nk141_0\tpyrodigal_v3.7.1\tCDS\t1000\t1150\t50.0\t+\t0\tID=k141_0_2;partial=00;\n" \
    | gzip > "${ACGM_WORK}/test_sample2.gff.gz"
NEXT_WORKDIR="${ACGM_WORK}"
expect_pass "arg_contig_level_report: an ARG gene missing from the GFF is reported" arg_contig_level_report.py
if grep -qF "WARNING: test_sample2: 1 ARG gene(s) on provirus contigs have no row in test_sample2.gff.gz, so their provirus overlap is left empty: k141_0_1" "${ACGM_WORK}.log"; then
    echo "✓ arg_contig_level_report: the missing gene is named on stderr"; PASS=$((PASS + 1))
else
    echo "✗ arg_contig_level_report: the missing gene is named on stderr"; tail -3 "${ACGM_WORK}.log" | sed 's/^/    /'; FAIL=$((FAIL + 1))
fi
check_grep "arg_contig_level_report: the missing gene has no provirus" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	chromosome	0.0300	0.0200				ACRA	"
# A Prodigal-form GFF ID (<seqnum>_<n>, ID=1_1) gives the same gene key
# (<contig>_<n>) as Pyrodigal's, as in gff2saf.sh and aggregate_functions.py
ACGP_WORK="${WORK}/arg_contig_level_report_genomad_gff_prodigal"
mkdir -p "${ACGP_WORK}"
cp "${ACG_WORK}"/test_sample2_* "${ACGP_WORK}/"
rm -f "${ACGP_WORK}/Contig_tax_and_arg_prediction.tsv"
printf "##gff-version  3\nk141_0\tProdigal_v2.6.3\tCDS\t1\t397\t50.0\t+\t0\tID=1_1;partial=10;\nk141_0\tProdigal_v2.6.3\tCDS\t1000\t1150\t50.0\t+\t0\tID=1_2;partial=00;\nk141_820\tProdigal_v2.6.3\tCDS\t10\t300\t50.0\t+\t0\tID=2_1;\nk141_231\tProdigal_v2.6.3\tCDS\t10\t300\t50.0\t-\t0\tID=3_1;\n" \
    | gzip > "${ACGP_WORK}/test_sample2.gff.gz"
NEXT_WORKDIR="${ACGP_WORK}"
expect_pass "arg_contig_level_report: Prodigal-form GFF IDs" arg_contig_level_report.py
check_grep "arg_contig_level_report: Prodigal-form ID still finds the provirus overlap" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	chromosome	0.0300	0.0200	200-900	Viruses;Duplodnaviria;;;;;		ACRA	"
ACGE_WORK="${WORK}/arg_contig_level_report_genomad_empty"
mkdir -p "${ACGE_WORK}"
cp "${ACR_WORK}"/test_sample2_* "${ACGE_WORK}/"
rm -f "${ACGE_WORK}/Contig_tax_and_arg_prediction.tsv"
touch "${ACGE_WORK}/test_sample2_filtered_contigs_aggregated_classification.tsv" \
      "${ACGE_WORK}/test_sample2_filtered_contigs_plasmid_summary.tsv" \
      "${ACGE_WORK}/test_sample2_filtered_contigs_virus_summary.tsv"
echo "" | gzip > "${ACGE_WORK}/test_sample2.gff.gz"
NEXT_WORKDIR="${ACGE_WORK}"
expect_pass "arg_contig_level_report: empty geNomad files (stub) still give the columns" arg_contig_level_report.py
check_grep "arg_contig_level_report: empty geNomad files give chromosome" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	chromosome						ACRA	"
# CheckV on geNomad's virus FASTA (--checkv_prediction, roadmap Phase 16 G2): the virus contig k141_231 and the
# provirus region k141_0|provirus_200_900, which ACRA overlaps, get CheckV's columns after geNomad's
ACC_WORK="${WORK}/arg_contig_level_report_checkv"
mkdir -p "${ACC_WORK}"
cp "${ACG_WORK}"/test_sample2_* "${ACG_WORK}/test_sample2.gff.gz" "${ACC_WORK}/"
rm -f "${ACC_WORK}/Contig_tax_and_arg_prediction.tsv"
printf "contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\twarnings\nk141_231\t1018\tNo\tNA\t2\t2\t0\tLow-quality\tGenome-fragment\t3.12\tAAI-based (medium-confidence)\t0.0\t1.0\t\nk141_0|provirus_200_900\t701\tYes\t650\t1\t1\t0\tNot-determined\tGenome-fragment\tNA\tNA\t7.15\t1.0\tno viral genes detected\n" \
    > "${ACC_WORK}/test_sample2_checkv_quality_summary.tsv"
NEXT_WORKDIR="${ACC_WORK}"
expect_pass "arg_contig_level_report: with CheckV quality summaries" arg_contig_level_report.py
check_grep "arg_contig_level_report: CheckV columns after geNomad's" "Contig_tax_and_arg_prediction.tsv" \
    "	plasmid_conjugation_genes	checkv_quality	checkv_completeness	checkv_contamination	checkv_provirus	ARG_gene	"
check_grep "arg_contig_level_report: virus contig gets its CheckV row" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_231	.*	virus	.*	Low-quality	3.12	0.0	No	BCRA	"
check_grep "arg_contig_level_report: ARG gene in a provirus gets the region's CheckV row" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	200-900	.*	Not-determined	NA	7.15	Yes	ACRA	"
check_grep "arg_contig_level_report: ARG gene outside the provirus has no CheckV values" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	.*	chromosome	0.0300	0.0200								TETM	"
check_grep "arg_contig_level_report: plasmid contig has no CheckV values" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_820	.*	MOBQ					MEFA	"
ACCN_WORK="${WORK}/arg_contig_level_report_checkv_no_genomad"
mkdir -p "${ACCN_WORK}"
cp "${ACR_WORK}"/test_sample2_* "${ACC_WORK}/test_sample2_checkv_quality_summary.tsv" "${ACCN_WORK}/"
rm -f "${ACCN_WORK}/Contig_tax_and_arg_prediction.tsv"
NEXT_WORKDIR="${ACCN_WORK}"
expect_err "arg_contig_level_report: CheckV tables without geNomad's fail" "ERROR: CheckV quality summaries but no geNomad tables" arg_contig_level_report.py

# arg_contig_level_report.py with AMRFinderPlus (roadmap Phase 32b, CT1): a
# synthetic combined-mode table (AMRFinderPlus 4.2 header) for the base
# fixtures. k141_0_1 is called by both tools (one row); k141_0_2 only by
# AMRFinderPlus, twice: an allele from the contig sequence (Protein id NA,
# placed on the gene by coordinates) and a BLASTP row, of which the allele is
# kept; a nucleotide call on k141_820 overlaps no gene and keeps its own row
# with an empty gene_id; a STRESS row is left out.
#
echo "--- arg_contig_level_report.py (AMRFinderPlus) ---"
ACA_WORK="${WORK}/arg_contig_level_report_amrfinderplus"
mkdir -p "${ACA_WORK}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
   "${REPO_DIR}/tests/data/reports/test_sample2_classifications.tsv" \
   "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" "${ACA_WORK}/"
AMR_HEADER="Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t%% Coverage of reference\t%% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description\n"
{
    printf "${AMR_HEADER}"
    printf "k141_0_1\tk141_0\t1\t397\t+\tacrF\tmultidrug efflux RND transporter AcrF\tplus\tAMR\tAMR\tEFFLUX\tEFFLUX\tBLASTP\t132\t1034\t12.77\t91.00\t132\tWP_000000001.1\tAcrF\tNA\tNA\n"
    printf "NA\tk141_0\t1010\t1148\t+\tblaMUN-1\tclass A beta-lactamase MUN-1\tcore\tAMR\tAMR\tBETA-LACTAM\tBETA-LACTAM\tALLELEX\t46\t302\t100.00\t100.00\t46\tWP_000000002.1\tMUN-1\tNA\tNA\n"
    printf "k141_0_2\tk141_0\t1000\t1150\t+\tblaMUN\tclass A beta-lactamase MUN\tcore\tAMR\tAMR\tBETA-LACTAM\tBETA-LACTAM\tBLASTP\t50\t302\t96.36\t100.00\t50\tWP_000000002.1\tMUN-1\tNA\tNA\n"
    printf "NA\tk141_820\t400\t900\t-\ttet(Q)\ttetracycline resistance protein Tet(Q)\tcore\tAMR\tAMR\tTETRACYCLINE\tTETRACYCLINE\tEXACTX\t167\t641\t100.00\t100.00\t167\tWP_000000003.1\tTet(Q)\tNA\tNA\n"
    printf "k141_456_1\tk141_456\t5\t200\t+\tmerR\tmercury resistance regulator MerR\tplus\tSTRESS\tMETAL\tMERCURY\tMERCURY\tBLASTP\t65\t144\t45.00\t80.00\t65\tWP_000000004.1\tMerR\tNA\tNA\n"
} > "${ACA_WORK}/test_sample2.amrfinderplus.tsv"
printf "##gff-version  3\nk141_0\tpyrodigal_v3.7.1\tCDS\t1\t397\t50.0\t+\t0\tID=k141_0_1;partial=10;\nk141_0\tpyrodigal_v3.7.1\tCDS\t1000\t1150\t50.0\t+\t0\tID=k141_0_2;partial=00;\nk141_820\tpyrodigal_v3.7.1\tCDS\t10\t300\t50.0\t+\t0\tID=k141_820_1;\nk141_456\tpyrodigal_v3.7.1\tCDS\t5\t200\t50.0\t+\t0\tID=k141_456_1;\n" \
    | gzip > "${ACA_WORK}/test_sample2.gff.gz"
NEXT_WORKDIR="${ACA_WORK}"
expect_pass "arg_contig_level_report: with an AMRFinderPlus table" arg_contig_level_report.py
check_grep "arg_contig_level_report: AMRFinderPlus columns after DeepARG's" "Contig_tax_and_arg_prediction.tsv" \
    "	alignment_evalue	counts	amrfinderplus_symbol	amrfinderplus_name	amrfinderplus_class	amrfinderplus_subclass	amrfinderplus_method	amrfinderplus_identity	amrfinderplus_coverage	amrfinderplus_accession	amrfinderplus_start	amrfinderplus_stop$"
check_grep "arg_contig_level_report: a gene both tools call is one row" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	.*	ACRA	multidrug	.*	acrF	multidrug efflux RND transporter AcrF	EFFLUX	EFFLUX	BLASTP	91.00	12.77	WP_000000001.1	1	397$"
check_grep "arg_contig_level_report: an allele from the contig sequence is placed on its gene, over the gene's BLASTP row" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_2	.*								blaMUN-1	class A beta-lactamase MUN-1	BETA-LACTAM	BETA-LACTAM	ALLELEX	100.00	100.00	WP_000000002.1	1010	1148$"
check_grep "arg_contig_level_report: a call on no predicted gene keeps its own row with an empty gene_id" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_820		.*	tet(Q)	.*	EXACTX	"
for absent in "	blaMUN	" "	merR	"; do
    if grep -qF "${absent}" "${ACA_WORK}/Contig_tax_and_arg_prediction.tsv"; then
        echo "✗ arg_contig_level_report: no row for '${absent//	/}' (duplicate on a gene, or not AMR)"; FAIL=$((FAIL + 1))
    else
        echo "✓ arg_contig_level_report: no row for '${absent//	/}' (duplicate on a gene, or not AMR)"; PASS=$((PASS + 1))
    fi
done
# An AMRFinderPlus table with AMR rows but no GFF to place them fails
ACAN_WORK="${WORK}/arg_contig_level_report_amrfinderplus_nogff"
mkdir -p "${ACAN_WORK}"
cp "${ACA_WORK}"/test_sample2_* "${ACA_WORK}/test_sample2.amrfinderplus.tsv" "${ACAN_WORK}/"
NEXT_WORKDIR="${ACAN_WORK}"
expect_err "arg_contig_level_report: AMRFinderPlus rows without a GFF fail" \
    "ERROR: AMRFinderPlus table for test_sample2 but no Pyrodigal GFF (test_sample2.gff.gz)" arg_contig_level_report.py
# A header-only AMRFinderPlus table (no AMR gene) still gives the columns,
# and the DeepARG rows are those of a run without AMRFinderPlus
ACAE_WORK="${WORK}/arg_contig_level_report_amrfinderplus_empty"
mkdir -p "${ACAE_WORK}"
cp "${ACA_WORK}"/test_sample2_* "${ACAE_WORK}/"
printf "${AMR_HEADER}" > "${ACAE_WORK}/test_sample2.amrfinderplus.tsv"
NEXT_WORKDIR="${ACAE_WORK}"
expect_pass "arg_contig_level_report: header-only AMRFinderPlus table" arg_contig_level_report.py
check_grep "arg_contig_level_report: header-only AMRFinderPlus table still gives the columns" "Contig_tax_and_arg_prediction.tsv" \
    "	counts	amrfinderplus_symbol	.*	amrfinderplus_stop$"
if [ "$(cut -f1-22 "${ACAE_WORK}/Contig_tax_and_arg_prediction.tsv" | tail -n +2 | md5sum)" = \
     "$(cut -f1-22 "${ACR_WORK}/Contig_tax_and_arg_prediction.tsv" 2>/dev/null | tail -n +2 | md5sum)" ]; then
    echo "✓ arg_contig_level_report: header-only AMRFinderPlus table keeps the DeepARG rows"; PASS=$((PASS + 1))
else
    echo "✗ arg_contig_level_report: header-only AMRFinderPlus table keeps the DeepARG rows"; FAIL=$((FAIL + 1))
fi

# arg_contig_level_report.py with RGI on the contig proteins (roadmap Phase
# 34b, CT4): a synthetic rgi main protein-mode table (RGI 6.0.8 header; ORF_ID
# is the Pyrodigal FASTA header, Contig / Start / Stop are empty) beside the
# AMRFinderPlus fixtures. k141_0_1 is called by all three tools (one row);
# k141_0_2 by AMRFinderPlus and RGI, RGI twice, of which the higher bit score
# is kept; k141_231_9 only by RGI.
#
echo "--- arg_contig_level_report.py (RGI on the contigs) ---"
ACG_WORK="${WORK}/arg_contig_level_report_rgi"
mkdir -p "${ACG_WORK}"
cp "${ACA_WORK}"/test_sample2_* "${ACA_WORK}/test_sample2.amrfinderplus.tsv" "${ACA_WORK}/test_sample2.gff.gz" "${ACG_WORK}/"
rm -f "${ACG_WORK}/Contig_tax_and_arg_prediction.tsv"
RGI_HEADER="ORF_ID\tContig\tStart\tStop\tOrientation\tCut_Off\tPass_Bitscore\tBest_Hit_Bitscore\tBest_Hit_ARO\tBest_Identities\tARO\tModel_type\tSNPs_in_Best_Hit_ARO\tOther_SNPs\tDrug Class\tResistance Mechanism\tAMR Gene Family\tPredicted_DNA\tPredicted_Protein\tCARD_Protein_Sequence\tPercentage Length of Reference Sequence\tID\tModel_ID\tNudged\tNote\tHit_Start\tHit_End\tAntibiotic\tAST_Source\n"
# rgi_row <gene id> <cut-off> <bit score> <ARO name> <identity> <ARO accession> <drug class> <mechanism> <family> <% length>
rgi_row() {
    printf "%s # 1 # 397 # 1 # ID=1_1;partial=00;start_type=ATG\t\t\t\t\t%s\t500\t%s\t%s\t%s\t%s\tprotein homolog model\tn/a\tn/a\t%s\t%s\t%s\t\tMKV\tMKV\t%s\tgnl|BL_ORD_ID|1\t100\t\t\t1\t100\t\t\n" \
        "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}"
}
{
    printf "${RGI_HEADER}"
    rgi_row k141_0_1 Strict 600.1 acrF 91.0 3000502 "fluoroquinolone antibiotic; cephalosporin" "antibiotic efflux" "resistance-nodulation-cell division (RND) antibiotic efflux pump" 98.5
    rgi_row k141_0_2 Strict 510.2 MUN-2 96.4 3009999 "penam" "antibiotic inactivation" "MUN beta-lactamase" 100.0
    rgi_row k141_0_2 Perfect 640.0 MUN-1 100.0 3009998 "penam" "antibiotic inactivation" "MUN beta-lactamase" 100.0
    rgi_row k141_231_9 Strict 505.0 vanTG 32.96 3002972 "glycopeptide antibiotic" "antibiotic target alteration" "glycopeptide resistance gene cluster; vanT" 101.4
    # a protein variant model with its mutations (Model_type and SNPs_in_Best_Hit_ARO, columns 12 and 13)
    rgi_row k141_456_1 Strict 1500.0 "gyrA mutant" 93.1 3003294 "fluoroquinolone antibiotic" "antibiotic target alteration" "fluoroquinolone resistant gyrA" 100.0 \
        | awk 'BEGIN { FS = OFS = "\t" } { $12 = "protein variant model"; $13 = "S83L, D87N"; print }'
} > "${ACG_WORK}/test_sample2.rgi_main.txt"
NEXT_WORKDIR="${ACG_WORK}"
expect_pass "arg_contig_level_report: with an rgi main table" arg_contig_level_report.py
check_grep "arg_contig_level_report: RGI columns after AMRFinderPlus's" "Contig_tax_and_arg_prediction.tsv" \
    "	amrfinderplus_start	amrfinderplus_stop	rgi_aro_name	rgi_aro_id	rgi_cut_off	rgi_identity	rgi_coverage	rgi_model_type	rgi_snps	rgi_drug_class	rgi_resistance_mechanism	rgi_gene_family$"
check_grep "arg_contig_level_report: a gene the three tools call is one row" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	.*	ACRA	multidrug	.*	acrF	multidrug efflux RND transporter AcrF	.*	1	397	acrF	ARO:3000502	Strict	91.0	98.5	protein homolog model		fluoroquinolone antibiotic; cephalosporin	antibiotic efflux	resistance-nodulation-cell division (RND) antibiotic efflux pump$"
check_grep "arg_contig_level_report: two RGI hits on one gene keep the higher bit score" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_2	.*	blaMUN-1	.*	1010	1148	MUN-1	ARO:3009998	Perfect	100.0	100.0	"
check_grep "arg_contig_level_report: a gene only RGI calls gets its own row on its contig" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_231	k141_231_9	.*														vanTG	ARO:3002972	Strict	32.96	101.4	protein homolog model		glycopeptide antibiotic	"
check_grep "arg_contig_level_report: a variant model's resistance mutations are kept (rgi_snps)" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_456	k141_456_1	.*	gyrA mutant	ARO:3003294	Strict	93.1	100.0	protein variant model	S83L, D87N	fluoroquinolone antibiotic	"
if grep -qF "	MUN-2	" "${ACG_WORK}/Contig_tax_and_arg_prediction.tsv"; then
    echo "✗ arg_contig_level_report: no row for the lower-scoring RGI hit of a gene"; FAIL=$((FAIL + 1))
else
    echo "✓ arg_contig_level_report: no row for the lower-scoring RGI hit of a gene"; PASS=$((PASS + 1))
fi
# The columns left of RGI's are those of the run without it (the two contigs
# of the genes only RGI calls aside: their rows now carry those genes' ids)
if [ "$(grep -Ev '^test_sample2	k141_(231|456)	' "${ACG_WORK}/Contig_tax_and_arg_prediction.tsv" | cut -f1-32 | md5sum)" = \
     "$(grep -Ev '^test_sample2	k141_(231|456)	' "${ACA_WORK}/Contig_tax_and_arg_prediction.tsv" | cut -f1-32 | md5sum)" ] \
   && [ "$(grep -c '^test_sample2	k141_231	' "${ACG_WORK}/Contig_tax_and_arg_prediction.tsv")" = 1 ]; then
    echo "✓ arg_contig_level_report: RGI leaves the DeepARG and AMRFinderPlus columns as they were"; PASS=$((PASS + 1))
else
    echo "✗ arg_contig_level_report: RGI leaves the DeepARG and AMRFinderPlus columns as they were"; FAIL=$((FAIL + 1))
fi
# RGI without AMRFinderPlus needs no GFF (its ORF_ID is the gene id): the
# columns come right after DeepARG's
ACGO_WORK="${WORK}/arg_contig_level_report_rgi_only"
mkdir -p "${ACGO_WORK}"
cp "${ACG_WORK}"/test_sample2_* "${ACG_WORK}/test_sample2.rgi_main.txt" "${ACGO_WORK}/"
rm -f "${ACGO_WORK}/Contig_tax_and_arg_prediction.tsv"
NEXT_WORKDIR="${ACGO_WORK}"
expect_pass "arg_contig_level_report: rgi main table without AMRFinderPlus or a GFF" arg_contig_level_report.py
check_grep "arg_contig_level_report: RGI columns after DeepARG's without AMRFinderPlus" "Contig_tax_and_arg_prediction.tsv" \
    "	alignment_evalue	counts	rgi_aro_name	.*	rgi_gene_family$"
# A header-only table (no hit) still gives the columns and changes no row
ACGE_WORK="${WORK}/arg_contig_level_report_rgi_empty"
mkdir -p "${ACGE_WORK}"
cp "${ACGO_WORK}"/test_sample2_* "${ACGE_WORK}/"
rm -f "${ACGE_WORK}/Contig_tax_and_arg_prediction.tsv"
printf "${RGI_HEADER}" > "${ACGE_WORK}/test_sample2.rgi_main.txt"
NEXT_WORKDIR="${ACGE_WORK}"
expect_pass "arg_contig_level_report: header-only rgi main table" arg_contig_level_report.py
if [ "$(cut -f1-22 "${ACGE_WORK}/Contig_tax_and_arg_prediction.tsv" | tail -n +2 | md5sum)" = \
     "$(cut -f1-22 "${ACR_WORK}/Contig_tax_and_arg_prediction.tsv" 2>/dev/null | tail -n +2 | md5sum)" ] \
   && head -1 "${ACGE_WORK}/Contig_tax_and_arg_prediction.tsv" | grep -q "	counts	rgi_aro_name	.*	rgi_gene_family$"; then
    echo "✓ arg_contig_level_report: header-only rgi main table gives the columns and keeps the DeepARG rows"; PASS=$((PASS + 1))
else
    echo "✗ arg_contig_level_report: header-only rgi main table gives the columns and keeps the DeepARG rows"; FAIL=$((FAIL + 1))
fi
# A contig-mode table (ORF_ID is not a Pyrodigal gene id) is refused
ACGB_WORK="${WORK}/arg_contig_level_report_rgi_bad"
mkdir -p "${ACGB_WORK}"
cp "${ACGO_WORK}"/test_sample2_* "${ACGB_WORK}/"
rm -f "${ACGB_WORK}/Contig_tax_and_arg_prediction.tsv"
{ printf "${RGI_HEADER}"; rgi_row contig7 Strict 600 acrF 91.0 3000502 x y z 98.5; } > "${ACGB_WORK}/test_sample2.rgi_main.txt"
NEXT_WORKDIR="${ACGB_WORK}"
expect_err "arg_contig_level_report: an rgi main table without Pyrodigal gene ids fails" \
    "has ORF_ID values that are not Pyrodigal gene ids" arg_contig_level_report.py

# arg_contig_level_report.py with IntegronFinder (roadmap Phase 32b, CT2): the
# positive control tests/data/integronfinder/ - the real IntegronFinder 2.0.5
# output and Pyrodigal GFF of NCBI OQ116833.1, a class 1 integron (intI1 and
# three cassettes, 4-4126) followed by sul1 (4120-4959) - as assembly sampleI,
# with synthetic BlobTools, Metabuli and DeepARG tables for its one contig:
# DeepARG hits on the VIM-4 (OQ116833.1_2) and aadA1 (OQ116833.1_4) cassettes
# and on sul1 (OQ116833.1_6), which lies outside the integron's span (7 bp
# overlap).
#
echo "--- arg_contig_level_report.py (IntegronFinder) ---"
ACI_WORK="${WORK}/arg_contig_level_report_integronfinder"
mkdir -p "${ACI_WORK}"
cp "${REPO_DIR}/tests/data/integronfinder/sampleI_filtered_contigs.integrons" \
   "${REPO_DIR}/tests/data/integronfinder/sampleI.gff.gz" "${ACI_WORK}/"
{
    head -n 11 "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" | sed 's/test_sample2/sampleI/g'
    printf "OQ116833.1\t4966\t0.5600\t0\t12.5000\n"
} > "${ACI_WORK}/sampleI_Blob_table.sampleI.blobDB.table.txt"
printf "#is_classified\tname\ttaxID\tquery_length\tscore\te_value\trank\tlineage\ttaxID:match_count\n1\tOQ116833.1\t67825\t4966\t0.91\t1e-07\tspecies\t-_cellular organisms;d_Bacteria;p_Pseudomonadota;c_Gammaproteobacteria;o_Enterobacterales;f_Enterobacteriaceae;g_Citrobacter;s_Citrobacter portucalensis\t\n" \
    > "${ACI_WORK}/sampleI_classifications.tsv"
{
    head -n 1 "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG"
    printf "VIM-4\t1\t266\tOQ116833.1_2\tbeta-lactam\tX|FEATURES|VIM-4|beta-lactam|VIM-4\t1.0\t100.0\t266\t540.0\t1e-150\t1\n"
    printf "AADA\t1\t259\tOQ116833.1_4\taminoglycoside\tX|FEATURES|aadA|aminoglycoside|aadA\t1.0\t99.6\t259\t520.0\t1e-140\t1\n"
    printf "SUL1\t1\t279\tOQ116833.1_6\tsulfonamide\tX|FEATURES|sul1|sulfonamide|sul1\t1.0\t100.0\t279\t560.0\t1e-160\t1\n"
} > "${ACI_WORK}/sampleI_contigs_deep_arg.out.mapping.ARG"
NEXT_WORKDIR="${ACI_WORK}"
expect_pass "arg_contig_level_report: with an IntegronFinder table" arg_contig_level_report.py
check_grep "arg_contig_level_report: integron columns after the ARG columns" "Contig_tax_and_arg_prediction.tsv" \
    "	alignment_evalue	counts	integron_id	integron_type$"
check_grep "arg_contig_level_report: a cassette gene lies in the complete integron (VIM-4)" "Contig_tax_and_arg_prediction.tsv" \
    "^sampleI	OQ116833.1	OQ116833.1_2	.*	VIM-4	.*	integron_01	complete$"
check_grep "arg_contig_level_report: a cassette gene lies in the complete integron (aadA)" "Contig_tax_and_arg_prediction.tsv" \
    "^sampleI	OQ116833.1	OQ116833.1_4	.*	AADA	.*	integron_01	complete$"
check_grep "arg_contig_level_report: a gene that only touches the integron is outside it (sul1)" "Contig_tax_and_arg_prediction.tsv" \
    "^sampleI	OQ116833.1	OQ116833.1_6	.*	SUL1	.*		$"
# an integron table without rows (no integron, or a stub) still gives the columns, empty
ACIE_WORK="${WORK}/arg_contig_level_report_integronfinder_empty"
mkdir -p "${ACIE_WORK}"
cp "${ACI_WORK}"/sampleI_Blob_table* "${ACI_WORK}"/sampleI_classifications.tsv "${ACI_WORK}"/sampleI_contigs_deep_arg.out.mapping.ARG "${ACIE_WORK}/"
: > "${ACIE_WORK}/sampleI_filtered_contigs.integrons"
NEXT_WORKDIR="${ACIE_WORK}"
expect_pass "arg_contig_level_report: empty IntegronFinder table" arg_contig_level_report.py
check_grep "arg_contig_level_report: empty IntegronFinder table gives empty integron columns" "Contig_tax_and_arg_prediction.tsv" \
    "^sampleI	OQ116833.1	OQ116833.1_2	.*	VIM-4	.*		$"
# integrons with ARG genes but no GFF to place them fail
ACIN_WORK="${WORK}/arg_contig_level_report_integronfinder_nogff"
mkdir -p "${ACIN_WORK}"
cp "${ACI_WORK}"/sampleI_Blob_table* "${ACI_WORK}"/sampleI_classifications.tsv "${ACI_WORK}"/sampleI_contigs_deep_arg.out.mapping.ARG \
   "${ACI_WORK}/sampleI_filtered_contigs.integrons" "${ACIN_WORK}/"
NEXT_WORKDIR="${ACIN_WORK}"
expect_err "arg_contig_level_report: integrons without a GFF fail" \
    "ERROR: IntegronFinder tables for sampleI but no Pyrodigal GFF (sampleI.gff.gz)" arg_contig_level_report.py

# arg_contig_level_report.py with ISEScan (roadmap Phase 32b, CT3): a
# synthetic ISEScan 1.7.3 table (real column layout) for the base fixtures:
# on k141_0 a complete IS3 element at 500-1200 (103 bp from ACRA's gene
# k141_0_1, 1-397) and a partial IS256 at 2000-2900; no element on the other
# contigs. A zero-byte table (ISEScan found nothing) still gives the columns.
#
echo "--- arg_contig_level_report.py (ISEScan) ---"
ACS_WORK="${WORK}/arg_contig_level_report_isescan"
mkdir -p "${ACS_WORK}"
cp "${REPO_DIR}/tests/data/reports/test_sample2_Blob_table.test_sample2.blobDB.table.txt" \
   "${REPO_DIR}/tests/data/reports/test_sample2_classifications.tsv" \
   "${REPO_DIR}/tests/data/reports/test_sample2_contigs_deep_arg.out.mapping.ARG" "${ACS_WORK}/"
printf "##gff-version  3\nk141_0\tpyrodigal_v3.7.1\tCDS\t1\t397\t50.0\t+\t0\tID=k141_0_1;partial=10;\n" | gzip > "${ACS_WORK}/test_sample2.gff.gz"
{
    printf "seqID\tfamily\tcluster\tisBegin\tisEnd\tisLen\tncopy4is\tstart1\tend1\tstart2\tend2\tscore\tirId\tirLen\tnGaps\torfBegin\torfEnd\tstrand\torfLen\tE-value\tE-value4copy\ttype\tov\ttir\n"
    printf "k141_0\tIS256\tIS256_47\t2000\t2900\t901\t1\t0\t0\t0\t0\t0\t0\t0\t0\t2000\t2900\t+\t901\t8.4e-11\t8.4e-11\tp\t0\t-\n"
    printf "k141_0\tIS3\tIS3_12\t500\t1200\t701\t2\t500\t520\t1180\t1200\t30\t18\t21\t0\t540\t1160\t-\t621\t2e-60\t2e-60\tc\t0\tTGTAAGGCTTAC:GTAAGCCTTACA\n"
} > "${ACS_WORK}/test_sample2.isescan.tsv"
NEXT_WORKDIR="${ACS_WORK}"
expect_pass "arg_contig_level_report: with an ISEScan table" arg_contig_level_report.py
check_grep "arg_contig_level_report: IS columns after the ARG columns" "Contig_tax_and_arg_prediction.tsv" \
    "	alignment_evalue	counts	is_nearest_family	is_nearest_type	is_distance_bp$"
check_grep "arg_contig_level_report: the nearest IS element and its distance" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	.*	ACRA	.*	IS3	complete	103$"
check_grep "arg_contig_level_report: a contig without IS elements has empty IS columns" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_456		.*			$"
# an overlapping element is at distance 0
ACSO_WORK="${WORK}/arg_contig_level_report_isescan_overlap"
mkdir -p "${ACSO_WORK}"
cp "${ACS_WORK}"/test_sample2_* "${ACS_WORK}/test_sample2.gff.gz" "${ACSO_WORK}/"
rm -f "${ACSO_WORK}/Contig_tax_and_arg_prediction.tsv"
sed 's/\t500\t1200\t701\t/\t300\t1200\t901\t/' "${ACS_WORK}/test_sample2.isescan.tsv" > "${ACSO_WORK}/test_sample2.isescan.tsv"
NEXT_WORKDIR="${ACSO_WORK}"
expect_pass "arg_contig_level_report: an IS element overlapping an ARG gene" arg_contig_level_report.py
check_grep "arg_contig_level_report: an overlapping IS element is at distance 0" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	.*	ACRA	.*	IS3	complete	0$"
# a zero-byte table (ISEScan found no element) gives the columns, empty
ACSE_WORK="${WORK}/arg_contig_level_report_isescan_empty"
mkdir -p "${ACSE_WORK}"
cp "${ACS_WORK}"/test_sample2_* "${ACSE_WORK}/"
rm -f "${ACSE_WORK}/Contig_tax_and_arg_prediction.tsv"
: > "${ACSE_WORK}/test_sample2.isescan.tsv"
NEXT_WORKDIR="${ACSE_WORK}"
expect_pass "arg_contig_level_report: empty ISEScan table (none found)" arg_contig_level_report.py
check_grep "arg_contig_level_report: empty ISEScan table gives empty IS columns" "Contig_tax_and_arg_prediction.tsv" \
    "^test_sample2	k141_0	k141_0_1	.*	ACRA	.*			$"

# every figure the suite drew (roadmap Phase 45d): width, text size, font, cut text, operators, column names
if "${SCRIPT_DIR}/figure_check.sh" "${WORK}"; then
    echo "✓ every figure passes the figure check"; PASS=$((PASS + 1))
else
    echo "✗ every figure passes the figure check"; FAIL=$((FAIL + 1))
fi

echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
