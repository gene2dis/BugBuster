#!/bin/bash
#
# The language of the summary's documents (roadmap Phase 45b): README.md,
# LLM_GUIDE.md, the HTML report and the PDF are written for a biologist who
# did not build the pipeline and does not know its history. Fails on
#   - a command-line flag (--word) or a column name (snake_case) in a sentence,
#   - a remark on an older version or on how the pipeline was developed,
#   - the name of a tool that did not run.
# and on the help text (roadmap Phase 45c): the "How to interpret" boxes, the
# takeaway sentences and the ARG tier legend are the same in both documents, and
# no sentence is said twice (tests/bin/report_interpret.py).
# The rules, their word lists and the allowed exceptions are in
# tests/bin/report_language.py. The summaries: a full run (every stage, two
# profilers), a full run merged with a smaller one, a minimal run (read QC and
# one profiler) and runs of one read-level ARG method each, where a sentence
# about all three methods names two that did not run. What ran is written here
# from how each directory is built, not read from the summary.
#
# Python runs inside the image pinned in modules/local/results_summary/main.nf.
# BB_REPO=<checkout>: test that checkout's bin/ and assets/ instead of this
# one's (to see the checks fail on an older version).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
CODE_DIR="$( cd "${BB_REPO:-${REPO_DIR}}" && pwd )"
FIX="${REPO_DIR}/tests/data/summary"
# shellcheck disable=SC2034  # read by summary_fixtures.sh
KM="${REPO_DIR}/tests/data/kmarvel" NP="${REPO_DIR}/tests/data/nonpareil"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

SUMMARY_IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" \
    "${REPO_DIR}/modules/local/results_summary/main.nf" | tr -d "'" | head -1)
POPPLER_IMG=community.wave.seqera.io/library/poppler:26.10.0--96c1e0f2336a684e
py() {
    docker run --rm -i -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -e XDG_CACHE_HOME=/tmp -e PYTHONPATH="${CODE_DIR}/bin" -e CODE_DIR="${CODE_DIR}" \
        -v "${REPO_DIR}:${REPO_DIR}:ro" -v "${CODE_DIR}:${CODE_DIR}:ro" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" \
        "${SUMMARY_IMG}" python3 "$@"
}
poppler() {
    docker run --rm -i -u "$(id -u):$(id -g)" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" "${POPPLER_IMG}" "$@"
}
# shellcheck source=tests/bin/summary_fixtures.sh
. "${SCRIPT_DIR}/summary_fixtures.sh"

PASS=0
FAIL=0
echo "=== language of the summary documents ==="
echo "image: ${SUMMARY_IMG}"
cd "${TMP_DIR}"

# ---- the results directories
CONTIG_TABLE=05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv
# full: reads, assemblies, MAGs and every optional stage. The add_* functions annotate genes of the contig/ fixture,
# so its rows join the contig table of the stages/ fixture
mkdir -p full && cp -r "${FIX}/stages/assembly" full/results
make_results full/results sampleA sampleB
py - "full/results/${CONTIG_TABLE}" "${FIX}/contig/Contig_tax_and_arg_prediction.tsv" <<'PYEOF'
import sys
import pandas as pd
a, b = (pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False) for p in sys.argv[1:])
pd.concat([a, b], ignore_index=True).fillna("")[list(a.columns)].to_csv(sys.argv[1], sep="\t", index=False)
PYEOF
mkdir -p full/results/05_arg_prediction/read_level/args_oap/argnorm full/results/04_binning/dereplicated/abundance \
    full/results/04_binning/per_sample/sampleA/quality/gunc
cp "${FIX}/argnorm/args_oap/sampleA.args_oap.argnorm.tsv" full/results/05_arg_prediction/read_level/args_oap/argnorm/
add_nonpareil full/results sampleA sampleB
add_motus full/results
add_checkv "full/results/${CONTIG_TABLE}"
add_amrfinderplus full/results
add_rgi_contig full/results
add_integrons full/results sampleA sampleB
add_is full/results sampleA sampleB
add_metal_biocide full/results sampleA
add_metal_biocide_mags full/results
add_metal_biocide_reads full/results no_hit
add_versions full/results BBNORM bbmap 40.05
add_versions full/results MULTISAMPLE_SPLIT_DEPTH busybox 1.36.1
printf '%s\n' $'genome\tclade_separation_score\tcontamination_portion\treference_representation_score\tpass.GUNC' \
    $'binette_bin10\t0.0\t0.0\t0.71\tTrue' $'binette_bin2\t0.62\t0.21\t0.79\tFalse' \
    > full/results/04_binning/per_sample/sampleA/quality/gunc/sampleA_gunc_maxCSS_level.tsv
printf '%s\n' $'assembly\tbin\tgenome\trepresentative\tani_pct' \
    $'sampleA\tbinette_bin10\tsampleA_binette_bin10\tsampleA_binette_bin10\t95' \
    $'sampleA\tbinette_bin2\tsampleA_binette_bin2\tsampleA_binette_bin10\t95' \
    > full/results/04_binning/dereplicated/mag_clusters.tsv
for s in sampleA sampleB; do
    printf '%s\n' $'Genome\tRelative Abundance (%)\tMean\tTrimmed Mean\tCovered Fraction' $'unmapped\t60.5\tNA\tNA\tNA' \
        $'sampleA_binette_bin10\t39.5\t12.25\t12\t0.98' \
        > "full/results/04_binning/dereplicated/abundance/${s}_coverm_genome.tsv"
done
# a grouped co-assembly with fewer stages, merged with the full run: "in the results directories where it ran"
mkdir -p groups && cp -r "${FIX}/stages/coassembly_groups" groups/results
# minimal: read QC and sylph; the one-method runs add one read-level ARG method to it
mkdir -p minimal/results/{01_quality_control/summary,02_taxonomy}
make_results reads/results sampleA sampleB
cp reads/results/01_quality_control/summary/Reads_report.csv minimal/results/01_quality_control/summary/
cp -r reads/results/02_taxonomy/{tables,sylph} minimal/results/02_taxonomy/
for m in kmarvel rgi args_oap; do
    mkdir -p "only_${m}" && cp -r minimal/results "only_${m}/results"
    mkdir -p "only_${m}/results/05_arg_prediction/read_level"
done
# an assembly run without the contig functional branch, so no read of a sample is counted on its contigs
mkdir -p no_functional && cp -r "${FIX}/stages/assembly" no_functional/results
cp -r minimal/results/01_quality_control no_functional/results/
rm -rf no_functional/results/07_functional_annotation
READS=reads/results/05_arg_prediction/read_level
cp -r "${READS}/kmarvel" only_kmarvel/results/05_arg_prediction/read_level/
cp -r "${READS}"/rgi* only_rgi/results/05_arg_prediction/read_level/
cp -r "${READS}/args_oap_summary" only_args_oap/results/05_arg_prediction/read_level/
# argNorm maps the hits to CARD in every ARGs-OAP run
cp -r full/results/05_arg_prediction/read_level/args_oap only_args_oap/results/05_arg_prediction/read_level/

# ---- summarise.py: the summary, and the PDF again without the tables' rows and column names (prose/), because the
# text of a PDF does not say what is a table
cat > summarise.py <<'PYEOF'
import os, sys
from pathlib import Path
import results_summary
import summary_pdf
import summary_report
build, kept = summary_report.build, {}


def keep(ctx, assets):
    kept["model"] = build(ctx, assets)
    return kept["model"]


summary_report.build = keep
sys.argv = ["results_summary.py"] + sys.argv[1:]
results_summary.main()
out = Path(sys.argv[sys.argv.index("--outdir") + 1])
model = kept["model"]
for s in model["sections"]:
    for t in s["tables"].values():
        if t and t.get("pdf"):
            t["pdf"].update(rows=[], header=[h.replace("_", " ") for h in t["pdf"]["header"]])
(out / "prose").mkdir()
assert summary_pdf.write_pdf(out / "prose", model, Path(os.environ["CODE_DIR"]) / "assets" / "report", out / "figures")
PYEOF

READ_ARGS=rpkm,card
CONTIGS=deeparg,amrfinderplus,genomad,checkv,integronfinder,isescan,metabuli,megahit,bbnorm,featurecounts,eggnog,dbcan
BINS=checkm2,mimag,gtdbtk,gunc,bakta,galah,coverm,metabat2
FULL=fastp,sylph,motus,nonpareil,kmarvel,rgi,args_oap,sarg,argnorm,panres,woltka,microbecensus,cpge,tpm
declare -A RESULTS=(
    [full]="full/results" [merge]="full/results groups/results" [minimal]="minimal/results"
    [no_functional]="no_functional/results"
    [only_kmarvel]="only_kmarvel/results" [only_rgi]="only_rgi/results" [only_args_oap]="only_args_oap/results"
)
declare -A RAN=(
    [full]="${FULL},${READ_ARGS},${CONTIGS},${BINS}" [merge]="${FULL},${READ_ARGS},${CONTIGS},${BINS}"
    [no_functional]="fastp,megahit,${BINS},deeparg,sarg,metabuli,genomad"
    [minimal]="fastp,sylph" [only_kmarvel]="fastp,sylph,kmarvel,${READ_ARGS}"
    [only_rgi]="fastp,sylph,rgi,${READ_ARGS}" [only_args_oap]="fastp,sylph,args_oap,sarg,argnorm,card"
)
RUNS=(full merge minimal no_functional only_kmarvel only_rgi only_args_oap)

one() {
    # one <run>: its summary and the text of its two PDFs
    local run="$1" labels=(--batch-labels "$1") card=()
    [ "${run}" != merge ] || labels=(--batch-labels full groups)
    # the CARD metadata (the pipeline passes it when argNorm or K-MARVEL ran)
    case "${run}" in full|merge|only_kmarvel|only_args_oap) card=(--kmarvel-db "${FIX}/argnorm/card") ;; esac
    # grouped samples: the sentences and the table of a group
    case "${run}" in full|merge) card+=(--group-by subject --order-by visit) ;; esac
    mkdir -p "${run}_out"
    # shellcheck disable=SC2086  # two results directories are two arguments
    py summarise.py --results ${RESULTS[${run}]} "${labels[@]}" --outdir "${run}_out" --metadata "${FIX}/metadata.tsv" \
        --min-clean-pairs 10000 --no-excel "${card[@]}"
    poppler pdftotext -layout "${run}_out/results_summary.pdf" "${run}_out/report.txt"
    poppler pdftotext -layout "${run}_out/prose/results_summary.pdf" "${run}_out/prose.txt"
}

declare -A PID
for r in "${RUNS[@]}"; do one "${r}" > "${r}.log" 2>&1 & PID[${r}]=$!; done
for r in "${RUNS[@]}"; do
    if ! wait "${PID[${r}]}"; then
        sed 's/^/  | /' "${r}.log"
        echo "✗ ${r}: the summary was not written"
        FAIL=$((FAIL + 1))
        continue
    fi
    if python3 -I "${SCRIPT_DIR}/report_language.py" "${r}_out" --ran "${RAN[${r}]}" \
        --pdf-text "${r}_out/report.txt" --pdf-prose "${r}_out/prose.txt" > "${r}.found"; then
        echo "✓ ${r}: no flag, column name, history or absent tool in the documents' sentences"
        PASS=$((PASS + 1))
    else
        head -60 "${r}.found" | cut -c1-240 | sed 's/^/  | /'
        tail -1 "${r}.found" | sed 's/^/  | /'
        echo "✗ ${r}: a word the documents may not use"
        FAIL=$((FAIL + 1))
    fi
done

# the help text (roadmap Phase 45c): boxes, takeaways and tier legend, in both documents and said once
for r in "${RUNS[@]}"; do
    [ -s "${r}_out/report.txt" ] || continue  # counted above
    if python3 -I "${SCRIPT_DIR}/report_interpret.py" "${r}_out" "${r}" "${r}_out/report.txt" > "${r}.help" 2>&1; then
        echo "✓ ${r}: interpretation in the HTML and the PDF: $(cat "${r}.help")"
        PASS=$((PASS + 1))
    else
        tail -3 "${r}.help" | cut -c1-600 | sed 's/^/  | /'
        echo "✗ ${r}: the boxes, takeaways or tier legend are not as expected"
        FAIL=$((FAIL + 1))
    fi
done

# the sentences no fixture reaches: the text of every template, without its expressions
if python3 -I "${SCRIPT_DIR}/report_language.py" --templates "${CODE_DIR}/assets/report" > templates.found; then
    echo "✓ templates: no flag or history word in any sentence"
    PASS=$((PASS + 1))
else
    sed 's/^/  | /' templates.found
    echo "✗ templates: a flag or a history word"
    FAIL=$((FAIL + 1))
fi

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
