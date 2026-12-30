#!/bin/bash
#
# config/modules.config reads params when a task runs, not when the file is
# parsed (roadmap Phase 38b, RW10; review finding W2-02). A -c file is merged
# after nextflow.config and the files it includes were evaluated, so an
# ext.args string built at parse time kept the default while the run's own
# parameter record showed the -c value.
#   1. By reading the file: every params.<name> outside a closure is reported.
#      The one exception is "mode: params.publish_dir_mode": Nextflow (25.10.7,
#      26.04.4) stops when publishDir's mode is a closure.
#   2. No publishDir "enabled:" is a closure: Nextflow then publishes nothing,
#      with no error, whatever the closure returns. A rule that depends on a
#      param uses closures for path and saveAs instead (saveAs null = off).
#   3. By resolving it: a generated pipeline with one task-less process per
#      withName selector prints each process's ext values and the publish rules
#      that depend on a param. With the same non-default params it must print
#      the same from a -c file as from a -params-file, and differ from the
#      defaults for every process with a param-dependent value.
#
# Usage: test_config_param_reads.sh            run the checks
#        test_config_param_reads.sh --print    print the resolved values with the
#                                              defaults and with VALUES (compare
#                                              two checkouts with REPO_DIR=<dir>)
# Requires nextflow and python3; no container runs.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="${REPO_DIR:-$( cd "${SCRIPT_DIR}/../.." && pwd )}"
TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

PASS=0
FAIL=0
pass() { echo "✓ $1"; PASS=$((PASS + 1)); }
fail() { echo "✗ $1"; FAIL=$((FAIL + 1)); }

# --- Non-default values for every param an ext value or a publish rule reads
python3 -I - "${TMP_DIR}" <<'EOF'
import json, sys
values = dict(
    fastp_qualified_quality_phred=21, fastp_unqualified_percent_limit=11, fastp_cut_front_window_size=5,
    fastp_cut_front_mean_quality=22, fastp_cut_right_window_size=6, fastp_cut_right_mean_quality=23,
    fastp_n_base_limit=3, kraken_confidence=0.5, bracken_read_len=100, bracken_tax_level="G",
    bowtie_ma=3, bowtie_mp="7,3", bowtie_score_min="G,16,7", bowtie_k=2, bowtie_N=0, bowtie_L=21, bowtie_R=3,
    bowtie_i="S,1,0.80", decontam_min_score=99, store_clean_reads=True, deeparg_min_prob=0.7,
    deeparg_arg_alignment_identity=45, deeparg_arg_alignment_evalue="1e-15", deeparg_arg_alignment_overlap=0.7,
    deeparg_arg_num_alignments_per_entry=900, deeparg_model_version="v1", bwamem3_min_identity=0.91,
    bwamem3_min_aligned_length=61, metabat_minContig=3000, metabat_maxP=94, metabat_minS=61, metabat_maxEdges=201,
    metabat_pTNF=1, metabat_minCV=2, metabat_minCVSum=2, metabat_minClsSize=100001, metabuli_min_score=0.2,
    metabuli_min_sp_score=0.3, kmarvel_min_coverage=81, kmarvel_min_identity=82, kmarvel_min_read_length=51,
    sylph_read_seq_id=99.1, motus_min_marker_genes=4, motus_count_mode="INSERT_RAW", megahit_min_count=3,
    dereplicate_ani=96, metal_biocide_min_identity=91, metal_biocide_min_coverage=81, woltka_uniq=True,
    bwamem3_dense_sa=True, summary_top_n=17, summary_group_by="patient's group", summary_order_by="day",
    summary_batch_label="b7", databases_dir="/p38b/dbs", custom_host_fasta="/p38b/host.fa",
    custom_sourmash_db=["/p38b/k.zip", "/p38b/l.csv"], binners=["semibin", "metabat2"], publish_intermediates=True)
out = sys.argv[1]
json.dump(values, open(f"{out}/values.json", "w"))
def groovy(v):
    if isinstance(v, bool): return str(v).lower()
    if isinstance(v, list): return "[" + ", ".join(map(groovy, v)) + "]"
    return json.dumps(v) if isinstance(v, str) else str(v)
open(f"{out}/values.config", "w").write("params {\n" + "".join(f"    {k} = {groovy(v)}\n" for k, v in values.items()) + "}\n")
EOF

# --- The probe: one exec process per selector name, called inside a workflow so
# that the '.*:NAME' selectors match too
python3 -I - "${REPO_DIR}/config/modules.config" "${TMP_DIR}" <<'EOF'
import re, sys
text = open(sys.argv[1]).read()
names = []
for sel in re.findall(r"withName:\s*'?([^'{\n]+?)'?\s*\{", text):
    for name in sel.split("|"):
        name = name.replace(".*:", "")
        if name not in names:
            names.append(name)
# resources are not under test, and several memory closures read staged inputs
with open(sys.argv[2] + "/resources.config", "w") as f:
    f.write("executor { queueSize = 8; $local { cpus = 8; memory = '16.GB' } }\nprocess {\n")
    f.writelines(f"    withName: '.*:{n}' {{ cpus = 1; memory = '1.GB'; time = '1.h'; errorStrategy = 'terminate'; storeDir = null }}\n" for n in names)
    f.write("}\n")
gated = "BOWTIE2_DECONTAMINATE BWAMEM3_DECONTAMINATE BOWTIE2_BUILD_COMBINED BWAMEM3_BUILD_COMBINED SOURMASH_TAX_PREPARE RGI_LOAD_WILDCARD MEGAHIT METABAT2 SEMIBIN COMEBIN".split()
sample = {"BOWTIE2_DECONTAMINATE": "s1_1_clean.fastq.gz", "BWAMEM3_DECONTAMINATE": "s1_1_clean.fastq.gz",
          "SOURMASH_TAX_PREPARE": "l.sqldb", "RGI_LOAD_WILDCARD": "card_db_with_wildcard"}
with open(sys.argv[2] + "/main.nf", "w") as f:
    for n in names:
        publish = ""
        if n in gated:
            publish = f"""
        [task.publishDir].flatten().each {{ rule ->
            def name = rule.saveAs ? rule.saveAs.call('{sample.get(n, 'contaminants_index')}') : 'any'
            lines << "publish " + (rule.enabled && name ? "ON ${{rule.path}}" : 'off')
        }}"""
        f.write(f"""process {n} {{
    input:
    val(meta)
    exec:
    def lines = []
    ['args', 'args2', 'min_identity', 'min_aligned_length', 'ani', 'batch_label', 'assembly_mode'].each {{ key ->
        if (task.ext[key] != null) {{ lines << "ext.${{key}} = ${{task.ext[key]}}" }}
    }}{publish}
    lines.each {{ line -> println "PROBE {n} ${{line}}" }}
}}
""")
    f.write("workflow PROBE {\n    main:\n    meta = channel.value([id: 's1', coassembly: false])\n")
    f.writelines(f"    {n}(meta)\n" for n in names)
    f.write("}\nworkflow {\n    PROBE()\n}\n")
EOF

resolve() {
    # resolve <name> <run options...>: the sorted probe lines
    local name="$1"; shift
    mkdir -p "${TMP_DIR}/${name}"
    (cd "${TMP_DIR}/${name}" && timeout 300 nextflow -q run "${TMP_DIR}/main.nf" -c "${REPO_DIR}/nextflow.config" -c "${TMP_DIR}/resources.config" "$@" \
        --output "/p38b/out" > run.log 2>&1) || { echo "✗ probe ${name} failed:"; tail -20 "${TMP_DIR}/${name}/run.log"; return 1; }
    grep -a '^PROBE ' "${TMP_DIR}/${name}/run.log" | sort > "${TMP_DIR}/${name}.txt"
}

if [ "${1:-}" = "--print" ]; then
    resolve defaults & resolve values -params-file "${TMP_DIR}/values.json" & wait
    sed 's/^/defaults: /' "${TMP_DIR}/defaults.txt"; sed 's/^/values: /' "${TMP_DIR}/values.txt"
    exit 0
fi

echo "=== Param reads in config/modules.config ($(nextflow -version 2>/dev/null | grep -o 'version [0-9.]*' | head -1)) ==="

# --- 1 and 2: by reading the file
found=$(python3 -I - "${REPO_DIR}/config/modules.config" <<'EOF'
import re, sys
text = open(sys.argv[1]).read()
def blank(m):  # comments out, line count kept
    return m.group(0) if m.group(0)[0] in "'\"" else re.sub(r"[^\n]", " ", m.group(0))
text = re.sub(r"'(?:\\.|[^'\\\n])*'|\"(?:\\.|[^\"\\\n])*\"|//[^\n]*|/\*.*?\*/", blank, text, flags=re.S)
stack, bad = [], []
for m in re.finditer(r"\{|\}|params\.\w+", text):
    line = text.count("\n", 0, m.start()) + 1
    if m.group(0) == "{":
        before = text[:m.start()].rstrip()
        # "${": string interpolation; "= {", ": {", "( {", ", {": a closure
        kind = "string" if text[m.start() - 1] == "$" else "closure" if before[-1:] in "=:(,?" else "block"
        if kind == "closure" and re.search(r"with(Name|Label):$", before): kind = "block"
        if kind == "closure" and re.search(r"\benabled:$", before):
            bad.append(f"line {line}: enabled: is a closure")
        stack.append(kind)
    elif m.group(0) == "}":
        stack.pop()
    elif "closure" not in stack:
        src = text.split("\n")[line - 1].strip().rstrip(",")
        if src != "mode: params.publish_dir_mode":
            bad.append(f"line {line}: {m.group(0)} read at parse time")
print("\n".join(bad))
EOF
)
if [ -z "${found}" ]; then pass "every param is read in a closure (mode: is the one exception), no enabled: closure"
else fail "params read when config/modules.config is parsed, or a publish rule that never publishes:"; echo "${found}" | sed 's/^/    /'; fi

# --- 3: by resolving it
ok=1
resolve defaults & p1=$!
resolve params_file -params-file "${TMP_DIR}/values.json" & p2=$!
resolve c_file -c "${TMP_DIR}/values.config" & p3=$!
resolve two_binners --binners "semibin, MetaBAT2" & p4=$!
resolve one_binner_twice --binners metabat2,MetaBAT2 & p5=$!
for p in ${p1} ${p2} ${p3} ${p4} ${p5}; do wait "${p}" || ok=0; done
if [ ${ok} -eq 0 ]; then fail "the probe pipeline did not run"
else
    n=$(cut -d' ' -f2 "${TMP_DIR}/params_file.txt" | sort -u | wc -l)
    if diff "${TMP_DIR}/params_file.txt" "${TMP_DIR}/c_file.txt" > "${TMP_DIR}/diff.txt"; then
        pass "a -c file gives the same ext values and publish rules as a -params-file (${n} processes with values)"
    else fail "a -c file and a -params-file resolve differently (< params file, > -c file):"; sed 's/^/    /' "${TMP_DIR}/diff.txt"; fi
    for p in NFCORE_FASTP NFCORE_FASTP_SINGLETON KRAKEN2 BRACKEN BOWTIE2_DECONTAMINATE BWAMEM3_DECONTAMINATE DEEPARG_CONTIGS \
             BWAMEM3_SAMTOOLS METABAT2 METABULI_CLASSIFY KMARVEL SYLPH_PROFILE MOTUS_PROFILE MEGAHIT GALAH_CLUSTER \
             METAL_BIOCIDE_GENES WOLTKA_CLASSIFY BWAMEM3_BUILD_COMBINED BOWTIE2_BUILD_COMBINED SOURMASH_TAX_PREPARE \
             RGI_LOAD_WILDCARD RESULTS_SUMMARY; do
        if cmp -s <(grep "^PROBE ${p} " "${TMP_DIR}/defaults.txt") <(grep "^PROBE ${p} " "${TMP_DIR}/c_file.txt"); then
            fail "${p}: the -c values do not reach it"; else PASS=$((PASS + 1)); fi
    done
    for p in BOWTIE2_DECONTAMINATE BWAMEM3_DECONTAMINATE BOWTIE2_BUILD_COMBINED BWAMEM3_BUILD_COMBINED SOURMASH_TAX_PREPARE MEGAHIT; do
        if grep -qxF "PROBE ${p} publish off" "${TMP_DIR}/defaults.txt" && grep -q "^PROBE ${p} publish ON " "${TMP_DIR}/c_file.txt"; then
            pass "${p}: copy off by default, on from a -c file"
        else fail "${p}: publish rule: $(grep -h "^PROBE ${p} publish" "${TMP_DIR}/defaults.txt" "${TMP_DIR}/c_file.txt" | tr '\n' ';')"; fi
    done
    # --publish_intermediates (roadmap Phase 41b): a binner's bins are the final ones
    # unless Binette refines them, which takes two different binners
    for p in METABAT2 SEMIBIN COMEBIN; do
        on="PROBE ${p} publish ON /p38b/out/04_binning/per_sample/s1/raw_bins/${p,,}"
        got=""
        for run in defaults two_binners one_binner_twice c_file; do
            grep -qxF "${on}" "${TMP_DIR}/${run}.txt" && got="${got}${run}=on " || true
            grep -qxF "PROBE ${p} publish off" "${TMP_DIR}/${run}.txt" && got="${got}${run}=off " || true
        done
        if [ "${got}" = "defaults=on two_binners=off one_binner_twice=on c_file=on " ]; then
            pass "${p}: bins published with one binner, with two only with --publish_intermediates"
        else fail "${p}: bins before refinement: ${got:-$(grep -h "^PROBE ${p} publish" "${TMP_DIR}/defaults.txt")}"; fi
    done
    if grep -qF "PROBE RESULTS_SUMMARY ext.args" "${TMP_DIR}/c_file.txt" && args=$(sed -n "s/^PROBE RESULTS_SUMMARY ext.args = //p" "${TMP_DIR}/c_file.txt") \
        && eval "set -- ${args}" 2>/dev/null && words=$(printf '%s\n' "$@") && grep -qxF "patient's group" <<< "${words}"; then
        pass "a column name with a quote stays one shell word (--summary_group_by)"
    else fail "a column name with a quote breaks the summary's command line"; fi
fi

echo ""
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
