#!/bin/bash
#
# Regression tests for bin/results_summary.py on the fixtures in
# tests/data/summary/ (tests/bin/make_summary_fixtures.sh) and the K-MARVEL
# tables in tests/data/kmarvel/ (sampleA: TEM + CTX-M, sampleB: no ARGs):
#   - read pairs = Reads_report.csv reads / 2; low-depth flag
#   - RPM / RPKM against a hand calculation; tiers from the default rule table
#   - a gene not found in a low-depth sample is NA_low_depth, not 0
#   - sylph ANI interval below 95% -> species_call_uncertain
#   - two results directories merge (taxa outer-joined), a sample in both fails
#   - CARD snps.txt check of variant-model mutations, gene names and tier rules
#     (cfr genes are tier 1)
#   - RGI bwt (tests/data/summary/rgi/): genes at the --rgi-min-coverage cutoff
#     (best reference sequence), reads summed per ARO and gene, k-mer host
#     check against the watchlist, the K-MARVEL vs RGI comparison and overlap
#     counts; an RGI-only directory makes RGI the primary ARG method
#   - depth classes, --taxa-per-sample, heatmap rows by phylum then A-Z
#   - HTML is self-contained (no external URLs)
#   - ARGs-OAP (tests/data/summary/args_oap/): SARG subtypes and types in copies
#     per cell, the cell estimates in samples_qc, low-depth and not-normalised cells
#   - read functional and MicrobeCensus (tests/data/summary/functional/): CPGE
#     tables against the source, COG names, NA_no_ags without MicrobeCensus
#   - README.md / LLM_GUIDE.md (no README.docx any more), the
#     stages read from an invalid software_versions.yml, "ran, no table found"
#   - contig ARGs on geNomad's plasmids / viruses / proviruses
#     (tests/data/summary/contig/): arg_contig_mobile per assembly and class
#   - every emitted column documented; taxonomy NA_low_depth and prevalence
#     denominator; one tier per gene across methods; CRP-1 keeps its name
#   - stage tables (tests/data/summary/stages/: a per-sample assembly and a
#     co-assembly results tree trimmed from a real run, samples renamed):
#     assembly statistics (BBMap's count/length N/L50), reads on contigs and
#     genes, MAGs with MIMAG tiers (rRNA/tRNA from Bakta, checkm2_only cap),
#     MAG depth (length-weighted / padded bin depth files), contig ARGs with
#     taxon and bin, ARG gene abundance keyed on the assembly (repeated gene
#     ids), bin ARG clusters (header parsing, sharing), contig function tables
#     (CAZy names, cazy_dbcan apart), ARG RPKG, the merge of both trees, and
#     the catalog's processes exist in the pipeline
#   - mOTUs (tests/data/summary/motus/): as a further profiler and as the
#     primary one: marker inserts, motus_count, the assigned share of inserts,
#     no classified panel in the read fate, nothing about it in a run without it
#   - the report text and Methods lines of the Phase 15-18 tools (GUNC, CheckV,
#     co-assembly groups, BBNorm, multi-sample binning, Nonpareil, dereplication)
#     only when they ran, in the HTML and the PDF, with the tables unchanged
#
# Python runs inside the image pinned in modules/local/results_summary/main.nf
# (docker; set RS_TEST_HOST=1 to use the host python3 instead).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
SUMMARY="${REPO_DIR}/bin/results_summary.py"
FIX="${REPO_DIR}/tests/data/summary"
KM="${REPO_DIR}/tests/data/kmarvel"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

SUMMARY_IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" \
    "${REPO_DIR}/modules/local/results_summary/main.nf" | tr -d "'" | head -1)
# REPORT_TEST_IMG=<image>: run the scripts in that image instead of the pinned one (to try an image before pinning it)
SUMMARY_IMG=${REPORT_TEST_IMG:-${SUMMARY_IMG}}
py() {
    # python3 in the module's image, with the repo and the scratch dir at their host paths
    if [ "${RS_TEST_HOST:-0}" = "1" ]; then
        PYTHONDONTWRITEBYTECODE=1 python3 "$@"
    else
        docker run --rm -i -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
            -e XDG_CACHE_HOME=/tmp -e SOURCE_DATE_EPOCH \
            -v "${REPO_DIR}:${REPO_DIR}:ro" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" \
            "${SUMMARY_IMG}" python3 "$@"
    fi
}

PASS=0
FAIL=0
no_external() {
    # no_external <summary dir>: no page or stylesheet of the HTML report loads anything over the network
    # (src/href to http(s) or //, CSS url() or @import of one); the references print DOIs as text
    ! grep -REq '(src|href)=["'"'"']?(https?:)?//|url\(["'"'"']?(https?:)?//|@import' \
        "$1/report" --include='*.html' --include='*.css'
}
check() {
    local desc="$1"
    shift
    if "$@"; then
        echo "✓ ${desc}"
        PASS=$((PASS + 1))
    else
        echo "✗ ${desc}"
        FAIL=$((FAIL + 1))
    fi
}
# For a command without a message to check (test -e, grep)
fails() {
    ! "$@" > /dev/null 2>&1
}
# stops_with <message> <command...>: a nonzero exit with <message> in the
# output and no traceback, so a crash for another reason is not a pass
# (roadmap Phase 38d, RW22)
stops_with() {
    local msg="$1" log
    shift
    if log=$("$@" 2>&1); then
        echo "  exit 0, expected a failure with: ${msg}"
        return 1
    fi
    if ! grep -qF -- "${msg}" <<< "${log}"; then
        echo "  failed without: ${msg}"; tail -3 <<< "${log}" | sed 's/^/  | /'
        return 1
    fi
    if grep -qF 'Traceback (most recent call last)' <<< "${log}"; then
        echo "  a traceback beside: ${msg}"
        return 1
    fi
}

# make_results <dir> <samples...>: a BugBuster results directory for the samples
make_results() {
    local dir="$1"
    shift
    mkdir -p "${dir}/01_quality_control/summary" "${dir}/02_taxonomy/tables" "${dir}/02_taxonomy/sylph"
    head -1 "${FIX}/Reads_report.csv" > "${dir}/01_quality_control/summary/Reads_report.csv"
    for s in "$@"; do
        grep "^${s}," "${FIX}/Reads_report.csv" >> "${dir}/01_quality_control/summary/Reads_report.csv"
        mkdir -p "${dir}/05_arg_prediction/read_level/kmarvel/${s}"
        cp "${KM}/${s}_kmarvel.tsv" "${dir}/05_arg_prediction/read_level/kmarvel/${s}/"
        [ -e "${FIX}/${s}_sylph_gtdb.tsv" ] && cp "${FIX}/${s}_sylph_gtdb.tsv" "${dir}/02_taxonomy/sylph/"
        if [ -e "${FIX}/rgi/${s}_rgi_bwt.allele_mapping_data.txt" ]; then
            mkdir -p "${dir}/05_arg_prediction/read_level/rgi/${s}"
            cp "${FIX}/rgi/${s}_rgi_bwt.allele_mapping_data.txt" "${dir}/05_arg_prediction/read_level/rgi/${s}/"
        fi
        if [ -e "${FIX}/rgi/${s}_rgi_kmer_61mer_analysis.gene.txt" ]; then
            mkdir -p "${dir}/05_arg_prediction/read_level/rgi_kmer/${s}"
            cp "${FIX}/rgi/${s}_rgi_kmer_61mer_analysis.gene.txt" "${dir}/05_arg_prediction/read_level/rgi_kmer/${s}/"
        fi
    done
    # the tables hold sampleA only (sampleB has no sylph genome, so a run of
    # sampleB alone has no taxonomy tables)
    case " $* " in *" sampleA "*) cp "${FIX}"/sylph_gtdb_*.tsv "${dir}/02_taxonomy/tables/" ;; esac
    # run-level ARGs-OAP and read functional tables, with this directory's samples only
    local oap="${dir}/05_arg_prediction/read_level/args_oap_summary" func="${dir}/07_functional_annotation/summary"
    mkdir -p "${oap}" "${func}"
    for t in args_oap_long args_oap_cells; do
        head -1 "${FIX}/args_oap/${t}.tsv" > "${oap}/${t}.tsv"
        for s in "$@"; do grep "^${s}"$'\t' "${FIX}/args_oap/${t}.tsv" >> "${oap}/${t}.tsv" || true; done
    done
    for t in read_function_abundance read_annotated_fraction read_sample_summary; do
        head -1 "${FIX}/functional/${t}.tsv" > "${func}/${t}.tsv"
        for s in "$@"; do grep "^${s}"$'\t' "${FIX}/functional/${t}.tsv" >> "${func}/${t}.tsv" || true; done
    done
    for s in "$@"; do
        if [ -e "${FIX}/functional/${s}.ags.tsv" ]; then
            mkdir -p "${dir}/07_functional_annotation/microbecensus/${s}"
            cp "${FIX}/functional/${s}.ags.tsv" "${dir}/07_functional_annotation/microbecensus/${s}/"
        fi
    done
    # software_versions.yml as published by older runs: the (removed) KARGVA entry indented with its heredoc
    # terminator left in (tab-indented module) and RGI's multi-line junk, so it is not valid YAML
    mkdir -p "${dir}/pipeline_info"
    printf '       "KARGVA":\n           kargva: 1.0\n       END_VERSIONS\n"KARGA":\n    karga: 1.1\n"KMARVEL":\n    kmarvel: 1.0.0\n"ARGS_OAP":\n    args_oap: 4.0.0\n"RGI_BWT":\n    rgi:\n\n\nunknown\n    kma:  Invalid option:\t--version\n"QC:FASTP":\n    fastp: 1.0.1\n"READ_FUNCTIONAL:WOLTKA_CLASSIFY":\n    woltka: 0.1.7\n"TAXONOMY:SYLPH_PROFILE":\n    sylph: 1.0.0\n' \
        > "${dir}/pipeline_info/software_versions.yml"
}

echo "=== results_summary.py test suite ==="
[ "${RS_TEST_HOST:-0}" = "1" ] && echo "python: host" || echo "image: ${SUMMARY_IMG}"
cd "${TMP_DIR}"
make_results run1/results sampleA sampleB
mkdir -p run1/results/05_arg_prediction/contig_level/summary
cp "${FIX}/contig/Contig_tax_and_arg_prediction.tsv" run1/results/05_arg_prediction/contig_level/summary/

check "single run with metadata, grouping and ordering" \
    py "${SUMMARY}" --results run1/results --outdir out --metadata "${FIX}/metadata.tsv" \
        --group-by subject --order-by visit --min-clean-pairs 10000
for f in samples_qc taxonomy_long taxonomy_species_wide taxonomy_species_prevalence watchlist arg_long \
         arg_gene_rpkm arg_presence arg_drug_class_rpkm arg_priority_panel group_arg_detection; do
    check "table ${f}.tsv written" test -s "out/tables/${f}.tsv"
done
check "Excel workbook written" test -s out/results_summary.xlsx
check "HTML report written: a page per section, the entry page links to it" \
    test -s out/report/index.html -a -s out/report/args.html -a -s out/report/methods.html -a -s out/report/dictionary.html
check "results_summary.html sends the browser to the report" grep -q 'url=report/index.html' out/results_summary.html
check "HTML report loads nothing from the network" no_external out
check "PDF report written" test -s out/results_summary.pdf
check "QC, taxonomy and ARG figures written" test -s out/figures/qc_read_fate.png -a -s out/figures/taxonomy_species_heatmap.svg -a -s out/figures/arg_priority_heatmap.pdf
check "genus bars: no Other bar when the named genera cover every sample" py - <<'PYEOF'
import pandas as pd
bars = pd.read_csv("out/figures/taxonomy_genus_bars.csv")
assert "Other" not in set(bars["genus"]), bars
assert "together they make up every sample" in open("out/report/taxonomy.html").read()
PYEOF

check "table contents" py - "${KM}" <<'PYEOF'
import sys
import pandas as pd
km = sys.argv[1]
qc = pd.read_csv("out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "clean_pairs"] == 60000, qc.at["sampleA", "clean_pairs"]
assert qc.at["sampleB", "raw_pairs"] == 2500
assert not qc.at["sampleA", "low_depth"] and qc.at["sampleB", "low_depth"]
assert qc.at["sampleB", "arg_status"] == "NA_low_depth"
assert qc.at["sampleA", "subject"] == "S1"

arg = pd.read_csv("out/tables/arg_long.tsv", sep="\t")
ref = pd.read_csv(f"{km}/sampleA_kmarvel.tsv", sep="\t")
for name, gene, tier, cat in (("CTX-M-107", "CTX-M", 2, "ESBL"), ("TEM-117", "TEM", 2, "broad_spectrum_bla")):
    row = arg[arg["aro_full_name"] == name].iloc[0]
    assert (row["gene"], row["tier"], row["category"]) == (gene, tier, cat), row
    r = ref[ref["aro_full_name"] == name].iloc[0]
    rpm = r["supporting_reads"] / 60000 * 1e6
    rpkm = rpm / (len(r["reference_sequence"]) * 3 / 1000)
    assert abs(row["rpm"] - rpm) < 1e-6 and abs(row["rpkm"] - rpkm) < 1e-6, (row["rpm"], rpm, row["rpkm"], rpkm)

pres = pd.read_csv("out/tables/arg_presence.tsv", sep="\t", index_col=0)
assert str(pres.at["CTX-M", "sampleA"]) == "1"
assert pres.at["CTX-M", "sampleB"] == "NA_low_depth"

tax = pd.read_csv("out/tables/taxonomy_long.tsv", sep="\t").set_index("taxon_id")
assert bool(tax.at["GCA_047199095.1", "species_call_uncertain"])
assert not bool(tax.at["GCF_000009045.1", "species_call_uncertain"])
assert tax.at["GCF_000009045.1", "est_read_pairs"] == 12507

grp = pd.read_csv("out/tables/group_arg_detection.tsv", sep="\t")
assert set(grp["pattern"]) == {"V1:+ V2:NA"}, grp["pattern"]
PYEOF

# counts stay integers when a sample has no value, and a sample without a read count has a blank low_depth (roadmap
# Phase 38a, RW5; review W5-05, W5-09): sampleB has no sylph profile; in run1_noreads it is not in Reads_report.csv
check "a count column with a blank is written as integers (n_species)" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert q.at["sampleB", "n_species"] == "" and q.at["sampleA", "n_species"] != "", q["n_species"]
assert "." not in q.at["sampleA", "n_species"], q["n_species"]
PYEOF
cp -r run1 run1_noreads
sed -i '/^sampleB,/d' run1_noreads/results/01_quality_control/summary/Reads_report.csv
check "summary of a directory whose reads report lacks a sample" \
    py "${SUMMARY}" --results run1_noreads/results --outdir noreads_out --min-clean-pairs 10000 --no-excel
check "a sample without a read count: blank low_depth and depth, the other sample's counts integers" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("noreads_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert (q.at["sampleB", "low_depth"], q.at["sampleB", "clean_pairs"], q.at["sampleB", "depth_class"]) == ("", "", ""), q.loc["sampleB"]
assert q.at["sampleA", "low_depth"] == "False", q["low_depth"]
assert (q.at["sampleA", "raw_pairs"], q.at["sampleA", "clean_pairs"]) == ("65000", "60000"), q.loc["sampleA"]
for c in [c for c in q.columns if c.startswith(("n_arg_calls_tier", "n_genes_")) or c in ("acquired_genes", "sarg_n_subtypes")]:
    assert not any(v.endswith(".0") for v in q[c]), (c, list(q[c]))
d = pd.read_csv("noreads_out/tables/sequencing_depth.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert d.at["sampleA", "clean_pairs"] == "60000" and d.at["sampleB", "clean_pairs"] == "", d["clean_pairs"]
PYEOF

check "contig ARGs on plasmids, viruses and proviruses (arg_contig_mobile)" py - <<'PYEOF'
import pandas as pd
mob = pd.read_csv("out/tables/arg_contig_mobile.tsv", sep="\t")
assert list(mob.columns[:3]) == ["assembly", "batch", "arg_class"] and set(mob["batch"]) == {"run1"}, mob
mob = mob.set_index(["assembly", "arg_class"])
assert list(mob.index) == [("sampleA", "tetracycline"), ("sampleA", "bacitracin"), ("sampleA", "multidrug")], mob
tet = mob.loc[("sampleA", "tetracycline")]
assert (tet["arg_genes"], tet["arg_genes_on_plasmid"], tet["arg_genes_on_virus"], tet["arg_genes_in_provirus"]) \
    == (2, 1, 0, 0) and tet["pct_mobile"] == 50.0, tet
assert mob.loc[("sampleA", "bacitracin"), "arg_genes_on_virus"] == 1
assert mob.loc[("sampleA", "multidrug"), "arg_genes_in_provirus"] == 1
md = open("out/README.md").read()
assert "ICE" in md or "integrative conjugative" in md
for stage in ("| Contig taxonomy and ARGs", "| Plasmid / virus classification of contigs (geNomad)"):
    row = next(l for l in md.splitlines() if l.startswith(stage))
    assert "| ran |" in row, row
PYEOF

# two merged co-assembly batches: both contig tables say 'coassembly', so the batch keeps them apart
make_results co1/results sampleA
make_results co2/results sampleB
for b in co1 co2; do
    mkdir -p "${b}/results/05_arg_prediction/contig_level/summary"
    sed 's/^sampleA\t/coassembly\t/' "${FIX}/contig/Contig_tax_and_arg_prediction.tsv" \
        > "${b}/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
done
check "merge of two co-assembly batches" \
    py "${SUMMARY}" --results co1/results co2/results --outdir co_out --min-clean-pairs 10000 --no-excel
check "arg_contig_mobile keeps the two co-assemblies apart (batch in the key)" py - <<'PYEOF'
import pandas as pd
mob = pd.read_csv("co_out/tables/arg_contig_mobile.tsv", sep="\t")
tet = mob[mob["arg_class"] == "tetracycline"]
assert sorted(tet["batch"]) == ["co1", "co2"] and set(tet["assembly"]) == {"coassembly"}, tet
assert list(tet["arg_genes"]) == [2, 2], tet
PYEOF

check "ARGs-OAP tables: SARG subtypes and types in copies per cell, cell estimates" py - <<'PYEOF'
import pandas as pd
sl = pd.read_csv("out/tables/arg_sarg_long.tsv", sep="\t")
assert sorted(sl["sarg_subtype"]) == ["multidrug__adeF", "novobiocin__novA", "polymyxin__rosB",
                                      "tetracycline__tetA(48)"] and set(sl["sample"]) == {"sampleA"}, sl
tet = sl[sl["sarg_subtype"] == "tetracycline__tetA(48)"].iloc[0]
# 4 reads (2 from the singletons), 0.548105 copies over 16 cells (pairs + singletons)
assert tet["read_count"] == 4 and abs(tet["copies_per_cell"] - 0.548104956 / 16) < 1e-9
assert {"subject", "visit", "batch"} <= set(sl.columns)
typ = pd.read_csv("out/tables/arg_sarg_type_cpc.tsv", sep="\t", index_col=0)
assert abs(float(typ.at["tetracycline", "sampleA"]) - 0.548104956 / 16) < 1e-9
# sampleB is low depth (--min-clean-pairs 10000) with no SARG hit: unknown, not absent
assert typ.at["novobiocin", "sampleB"] == "NA_low_depth"
sub = pd.read_csv("out/tables/arg_sarg_subtype_cpc.tsv", sep="\t", index_col=[0, 1])
assert ("multidrug", "multidrug__adeF") in sub.index
qc = pd.read_csv("out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "args_oap_ncell"] == 16 and qc.at["sampleA", "args_oap_n16S"] == 32
assert qc.at["sampleA", "sarg_n_subtypes"] == 4
assert abs(qc.at["sampleA", "sarg_copies_per_cell"] - pd.to_numeric(typ["sampleA"]).sum()) < 1e-12
assert abs(qc.at["sampleA", "sarg_copies_per_cell"] - 0.895062 / 16) < 1e-6
PYEOF
check "ARGs-OAP figure written" test -s out/figures/arg_sarg_type_heatmap.svg

check "read functional and MicrobeCensus: CPGE tables, COG names, samples_qc columns" py - "${FIX}" <<'PYEOF'
import sys
import pandas as pd
fix = sys.argv[1]
ko = pd.read_csv("out/tables/function_read_ko.tsv", sep="\t", index_col=0)
src = pd.read_csv(f"{fix}/functional/read_function_abundance.tsv", sep="\t")
row = src[(src["sample_id"] == "sampleA") & (src["ontology"] == "ko") & (src["accession"] == "K00001")].iloc[0]
assert abs(float(ko.at["K00001", "sampleA"]) - row["abundance_cpge"]) < 1e-9
assert ko.at["K00001", "description"].startswith("E1.1.1.1")
# sampleB is low depth and has no MicrobeCensus: a term found there has no CPGE (NA_no_ags), a term not found
# is unknown (NA_low_depth), as in the ARG RPKG tables (R5-03)
# (every fixture KO is found in sampleB; the not-found case is the nob fixture below)
assert set(ko["sampleB"]) == {"NA_no_ags"}
cog = pd.read_csv("out/tables/function_read_cog.tsv", sep="\t", index_col=0)
assert cog.at["E", "description"] == "Amino acid transport and metabolism"
long = pd.read_csv("out/tables/function_read_long.tsv", sep="\t")
assert set(long["sample"]) == {"sampleA", "sampleB"} and "abundance_tpm" not in long
assert long.loc[long["ontology"] == "cog", "term_description"].notna().all()
qc = pd.read_csv("out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "mc_genome_equivalents"] == 2.0 and qc.at["sampleA", "mc_avg_genome_size_bp"] == 3e6
assert qc.at["sampleA", "func_reads_assigned"] == 20 and qc.at["sampleA", "func_fraction_annotated"] == 0.9
assert pd.isna(qc.at["sampleB", "mc_genome_equivalents"])
PYEOF
check "COG figure written" test -s out/figures/function_cog_heatmap.png
make_results nob/results sampleA sampleB
awk -F'\t' '!($1 == "sampleB" && $4 == "ko" && $5 == "K00002")' "${FIX}/functional/read_function_abundance.tsv" \
    > nob/results/07_functional_annotation/summary/read_function_abundance.tsv
check "a term not found in a low-depth sample without MicrobeCensus" \
    py "${SUMMARY}" --results nob/results --outdir nob_out --min-clean-pairs 10000 --no-excel
check "found there: NA_no_ags; not found: NA_low_depth (R5-03)" py - <<'PYEOF'
import pandas as pd
ko = pd.read_csv("nob_out/tables/function_read_ko.tsv", sep="\t", index_col=0)
assert ko.at["K00002", "sampleB"] == "NA_low_depth", ko["sampleB"].to_dict()
assert set(ko.drop(index="K00002")["sampleB"]) == {"NA_no_ags"}, ko["sampleB"].to_dict()
PYEOF
check "--min-clean-pairs 100: a sample without MicrobeCensus is NA_no_ags in the CPGE tables" \
    py "${SUMMARY}" --results run1/results --outdir lowmin --min-clean-pairs 100 --no-excel
check "NA_no_ags" py - <<'PYEOF'
import pandas as pd
ko = pd.read_csv("lowmin/tables/function_read_ko.tsv", sep="\t", index_col=0)
assert set(ko["sampleB"]) == {"NA_no_ags"} and pd.to_numeric(ko["sampleA"]).gt(0).any()
PYEOF

check "README.md and LLM_GUIDE.md" py - <<'PYEOF'
import os, re
md = open("out/README.md").read()
for text in ("## What ran", "## Tables", "## Figures", "## Units and missing values", "## ARG reporting tiers",
             "`tables/arg_long.tsv`", "`tables/arg_sarg_long.tsv`", "## Software versions", "ARGs-OAP"):
    assert text in md, text
# stage table: the fixture's versions file lists RGI_BWT and the RGI table is there; no assembly
row = next(l for l in md.splitlines() if l.startswith("| Read-level ARGs: RGI"))
assert "| ran |" in row, row
assert re.search(r"\| Assembly \(MEGAHIT\) \| not run \|", md)
# versions read line by line from the invalid YAML
assert "| KARGVA | kargva | 1.0 |" in md and "| RGI_BWT | kma | unknown |" in md
assert not os.path.exists("out/README.docx")
guide = open("out/LLM_GUIDE.md").read()
for text in ("## Run facts", "n_samples: 2", "## Pitfalls", "### arg_long.tsv", "### arg_sarg_long.tsv", "### samples_qc.tsv",
             "`tables/samples_qc.tsv`", "## Figures (figures/)", "### Binning and MAGs", "## Recipes"):
    assert text in guide, text
# the summary folder is what gets shared: paths relative to it, no local path, inputs by file name
html = "".join(open(p).read() for p in sorted(__import__("glob").glob("out/report/**/*.html", recursive=True)))
for doc in (md, guide, html):
    assert os.getcwd() not in doc and "00_summary/" not in doc and "results_dir" not in doc
    assert not re.search(r"--[a-z-]+ /\w", doc)  # a flag followed by an absolute path
assert "--arg-priority arg_priority_tiers.tsv" in md and "--results: " in md
assert "05_arg_prediction" not in guide
# every column row of the guide has a meaning
cols = re.findall(r"^\| `([^`]+)` \| (.*) \|$", guide, flags=re.M)
assert cols and all(meaning.strip() for _, meaning in cols), [c for c, m in cols if not m.strip()][:5]
PYEOF
check "Excel README sheet lists every table written" py - <<'PYEOF'
import os
import pandas as pd
readme = pd.read_excel("out/results_summary.xlsx", sheet_name="README")
tables = {f[:-4][:31] for f in os.listdir("out/tables")}
assert set(readme["table"]) == tables, set(readme["table"]) ^ tables
PYEOF

check "RGI genes at the coverage cutoff, k-mer hosts and the method comparison" py - <<'PYEOF'
import pandas as pd
arg = pd.read_csv("out/tables/arg_long.tsv", sep="\t")
rgi = arg[arg["method"] == "rgi"].set_index("aro_full_name")
# KPC-3 (30%) and CTX-M-15 (50%) are below the 80% cutoff
assert set(rgi.index) == {"KPC-2", "TEM-1", "poxtA", "cfrE"}, set(rgi.index)
kpc = rgi.loc["KPC-2"]
# two reference sequences: best coverage 100%, reads summed (30 + 10); read pairs = reads / 2
assert kpc["rgi_mapped_reads"] == 40 and kpc["assembly_coverage"] == 100 and kpc["supporting_reads"] == 20
rpkm = 20 / 60000 * 1e6 / 0.882
assert abs(kpc["rpkm"] - rpkm) < 1e-6
# the gene sums all its AROs, KPC-3's 4 reads (2 pairs) included
assert abs(kpc["gene_rpkm"] - (rpkm + 2 / 60000 * 1e6 / 0.882)) < 1e-6
assert kpc["rgi_kmer_hosts"].startswith("Klebsiella pneumoniae (25)") and kpc["rgi_host_check"] == "watchlist_host"
assert rgi.at["poxtA", "rgi_host_check"] == "non_watchlist_host"
assert rgi.at["poxtA", "rgi_best_ref"] == "WildCARD: Blautia producta"
assert rgi.at["cfrE", "rgi_host_check"] == "no_kmer_host" and rgi.at["cfrE", "tier"] == 1
assert rgi.at["TEM-1", "rgi_host_check"] == "watchlist_host"
comp = pd.read_csv("out/tables/arg_method_comparison.tsv", sep="\t").set_index("gene")
assert comp.at["TEM", "detected_by"] == "K-MARVEL + RGI"
assert comp.at["CTX-M", "detected_by"] == "K-MARVEL only" and bool(comp.at["CTX-M", "rgi_below_cutoff"])
assert comp.at["KPC", "detected_by"] == "RGI only" and comp.at["KPC", "rgi_read_pairs"] == 22
ov = pd.read_csv("out/tables/arg_method_overlap.tsv", sep="\t")
row = ov[(ov["unit"] == "genes") & (ov["level"] == "all")].iloc[0]
got = (row["K-MARVEL + RGI"], row["K-MARVEL only"], row["RGI only"], row["K-MARVEL only, RGI below cutoff"], row["total"])
assert got == (1, 1, 3, 1, 5), got
qc = pd.read_csv("out/tables/samples_qc.tsv", sep="\t").set_index("sample")
got = (qc.at["sampleA", "n_genes_kmarvel"], qc.at["sampleA", "n_genes_rgi"], qc.at["sampleA", "n_genes_all_methods"])
assert got == (2, 4, 1), got
assert qc.at["sampleB", "n_genes_rgi"] == 0
# depth classes: --min-clean-pairs 10000 and the default marks (10M, 20M)
assert qc.at["sampleA", "depth_class"] == "10k-10M" and qc.at["sampleB", "depth_class"] == "<10k"
html = "".join(open(p).read() for p in sorted(__import__("glob").glob("out/report/*.html")))
assert "Comparison of ARG methods" in html and "possibly a related gene of a commensal" in html
assert "samples with &gt;= 10M clean pairs" in html
# the methods page explains tiers and both methods
methods = open("out/report/methods.html").read()
assert "Reading this report</h2>" in methods and "ARG reporting tiers" in methods
assert "RGI k-mer (pathogen of origin)" in methods
import os
for gone in ("taxonomy_diversity", "taxonomy_pcoa", "group_timeline", "arg_tier1_timeline"):
    assert not os.path.exists(f"out/figures/{gone}.png"), gone
PYEOF
check "method comparison figures written" test -s out/figures/arg_method_upset.svg -a -s out/figures/arg_method_by_category.png
check "tiers presented as pipeline-defined, with a basis per tier 1 rule and the WHO / Zhang references" py - <<'PYEOF'
import glob, html, re
def text(p):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(p).read())))
me, readme = text("out/report/methods.html"), open("out/README.md").read()
assert "pipeline-defined reporting rules, not a published ranking" in me
assert "consistent with WHO BPPL 2024: carbapenem-resistant Enterobacterales" in me
assert "WHO bacterial priority pathogens list, 2024" in me and "An omics-based framework" in me
assert "who.int" in me, "the WHO report has no DOI: its URL is printed"
# the two are cited before the tools: references 1 and 2
assert re.search(r"Pathogens List 2024 \[ 1 \]", me) and re.search(r"pathogen hosts\) \[ 2 \]", me), me[:300]
assert "| Tier | Meaning | Categories (rule notes) | Basis |" in readme and "High-concern acquired" in readme
for p in glob.glob("out/report/**/*.html", recursive=True) + ["out/README.md", "out/LLM_GUIDE.md"]:
    assert "clinical priority" not in open(p).read().lower(), p
PYEOF
documented() {
    # documented <outdir> <args...>: a run whose every emitted column is in summary_docs.TABLE_DOCS
    local out="$1"
    shift
    py "${SUMMARY}" --outdir "${out}" --no-excel "$@" > "${out}.log" 2>&1 || return 1
    ! grep -q "columns without documentation" "${out}.log"
}
check "every column documented (metadata, grouping, every method)" \
    documented docs1 --results run1/results --metadata "${FIX}/metadata.tsv" --group-by subject --order-by visit \
        --min-clean-pairs 10000
check "no stale column documentation (only columns this fixture cannot produce are unused)" py - "${REPO_DIR}/bin" <<'PYEOF'
import os, sys
import pandas as pd
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
from summary_docs import unused_doc_columns
tables = {}
for f in sorted(os.listdir("docs1/tables")):
    name = f[:-4]
    df = pd.read_csv(f"docs1/tables/{f}", sep="\t")
    tables[name] = (df, False)
unused = set(unused_doc_columns(tables, "subject"))
# --card-prevalence columns and mean_read_length (fastp JSON) have no fixture
allowed = {("arg_long", "card_plasmid_associated"), ("arg_long", "candidate_hosts"), ("samples_qc", "mean_read_length"),
           # the assembly and contig functional columns (tested on tests/data/summary/stages below)
           ("samples_qc", "pct_reads_on_genes"), ("samples_qc", "func_contig_genes_annotated_pct"),
           ("samples_qc", "func_contig_annotated_by_abundance_pct"),
           # CheckV's tier counts (tested on a copy of this fixture with CheckV columns below)
           ("arg_contig_mobile", "arg_genes_viral_checkv_high"), ("arg_contig_mobile", "arg_genes_viral_checkv_medium"),
           ("arg_contig_mobile", "arg_genes_viral_checkv_low"),
           ("arg_contig_mobile", "arg_genes_viral_checkv_not_determined"),
           # Nonpareil's columns (tested on a copy of this fixture with Nonpareil tables below)
           ("samples_qc", "nonpareil_coverage"), ("samples_qc", "nonpareil_diversity"),
           ("samples_qc", "nonpareil_depth_95pct"),
           # ARGs-OAP through argNorm's CARD mapping (tested on tests/data/summary/argnorm below)
           ("arg_method_comparison", "detected_args_oap"), ("arg_method_comparison", "args_oap_read_hits"),
           ("samples_qc", "n_genes_args_oap"),
           # IntegronFinder's ARG count (tested on a copy of this fixture with integron columns below)
           ("arg_contig_mobile", "arg_genes_in_integron"),
           # ISEScan's ARG count (tested on a copy of this fixture with IS columns below)
           ("arg_contig_mobile", "arg_genes_near_is"),
           # sequencing_depth: Nonpareil's columns and ARGs-OAP's (tested on the Nonpareil and argNorm fixtures below)
           ("sequencing_depth", "nonpareil_coverage"), ("sequencing_depth", "nonpareil_diversity"),
           ("sequencing_depth", "nonpareil_depth_95pct"), ("sequencing_depth", "arg_richness_args_oap"),
           ("sequencing_depth", "arg_saturation_args_oap"), ("sequencing_depth", "arg_detection_reads_args_oap")}
assert unused <= allowed, sorted(unused - allowed)
PYEOF

# CheckV (--checkv_prediction, roadmap Phase 16 G2): its columns in the contig table add the CheckV tier counts to
# arg_contig_mobile and change nothing else. The virus contig's BCRA is High-quality; ACRA sits in two proviruses,
# Low- and Medium-quality, and counts once, at medium. Merged with a batch without CheckV, that batch's counts are
# blank
add_checkv() {
    # add_checkv <contig table>: CheckV's four columns after geNomad's, filled for ACRA and BCRA
    py - "$1" <<'PYEOF'
import sys
import pandas as pd
p = sys.argv[1]
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
i = list(t.columns).index("plasmid_conjugation_genes") + 1
for k, c in enumerate(["checkv_quality", "checkv_completeness", "checkv_contamination", "checkv_provirus"]):
    t.insert(i + k, c, "")
acra = t["ARG_gene"] == "ACRA"
t.loc[acra, ["provirus", "checkv_quality", "checkv_completeness", "checkv_contamination", "checkv_provirus"]] = \
    ["200-900;1000-1200", "Low-quality;Medium-quality", "12.5;61.0", "0.0;3.2", "No;Yes"]
t.loc[t["ARG_gene"] == "BCRA", ["checkv_quality", "checkv_completeness", "checkv_contamination", "checkv_provirus"]] = \
    ["High-quality", "93.4", "0.0", "No"]
t.to_csv(p, sep="\t", index=False)
PYEOF
}
cp -r run1 run1_cv
add_checkv run1_cv/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv
check "the same tree without CheckV, plain options" \
    documented docs_plain_out --results run1/results --batch-labels run1 --min-clean-pairs 10000
check "CheckV: every column documented" \
    documented run1_cv_out --results run1_cv/results --batch-labels run1 --min-clean-pairs 10000
check "CheckV: tier counts appended to arg_contig_mobile, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
old = pd.read_csv("out/tables/arg_contig_mobile.tsv", sep="\t")
new = pd.read_csv("run1_cv_out/tables/arg_contig_mobile.tsv", sep="\t")
cv = ["arg_genes_viral_checkv_high", "arg_genes_viral_checkv_medium", "arg_genes_viral_checkv_low",
      "arg_genes_viral_checkv_not_determined"]
assert list(new.columns) == list(old.columns) + cv, new.columns
assert new[list(old.columns)].equals(old), "CheckV changed another arg_contig_mobile column"
m = new.set_index("arg_class")
assert list(m.loc["bacitracin", cv]) == [1, 0, 0, 0], m.loc["bacitracin"]
assert list(m.loc["multidrug", cv]) == [0, 1, 0, 0], m.loc["multidrug"]
assert list(m.loc["tetracycline", cv]) == [0, 0, 0, 0], m.loc["tetracycline"]
assert (m[cv].sum(axis=1) == m["arg_genes_on_virus"] + m["arg_genes_in_provirus"]).all()
# out/ ran with metadata and grouping options: compare with a run of run1 without them
differ = [t for t in sorted(os.listdir("docs_plain_out/tables"))
          if not filecmp.cmp(f"docs_plain_out/tables/{t}", f"run1_cv_out/tables/{t}", shallow=False)]
assert differ == ["arg_contig_mobile.tsv"], differ
md = open("run1_cv_out/README.md").read()
assert "CheckV's quality tiers" in md and "CheckV's quality tiers" not in open("docs_plain_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Virus quality (CheckV)"))
assert "| ran |" in row, row
PYEOF
# a co-assembly batch with CheckV merged with one without: the latter's tier counts are blank
cp -r co1 co1_cv
add_checkv co1_cv/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv
check "CheckV: a batch without CheckV merged with one with it" \
    documented cv_merge_out --results co1_cv/results co2/results --batch-labels cv plain --min-clean-pairs 10000
check "CheckV: the batch without CheckV has blank tier counts" py - <<'PYEOF'
import pandas as pd
m = pd.read_csv("cv_merge_out/tables/arg_contig_mobile.tsv", sep="\t", dtype=str, keep_default_na=False)
plain, cv = m[m["batch"] == "plain"], m[m["batch"] == "cv"]
assert not plain.empty and (plain["arg_genes_viral_checkv_high"] == "").all(), plain
assert set(cv["arg_genes_viral_checkv_high"]) == {"0", "1"}, cv
PYEOF
# a CheckV batch whose contig table has no ARG rows, merged with a batch without CheckV: no CheckV columns to count
# on (this stopped the summary with KeyError: 'checkv_quality')
cp -r co1_cv co1_cv_noarg
py - co1_cv_noarg/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv <<'PYEOF'
import sys
import pandas as pd
t = pd.read_csv(sys.argv[1], sep="\t", dtype=str, keep_default_na=False)
t[t["ARG_gene"] == ""].to_csv(sys.argv[1], sep="\t", index=False)
PYEOF
check "CheckV: a CheckV batch without ARGs merged with one without CheckV" \
    documented cv_noarg_out --results co1_cv_noarg/results co2/results --batch-labels cv plain --min-clean-pairs 10000

# AMRFinderPlus on the contigs (--amrfinderplus_prediction, roadmap Phase 32b, CT1): the contig table's gene_id and
# amrfinderplus_* columns and the argNorm table give arg_contig_amrfinderplus and arg_contig_method_overlap; every
# other table is unchanged. ACRA's gene k141_0_1 is also an AMRFinderPlus allele (blaTEM-1, ALLELEX); k141_820_2 is
# called by AMRFinderPlus only (tet(W)); the argNorm table also holds a STRESS row, which is left out
add_amrfinderplus() {
    # add_amrfinderplus <results dir> [assembly]: gene_id and AMRFinderPlus columns in the contig table, and the
    # assembly's argNorm table (assembly sampleA by default)
    py - "$1" "${2:-sampleA}" <<'PYEOF'
import os, sys
import pandas as pd
root, assembly = sys.argv[1], sys.argv[2]
p = f"{root}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
genes = {"ACRA": "k141_0_1", "TETM": "k141_0_2", "MEFA": "k141_820_1", "BCRA": "k141_231_1"}
t.insert(2, "gene_id", t["ARG_gene"].map(genes).fillna(""))
cols = ["amrfinderplus_symbol", "amrfinderplus_name", "amrfinderplus_class", "amrfinderplus_subclass",
        "amrfinderplus_method", "amrfinderplus_identity", "amrfinderplus_coverage", "amrfinderplus_accession",
        "amrfinderplus_start", "amrfinderplus_stop"]
for c in cols:
    t[c] = ""
tem = ["blaTEM-1", "class A beta-lactamase TEM-1", "BETA-LACTAM", "BETA-LACTAM", "ALLELEX", "100.00", "100.00",
       "WP_000027057.1", "1", "397"]
t.loc[t["ARG_gene"] == "ACRA", cols] = tem
new = t[t["contig_name"] == "k141_820"].iloc[[0]].copy()
for c in t.columns[t.columns.get_loc("ARG_gene"):t.columns.get_loc("counts") + 1]:
    new[c] = ""
new["gene_id"] = "k141_820_2"
new[cols] = ["tet(W)", "tetracycline resistance ribosomal protection protein Tet(W)", "TETRACYCLINE", "TETRACYCLINE",
             "BLASTP", "98.50", "100.00", "WP_000691735.1", "400", "900"]
pd.concat([t, new], ignore_index=True).to_csv(p, sep="\t", index=False)
d = f"{root}/05_arg_prediction/contig_level/amrfinderplus/{assembly}"
os.makedirs(d, exist_ok=True)
head = ["Protein id", "Contig id", "Start", "Stop", "Strand", "Element symbol", "Element name", "Scope", "Type",
        "Subtype", "Class", "Subclass", "Method", "Target length", "Reference sequence length",
        "% Coverage of reference", "% Identity to reference", "Alignment length", "Closest reference accession",
        "Closest reference name", "HMM accession", "HMM description", "ARO", "ARO_name", "Cut_Off",
        "confers_resistance_to", "confers_resistance_to_names", "resistance_to_drug_classes",
        "resistance_to_drug_classes_names"]
rows = [["NA", "k141_0", "1", "397", "+", "blaTEM-1", "class A beta-lactamase TEM-1", "core", "AMR", "AMR",
         "BETA-LACTAM", "BETA-LACTAM", "ALLELEX", "286", "286", "100.00", "100.00", "286", "WP_000027057.1", "TEM-1",
         "NA", "NA", "ARO:3000873", "TEM-1", "Strict", "ARO:0000054", "ampicillin", "ARO:0000044", "penam"],
        ["k141_820_2", "k141_820", "400", "900", "+", "tet(W)", "tetracycline resistance ribosomal protection protein Tet(W)",
         "core", "AMR", "AMR", "TETRACYCLINE", "TETRACYCLINE", "BLASTP", "639", "639", "100.00", "98.50", "639",
         "WP_000691735.1", "Tet(W)", "NA", "NA", "ARO:3000194", "tet(W)", "Strict", "ARO:0000051", "tetracycline",
         "ARO:3000050", "tetracycline antibiotic"],
        ["k141_231_1", "k141_231", "10", "300", "+", "merR", "mercury resistance regulator MerR", "plus", "STRESS",
         "METAL", "MERCURY", "MERCURY", "BLASTP", "96", "144", "66.00", "80.00", "96", "WP_000000004.1", "MerR",
         "NA", "NA", "", "", "", "", "", "", ""]]
with open(f"{d}/{assembly}.amrfinderplus.argnorm.tsv", "w") as fh:
    fh.write("# argNorm version: 1.1.0\n" + "\t".join(head) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
PYEOF
}
cp -r run1 run1_amr
add_amrfinderplus run1_amr/results
check "AMRFinderPlus: the same tree without it, with the CARD metadata" \
    documented amr_plain_out --results run1/results --batch-labels run1 --min-clean-pairs 10000 --kmarvel-db "${FIX}/argnorm/card"
check "AMRFinderPlus: every column documented" \
    documented amr_out --results run1_amr/results --batch-labels run1 --min-clean-pairs 10000 --kmarvel-db "${FIX}/argnorm/card"
check "AMRFinderPlus: its two tables, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
a = pd.read_csv("amr_out/tables/arg_contig_amrfinderplus.tsv", sep="\t", dtype=str, keep_default_na=False)
assert list(a["element_symbol"]) == ["blaTEM-1", "tet(W)"], a
tem, tet = a.iloc[0], a.iloc[1]
assert (tem["gene_id"], tem["method"], tem["aro_id"], tem["found_by_deeparg"]) == ("k141_0_1", "ALLELEX", "ARO:3000873", "True"), tem
assert tem["gene"] != "" and tem["tier"] not in ("", "NA_no_aro_mapping"), tem
assert (tet["gene_id"], tet["aro_id"], tet["found_by_deeparg"]) == ("k141_820_2", "ARO:3000194", "False"), tet
assert "merR" not in set(a["element_symbol"])
o = pd.read_csv("amr_out/tables/arg_contig_method_overlap.tsv", sep="\t", dtype=str, keep_default_na=False)
got = {(r.found_by, r.deeparg_class, r.amrfinderplus_class): int(r.arg_genes) for r in o.itertuples()}
assert got == {("both", "multidrug", "BETA-LACTAM"): 1, ("amrfinderplus_only", "", "TETRACYCLINE"): 1,
               ("deeparg_only", "tetracycline", ""): 2, ("deeparg_only", "bacitracin", ""): 1}, got
differ = [t for t in sorted(os.listdir("amr_plain_out/tables"))
          if not filecmp.cmp(f"amr_plain_out/tables/{t}", f"amr_out/tables/{t}", shallow=False)]
assert differ == [], differ
extra = sorted(set(os.listdir("amr_out/tables")) - set(os.listdir("amr_plain_out/tables")))
assert extra == ["arg_contig_amrfinderplus.tsv", "arg_contig_method_overlap.tsv"], extra
md = open("amr_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Contig ARGs with AMRFinderPlus"))
assert "| ran |" in row, row
assert "Contig ARGs, second tool: AMRFinderPlus in combined mode" in open("amr_out/report/methods.html").read()
assert "called 2 ARG genes on the contigs of 1 assembly, 1 of them named to the allele" in open("amr_out/report/contig_args.html").read()
PYEOF
# AMRFinderPlus without --contig_tax_and_arg: its argNorm table is there but the contig table has no amrfinderplus
# columns, so the argNorm rows are not read (no CARD warning naming ARGs-OAP / DeepARG, which did not run)
cp -r run1 run1_amr_only
mkdir -p run1_amr_only/results/05_arg_prediction/contig_level/amrfinderplus/sampleA
cp run1_amr/results/05_arg_prediction/contig_level/amrfinderplus/sampleA/sampleA.amrfinderplus.argnorm.tsv \
    run1_amr_only/results/05_arg_prediction/contig_level/amrfinderplus/sampleA/
check "AMRFinderPlus without the contig table: summary" \
    py "${SUMMARY}" --results run1_amr_only/results --outdir amr_only_out --min-clean-pairs 10000 --no-excel \
    2> amr_only.err
check "AMRFinderPlus without the contig table: its argNorm rows are not read" bash -c \
    "! grep -qF 'no --kmarvel-db (CARD metadata)' amr_only.err && [ ! -e amr_only_out/tables/arg_contig_amrfinderplus.tsv ]"
# the contig table's AMRFinderPlus columns without the argNorm table (a copied results tree): every tier is an NA code
cp -r run1_amr run1_amr_noan
rm run1_amr_noan/results/05_arg_prediction/contig_level/amrfinderplus/sampleA/sampleA.amrfinderplus.argnorm.tsv
check "AMRFinderPlus without its argNorm table: summary" \
    py "${SUMMARY}" --results run1_amr_noan/results --outdir amr_noan_out --min-clean-pairs 10000 --no-excel
check "AMRFinderPlus without its argNorm table: tier NA_no_aro_mapping, no ARO" py - <<'PYEOF'
import pandas as pd
a = pd.read_csv("amr_noan_out/tables/arg_contig_amrfinderplus.tsv", sep="\t", dtype=str, keep_default_na=False)
assert len(a) == 2 and set(a["tier"]) == {"NA_no_aro_mapping"} and set(a["aro_id"]) == {""}, a
PYEOF
# a co-assembly batch with AMRFinderPlus merged with one without: the tables hold the AMRFinderPlus batch only, and
# the report says where it ran
cp -r co1 co1_amr
add_amrfinderplus co1_amr/results coassembly
check "AMRFinderPlus: a batch without it merged with one with it" \
    documented amr_merge_out --results co1_amr/results co2/results --batch-labels amr plain --min-clean-pairs 10000 \
    --kmarvel-db "${FIX}/argnorm/card"
check "AMRFinderPlus: only the batch where it ran, and the report says so" py - <<'PYEOF'
import pandas as pd
for t in ("arg_contig_amrfinderplus", "arg_contig_method_overlap"):
    d = pd.read_csv(f"amr_merge_out/tables/{t}.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert set(d["batch"]) == {"amr"}, (t, set(d["batch"]))
assert "AMRFinderPlus (in the results directories where it ran) in combined mode" in open("amr_merge_out/report/methods.html").read()
assert "AMRFinderPlus, in the results directories where it ran, called" in open("amr_merge_out/report/contig_args.html").read()
PYEOF

# RGI on the contig genes (--rgi_contig_prediction, roadmap Phase 34b, CT4): the contig table's rgi_* columns give
# arg_contig_rgi and the '+' vocabulary of arg_contig_method_overlap. ACRA's gene k141_0_1 is a Perfect TEM-1 (also
# AMRFinderPlus' blaTEM-1 when that ran), TETM's gene a Strict tet(M); k141_820_2 (AMRFinderPlus' tet(W), when that
# ran) and k141_231_9 (a 33 % identity vanTG, RGI only) get rows of their own
add_rgi_contig() {
    # add_rgi_contig <results dir>: RGI columns in the contig table (and gene_id when it has none)
    py - "$1" <<'PYEOF'
import sys
import pandas as pd
p = f"{sys.argv[1]}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
if "gene_id" not in t:
    genes = {"ACRA": "k141_0_1", "TETM": "k141_0_2", "MEFA": "k141_820_1", "BCRA": "k141_231_1"}
    t.insert(2, "gene_id", t["ARG_gene"].map(genes).fillna(""))
cols = ["rgi_aro_name", "rgi_aro_id", "rgi_cut_off", "rgi_identity", "rgi_coverage", "rgi_model_type", "rgi_snps",
        "rgi_drug_class", "rgi_resistance_mechanism", "rgi_gene_family"]
at = t.columns.get_loc("amrfinderplus_stop" if "amrfinderplus_stop" in t else "counts") + 1
for i, c in enumerate(cols):
    t.insert(at + i, c, "")
hom = "protein homolog model"
tem = ["TEM-1", "ARO:3000873", "Perfect", "100.0", "100.0", hom, "", "monobactam; cephalosporin; penam",
       "antibiotic inactivation", "TEM beta-lactamase"]
tetm = ["tet(M)", "ARO:3000186", "Strict", "97.5", "100.0", hom, "", "tetracycline antibiotic",
        "antibiotic target protection", "tetracycline-resistant ribosomal protection protein"]
tetw = ["tet(W)", "ARO:3000194", "Strict", "98.5", "100.0", hom, "", "tetracycline antibiotic",
        "antibiotic target protection", "tetracycline-resistant ribosomal protection protein"]
vant = ["vanTG", "ARO:3002972", "Strict", "32.96", "101.4", hom, "", "glycopeptide antibiotic",
        "antibiotic target alteration", "glycopeptide resistance gene cluster; vanT"]
t.loc[t["ARG_gene"] == "ACRA", cols] = tem
t.loc[(t["ARG_gene"] == "TETM") & (t["contig_name"] == "k141_0"), cols] = tetm
new = []
if "amrfinderplus_symbol" in t:
    t.loc[t["gene_id"] == "k141_820_2", cols] = tetw
else:
    new.append(("k141_820", "k141_820_2", tetw))
new.append(("k141_231", "k141_231_9", vant))
for contig, gene, values in new:
    row = t[t["contig_name"] == contig].iloc[[0]].copy()
    for c in t.columns[t.columns.get_loc("ARG_gene"):t.columns.get_loc("rgi_aro_name")]:
        row[c] = ""
    row["gene_id"] = gene
    row[cols] = values
    t = pd.concat([t, row], ignore_index=True)
t.to_csv(p, sep="\t", index=False)
PYEOF
}
cp -r run1_amr run1_amr_rgi
add_rgi_contig run1_amr_rgi/results
check "RGI on the contigs: every column documented" \
    documented rgic_out --results run1_amr_rgi/results --batch-labels run1 --min-clean-pairs 10000 --kmarvel-db "${FIX}/argnorm/card"
check "RGI on the contigs: arg_contig_rgi, the '+' overlap vocabulary, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
r = pd.read_csv("rgic_out/tables/arg_contig_rgi.tsv", sep="\t", dtype=str, keep_default_na=False)
assert list(r["aro_name"]) == ["TEM-1", "tet(M)", "vanTG", "tet(W)"], r
by = {x.aro_name: x for x in r.itertuples()}
assert (by["TEM-1"].gene_id, by["TEM-1"].gene, by["TEM-1"].cut_off, by["TEM-1"].found_by_deeparg,
        by["TEM-1"].found_by_amrfinderplus) == ("k141_0_1", "TEM", "Perfect", "True", "True"), by["TEM-1"]
assert (by["tet(M)"].found_by_deeparg, by["tet(M)"].found_by_amrfinderplus) == ("True", "False")
assert (by["tet(W)"].found_by_deeparg, by["tet(W)"].found_by_amrfinderplus) == ("False", "True")
assert (by["vanTG"].gene_id, by["vanTG"].identity_pct, by["vanTG"].found_by_deeparg,
        by["vanTG"].found_by_amrfinderplus) == ("k141_231_9", "32.96", "False", "False")
assert by["TEM-1"].drug_classes == "monobactam;cephalosporin;penam"
assert set(r["tier"]) <= {"1", "2", "3", "4"}, set(r["tier"])
a = pd.read_csv("rgic_out/tables/arg_contig_amrfinderplus.tsv", sep="\t", dtype=str, keep_default_na=False)
assert list(a["found_by_rgi"]) == ["True", "True"], a
# a gene both have takes AMRFinderPlus' tier (RGI on the contigs follows)
assert by["TEM-1"].tier == a.iloc[0]["tier"] and by["tet(W)"].tier == a.iloc[1]["tier"]
old = pd.read_csv("amr_out/tables/arg_contig_amrfinderplus.tsv", sep="\t", dtype=str, keep_default_na=False)
assert a.drop(columns="found_by_rgi").equals(old), "RGI changed arg_contig_amrfinderplus"
o = pd.read_csv("rgic_out/tables/arg_contig_method_overlap.tsv", sep="\t", dtype=str, keep_default_na=False)
got = {(x.found_by, x.deeparg_class, x.amrfinderplus_class, x.rgi_drug_class): int(x.arg_genes) for x in o.itertuples()}
assert got == {("deeparg+amrfinderplus+rgi", "multidrug", "BETA-LACTAM", "monobactam;cephalosporin;penam"): 1,
               ("deeparg+rgi", "tetracycline", "", "tetracycline antibiotic"): 1,
               ("deeparg", "tetracycline", "", ""): 1, ("deeparg", "bacitracin", "", ""): 1,
               ("amrfinderplus+rgi", "", "TETRACYCLINE", "tetracycline antibiotic"): 1,
               ("rgi", "", "", "glycopeptide antibiotic"): 1}, got
changed = {"arg_contig_amrfinderplus.tsv", "arg_contig_method_overlap.tsv"}
differ = [t for t in sorted(os.listdir("amr_out/tables")) if t not in changed
          and not filecmp.cmp(f"amr_out/tables/{t}", f"rgic_out/tables/{t}", shallow=False)]
assert differ == [], differ
extra = sorted(set(os.listdir("rgic_out/tables")) - set(os.listdir("amr_out/tables")))
assert extra == ["arg_contig_rgi.tsv"], extra
md = open("rgic_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Contig ARGs with RGI"))
assert "| ran |" in row, row
assert "Strict hits by each model's bit-score cutoff" in md
assert "Contig ARGs with RGI: rgi main in protein mode" in open("rgic_out/report/methods.html").read()
page = open("rgic_out/report/contig_args.html").read()
assert "reported 4 genes on the contigs of 1 assembly, 1 as a Perfect hit " in page, "RGI sentence"
assert "1 of them is called by no other contig ARG tool; its identity to the CARD reference is 33 %" in page
# DeepARG against AMRFinderPlus is counted as without RGI, and not worded "only" (RGI also calls tet(W))
assert ("Gene by gene, 1 is called by both tools, 1 by AMRFinderPlus and not DeepARG, and 3 by DeepARG and not "
        "AMRFinderPlus (RGI's calls aside; DeepARG's database") in page
PYEOF
# RGI ran and reported nothing (rgi_* columns present, all empty): no table, and the report says so
cp -r run1_amr_rgi run1_rgi_none
py - <<'PYEOF'
import pandas as pd
p = "run1_rgi_none/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
t.loc[:, [c for c in t.columns if c.startswith("rgi_")]] = ""
t.to_csv(p, sep="\t", index=False)
PYEOF
check "RGI on the contigs with no hit: every column documented" \
    documented rgic_none_out --results run1_rgi_none/results --batch-labels run1 --min-clean-pairs 10000 --kmarvel-db "${FIX}/argnorm/card"
check "RGI on the contigs with no hit: no table, the report says it found nothing" py - <<'PYEOF'
import os
assert not os.path.exists("rgic_none_out/tables/arg_contig_rgi.tsv")
page = open("rgic_none_out/report/contig_args.html").read()
assert "RGI (rgi main on the predicted proteins, CARD) reported no Perfect or Strict hit on the genes of the contigs." in page
row = next(l for l in open("rgic_none_out/README.md").read().splitlines() if l.startswith("| Contig ARGs with RGI"))
assert "| ran |" in row, row
PYEOF
# RGI on the contigs without AMRFinderPlus: the overlap table exists for DeepARG and RGI, without AMRFinderPlus'
# class column; without the CARD metadata the tiers still come from RGI's own annotation
cp -r run1 run1_rgic
add_rgi_contig run1_rgic/results
check "RGI on the contigs without AMRFinderPlus: every column documented" \
    documented rgic_alone_out --results run1_rgic/results --batch-labels run1 --min-clean-pairs 10000
check "RGI on the contigs without AMRFinderPlus: tables" py - <<'PYEOF'
import filecmp, os
import pandas as pd
r = pd.read_csv("rgic_alone_out/tables/arg_contig_rgi.tsv", sep="\t", dtype=str, keep_default_na=False)
assert "found_by_amrfinderplus" not in r.columns and len(r) == 4, r
assert set(r["tier"]) <= {"1", "2", "3", "4"} and (r["gene"] != "").all(), r
o = pd.read_csv("rgic_alone_out/tables/arg_contig_method_overlap.tsv", sep="\t", dtype=str, keep_default_na=False)
assert "amrfinderplus_class" not in o.columns, list(o.columns)
got = {x.found_by: 0 for x in o.itertuples()}
for x in o.itertuples():
    got[x.found_by] += int(x.arg_genes)
assert got == {"deeparg+rgi": 2, "deeparg": 2, "rgi": 2}, got
assert not os.path.exists("rgic_alone_out/tables/arg_contig_amrfinderplus.tsv")
PYEOF
check "RGI on the contigs: the same tree without it" \
    documented rgic_plain_out --results run1/results --batch-labels run1 --min-clean-pairs 10000
check "RGI on the contigs without AMRFinderPlus: every other table identical" py - <<'PYEOF'
import filecmp, os
differ = [t for t in sorted(os.listdir("rgic_plain_out/tables"))
          if not filecmp.cmp(f"rgic_plain_out/tables/{t}", f"rgic_alone_out/tables/{t}", shallow=False)]
assert differ == [], differ
extra = sorted(set(os.listdir("rgic_alone_out/tables")) - set(os.listdir("rgic_plain_out/tables")))
assert extra == ["arg_contig_method_overlap.tsv", "arg_contig_rgi.tsv"], extra
PYEOF
# a batch with AMRFinderPlus and RGI merged with one with AMRFinderPlus only: each batch keeps its found_by
# vocabulary, found_by_rgi is blank where RGI did not run, and the report says where it ran
cp -r co1_amr co1_amr_rgi
add_rgi_contig co1_amr_rgi/results
cp -r co2 co2_amr
add_amrfinderplus co2_amr/results coassembly
check "RGI on the contigs: a batch without it merged with one with it" \
    documented rgic_merge_out --results co1_amr_rgi/results co2_amr/results --batch-labels both amr \
    --min-clean-pairs 10000 --kmarvel-db "${FIX}/argnorm/card"
check "RGI on the contigs: each batch's vocabulary, and the report says where it ran" py - <<'PYEOF'
import pandas as pd
o = pd.read_csv("rgic_merge_out/tables/arg_contig_method_overlap.tsv", sep="\t", dtype=str, keep_default_na=False)
plain = set(o.loc[o["batch"] == "amr", "found_by"])
assert plain and plain <= {"both", "deeparg_only", "amrfinderplus_only"}, plain
assert "deeparg+amrfinderplus+rgi" in set(o.loc[o["batch"] == "both", "found_by"])
assert set(o.loc[o["batch"] == "amr", "rgi_drug_class"]) == {""}
a = pd.read_csv("rgic_merge_out/tables/arg_contig_amrfinderplus.tsv", sep="\t", dtype=str, keep_default_na=False)
assert set(a.loc[a["batch"] == "amr", "found_by_rgi"]) == {""}, a
assert set(a.loc[a["batch"] == "both", "found_by_rgi"]) == {"True"}, a
r = pd.read_csv("rgic_merge_out/tables/arg_contig_rgi.tsv", sep="\t", dtype=str, keep_default_na=False)
assert set(r["batch"]) == {"both"}
assert "rgi main (in the results directories where it ran) in protein mode" in open("rgic_merge_out/report/methods.html").read()
assert "RGI, in the results directories where it ran, (rgi main" in open("rgic_merge_out/report/contig_args.html").read()
PYEOF

# a batch with RGI alone merged with a batch with AMRFinderPlus alone: the report's DeepARG-against-AMRFinderPlus
# sentence counts the AMRFinderPlus batch only (the overlap table also holds the RGI batch's deeparg rows)
cp -r co1 co1_rgic
add_rgi_contig co1_rgic/results
check "RGI on the contigs: an RGI-only batch merged with an AMRFinderPlus-only batch" \
    documented rgic_split_out --results co1_rgic/results co2_amr/results --batch-labels rgi amr \
    --min-clean-pairs 10000 --kmarvel-db "${FIX}/argnorm/card"
check "RGI on the contigs: DeepARG against AMRFinderPlus counted where AMRFinderPlus ran" py - <<'PYEOF'
import pandas as pd
o = pd.read_csv("rgic_split_out/tables/arg_contig_method_overlap.tsv", sep="\t", dtype=str, keep_default_na=False)
assert set(o.loc[o["batch"] == "rgi", "found_by"]) == {"deeparg+rgi", "deeparg", "rgi"}, o
assert set(o.loc[o["batch"] == "rgi", "amrfinderplus_class"]) == {""}
r = pd.read_csv("rgic_split_out/tables/arg_contig_rgi.tsv", sep="\t", dtype=str, keep_default_na=False)
assert "found_by_amrfinderplus" not in r.columns, list(r.columns)
a = pd.read_csv("rgic_split_out/tables/arg_contig_amrfinderplus.tsv", sep="\t", dtype=str, keep_default_na=False)
assert "found_by_rgi" not in a.columns, list(a.columns)
page = open("rgic_split_out/report/contig_args.html").read()
assert "Gene by gene, 1 is called by both tools, 1 by AMRFinderPlus only and 3 by DeepARG only" in page, "counts"
PYEOF

# IntegronFinder (--integronfinder_prediction, roadmap Phase 32b, CT2): its .summary files give contig_integrons, and
# the contig table's integron columns add arg_genes_in_integron to arg_contig_mobile; nothing else changes. sampleA
# has one complete integron holding ACRA, sampleB none
add_integrons() {
    # add_integrons <results dir> <assemblies...>: integron columns in the contig table (ACRA's gene in a complete
    # integron), and an IntegronFinder .summary per assembly (the first with one complete integron)
    py - "$@" <<'PYEOF'
import os, sys
import pandas as pd
root, assemblies = sys.argv[1], sys.argv[2:]
p = f"{root}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
t["integron_id"], t["integron_type"] = "", ""
t.loc[t["ARG_gene"] == "ACRA", ["integron_id", "integron_type"]] = ["integron_01", "complete"]
t.to_csv(p, sep="\t", index=False)
for k, a in enumerate(assemblies):
    d = f"{root}/06_contig_taxonomy/integronfinder/{a}/Results_Integron_Finder_{a}_filtered_contigs"
    os.makedirs(d, exist_ok=True)
    rows = "k141_0\t0\t1\t0\tlin\t1196\nk141_820\t0\t0\t0\tlin\t1015\n" if k == 0 else "k141_5\t0\t0\t0\tlin\t900\n"
    open(f"{d}/{a}_filtered_contigs.summary", "w").write(
        "# integron_finder 2.0.5 \n# cmd: integron_finder --cpu 1 x.fa\nID_replicon\tCALIN\tcomplete\tIn0\ttopology\tsize\n" + rows)
PYEOF
}
cp -r run1 run1_int
add_integrons run1_int/results sampleA sampleB
check "IntegronFinder: every column documented" \
    documented int_out --results run1_int/results --batch-labels run1 --min-clean-pairs 10000
check "IntegronFinder: contig_integrons and the integron column, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
ig = pd.read_csv("int_out/tables/contig_integrons.tsv", sep="\t", dtype=str, keep_default_na=False)
got = {r.assembly: (r.integrons_complete, r.integrons_in0, r.integrons_calin, r.contigs_with_integron) for r in ig.itertuples()}
assert got == {"sampleA": ("1", "0", "0", "1"), "sampleB": ("0", "0", "0", "0")}, got
old = pd.read_csv("docs_plain_out/tables/arg_contig_mobile.tsv", sep="\t")
new = pd.read_csv("int_out/tables/arg_contig_mobile.tsv", sep="\t")
assert list(new.columns) == list(old.columns) + ["arg_genes_in_integron"], new.columns
assert new[list(old.columns)].equals(old), "IntegronFinder changed another arg_contig_mobile column"
assert dict(zip(new["arg_class"], new["arg_genes_in_integron"]))["multidrug"] == 1, new
assert new["arg_genes_in_integron"].sum() == 1, new
differ = [t for t in sorted(os.listdir("docs_plain_out/tables"))
          if not filecmp.cmp(f"docs_plain_out/tables/{t}", f"int_out/tables/{t}", shallow=False)]
assert differ == ["arg_contig_mobile.tsv"], differ
extra = sorted(set(os.listdir("int_out/tables")) - set(os.listdir("docs_plain_out/tables")))
assert extra == ["contig_integrons.tsv"], extra
row = next(l for l in open("int_out/README.md").read().splitlines() if l.startswith("| Integrons on the contigs"))
assert "| ran |" in row, row
page = open("int_out/report/contig_args.html").read()
assert "IntegronFinder found 1 complete integron, 0 In0 (" in page and "and 0 CALIN (" in page
assert "of them lie inside an integron" not in page and " 1 lies inside an integron" in page
PYEOF
# a co-assembly batch with IntegronFinder merged with one without: the latter's integron counts are blank
cp -r co1 co1_int
add_integrons co1_int/results coassembly
check "IntegronFinder: a batch without it merged with one with it" \
    documented int_merge_out --results co1_int/results co2/results --batch-labels int plain --min-clean-pairs 10000
check "IntegronFinder: the batch without it has blank integron counts" py - <<'PYEOF'
import pandas as pd
m = pd.read_csv("int_merge_out/tables/arg_contig_mobile.tsv", sep="\t", dtype=str, keep_default_na=False)
plain, it = m[m["batch"] == "plain"], m[m["batch"] == "int"]
assert not plain.empty and (plain["arg_genes_in_integron"] == "").all(), plain
assert set(it["arg_genes_in_integron"]) == {"0", "1"}, it
ig = pd.read_csv("int_merge_out/tables/contig_integrons.tsv", sep="\t", dtype=str, keep_default_na=False)
assert list(ig["batch"]) == ["int"], ig
assert "IntegronFinder, in the results directories where it ran, found" in open("int_merge_out/report/contig_args.html").read()
PYEOF
# IntegronFinder without geNomad: arg_contig_mobile has the integron column and none of geNomad's
cp -r run1_int run1_int_ng
py - run1_int_ng/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv <<'PYEOF'
import sys
import pandas as pd
t = pd.read_csv(sys.argv[1], sep="\t", dtype=str, keep_default_na=False)
t.drop(columns=["mobile_class", "plasmid_score", "virus_score", "provirus", "virus_taxonomy",
                "plasmid_conjugation_genes"]).to_csv(sys.argv[1], sep="\t", index=False)
PYEOF
check "IntegronFinder without geNomad: every column documented" \
    documented int_ng_out --results run1_int_ng/results --batch-labels run1 --min-clean-pairs 10000
check "IntegronFinder without geNomad: arg_contig_mobile holds the integron count only" py - <<'PYEOF'
import re
import pandas as pd
m = pd.read_csv("int_ng_out/tables/arg_contig_mobile.tsv", sep="\t")
assert list(m.columns) == ["assembly", "batch", "arg_class", "arg_genes", "arg_genes_in_integron"], m.columns
page = open("int_ng_out/report/contig_args.html").read()
assert "geNomad places" not in page and re.search(r" lies? inside an integron", page)
PYEOF

# ISEScan (--isescan_prediction, roadmap Phase 32b, CT3): its tables give arg_contig_is_elements, and the contig
# table's IS columns add arg_genes_near_is (within 5 kb) to arg_contig_mobile; nothing else changes. On sampleA, ACRA
# is 120 bp from an IS3 element and TETM (k141_0) 8 kb from it; sampleB's ISEScan found nothing (an empty table)
add_is() {
    # add_is <results dir> <assemblies...>: IS columns in the contig table, and an ISEScan table per assembly (the
    # first with two elements, the others empty)
    py - "$@" <<'PYEOF'
import os, sys
import pandas as pd
root, assemblies = sys.argv[1], sys.argv[2:]
p = f"{root}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
for c in ("is_nearest_family", "is_nearest_type", "is_distance_bp"):
    t[c] = ""
t.loc[t["ARG_gene"] == "ACRA", ["is_nearest_family", "is_nearest_type", "is_distance_bp"]] = ["IS3", "complete", "120"]
t.loc[(t["ARG_gene"] == "TETM") & (t["contig_name"] == "k141_0"),
      ["is_nearest_family", "is_nearest_type", "is_distance_bp"]] = ["IS3", "complete", "8000"]
t.to_csv(p, sep="\t", index=False)
head = ("seqID\tfamily\tcluster\tisBegin\tisEnd\tisLen\tncopy4is\tstart1\tend1\tstart2\tend2\tscore\tirId\tirLen\t"
        "nGaps\torfBegin\torfEnd\tstrand\torfLen\tE-value\tE-value4copy\ttype\tov\ttir\n")
for k, a in enumerate(assemblies):
    d = f"{root}/06_contig_taxonomy/isescan/{a}"
    os.makedirs(d, exist_ok=True)
    rows = ("k141_0\tIS3\tIS3_12\t520\t1200\t681\t2\t520\t540\t1180\t1200\t30\t18\t21\t0\t540\t1160\t-\t621\t2e-60\t2e-60\tc\t0\t-\n"
            "k141_820\tIS256\tIS256_47\t2000\t2900\t901\t1\t0\t0\t0\t0\t0\t0\t0\t0\t2000\t2900\t+\t901\t8e-11\t8e-11\tp\t0\t-\n")
    open(f"{d}/{a}.isescan.tsv", "w").write(head + rows if k == 0 else "")
PYEOF
}
cp -r run1 run1_is
add_is run1_is/results sampleA sampleB
check "ISEScan: every column documented" \
    documented is_out --results run1_is/results --batch-labels run1 --min-clean-pairs 10000
check "ISEScan: arg_contig_is_elements and the near-IS column, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
ise = pd.read_csv("is_out/tables/arg_contig_is_elements.tsv", sep="\t", dtype=str, keep_default_na=False)
got = {(r.assembly, r.family): (r.is_elements, r.complete, r.partial, r.contigs) for r in ise.itertuples()}
assert got == {("sampleA", "IS3"): ("1", "1", "0", "1"), ("sampleA", "IS256"): ("1", "0", "1", "1")}, got
old = pd.read_csv("docs_plain_out/tables/arg_contig_mobile.tsv", sep="\t")
new = pd.read_csv("is_out/tables/arg_contig_mobile.tsv", sep="\t")
assert list(new.columns) == list(old.columns) + ["arg_genes_near_is"], new.columns
assert new[list(old.columns)].equals(old), "ISEScan changed another arg_contig_mobile column"
near = dict(zip(new["arg_class"], new["arg_genes_near_is"]))
assert near["multidrug"] == 1 and new["arg_genes_near_is"].sum() == 1, new  # 8 kb is not near
differ = [t for t in sorted(os.listdir("docs_plain_out/tables"))
          if not filecmp.cmp(f"docs_plain_out/tables/{t}", f"is_out/tables/{t}", shallow=False)]
assert differ == ["arg_contig_mobile.tsv"], differ
extra = sorted(set(os.listdir("is_out/tables")) - set(os.listdir("docs_plain_out/tables")))
assert extra == ["arg_contig_is_elements.tsv"], extra
row = next(l for l in open("is_out/README.md").read().splitlines() if l.startswith("| IS elements on the ARG-bearing contigs"))
assert "| ran |" in row, row
page = open("is_out/report/contig_args.html").read()
assert "found 2 IS elements of 2 families on them, 1 complete" in page and " 1 lies within 5 kb of an IS element" in page
assert "IS elements: ISEScan on the contigs that carry an ARG gene" in open("is_out/report/methods.html").read()
PYEOF
# a co-assembly batch with ISEScan merged with one without: the latter's near-IS counts are blank
cp -r co1 co1_is
add_is co1_is/results coassembly
check "ISEScan: a batch without it merged with one with it" \
    documented is_merge_out --results co1_is/results co2/results --batch-labels is plain --min-clean-pairs 10000
check "ISEScan: the batch without it has blank near-IS counts" py - <<'PYEOF'
import pandas as pd
m = pd.read_csv("is_merge_out/tables/arg_contig_mobile.tsv", sep="\t", dtype=str, keep_default_na=False)
plain, it = m[m["batch"] == "plain"], m[m["batch"] == "is"]
assert not plain.empty and (plain["arg_genes_near_is"] == "").all(), plain
assert set(it["arg_genes_near_is"]) == {"0", "1"}, it
assert "ISEScan, in the results directories where it ran, searched" in open("is_merge_out/report/contig_args.html").read()
PYEOF

# Metal and biocide resistance genes on the contigs (--metal_biocide_contigs, roadmap Phase 36b, MR3): the summary
# reads the stage's own report (Contig_metal_biocide_genes.tsv and the identity bands), never AMRFinderPlus's raw table
add_metal_biocide() {
    # add_metal_biocide <results dir> <assembly> [core]: the report's two tables for one assembly; with "core" the
    # table has no bin / geNomad / integron / IS column (no other tool ran)
    py - "$@" <<'PYEOF'
import os, sys
root, assembly, core = sys.argv[1], sys.argv[2], len(sys.argv) > 3
cols = ["Sample", "contig_name", "gene_id", "start", "stop", "gene", "class", "also_drug", "compound", "found_by",
        "identity", "panres_id", "panres_gene", "panres_identity", "panres_coverage", "panres_ecoli_homolog",
        "panres_source", "amrfinderplus_symbol", "amrfinderplus_name", "amrfinderplus_subtype", "amrfinderplus_class",
        "amrfinderplus_subclass", "amrfinderplus_method", "amrfinderplus_identity", "amrfinderplus_coverage"]
opt = ["bin", "mobile_class", "plasmid_score", "virus_score", "provirus", "integron_id", "integron_type",
       "is_nearest_family", "is_nearest_type", "is_distance_bp"]
arg = ["is_arg", "arg_called_by", "contig_other_arg_genes", "contig_other_args", "arg_tools"]
tools = "deeparg;amrfinderplus"
rows = [
    # a mercury gene of both sources, in an integron, next to an IS element, on a plasmid contig with one ARG gene
    dict(contig_name="k141_0", gene_id="k141_0_3", start="2100", stop="3800", gene="merA", **{"class": "metal"},
         also_drug="0", compound="Mercury", found_by="both", identity="99.1", panres_id="PAN1", panres_gene="merA",
         panres_identity="99.1", panres_coverage="100.0", panres_ecoli_homolog="0", panres_source="MegaRes|MetalRes",
         amrfinderplus_symbol="merA", amrfinderplus_name="mercury(II) reductase", amrfinderplus_subtype="METAL",
         amrfinderplus_class="MERCURY", amrfinderplus_subclass="MERCURY", amrfinderplus_method="BLASTP",
         amrfinderplus_identity="99.10", amrfinderplus_coverage="100.00", bin="sampleA_binette_bin1",
         mobile_class="plasmid", plasmid_score="0.91", virus_score="0.02", integron_id="integron_01",
         integron_type="complete", is_nearest_family="IS3", is_nearest_type="complete", is_distance_bp="900",
         is_arg="0", arg_called_by="", contig_other_arg_genes="1", contig_other_args="ACRA", arg_tools=tools),
    # a biocide efflux pump DeepARG itself calls an ARG: marked, and not co-occurrence
    dict(contig_name="k141_0", gene_id="k141_0_1", start="1", stop="950", gene="acrA", **{"class": "biocide"},
         also_drug="1", compound="Disinfecting_Agents_And_Antiseptics;Tetracycline", found_by="panres",
         identity="93.0", panres_id="PAN2", panres_gene="acrA", panres_identity="93.0", panres_coverage="98.0",
         panres_ecoli_homolog="1", panres_source="CARD|MegaRes", mobile_class="plasmid", plasmid_score="0.91",
         virus_score="0.02", bin="sampleA_binette_bin1", is_nearest_family="IS3", is_nearest_type="complete",
         is_distance_bp="0", is_arg="1", arg_called_by="deeparg", contig_other_arg_genes="0", contig_other_args="",
         arg_tools=tools),
    # a metal+biocide gene only PanRes finds, on a contig without any ARG
    dict(contig_name="k141_77", gene_id="k141_77_2", start="300", stop="900", gene="sodB", **{"class": "metal+biocide"},
         also_drug="0", compound="Selenium;Peroxide", found_by="panres", identity="90.2", panres_id="PAN3",
         panres_gene="sodB", panres_identity="90.2", panres_coverage="100.0", panres_ecoli_homolog="1",
         panres_source="MegaRes", mobile_class="chromosome", plasmid_score="0.03", virus_score="0.01", is_arg="0",
         arg_called_by="", contig_other_arg_genes="0", contig_other_args="", arg_tools=tools),
]
use = cols + ([] if core else opt) + arg
d = f"{root}/05_arg_prediction/contig_level/summary"
os.makedirs(d, exist_ok=True)
with open(f"{d}/Contig_metal_biocide_genes.tsv", "w") as fh:
    fh.write("\t".join(use) + "\n")
    for r in rows:
        r["Sample"] = assembly
        fh.write("\t".join(r.get(c, "") for c in use) + "\n")
with open(f"{d}/Contig_metal_biocide_identity_bands.tsv", "w") as fh:
    fh.write("Sample\tclass\tidentity_band\tgenes\tmin_coverage\n")
    for cls, counts in (("metal", (12, 4, 2)), ("biocide", (3, 1, 2))):
        for band, n in zip(("50-70", "70-90", ">=90"), counts):
            fh.write(f"{assembly}\t{cls}\t{band}\t{n}\t80\n")
PYEOF
}
# without the flag: AMRFinderPlus's raw table with stress rows (every --amrfinderplus_prediction run has them) gives
# no metal / biocide table and changes nothing
cp -r run1 run1_stress
mkdir -p run1_stress/results/05_arg_prediction/contig_level/amrfinderplus/sampleA
printf 'Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t%% Coverage of reference\t%% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description\nk141_0_3\tk141_0\t2100\t3800\t+\tmerA\tmercury(II) reductase\tplus\tSTRESS\tMETAL\tMERCURY\tMERCURY\tBLASTP\t560\t561\t100.00\t99.10\t560\tWP_1\tx\tNA\tNA\n' \
    > run1_stress/results/05_arg_prediction/contig_level/amrfinderplus/sampleA/sampleA.amrfinderplus.tsv
check "metal / biocide: summary of a run without the flag whose AMRFinderPlus table has stress rows" \
    documented mb_off_out --results run1_stress/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide: without the flag no metal / biocide table, every table identical" py - <<'PYEOF'
import filecmp, os
a, b = sorted(os.listdir("docs_plain_out/tables")), sorted(os.listdir("mb_off_out/tables"))
assert a == b, sorted(set(a) ^ set(b))
assert not [t for t in b if t.startswith("metal_biocide")]
differ = [t for t in a if not filecmp.cmp(f"docs_plain_out/tables/{t}", f"mb_off_out/tables/{t}", shallow=False)]
assert differ == [], differ
PYEOF
cp -r run1 run1_mb
add_metal_biocide run1_mb/results sampleA
check "metal / biocide: every column documented" \
    documented mb_out --results run1_mb/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide: its three tables, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
def t(name):
    return pd.read_csv(f"mb_out/tables/{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
c = t("metal_biocide_contig")
assert list(c.columns[:6]) == ["assembly", "batch", "contig", "gene_id", "start", "stop"], list(c.columns)
# sorted by contig, then position (a number, not text: 1 before 2100)
assert list(c["gene_id"]) == ["k141_0_1", "k141_0_3", "k141_77_2"], list(c["gene_id"])
assert set(c["assembly"]) == {"sampleA"} and set(c["batch"]) == {"run1"}
mer = c[c["gene"] == "merA"].iloc[0]
assert (mer["class"], mer["compound"], mer["found_by"], mer["identity"], mer["panres_ecoli_homolog"]) == \
    ("metal", "Mercury", "both", "99.1", "0"), mer
assert (mer["bin"], mer["mobile_class"], mer["integron_id"], mer["integron_type"], mer["is_distance_bp"]) == \
    ("sampleA_binette_bin1", "plasmid", "integron_01", "complete", "900"), mer
# two classes that can be read apart: a metal+biocide gene is found by either filter
assert list(c[c["class"].str.contains("metal")]["gene"]) == ["merA", "sodB"]
assert list(c[c["class"].str.contains("biocide")]["gene"]) == ["acrA", "sodB"]
o = t("metal_biocide_cooccurrence")
got = {r.gene: (r.is_arg, r.arg_called_by, r.cooccurs_with_arg, r.contig_other_arg_genes) for r in o.itertuples()}
# a gene that is itself called an ARG is listed and marked, and does not count; a gene on a contig without an ARG
# is not listed
assert got == {"acrA": ("1", "deeparg", "0", "0"), "merA": ("0", "", "1", "1")}, got
assert {"mobile_class", "integron_id", "is_distance_bp", "bin"} <= set(o.columns), list(o.columns)
i = t("metal_biocide_contig_identity")
assert [(r["class"], r.identity_band, r.genes) for _, r in i.iterrows()] == [
    ("metal", "50-70", "12"), ("metal", "70-90", "4"), ("metal", ">=90", "2"),
    ("biocide", "50-70", "3"), ("biocide", "70-90", "1"), ("biocide", ">=90", "2")], i
differ = [x for x in sorted(os.listdir("docs_plain_out/tables"))
          if not filecmp.cmp(f"docs_plain_out/tables/{x}", f"mb_out/tables/{x}", shallow=False)]
assert differ == [], differ
extra = sorted(set(os.listdir("mb_out/tables")) - set(os.listdir("docs_plain_out/tables")))
assert extra == ["metal_biocide_contig.tsv", "metal_biocide_contig_identity.tsv", "metal_biocide_cooccurrence.tsv"], extra
md = open("mb_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Metal and biocide resistance genes on the contigs"))
assert "| ran |" in row, row
assert "Metal and biocide resistance genes on the contigs: two sources" in open("mb_out/report/methods.html").read()
for page in ("mb_out/README.md", "mb_out/LLM_GUIDE.md"):
    assert "metal_biocide_contig" in open(page).read(), page
PYEOF
check "metal / biocide: no ARG table, tier or count changes (samples_qc, arg_long, the contig ARG tables)" bash -c \
    'for t in samples_qc arg_long arg_contig_long arg_contig_mobile; do [ ! -e docs_plain_out/tables/$t.tsv ] || cmp -s docs_plain_out/tables/$t.tsv mb_out/tables/$t.tsv || exit 1; done'
# the flag alone (no binning, geNomad, IntegronFinder or ISEScan): the tool columns are absent
cp -r run1 run1_mb_core
add_metal_biocide run1_mb_core/results sampleA core
check "metal / biocide: without the other tools their columns are absent" \
    documented mb_core_out --results run1_mb_core/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide: no bin, mobile, integron or IS column" py - <<'PYEOF'
import pandas as pd
for name in ("metal_biocide_contig", "metal_biocide_cooccurrence"):
    cols = set(pd.read_csv(f"mb_core_out/tables/{name}.tsv", sep="\t").columns)
    assert not cols & {"bin", "mobile_class", "provirus", "integron_id", "is_distance_bp"}, (name, cols)
    assert {"is_arg", "arg_tools"} <= cols, (name, cols)
PYEOF
# a stub's empty report: the stage ran, the tables have no row
cp -r run1 run1_mb_empty
: > run1_mb_empty/results/05_arg_prediction/contig_level/summary/Contig_metal_biocide_genes.tsv
: > run1_mb_empty/results/05_arg_prediction/contig_level/summary/Contig_metal_biocide_identity_bands.tsv
check "metal / biocide: summary of an empty report" \
    py "${SUMMARY}" --results run1_mb_empty/results --outdir mb_empty_out --min-clean-pairs 10000 --no-excel
check "metal / biocide: header-only tables" bash -c \
    '[ "$(wc -l < mb_empty_out/tables/metal_biocide_contig.tsv)" -eq 1 ] && [ "$(wc -l < mb_empty_out/tables/metal_biocide_cooccurrence.tsv)" -eq 1 ]'
# the identity bands are fixed and the report states the run's identity cutoff from their min_identity column
# (roadmap Phase 38a, RW3; review W6-01 = W5-03): one value, one per results directory when they differ, "not
# recorded" for a bands table made before the column
add_cutoff() {  # add_cutoff <results dir> <cutoff>: the min_identity column of the bands table
    sed -i "1s/\$/\tmin_identity/; 2,\$s/\$/\t$2/" "$1/05_arg_prediction/contig_level/summary/Contig_metal_biocide_identity_bands.tsv"
}
cp -r run1_mb run1_mb_cut
add_cutoff run1_mb_cut/results 80
make_results mbA/results sampleA
add_metal_biocide mbA/results sampleA
add_cutoff mbA/results 80
make_results mbB/results sampleB
add_metal_biocide mbB/results sampleB
add_cutoff mbB/results 95
check "metal / biocide: the identity cutoff of the run in the bands table" \
    documented mb_cut_out --results run1_mb_cut/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide: a merge of two runs with different identity cutoffs" \
    py "${SUMMARY}" --results mbA/results mbB/results --batch-labels lo hi --outdir mb_cut2_out \
        --min-clean-pairs 10000 --no-excel
check "metal / biocide: the bands are fixed, the report states each run's identity cutoff" py - <<'PYEOF'
import html, re
import pandas as pd
def page(out):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(f"{out}/report/metal_biocide.html").read())))
i = pd.read_csv("mb_cut_out/tables/metal_biocide_contig_identity.tsv", sep="\t", dtype=str, keep_default_na=False)
assert list(i.columns[-2:]) == ["min_coverage", "min_identity"] and set(i["min_identity"]) == {"80"}, i
old = pd.read_csv("mb_out/tables/metal_biocide_contig_identity.tsv", sep="\t", dtype=str, keep_default_na=False)
assert "min_identity" not in old.columns  # a bands table made before the column: the table is as it was
assert i.drop(columns="min_identity").equals(old), (i, old)
assert "the reported genes are those at the run's identity cutoff (80 %)" in page("mb_cut_out")
assert "whatever the identity cutoff" in page("mb_cut_out")
assert "the reported genes are those at the run's identity cutoff (lo: 80 %; hi: 95 %)" in page("mb_cut2_out")
assert "the reported genes are those at the run's identity cutoff (not recorded in these results)" in page("mb_out")
for out in ("mb_out", "mb_cut_out"):
    assert "Only the top band" not in open(f"{out}/README.md").read()
PYEOF
# a bands table with the column and no row: "not recorded", not an empty bracket
cp -r run1_mb run1_mb_norows
printf 'Sample\tclass\tidentity_band\tgenes\tmin_coverage\tmin_identity\n' \
    > run1_mb_norows/results/05_arg_prediction/contig_level/summary/Contig_metal_biocide_identity_bands.tsv
check "metal / biocide: a bands table without rows" \
    py "${SUMMARY}" --results run1_mb_norows/results --outdir mb_norows_out --min-clean-pairs 10000 --no-excel --no-pdf
check "metal / biocide: no cutoff in a bands table without rows is 'not recorded'" bash -c \
    'grep -q "identity cutoff (not recorded in these results)" mb_norows_out/report/metal_biocide.html && ! grep -q "identity cutoff ()" mb_norows_out/report/metal_biocide.html'
# a batch with the stage merged with one without: its rows only, the tool columns of the batch that has them, and
# the methods text says where it ran
cp -r co1 co1_mb
add_metal_biocide co1_mb/results coassembly
check "metal / biocide: a batch without it merged with one with it" \
    documented mb_merge_out --results co1_mb/results co2/results --batch-labels mb plain --min-clean-pairs 10000
check "metal / biocide: only the batch where it ran, and the report says so" py - <<'PYEOF'
import pandas as pd
for t in ("metal_biocide_contig", "metal_biocide_cooccurrence", "metal_biocide_contig_identity"):
    d = pd.read_csv(f"mb_merge_out/tables/{t}.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert set(d["batch"]) == {"mb"} and set(d["assembly"]) == {"coassembly"}, (t, d)
assert "Metal and biocide resistance genes on the contigs (in the results directories where it ran): two sources" \
    in open("mb_merge_out/report/methods.html").read()
PYEOF
# with --metal_biocide_contigs ISEScan also reads the contigs of metal / biocide genes; ISESCAN_CONTIG_SUBSET's list
# keeps arg_contig_is_elements to the ARG-bearing contigs (here k141_820 was chosen for a metal gene only)
cp -r run1_is run1_is_mb
printf 'contig\targ\tmetal_biocide\nk141_0\t1\t1\nk141_820\t0\t1\n' \
    > run1_is_mb/results/06_contig_taxonomy/isescan/sampleA/sampleA.isescan_contigs.tsv
check "metal / biocide: ISEScan with the contig list: summary" \
    documented is_mb_out --results run1_is_mb/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide: arg_contig_is_elements counts the ARG-bearing contigs only" py - <<'PYEOF'
import pandas as pd
ise = pd.read_csv("is_mb_out/tables/arg_contig_is_elements.tsv", sep="\t", dtype=str, keep_default_na=False)
got = {(r.assembly, r.family): (r.is_elements, r.contigs) for r in ise.itertuples()}
assert got == {("sampleA", "IS3"): ("1", "1")}, got
PYEOF
printf 'contig\targ\tmetal_biocide\nk141_0\t1\t1\nk141_820\t1\t0\n' \
    > run1_is_mb/results/06_contig_taxonomy/isescan/sampleA/sampleA.isescan_contigs.tsv
check "metal / biocide: ISEScan with a list of ARG contigs only: summary" \
    py "${SUMMARY}" --results run1_is_mb/results --batch-labels run1 --outdir is_mb_same_out --min-clean-pairs 10000 --no-excel
check "metal / biocide: the IS table is then the one of a run without the list" \
    cmp -s is_out/tables/arg_contig_is_elements.tsv is_mb_same_out/tables/arg_contig_is_elements.tsv

# Metal / biocide resistance genes in the reads (--metal_biocide_reads, roadmap Phase 36c, MR2): the read report's
# two tables give metal_biocide_read_long and four samples_qc columns; nothing else changes. Synthetic tables:
# sampleA with a metal, a biocide and a metal+biocide gene, sampleB with no read left after the search
add_metal_biocide_reads() {
    # add_metal_biocide_reads <results dir> <sampleB status> [sample...]: the read report's tables for the samples
    # (default sampleA and sampleB)
    local res="$1" status_b="$2"
    shift 2
    local d="${res}/05_arg_prediction/read_level/metal_biocide_summary"
    mkdir -p "${d}"
    printf 'sample\tpanres_id\tgene\tclass\talso_drug\tcompound\thits\tcopies\tcopies_per_cell\tcopies_per_16S\n' > "${d}/metal_biocide_read_genes.tsv"
    printf 'sample\tnRead\tn16S\tnCell\thits\tstatus\n' > "${d}/metal_biocide_read_cells.tsv"
    local samples=("$@"); [ "${#samples[@]}" -gt 0 ] || samples=(sampleA sampleB)
    for s in "${samples[@]}"; do
        if [ "${s}" = sampleA ]; then
            {
                printf 'sampleA\tPAN20\tqacE\tbiocide\t0\tQuaternary_Ammonium\t4\t1.0\t0.25\t0.1\n'
                printf 'sampleA\tPAN10\tmerA\tmetal\t0\tMercury\t12\t3.0\t0.75\t0.3\n'
                printf 'sampleA\tPAN40\tmerA\tmetal\t0\tMercury\t2\t0.4\t0.1\t0.04\n'
                printf 'sampleA\tPAN30\tczcA\tmetal+biocide\t1\tCadmium;Zinc;Quaternary_Ammonium\t8\t2.0\t0.5\t0.2\n'
            } >> "${d}/metal_biocide_read_genes.tsv"
            printf 'sampleA\t200000\t10.0\t4.0\t26\tok\n' >> "${d}/metal_biocide_read_cells.tsv"
        else
            local n16=3.0 ncell=1.5
            [ "${status_b}" = not_normalised ] && n16=0.0 && ncell=0.0
            printf '%s\t150000\t%s\t%s\t0\t%s\n' "${s}" "${n16}" "${ncell}" "${status_b}" >> "${d}/metal_biocide_read_cells.tsv"
        fi
    done
}
cp -r run1 run1_mbr
add_metal_biocide_reads run1_mbr/results no_hit
check "metal / biocide reads: every column documented" \
    documented mbr_out --results run1_mbr/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide reads: the long table and the class totals; every other table identical but samples_qc" py - <<'PYEOF'
import filecmp, os
import pandas as pd
def t(name, out="mbr_out"):
    return pd.read_csv(f"{out}/tables/{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
r = t("metal_biocide_read_long")
assert list(r.columns) == ["sample", "batch", "panres_id", "gene", "class", "also_drug", "compound", "hits",
                           "copies_per_cell", "copies_per_16S"], list(r.columns)
# sample order, then metal, metal+biocide, biocide; two proteins of one gene name stay two rows
assert [(x["sample"], x.panres_id, x.gene, x["class"]) for _, x in r.iterrows()] == [
    ("sampleA", "PAN10", "merA", "metal"), ("sampleA", "PAN40", "merA", "metal"),
    ("sampleA", "PAN30", "czcA", "metal+biocide"), ("sampleA", "PAN20", "qacE", "biocide")], r
assert set(r["batch"]) == {"run1"} and list(r["hits"]) == ["12", "2", "8", "4"]
q = t("samples_qc").set_index("sample")
plain = t("samples_qc", "docs_plain_out").set_index("sample")
new = [c for c in q.columns if c not in plain.columns]
assert new == ["metal_copies_per_cell", "biocide_copies_per_cell", "metal_copies_per_16S", "biocide_copies_per_16S",
               "metal_biocide_read_status"], new
# the stage's outcome per sample: the fifth column (roadmap Phase 36d)
assert list(q["metal_biocide_read_status"]) == ["ok", "no_hit"], q["metal_biocide_read_status"]
added, new = new, new[:4]
# the metal+biocide gene counts in both classes: metal 0.75 + 0.1 + 0.5, biocide 0.25 + 0.5
a = q.loc["sampleA"]
assert [round(float(a[c]), 6) for c in new] == [1.35, 0.75, 0.54, 0.3], a[new]
# no read left after the search: 0, not blank
assert [float(q.loc["sampleB", c]) for c in new] == [0.0, 0.0, 0.0, 0.0], q.loc["sampleB", new]
assert q.drop(columns=added).equals(plain), "samples_qc: an existing column changed"
differ = [x for x in sorted(os.listdir("docs_plain_out/tables")) if x != "samples_qc.tsv"
          and not filecmp.cmp(f"docs_plain_out/tables/{x}", f"mbr_out/tables/{x}", shallow=False)]
assert differ == [], differ
extra = sorted(set(os.listdir("mbr_out/tables")) - set(os.listdir("docs_plain_out/tables")))
assert extra == ["metal_biocide_read_long.tsv"], extra
md = open("mbr_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Metal and biocide resistance genes in the reads"))
assert "| ran |" in row, row
# the read flag alone runs PANRES_METAL_BIOCIDE too: the contig stage still reads "not run"
contig = next(l for l in md.splitlines() if l.startswith("| Metal and biocide resistance genes on the contigs"))
assert "| not run |" in contig, contig
assert "Metal and biocide resistance genes in the reads: ARGs-OAP" in open("mbr_out/report/methods.html").read()
# the class totals are in the data dictionary only when the stage ran
assert "metal_copies_per_cell" in open("mbr_out/report/dictionary.html").read()
assert "metal_copies_per_cell" not in open("docs_plain_out/report/dictionary.html").read()
for page in ("mbr_out/README.md", "mbr_out/LLM_GUIDE.md"):
    text = open(page).read()
    assert "metal_biocide_read_long" in text and "Read-level metal and biocide genes" in text, page
PYEOF
# the versions file of a read-flag run names the shared PanRes process: the contig stage must not read as run
cp -r run1_mbr run1_mbr_v
cat >> run1_mbr_v/results/pipeline_info/software_versions.yml <<'YML'
"PREPARE_DATABASES:PANRES_METAL_BIOCIDE":
    python: 3.13.18
"READ_METAL_BIOCIDE:METAL_BIOCIDE_READS":
    args_oap: 4.0.0
YML
check "metal / biocide reads: with PANRES_METAL_BIOCIDE in the versions file: summary" \
    py "${SUMMARY}" --results run1_mbr_v/results --batch-labels run1 --outdir mbr_v_out --min-clean-pairs 10000 --no-excel
check "metal / biocide reads: the contig stage is 'not run', not 'ran, no table found'" py - <<'PYEOF'
md = open("mbr_v_out/README.md").read()
contig = next(l for l in md.splitlines() if l.startswith("| Metal and biocide resistance genes on the contigs"))
assert "| not run |" in contig, contig
PYEOF
# no sample with a gene row (header-only genes table): 0 for the no-hit sample, a header-only long table
cp -r run1 run1_mbr_none
add_metal_biocide_reads run1_mbr_none/results no_hit sampleB
check "metal / biocide reads: no gene row in the run: summary" \
    documented mbr_none_out --results run1_mbr_none/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide reads: 0 for the no-hit sample, blank for the other, header-only table" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("mbr_none_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert float(q.loc["sampleB", "metal_copies_per_cell"]) == 0 and float(q.loc["sampleB", "biocide_copies_per_16S"]) == 0
assert q.loc["sampleA", "metal_copies_per_cell"] == "", q.loc["sampleA"]
assert len(pd.read_csv("mbr_none_out/tables/metal_biocide_read_long.tsv", sep="\t")) == 0
PYEOF
# not normalised (no 16S or no cells): blank totals, not 0
cp -r run1 run1_mbr_nn
add_metal_biocide_reads run1_mbr_nn/results not_normalised
check "metal / biocide reads: a sample that could not be normalised: summary" \
    documented mbr_nn_out --results run1_mbr_nn/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide reads: its totals are blank" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("mbr_nn_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert [q.loc["sampleB", c] for c in ("metal_copies_per_cell", "biocide_copies_per_cell", "metal_copies_per_16S",
                                       "biocide_copies_per_16S")] == ["", "", "", ""], q.loc["sampleB"]
assert float(q.loc["sampleA", "metal_copies_per_cell"]) == 1.35
assert list(q["metal_biocide_read_status"]) == ["ok", "not_normalised"], q["metal_biocide_read_status"]
PYEOF
# the read flag alone, nothing else in the results directory
mkdir -p mbr_only/results
add_metal_biocide_reads mbr_only/results no_hit
check "metal / biocide reads: a results directory with this stage only: summary" \
    documented mbr_only_out --results mbr_only/results --batch-labels run1 --min-clean-pairs 10000
check "metal / biocide reads: its samples and table" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("mbr_only_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False)
assert list(q["sample"]) == ["sampleA", "sampleB"], list(q["sample"])
assert len(pd.read_csv("mbr_only_out/tables/metal_biocide_read_long.tsv", sep="\t")) == 4
PYEOF
# merge: a batch with the stage and a batch without; the other batch's samples are blank, and the note says so
make_results mbrA/results sampleA
make_results mbrB/results sampleB
add_metal_biocide_reads mbrA/results no_hit sampleA
check "metal / biocide reads: merged with a batch without the stage: summary" \
    documented mbr_merge_out --results mbrA/results mbrB/results --batch-labels a b --min-clean-pairs 10000
check "metal / biocide reads: merge: the batch without the stage is blank, the rebuilt values equal the single run's" py - <<'PYEOF'
import pandas as pd
def t(out, name):
    return pd.read_csv(f"{out}/tables/{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
q = t("mbr_merge_out", "samples_qc").set_index("sample")
cols = ["metal_copies_per_cell", "biocide_copies_per_cell", "metal_copies_per_16S", "biocide_copies_per_16S"]
assert [q.loc["sampleB", c] for c in cols] == ["", "", "", ""], q.loc["sampleB", cols]
# blank status = the stage did not run on the sample
assert list(q["metal_biocide_read_status"]) == ["ok", ""], q["metal_biocide_read_status"]
single = t("mbr_out", "samples_qc").set_index("sample")
assert list(q.loc["sampleA", cols]) == list(single.loc["sampleA", cols])
m, s = t("mbr_merge_out", "metal_biocide_read_long"), t("mbr_out", "metal_biocide_read_long")
assert set(m["batch"]) == {"a"} and m.drop(columns="batch").equals(s.drop(columns="batch"))
assert "Metal and biocide resistance genes in the reads (in the results directories where it ran)" \
    in open("mbr_merge_out/report/methods.html").read()
PYEOF

# Nonpareil (--nonpareil, roadmap Phase 17 N1), from tests/data/nonpareil (tests/bin/make_nonpareil_fixtures.sh):
# sampleA a real 2 M-pair curve with a model (coverage 0.18), sampleB 500 reads without one (coverage 0.04, Nd and
# the 95 % depth blank). Its three samples_qc columns, figure, note and caveat are additions; nothing else changes
NP="${REPO_DIR}/tests/data/nonpareil"
add_nonpareil() {
    # add_nonpareil <results dir> <sample>...: the NONPAREIL tables of the samples, at their published paths
    local res="$1"
    shift
    for s in "$@"; do
        mkdir -p "${res}/01_quality_control/nonpareil/${s}"
        cp "${NP}/${s}_nonpareil.tsv" "${NP}/${s}_nonpareil_curve.tsv" "${res}/01_quality_control/nonpareil/${s}/"
    done
}
cp -r run1 run1_np
add_nonpareil run1_np/results sampleA sampleB
check "Nonpareil: every column documented" \
    documented run1_np_out --results run1_np/results --batch-labels run1 --min-clean-pairs 10000
check "Nonpareil: three columns added to samples_qc and sequencing_depth, every other table identical" py - <<'PYEOF'
import filecmp, os
import pandas as pd
old = pd.read_csv("docs_plain_out/tables/samples_qc.tsv", sep="\t")
new = pd.read_csv("run1_np_out/tables/samples_qc.tsv", sep="\t")
np_cols = ["nonpareil_coverage", "nonpareil_diversity", "nonpareil_depth_95pct"]
assert [c for c in new.columns if c not in old.columns] == np_cols, new.columns
assert [c for c in new.columns if c in old.columns] == list(old.columns)
assert new[list(old.columns)].equals(old), "Nonpareil changed another samples_qc column"
q = new.set_index("sample")
assert abs(q.at["sampleA", "nonpareil_coverage"] - 0.183501243) < 1e-9
assert abs(q.at["sampleA", "nonpareil_diversity"] - 21.14216656) < 1e-6
assert abs(q.at["sampleA", "nonpareil_depth_95pct"] - 629395994.1) < 1
assert abs(q.at["sampleB", "nonpareil_coverage"] - 0.04188659059) < 1e-9
assert pd.isna(q.at["sampleB", "nonpareil_diversity"]) and pd.isna(q.at["sampleB", "nonpareil_depth_95pct"])
differ = [t for t in sorted(os.listdir("docs_plain_out/tables"))
          if not filecmp.cmp(f"docs_plain_out/tables/{t}", f"run1_np_out/tables/{t}", shallow=False)]
assert differ == ["samples_qc.tsv", "sequencing_depth.tsv"], differ
sd_old = pd.read_csv("docs_plain_out/tables/sequencing_depth.tsv", sep="\t")
sd_new = pd.read_csv("run1_np_out/tables/sequencing_depth.tsv", sep="\t")
assert [c for c in sd_new.columns if c not in sd_old.columns] == np_cols, sd_new.columns
assert sd_new[np_cols].equals(new[np_cols]) and sd_new[list(sd_old.columns)].equals(sd_old)
md = open("run1_np_out/README.md").read()
plain = open("docs_plain_out/README.md").read()
assert "Nonpareil coverage (samples_qc" in md and "Nonpareil coverage (samples_qc" not in plain
assert "2 samples with Nonpareil coverage below 0.6: sampleA, sampleB" in md
row = next(l for l in md.splitlines() if l.startswith("| Sequencing coverage and diversity (Nonpareil)"))
assert "| ran |" in row, row
row = next(l for l in plain.splitlines() if l.startswith("| Sequencing coverage and diversity (Nonpareil)"))
assert "| not run |" in row, row
assert "--min-nonpareil-coverage" in md and "--min-nonpareil-coverage" not in plain
guide, plain_guide = open("run1_np_out/LLM_GUIDE.md").read(), open("docs_plain_out/LLM_GUIDE.md").read()
assert "low_coverage_samples: [sampleA, sampleB]" in guide and "min_nonpareil_coverage: 0.6" in guide
assert "low_coverage_samples" not in plain_guide
PYEOF
# nine samples (above the figure's seven sample colours: coloured by group) and a sample named NA, which pandas
# would read as missing: every sample keeps its curve, values and colour. Nonpareil's tables only: Reads_report.csv
# is read with pandas' default NA parsing, so a sample named NA does not survive it (not Nonpareil's to fix)
mkdir -p np9/results
py - "${NP}" <<'PYEOF'
import os, sys
import pandas as pd
np_dir = sys.argv[1]
names = ["NA", "s2", "s3", "s4", "s5", "s6", "s7", "s8", "s9"]
for s in names:
    d = f"np9/results/01_quality_control/nonpareil/{s}"
    os.makedirs(d)
    for kind in ("nonpareil", "nonpareil_curve"):
        t = pd.read_csv(f"{np_dir}/sampleA_{kind}.tsv", sep="\t", dtype=str, keep_default_na=False)
        t["sample"] = s
        t.to_csv(f"{d}/{s}_{kind}.tsv", sep="\t", index=False)
PYEOF
printf 'sample\tsite\nNA\tx\ns2\tx\ns3\tx\ns4\tx\ns5\ty\ns6\ty\ns7\ty\ns8\ty\ns9\ty\n' > np9_meta.tsv
check "Nonpareil: nine samples, one named NA" \
    documented np9_out --results np9/results --metadata np9_meta.tsv --group-by site --min-clean-pairs 10000
check "Nonpareil: every sample in the table and the figure, coloured by group" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("np9_out/tables/samples_qc.tsv", sep="\t", keep_default_na=False, na_values=[""])
assert sorted(q["sample"]) == sorted(["NA"] + [f"s{i}" for i in range(2, 10)]), q["sample"]
assert q["nonpareil_coverage"].notna().all()
src = pd.read_csv("np9_out/figures/nonpareil_curves.csv", keep_default_na=False, na_values=[""])
assert set(src["sample"]) == set(q["sample"]), set(src["sample"])
# the curves are in the Sequencing depth section (roadmap Phase 34e), which Nonpareil alone brings
assert "nonpareil_curves.svg" not in open("np9_out/report/index.html").read()
html = open("np9_out/report/depth.html").read()
try:
    import altair  # noqa: F401
    assert 'id="vis-nonpareil_curves"' in html and '"field":"group"' in html.replace(" ", "")
except ImportError:
    pass
PYEOF
check "Nonpareil: curve figure (observed, model, sequenced depth) and its interactive version" py - <<'PYEOF'
import os
import pandas as pd
for ext in ("pdf", "svg", "png", "csv"):
    assert os.path.getsize(f"run1_np_out/figures/nonpareil_curves.{ext}") > 0, ext
assert not os.path.exists("docs_plain_out/figures/nonpareil_curves.png")
src = pd.read_csv("run1_np_out/figures/nonpareil_curves.csv")
kinds = src.groupby("sample")["kind"].apply(set).to_dict()
assert kinds == {"sampleA": {"observed", "model", "sequenced"}, "sampleB": {"observed", "sequenced"}}, kinds
seq = src[src["kind"] == "sequenced"].set_index("sample")
assert seq.at["sampleA", "read_pairs"] == 1876407 and abs(seq.at["sampleA", "coverage"] - 0.183501243) < 1e-9
index = open("run1_np_out/report/index.html").read()
assert "nonpareil_curves.svg" not in index and 'href="depth.html' in index
html = open("run1_np_out/report/depth.html").read()
assert "nonpareil_curves.svg" in html and "below 0.6 (sampleA, sampleB)" in html
try:
    import altair  # noqa: F401
    assert 'id="vis-nonpareil_curves"' in html
except ImportError:
    pass
PYEOF
check "Nonpareil: the note follows --min-nonpareil-coverage" \
    py "${SUMMARY}" --results run1_np/results --outdir np_cut --no-excel --no-pdf --min-clean-pairs 10000 \
        --min-nonpareil-coverage 0.1
check "Nonpareil: at 0.1 only sampleB is below" py - <<'PYEOF'
md = open("np_cut/README.md").read()
assert "1 sample with Nonpareil coverage below 0.1: sampleB" in md, [l for l in md.splitlines() if "Nonpareil" in l]
PYEOF
# a batch with Nonpareil merged with one without: the latter's columns are blank
cp -r co1 co1_np
add_nonpareil co1_np/results sampleA
check "Nonpareil: a batch with Nonpareil merged with one without" \
    documented np_merge_out --results co1_np/results co2/results --batch-labels np plain --min-clean-pairs 10000
check "Nonpareil: the batch without it has blank values" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("np_merge_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert q.at["sampleA", "nonpareil_coverage"] > 0.18 and pd.isna(q.at["sampleB", "nonpareil_coverage"]), q
PYEOF


# a metadata table with a byte-order mark and spaces around its names and values reads as the trimmed one
printf '\xef\xbb\xbfsample \t subject\nsampleA \t S1\n sampleB\tS2 \n' > padded_meta.tsv
check "metadata with a BOM and padded names and values" \
    py "${SUMMARY}" --results run1/results --outdir paddedmeta --metadata padded_meta.tsv --group-by subject --min-clean-pairs 10000
check "the padded table's samples and groups are read trimmed" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("paddedmeta/tables/samples_qc.tsv", sep="\t", dtype=str)
assert dict(zip(qc["sample"], qc["subject"])) == {"sampleA": "S1", "sampleB": "S2"}, qc[["sample", "subject"]]
PYEOF

# metadata columns named like common study variables are kept as they are
printf 'sample\tgroup\ttype\tclass\tdescription\nsampleA\tg1\tt1\tc1\td1\nsampleB\tg2\tt2\tc2\td2\n' > common_meta.tsv
check "metadata with group / type / class / description columns" \
    documented commonmeta --results run1/results --metadata common_meta.tsv --group-by group --min-clean-pairs 10000
check "those columns are not renamed" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("commonmeta/tables/samples_qc.tsv", sep="\t")
assert {"group", "type", "class", "description"} <= set(qc.columns), qc.columns
al = pd.read_csv("commonmeta/tables/arg_long.tsv", sep="\t")
assert {"group", "gene"} <= set(al.columns), al.columns
PYEOF

# low depth in the taxonomy tables: sampleA below --min-clean-pairs
check "--min-clean-pairs 100000 makes sampleA low depth" \
    py "${SUMMARY}" --results run1/results --outdir lowA --min-clean-pairs 100000 --no-excel
check "taxonomy: a taxon not found in a low-depth sample is NA_low_depth; prevalence leaves it out" py - <<'PYEOF'
import pandas as pd
wl = pd.read_csv("lowA/tables/watchlist.tsv", sep="\t").set_index("taxon")
assert wl.at["Klebsiella pneumoniae", "sampleA"] == "NA_low_depth", wl.loc["Klebsiella pneumoniae"]
prev = pd.read_csv("lowA/tables/taxonomy_species_prevalence.tsv", sep="\t")
assert (prev["n_samples_evaluable"] == prev["n_samples_detected"]).all()
assert (prev["pct_samples_detected"] == 100).all()
PYEOF

check "--rgi-min-coverage 20 detects the low-coverage genes" \
    py "${SUMMARY}" --results run1/results --outdir cut20 --min-clean-pairs 10000 --rgi-min-coverage 20 --no-excel
check "cutoff 20: KPC-3 and CTX-M-15 are RGI calls" py - <<'PYEOF'
import pandas as pd
arg = pd.read_csv("cut20/tables/arg_long.tsv", sep="\t")
assert {"KPC-3", "CTX-M-15"} <= set(arg.loc[arg["method"] == "rgi", "aro_full_name"])
comp = pd.read_csv("cut20/tables/arg_method_comparison.tsv", sep="\t").set_index("gene")
assert comp.at["CTX-M", "detected_by"] == "K-MARVEL + RGI"
PYEOF
check "--taxa-per-sample 1 draws one species row" \
    py "${SUMMARY}" --results run1/results --outdir top1 --min-clean-pairs 10000 --taxa-per-sample 1 --no-excel
check "species heatmap caption gives one row" grep -q "most abundant species taxa (1 row)" top1/report/taxonomy.html

# Edge cases that used to crash the report: no tier 1-2 gene in any group, an empty watchlist,
# metadata columns named like summary columns
printf 'match\tpattern\ttier\tcategory\tnote\nname\t.\t3\tall_tier3\ttest: every gene tier 3\n' > tier3.tsv
printf 'taxon\trank\tnote\n' > empty_watchlist.tsv
printf 'sample\tsubject\tvisit\tclean_pairs\ttier\nsampleA\tS1\tV1\t5\tx\nsampleB\tS1\tV2\t6\ty\n' > clash_meta.tsv
check "no tier 1-2 gene with --group-by, empty watchlist, clashing metadata columns" \
    py "${SUMMARY}" --results run1/results --outdir edge --min-clean-pairs 10000 --no-excel \
        --metadata clash_meta.tsv --group-by subject --order-by visit --arg-priority tier3.tsv \
        --watchlist empty_watchlist.tsv
check "edge cases: metadata renamed, computed columns kept, empty tables typed" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("edge/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "clean_pairs"] == 60000 and str(qc.at["sampleA", "meta_clean_pairs"]) == "5"
assert qc.at["sampleA", "meta_tier"] == "x"
grp = pd.read_csv("edge/tables/group_arg_detection.tsv", sep="\t")
assert grp.empty and "tier" in grp.columns
wl = pd.read_csv("edge/tables/watchlist.tsv", sep="\t")
assert wl.empty and "n_samples_detected" in wl.columns
PYEOF

# RGI without K-MARVEL: RGI is the primary ARG method, nothing to compare
make_results rgionly/results sampleA sampleB
rm -r rgionly/results/05_arg_prediction/read_level/kmarvel
check "RGI-only results directory" py "${SUMMARY}" --results rgionly/results --outdir rgi1 --min-clean-pairs 10000 --no-excel
check "RGI-only: RGI drives the ARG matrices, no comparison" py - <<'PYEOF'
import os
import pandas as pd
assert set(pd.read_csv("rgi1/tables/arg_long.tsv", sep="\t")["method"]) == {"rgi"}
panel = pd.read_csv("rgi1/tables/arg_priority_panel.tsv", sep="\t", index_col=0)
assert {"KPC", "cfrE", "poxtA"} <= set(panel.index), panel.index
assert not os.path.exists("rgi1/tables/arg_method_comparison.tsv")
assert "Antimicrobial resistance genes (RGI)" in "".join(open(p).read() for p in sorted(__import__("glob").glob("rgi1/report/*.html")))
PYEOF
check "--arg-primary kmarvel without K-MARVEL output fails" \
    stops_with "--arg-primary kmarvel: no K-MARVEL output in the results directories" \
        py "${SUMMARY}" --results rgionly/results --outdir bad --arg-primary kmarvel --no-excel

# Two results directories; sampleB's has no taxonomy tables
make_results batchA/results sampleA
make_results batchB/results sampleB
check "two results directories merge" \
    py "${SUMMARY}" --results batchA/results batchB/results --outdir merged --min-clean-pairs 10000 --no-excel
check "merged tables match the single run" py - <<'PYEOF'
import pandas as pd
for name in ("arg_long", "arg_presence", "taxonomy_species_wide"):
    a = pd.read_csv(f"out/tables/{name}.tsv", sep="\t")
    b = pd.read_csv(f"merged/tables/{name}.tsv", sep="\t")
    cols = [c for c in a.columns if c not in ("batch", "subject", "visit")]
    pd.testing.assert_frame_equal(a[cols].reset_index(drop=True), b[cols].reset_index(drop=True))
qc = pd.read_csv("merged/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "batch"] == "batchA" and qc.at["sampleB", "batch"] == "batchB"
# sampleB's directory has no profile: no profiler label either (R5-04)
assert qc.at["sampleA", "taxonomy_db"] == "sylph_gtdb", qc["taxonomy_db"].tolist()
assert pd.isna(qc.at["sampleB", "taxonomy_db"]) and pd.isna(qc.at["sampleB", "n_species"])
PYEOF
check "--batch-labels names the batches" \
    py "${SUMMARY}" --results batchA/results batchB/results --batch-labels b1 b2 --outdir labelled \
        --min-clean-pairs 10000 --no-excel
check "batch column holds the given labels" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("labelled/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "batch"] == "b1" and qc.at["sampleB", "batch"] == "b2"
PYEOF
check "--batch-labels with fewer labels than directories fails" \
    stops_with "--batch-labels has 1 labels for 2 --results directories" \
        py "${SUMMARY}" --results batchA/results batchB/results --batch-labels b1 --outdir bad --no-excel
check "duplicate --batch-labels fail" \
    stops_with "--batch-labels: b1 given more than once" \
        py "${SUMMARY}" --results batchA/results batchB/results --batch-labels b1 b1 --outdir bad --no-excel
check "K-MARVEL ran but found no ARG in any sample" \
    py "${SUMMARY}" --results batchB/results --outdir noarg --min-clean-pairs 100 --no-excel
check "no-ARG run: zero calls reported, no ARG matrices" py - <<'PYEOF'
import os
import pandas as pd
qc = pd.read_csv("noarg/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleB", "arg_status"] == "ok" and qc.at["sampleB", "n_arg_calls_tier1"] == 0
assert not os.path.exists("noarg/tables/arg_long.tsv")
PYEOF
check "a sample in two results directories fails" \
    stops_with "sample sampleA is in both" \
        py "${SUMMARY}" --results run1/results batchA/results --outdir dup --no-excel
check "an unknown --group-by column fails" \
    stops_with "--group-by/--order-by column 'patient' is not in the metadata" \
        py "${SUMMARY}" --results run1/results --outdir bad --metadata "${FIX}/metadata.tsv" --group-by patient --no-excel

# QC only: taxonomy and ARG sections are skipped
mkdir -p qconly/results/01_quality_control/summary
cp "${FIX}/Reads_report.csv" qconly/results/01_quality_control/summary/
check "QC-only results directory" py "${SUMMARY}" --results qconly/results --outdir qc --no-excel
check "QC-only: only samples_qc.tsv" test "$(ls qc/tables)" = "samples_qc.tsv"

# --quality_control false: READS_REPORT still writes Reads_report.csv, with the input counts only. Read QC did not
# run (before 2.0.0 the summary said "ran", and 0 % removed read as "no host reads found")
mkdir -p noqc/results/01_quality_control/summary noqc/results/pipeline_info
printf 'Id,Raw reads\nk1,2000\nk2,2400\n' > noqc/results/01_quality_control/summary/Reads_report.csv
printf 'COUNT_READS:\n    ubuntu: 24.04\nREADS_REPORT:\n    python: 3.13\n' > noqc/results/pipeline_info/software_versions.yml
check "read QC off" py "${SUMMARY}" --results noqc/results --outdir noqc_out --no-excel
check "read QC off: 'not run' in the README and Methods; 'ran' with fastp and decontamination counts" py - <<'PYEOF'
import pandas as pd
def row(d):
    return next(l for l in open(f"{d}/README.md") if l.startswith("|") and "host/contaminant removal" in l)
off, on = open("noqc_out/README.md").read(), open("qc/README.md").read()
assert "| not run |" in row("noqc_out") and "| ran |" in row("qc"), (row("noqc_out"), row("qc"))
assert "Read QC and host removal did not run" in off and "fastp trims and filters" not in off
assert "fastp trims and filters" in on and "Read QC and host removal did not run" not in on
q = pd.read_csv("noqc_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert list(q["raw_pairs"]) == [1000, 1200] and list(q["clean_pairs"]) == [1000, 1200], q
PYEOF

# kraken2's Reads_report.csv holds Classified as a percentage
mkdir -p kraken/results/01_quality_control/summary
printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed),Kraken DB,Unclassified,Classified\nk1,2000,1900,1800,standard-8,14.5,85.5\nk2,2000,1900,1800,standard-8,99.5,0.5\n' \
    > kraken/results/01_quality_control/summary/Reads_report.csv
check "kraken2 Reads_report.csv" py "${SUMMARY}" --results kraken/results --outdir kr --no-excel
check "kraken2 classified percentage becomes a fraction" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("kr/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert abs(qc.at["k1", "classified_fraction"] - 0.855) < 1e-9 and abs(qc.at["k2", "classified_fraction"] - 0.005) < 1e-9
PYEOF

# roadmap Phase 41a, RX7: a sample --min_read_sample dropped after fastp has blank clean reads and a Status column
# (dev: 0 clean reads, low depth). It is named under Attention and is not a low-depth sample
mkdir -p dropped/results/01_quality_control/summary
printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed),Status\nk1,2000,1900,1800,kept\nk2,200,190,,dropped (--min_read_sample)\n' \
    > dropped/results/01_quality_control/summary/Reads_report.csv
check "a sample dropped by --min_read_sample" documented dropped_out --results dropped/results --min-clean-pairs 10
check "dropped sample: blank clean pairs, an Attention item, not low depth" py - <<'PYEOF'
import re
import pandas as pd
qc = pd.read_csv("dropped_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert qc.at["k1", "clean_pairs"] == "900" and qc.at["k1", "low_depth"] == "False", qc.loc["k1"]
assert qc.at["k2", "raw_pairs"] == "100" and qc.at["k2", "qc_pass_pairs"] == "95", qc.loc["k2"]
assert all(qc.at["k2", c] == "" for c in ("clean_pairs", "low_depth", "depth_class", "pct_clean")), qc.loc["k2"]
text = "1 sample dropped after fastp: k2 (fewer reads than --min_read_sample)"
readme = open("dropped_out/README.md").read()
flags = [l for l in readme.splitlines() if l.startswith("- ") and "k2" in l]
assert len(flags) == 1 and text in flags[0], flags
page = re.sub(r"\s+", " ", re.sub("<[^>]*>", "", open("dropped_out/report/index.html").read()))
assert text in page and "Samples dropped by --min_read_sample" in page
assert text in re.sub("<[^>]*>", "", open("dropped_out/report/samples/k2.html").read())
assert text not in re.sub("<[^>]*>", "", open("dropped_out/report/samples/k1.html").read())
PYEOF
# the same with a profiler: the reads report is TAXONOMY_REPORT's, with Status before the profiler's columns
mkdir -p dropped_tax/results/02_taxonomy/tables
printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed),Status,Kraken DB,Unclassified,Classified\nk1,2000,1900,1800,kept,std8,20.0,80.0\nk2,200,190,,dropped (--min_read_sample),,,\n' \
    > dropped_tax/results/02_taxonomy/tables/Reads_report_taxonomy.csv
printf '\tk1\n562\t600.0\n' > dropped_tax/results/02_taxonomy/tables/kraken2_std8_otu_table.tsv
printf '\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n562\tBacteria\tPseudomonadota\tGammaproteobacteria\tEnterobacterales\tEnterobacteriaceae\tEscherichia\tEscherichia coli\n' \
    > dropped_tax/results/02_taxonomy/tables/kraken2_std8_tax_table.tsv
check "a dropped sample with a profiler" documented dropped_tax_out --results dropped_tax/results --min-clean-pairs 10
check "dropped sample with a profiler: clean pairs and classified fraction of the kept one only" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("dropped_tax_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
cols = ["raw_pairs", "qc_pass_pairs", "clean_pairs", "classified_fraction", "n_species"]
assert list(qc.loc["k1", cols]) == ["1000", "950", "900", "0.8", "1"], qc.loc["k1"]
assert list(qc.loc["k2", cols[:4]]) == ["100", "95", "", ""], qc.loc["k2"]
assert "1 sample dropped after fastp: k2 (" in open("dropped_tax_out/README.md").read()
PYEOF

# roadmap Phase 41a, RX4: Bracken at --bracken_tax_level G. The tables stop at genus: the summary said 0 species were
# detected with a Shannon index of 0, listed "unassigned species 100 %" and gave the watchlist's species as absent.
# Now the species values are blank, no species table or figure is written, and the report names the level
genus_batch() {
    # genus_batch <results dir> <sample> <sample>: a kraken2 run at genus level, without species names
    local dir="$1/02_taxonomy/tables"
    mkdir -p "${dir}"
    printf '\t%s\t%s\n561\t610.0\t380.0\n1279\t265.0\t0.0\n' "$2" "$3" > "${dir}/kraken2_std8_otu_table.tsv"
    {
        printf '\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n'
        printf '561\tBacteria\tPseudomonadota\tGammaproteobacteria\tEnterobacterales\tEnterobacteriaceae\tEscherichia\t\n'
        printf '1279\tBacteria\tBacillota\tBacilli\tBacillales\tStaphylococcaceae\tStaphylococcus\t\n'
    } > "${dir}/kraken2_std8_tax_table.tsv"
    printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed),Kraken DB,Unclassified,Classified\n%s,2000,1900,1800,std8,14.5,85.5\n%s,2000,1900,1800,std8,99.5,0.5\n' \
        "$2" "$3" > "${dir}/Reads_report_taxonomy.csv"
}
genus_batch genus/results g1 g2
printf 'taxon\trank\tnote\nEscherichia coli\tspecies\ttest\nStaphylococcus\tgenus\ttest\n' > genus/watchlist.tsv
check "kraken2 at genus level: the summary finishes, every column documented" \
    documented genus_out --results genus/results --min-clean-pairs 10 --watchlist genus/watchlist.tsv
check "kraken2 at genus level: species values blank, no species table or figure" py - <<'PYEOF'
import os, re
import pandas as pd
tab = "genus_out/tables"
qc = pd.read_csv(f"{tab}/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert set(qc["n_species"]) == {""} and set(qc["shannon"]) == {""}, qc[["n_species", "shannon"]]
assert set(qc["taxonomy_db"]) == {"kraken2_std8"} and qc.at["g1", "classified_fraction"] == "0.855", qc.loc["g1"]
names = set(os.listdir(tab))
assert not {"taxonomy_species_wide.tsv", "taxonomy_species_prevalence.tsv", "diversity.tsv"} & names, names
assert {"taxonomy_genus_wide.tsv", "taxonomy_long.tsv"} <= names, names
figs = set(os.listdir("genus_out/figures"))
assert not any("species" in f for f in figs) and "taxonomy_genus_heatmap.svg" in figs, figs
wl = pd.read_csv(f"{tab}/watchlist.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("taxon")
assert list(wl.loc["Escherichia coli", ["n_samples_detected", "g1", "g2"]]) == ["", "NA_not_evaluated", "NA_not_evaluated"], wl
assert wl.at["Staphylococcus", "n_samples_detected"] == "1" and float(wl.at["Staphylococcus", "g1"]) > 0, wl
page = re.sub(r"\s+", " ", re.sub("<[^>]*>", "", open("genus_out/report/taxonomy.html").read()))
assert "The profile stops at genus level (--bracken_tax_level)" in page and "species were detected" not in page, page
over = re.sub(r"\s+", " ", re.sub("<[^>]*>", "", open("genus_out/report/index.html").read()))
assert "species detected" not in over
readme = open("genus_out/README.md").read()
assert "re-estimated at genus level by Bracken" in readme and "species level by Bracken" not in readme, readme
PYEOF
mkdir -p genus_species/results/02_taxonomy/tables
sed 's/sampleA\tsampleB/s1\ts2/' "${FIX}/kraken2/kraken2_std8_otu_table.tsv" > genus_species/results/02_taxonomy/tables/kraken2_std8_otu_table.tsv
cp "${FIX}/kraken2/kraken2_std8_tax_table.tsv" genus_species/results/02_taxonomy/tables/
check "kraken2 batches at genus and at species level are not merged" \
    stops_with "['kraken2_std8', 'kraken2_std8 at genus level']" \
        py "${SUMMARY}" --results genus/results genus_species/results --outdir gs_out --no-excel
# Only Bracken has a level: a custom viral database without species names, whose deepest named rank differs between two
# batches, is one database and merges
viral_batch() {
    # viral_batch <results dir> <sample> <family> <genus>
    local dir="$1/02_taxonomy/tables"
    mkdir -p "${dir}"
    printf '\t%s\nV1\t100.0\n' "$2" > "${dir}/sylph_viral_otu_table.tsv"
    printf '\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\nV1\tViruses\tUroviricota\tCaudoviricetes\t\t%s\t%s\t\n' \
        "$3" "$4" > "${dir}/sylph_viral_tax_table.tsv"
}
viral_batch viral_a/results v1 Drexlerviridae ""
viral_batch viral_b/results v2 Drexlerviridae Tunavirus
check "sylph batches of a database without species names merge" \
    py "${SUMMARY}" --results viral_a/results viral_b/results --outdir viral_out --no-excel
check "sylph without species names: no Bracken level in the report" \
    fails grep -q "bracken_tax_level" viral_out/report/taxonomy.html

# roadmap Phase 20, RV2: a digit-only database label (a custom database named 2024) was read as a number and
# taken for the last read-count step, so clean_pairs was 1012; and the ids 001 / NA came back as 1 / missing
mkdir -p numlabel/results/01_quality_control/summary
printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed),Kraken DB,Unclassified,Classified\n001,2000,1900,1800,2024,14.5,85.5\nNA,2000,1900,1600,2024,99.5,0.5\n' \
    > numlabel/results/01_quality_control/summary/Reads_report.csv
check "Reads_report.csv with a digit-only DB label and ids 001 / NA" py "${SUMMARY}" --results numlabel/results --outdir numlab --no-excel
check "digit-only DB label is not a read count; ids 001 and NA kept" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("numlab/tables/samples_qc.tsv", sep="\t", dtype={"sample": str}, keep_default_na=False).set_index("sample")
assert list(qc.index) == ["001", "NA"], list(qc.index)
assert int(qc.at["001", "clean_pairs"]) == 900 and int(qc.at["NA", "clean_pairs"]) == 800, qc[["clean_pairs"]]
PYEOF

check "CARD snps.txt check, gene names, tier rules, heatmap row order and k-mer parsing" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys, tempfile, os
import pandas as pd
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
import summary_args as rs
from summary_common import strip_gtdb
from summary_figures import lineage_order
d = tempfile.mkdtemp()
with open(os.path.join(d, "snps.txt"), "w") as fh:
    fh.write("Accession\tName\tModel Type\tParameter Type\tMutations\tCARD Short Name\tsource\tcitation\n")
    fh.write("3003308\tparC\tprotein variant model\tsingle resistance variant\tS80I\tx\tx\tx\n")
    fh.write("3003381\tsoxR\tprotein variant model\tmultiple resistance variants\tT38S,G74R\tx\tx\tx\n")
    fh.write("3003378\tmarR\tprotein overexpression model\tnonsense mutation\tE31Ter\tx\tx\tx\n")
snps = rs.load_snps(d)
assert rs.snp_status("ARO:3003308", "A10T;S80I", snps) == ("card_snp_present", "S80I")
assert rs.snp_status("ARO:3003308", "A10T;S80R", snps) == ("no_card_snp", "")
assert rs.snp_status("ARO:3003381", "T38S", snps) == ("no_card_snp", "")
assert rs.snp_status("ARO:3003381", "G74R;T38S", snps)[0] == "card_snp_present"
assert rs.snp_status("ARO:3003378", "E31*", snps)[0] == "card_snp_present"
assert rs.snp_status("ARO:3000001", "A1B", snps) == ("no_snp_definition", "")
assert rs.gene_name("KPC-2", "KPC beta-lactamase") == "KPC"
assert rs.gene_name("OXA-181", "OXA-48-like beta-lactamase") == "OXA-48-like"
assert rs.gene_name("MCR-9.1", "MCR phosphoethanolamine transferase") == "MCR-9"
assert rs.gene_name("QnrB19", "quinolone resistance protein (qnr)") == "QnrB"
assert rs.gene_name("tet(Q)", "tetracycline-resistant ribosomal protection protein") == "tet(Q)"
assert strip_gtdb("Enterococcus_B faecium") == "Enterococcus faecium"
rules = rs.load_rules(os.path.join(sys.argv[1], "..", "assets", "arg_priority_tiers.tsv"))
def tier(name, family, mech="antibiotic target alteration"):
    row = {"aro_full_name": name, "gene_family": family, "aro_id": "ARO:0", "model": "protein homolog model",
           "resistance_mechanism": mech}
    return rs.assign_tier(row, rules, None)[0]
# a name rule wins over every later family rule: cfr genes must reach the tier 1 Cfr family rule
assert tier("cfrE", "Cfr 23S ribosomal RNA methyltransferase") == 1
assert tier("cfr(B)", "Cfr 23S ribosomal RNA methyltransferase") == 1
assert tier("qacEdelta1", "major facilitator superfamily (MFS) antibiotic efflux pump", "antibiotic efflux") == 2
assert tier("poxtA", "Miscellaneous ABC-F subfamily ATP-binding cassette ribosomal protection proteins") == 1
# vanG (common on the chromosome of gut Clostridia) is tier 3; the other Van ligases stay tier 1
assert tier("vanG", "glycopeptide resistance gene cluster;Van ligase") == 3
for ligase in ("vanA", "vanB", "vanD"):
    assert tier(ligase, "glycopeptide resistance gene cluster;Van ligase") == 1, ligase
# chromosomal genes of Actinomycetota are tier 3: RbpA, and the vanO cluster (Rhodococcus); vanR of other
# clusters stays an accessory gene (tier 2)
assert tier("RbpA", "RbpA bacterial RNA polymerase-binding protein", "antibiotic target protection") == 3
assert tier("vanO", "Van ligase;glycopeptide resistance gene cluster") == 3
assert tier("vanR gene in vanO cluster", "glycopeptide resistance gene cluster;vanR") == 3
assert tier("vanR gene in vanA cluster", "glycopeptide resistance gene cluster;vanR") == 2
assert rs.gene_name("vanR gene in vanO cluster", "glycopeptide resistance gene cluster;vanR") \
    == "vanR gene in vanO cluster"
# genes CARD files under a tier 1 family that the rule table takes out of tier 1 (roadmap Phase 27b): the NmcA
# regulator, the MecC-type repressor, the producers' self-resistance 16S methyltransferases and two class D
# enzymes CARD 4.0.1 files under the IMP / VIM families; the families' own genes stay tier 1
assert tier("NmcR", "IMI beta-lactamase", "antibiotic inactivation") == 3
assert tier("NmcA", "IMI beta-lactamase", "antibiotic inactivation") == 1
assert tier("MecC-type methicillin resistance repressor MecI", "methicillin resistant PBP2",
            "antibiotic target replacement") == 3
assert tier("mecA", "methicillin resistant PBP2", "antibiotic target replacement") == 1
assert tier("kamB", "16S rRNA methyltransferase (A1408)") == 3
assert tier("sgm", "16S rRNA methyltransferase (G1405)") == 3
assert tier("armA", "16S rRNA methyltransferase (G1405)") == 1
assert tier("OXA-1262", "IMP beta-lactamase", "antibiotic inactivation") == 2
assert tier("OXA-1263", "VIM beta-lactamase", "antibiotic inactivation") == 2
assert tier("IMP-1", "IMP beta-lactamase", "antibiotic inactivation") == 1
# CARD 4.0.1 names one MCR-10 allele in lower case: it collapses with the others
assert rs.gene_name("mcr-10.1", "MCR phosphoethanolamine transferase") == "MCR-10"
assert rs.gene_name("MCR-10.2", "MCR phosphoethanolamine transferase") == "MCR-10"
# every tier 1 rule of the default table says its basis
tiers = pd.read_csv(os.path.join(sys.argv[1], "..", "assets", "arg_priority_tiers.tsv"), sep="\t", comment="#",
                    dtype=str, keep_default_na=False)
t1 = tiers[tiers["tier"] == "1"]
assert len(t1) == 9 and t1["basis"].str.match(r"^(consistent with WHO BPPL 2024|pipeline judgement): ").all(), t1
assert (tiers.loc[tiers["tier"] != "1", "basis"] == "").all()
# heatmap rows: grouped by phylum (largest first), alphabetical within each phylum, GTDB suffixes ignored
tax = pd.DataFrame({"Phylum": ["Bacillota", "Bacillota", "Bacillota", "Bacteroidota"],
                    "Species": ["Zeta b", "alpha_A c", "Beta d", "Aaa e"]}, index=["g1", "g2", "g3", "g4"])
order, phyla, label = lineage_order(["Zeta b", "Aaa e", "Beta d", "alpha_A c"], {"tax": tax, "ranks": ["Phylum", "Species"]},
                                    "Species")
assert order == ["alpha_A c", "Beta d", "Zeta b", "Aaa e"], order
assert phyla == ["Bacillota"] * 3 + ["Bacteroidota"] and label == "Phylum"
# RGI host check: a tie goes to the host rgi_kmer_hosts lists first (alphabetical)
is_watch = rs.watchlist_matcher(pd.DataFrame({"taxon": ["Klebsiella pneumoniae"], "rank": ["species"]}))
assert rs.host_check({"Klebsiella pneumoniae": 5, "Blautia producta": 5}, is_watch, True) == "non_watchlist_host"
assert rs.host_check({"Klebsiella pneumoniae": 6, "Blautia producta": 5}, is_watch, True) == "watchlist_host"
# RGI k-mer prediction strings
assert rs.parse_kmer_prediction("Klebsiella pneumoniae (chromosome or plasmid): 83; Escherichia coli (plasmid): 2; ") \
    == {"Klebsiella pneumoniae": 83, "Escherichia coli": 2}
# a collapsed allele name that is another CARD gene keeps its own name: CRP-1 (CRP beta-lactamase) is not CRP
fams = {"CRP": "resistance-nodulation-cell division (RND) antibiotic efflux pump", "CfxA": "CfxA beta-lactamase"}
assert rs.gene_name("CRP-1", "CRP beta-lactamase", fams) == "CRP-1"
assert rs.gene_name("CfxA2", "CfxA beta-lactamase", fams) == "CfxA"
assert rs.gene_name("CRP-1", "CRP beta-lactamase") == "CRP"
assert rs.norm_list("a; b ;c") == "a;b;c"
# software_versions.yml read line by line: a tab-indented heredoc's terminator and RGI's junk do not break it
from summary_common import parse_versions
v = parse_versions('       "KARGVA":\n           kargva: 1.0\n       END_VERSIONS\n"QC:FASTP":\n    fastp: 1.0.1\n'
                   '"RGI_BWT":\n    rgi:\n\n\nunknown\n    kma:  Invalid option:\t--version\n')
assert v == {"KARGVA": {"kargva": "1.0"}, "FASTP": {"fastp": "1.0.1"},
             "RGI_BWT": {"rgi": "unknown", "kma": "unknown"}}, v
# a version SOFTWARE_VERSIONS double-quoted for its YAML syntax reads as the text an old unquoted file gives
# (roadmap Phase 31, RF3: HUMAnN's DB_VERSION line "<key>: <provenance>")
hv = "v4_alpha-full: HUMAnN v4_alpha (full ChocoPhlAn); MetaPhlAn mpa_vOct22"
old_v = parse_versions('"READ_FUNCTIONAL:HUMANN":\n    humann_db: ' + hv + '\n')
new_v = parse_versions('"READ_FUNCTIONAL:HUMANN":\n    humann_db: "' + hv + '"\n    a: "back\\\\slash \\"q\\""\n'
                       "    b: 'it''s'\n    card: \"CARD 4.0.1 (broadstreet-v4.0.1)\"\n")
assert old_v == {"HUMANN": {"humann_db": hv}}, old_v
assert new_v == {"HUMANN": {"humann_db": hv, "a": 'back\\slash "q"', "b": "it's", "card": "CARD 4.0.1 (broadstreet-v4.0.1)"}}, new_v
# YAML's other escapes are decoded; a "..." with an escape YAML does not have (an older file's Windows path)
# reads as before; a quoted tool key is a tool, with or without a version, when indented under its process
from summary_common import unquote_yaml_scalar
assert unquote_yaml_scalar('"caf\\u00e9 \\x41\\/1"') == "café A/1"
assert unquote_yaml_scalar('"C:\\data\\v2"') == "C:\\data\\v2"
qv = parse_versions('"P":\n    "r-base": 4.2.1\n    "empty":\n    after: 2.0\n    # a comment: 9\n')
assert qv == {"P": {"r-base": "4.2.1", "empty": "unknown", "after": "2.0"}}, qv
# the catalog names processes as parse_versions keys them: the nf-core aliases (TAXONOMY:KRAKEN2 -> KRAKEN2)
from summary_catalog import stage_status
kv = parse_versions('"TAXONOMY:KRAKEN2":\n    kraken2: 2.1.6\n"TAXONOMY:BRACKEN":\n    bracken: 3.0.1\n')
assert dict((st["key"], s) for st, s in stage_status(kv, set()))["taxonomy"] == "ran, no table found"
# the gene calling and DeepARG shared with the bin ARGs (--arg_bin_clustering alone) do not make the contig
# functional or contig ARG stage look run
cv = parse_versions('"PYRODIGAL":\n    pyrodigal: 3.6.3\n"DEEPARG_CONTIGS":\n    deeparg: 1.0.4\n'
                    '"BIN_ARG_SPLIT":\n    python: 3.12.0\n')
st_bin = dict((st["key"], s) for st, s in stage_status(cv, {"bin_arg"}))
assert st_bin["contig_functional"] == "not run" and st_bin["contig_arg"] == "not run", st_bin
# one tier per gene across methods: the first method's tier wins
k = pd.DataFrame({"gene": ["g1"], "tier": [2], "category": ["a"], "tier_note": [""],
                  "resistance_snp_status": [""], "resistance_snps_found": [""]})
r = pd.DataFrame({"gene": ["g1"], "tier": [3], "category": ["b"], "tier_note": [""], "resistance_snp_status": [""]})
assert rs.unify_gene_tiers({"kmarvel": k, "rgi": r}, ["kmarvel", "rgi"]) == ["g1"]
assert r.at[0, "tier"] == 2 and r.at[0, "category"] == "a"
# a K-MARVEL row raised to tier 4 by the reference method gets its CARD SNP check
k4 = pd.DataFrame({"gene": ["g2"], "tier": [2], "category": ["a"], "tier_note": [""], "aro_id": ["ARO:3000001"],
                   "mutation_data": ["S83L"], "resistance_snp_status": [""], "resistance_snps_found": [""]})
r4 = pd.DataFrame({"gene": ["g2"], "tier": [4], "category": ["mutation_dependent"], "tier_note": [""],
                   "resistance_snp_status": ["not_checked_rgi"]})
rs.unify_gene_tiers({"rgi": r4, "kmarvel": k4}, ["rgi", "kmarvel"], {"3000001": [{"S83L"}]})
assert k4.at[0, "tier"] == 4 and k4.at[0, "resistance_snp_status"] == "card_snp_present", k4.iloc[0].to_dict()
PYEOF

# a stage that ran (software_versions.yml) without its table in the results directory is reported
make_results notable/results sampleA
rm -r notable/results/05_arg_prediction/read_level/rgi notable/results/05_arg_prediction/read_level/rgi_kmer
check "RGI_BWT in software_versions.yml without RGI tables" \
    py "${SUMMARY}" --results notable/results --outdir notab --min-clean-pairs 10000 --no-excel
check "stage reported as 'ran, no table found'" \
    grep -q "| Read-level ARGs: RGI bwt + k-mer pathogen of origin (CARD + WildCARD) | ran, no table found |" notab/README.md

# with a profiler, TAXONOMY_REPORT publishes its copy (with the classified fraction) under its own name; the
# summary reads it first, so the QC copy without those columns does not lose the classified fraction
make_results taxrep/results sampleA sampleB
cut -d, -f1-4 "${FIX}/Reads_report.csv" > taxrep/results/01_quality_control/summary/Reads_report.csv
cp "${FIX}/Reads_report.csv" taxrep/results/02_taxonomy/tables/Reads_report_taxonomy.csv
check "02_taxonomy/tables/Reads_report_taxonomy.csv next to a QC copy without Classified" \
    py "${SUMMARY}" --results taxrep/results --outdir taxrep_out --min-clean-pairs 10000 --no-excel
check "classified fraction read from the taxonomy copy" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("taxrep_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "classified_fraction"] == 1.0 and qc.at["sampleB", "classified_fraction"] == 0.0
PYEOF

# no Reads_report.csv: no RPKM, so a gene that was called is blank in the matrices, never 0 (= not detected)
make_results noreads/results sampleA sampleB
rm noreads/results/01_quality_control/summary/Reads_report.csv
check "results directory without Reads_report.csv" \
    py "${SUMMARY}" --results noreads/results --outdir noreads_out --no-excel
check "a call without RPKM is blank in arg_gene_rpkm and 1 in arg_presence" py - <<'PYEOF'
import pandas as pd
arg = pd.read_csv("noreads_out/tables/arg_long.tsv", sep="\t")
called = arg[(arg["method"] == "kmarvel") & arg["gene_representative"]]
rpkm = pd.read_csv("noreads_out/tables/arg_gene_rpkm.tsv", sep="\t", index_col=0, dtype=str, keep_default_na=False)
pres = pd.read_csv("noreads_out/tables/arg_presence.tsv", sep="\t", index_col=0, dtype=str, keep_default_na=False)
assert not called.empty
for g, s in zip(called["gene"], called["sample"]):
    assert rpkm.at[g, s] == "", (g, s, rpkm.at[g, s])
    assert pres.at[g, s] == "1", (g, s, pres.at[g, s])
PYEOF

# tier rules: a tier outside 1-4 fails clearly; the note column is optional
py - "${REPO_DIR}/assets/arg_priority_tiers.tsv" <<'PYEOF'
import sys
import pandas as pd
rules = pd.read_csv(sys.argv[1], sep="\t", comment="#", dtype=str, keep_default_na=False)
bad = pd.concat([rules, pd.DataFrame([{"match": "name", "pattern": "^TEM", "tier": "5", "category": "x", "note": ""}])])
bad.to_csv("tiers_bad.tsv", sep="\t", index=False)
rules.drop(columns="note").to_csv("tiers_nonote.tsv", sep="\t", index=False)
PYEOF
check "a tier 5 rule fails" \
    stops_with "tier must be 1, 2, 3 or 4" \
        py "${SUMMARY}" --results run1/results --outdir tier5 --arg-priority tiers_bad.tsv --no-excel
check "a rule table without a note column" \
    py "${SUMMARY}" --results run1/results --outdir nonote --arg-priority tiers_nonote.tsv --no-excel
check "its tier table still lists the rule categories" grep -q "intrinsic_glycopeptide" nonote/README.md

# taxa without a species name are pooled as 'unassigned species': not counted as a species
make_results unas/results sampleA
awk -F'\t' 'BEGIN{OFS="\t"} $1=="GCF_000009045.1"{$NF=""} {print}' "${FIX}/sylph_gtdb_tax_table.tsv" \
    > unas/results/02_taxonomy/tables/sylph_gtdb_tax_table.tsv
check "a taxon without a species name" \
    py "${SUMMARY}" --results unas/results --outdir unas_out --min-clean-pairs 10000 --no-excel
check "n_species and Shannon leave 'unassigned species' out" py - <<'PYEOF'
import numpy as np
import pandas as pd
full = pd.read_csv("out/tables/samples_qc.tsv", sep="\t").set_index("sample")
qc = pd.read_csv("unas_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
wide = pd.read_csv("unas_out/tables/taxonomy_species_wide.tsv", sep="\t", index_col=0)
assert "unassigned species" in wide.index
assert qc.at["sampleA", "n_species"] == full.at["sampleA", "n_species"] - 1
named = wide.loc[[i for i in wide.index if i != "unassigned species"], "sampleA"].astype(float)
p = named[named > 0] / named.sum()
assert abs(qc.at["sampleA", "shannon"] - float(-(p * np.log(p)).sum())) < 1e-9
# ... and the prevalence table lists species only (R5-13): one row fewer than the full run, as n_species
prev = pd.read_csv("unas_out/tables/taxonomy_species_prevalence.tsv", sep="\t", index_col=0)
full_prev = pd.read_csv("out/tables/taxonomy_species_prevalence.tsv", sep="\t", index_col=0)
assert "unassigned species" not in prev.index and len(prev) == len(full_prev) - 1, (len(prev), len(full_prev))
PYEOF

# A genome without a genus: its share is not a named genus, so the genus bars pool it into Other
make_results nogenus/results sampleA
awk -F'\t' 'BEGIN{OFS="\t"} $1=="GCF_000009045.1"{$7=""; $8=""} {print}' "${FIX}/sylph_gtdb_tax_table.tsv" \
    > nogenus/results/02_taxonomy/tables/sylph_gtdb_tax_table.tsv
check "a taxon without a genus name" \
    py "${SUMMARY}" --results nogenus/results --outdir nogenus_out --min-clean-pairs 10000 --no-excel
check "genus bars: the taxon without a genus is drawn as Other" py - <<'PYEOF'
import pandas as pd
bars = pd.read_csv("nogenus_out/figures/taxonomy_genus_bars.csv").set_index(["genus", "sample"])
assert abs(bars.at[("Other", "sampleA"), "relative_abundance_pct"] - 22.3376) < 1e-6, bars
assert "everything else is &#39;Other&#39;" in open("nogenus_out/report/taxonomy.html").read()
PYEOF

# ARGs-OAP had no 16S or cell estimate for a sample (stage two stopped): its SARG cells are blank, not 0
make_results nonorm/results sampleA sampleB
sed -i 's/^sampleB\t4000\t1.0\t0.5\t0.0\tno_sarg_hit$/sampleB\t4000\t0.0\t0.0\t0.0\tnot_normalised/' \
    nonorm/results/05_arg_prediction/read_level/args_oap_summary/args_oap_cells.tsv
check "ARGs-OAP sample without a cell estimate" \
    py "${SUMMARY}" --results nonorm/results --outdir nonorm_out --min-clean-pairs 100 --no-excel
check "not normalised: blank SARG cells and counts, cell estimates kept" py - <<'PYEOF'
import pandas as pd
typ = pd.read_csv("nonorm_out/tables/arg_sarg_type_cpc.tsv", sep="\t", index_col=0)
assert typ["sampleB"].isna().all() and (pd.to_numeric(typ["sampleA"]) > 0).all(), typ
qc = pd.read_csv("nonorm_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert pd.isna(qc.at["sampleB", "sarg_n_subtypes"]) and qc.at["sampleB", "args_oap_ncell"] == 0
assert "No 16S or cell estimate, so nothing normalised: sampleB" in "".join(open(p).read() for p in sorted(__import__("glob").glob("nonorm_out/report/*.html")))
PYEOF
# the same sample at low depth (--min-clean-pairs 10000): still blank, not 0 or NA_low_depth
check "low-depth ARGs-OAP sample without a cell estimate" \
    py "${SUMMARY}" --results nonorm/results --outdir nonorm_low --min-clean-pairs 10000 --no-excel
check "not normalised at low depth: blank SARG cells and counts" py - <<'PYEOF'
import pandas as pd
typ = pd.read_csv("nonorm_low/tables/arg_sarg_type_cpc.tsv", sep="\t", index_col=0)
assert typ["sampleB"].isna().all(), typ
qc = pd.read_csv("nonorm_low/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleB", "low_depth"] and pd.isna(qc.at["sampleB", "sarg_copies_per_cell"])
assert pd.isna(qc.at["sampleB", "sarg_n_subtypes"])
assert "No 16S or cell estimate, so nothing normalised: sampleB" in "".join(open(p).read() for p in sorted(__import__("glob").glob("nonorm_low/report/*.html")))
PYEOF

# a 0 cutoff is recorded in the README's inputs, not dropped as if it were unset
check "--rgi-min-coverage 0 --min-clean-pairs 0" \
    py "${SUMMARY}" --results run1/results --outdir zero_out --rgi-min-coverage 0 --min-clean-pairs 0 --no-excel
check "zero settings listed in the README inputs" \
    sh -c 'grep -q "^--rgi-min-coverage 0" zero_out/README.md && grep -q "^--min-clean-pairs 0" zero_out/README.md'

# merged batches where RGI ran on one only: a tier 1 call in the K-MARVEL-only batch is in the header list
make_results kmonly/results sampleB
rm -r kmonly/results/05_arg_prediction/read_level/rgi kmonly/results/05_arg_prediction/read_level/rgi_kmer 2>/dev/null || true
# sampleB's K-MARVEL calls: sampleA's with TEM-117 replaced by KPC-2 (tier 1)
sed 's/^TEM-117\tARO:3000980\tTEM beta-lactamase/KPC-2\tARO:3002312\tKPC beta-lactamase/' "${KM}/sampleA_kmarvel.tsv" \
    > kmonly/results/05_arg_prediction/read_level/kmarvel/sampleB/sampleB_kmarvel.tsv
make_results withrgi/results sampleA
check "merge of a K-MARVEL + RGI batch and a K-MARVEL-only batch" \
    py "${SUMMARY}" --results withrgi/results kmonly/results --outdir mixed_out --min-clean-pairs 10000 --no-excel
check "header lists tier 1 calls of samples outside the method comparison" py - <<'PYEOF'
import pandas as pd
arg = pd.read_csv("mixed_out/tables/arg_long.tsv", sep="\t")
t1 = arg[(arg["tier"] == 1) & (arg["sample"] == "sampleB") & arg["gene_representative"]]
html = "".join(open(p).read() for p in sorted(__import__("glob").glob("mixed_out/report/*.html")))
assert set(t1["gene"]) == {"KPC"}, set(t1["gene"])
# KPC: RGI only in sampleA (both methods ran), K-MARVEL in sampleB (RGI did not run there)
assert "KPC: 2 samples (sampleA, sampleB)" in html and "K-MARVEL (not every method ran) / RGI only" in html
PYEOF
# statements about a method only when it ran (R5-06): K-MARVEL alone (no RGI, no profile), ARGs-OAP alone
make_results oaponly/results sampleA sampleB
rm -rf oaponly/results/05_arg_prediction/read_level/{kmarvel,rgi,rgi_kmer}
check "summary of a K-MARVEL-only directory" \
    py "${SUMMARY}" --results kmonly/results --outdir kmonly_out --min-clean-pairs 10000 --no-excel
check "summary of an ARGs-OAP-only directory" \
    py "${SUMMARY}" --results oaponly/results --outdir oaponly_out --min-clean-pairs 10000 --no-excel
check "no RGI, sylph or tier text where the method did not run; present where it did" py - <<'PYEOF'
import glob, html
def text(d):
    return {p.split("/", 1)[1]: html.unescape(open(p).read())
            for p in glob.glob(f"{d}/report/**/*.html", recursive=True) + [f"{d}/README.md", f"{d}/LLM_GUIDE.md"]}
km, oap, mixed = text("kmonly_out"), text("oaponly_out"), text("mixed_out")
for phrase in ("RGI genes count when reads cover", "RGI bwt maps reads to CARD", "rgi_min_coverage_percent",
               "WildCARD includes resistance-gene sequences", "The sylph classified fraction"):
    assert not any(phrase in t for t in km.values()), phrase
assert any("RGI genes count when reads cover" in t for t in mixed.values())
assert any("rgi_min_coverage_percent" in t for t in mixed.values())
assert "ARG reporting tiers" in km["README.md"] and "ARG reporting tiers" not in oap["README.md"]
assert not any("Tier 4 (variant-model) hits" in t for t in oap.values())
assert any("The sylph classified fraction" in t for t in text("out").values())
PYEOF
# argNorm's CARD mapping of the ARGs-OAP and DeepARG hits (roadmap Phase 27b; tests/data/summary/argnorm/, see
# tests/bin/make_argnorm_summary_fixtures.sh). sampleA's SARG hits: KPC and TEM (also K-MARVEL / RGI calls), mecA
# on 3 Strict hits (ARGs-OAP only, tier 1), vanA on 2 (under the minimum), rosB on 3 Loose hits, tetA(58) on 3 hits
# whose ARO the CARD extract lacks; sampleB has no ARGs-OAP hit table (ARGs-OAP found no SARG hit: no_sarg_hit,
# so it ran, with no gene). DeepARG: the assembly fixtures' hits
AN="${FIX}/argnorm"
make_results an_base/results sampleA sampleB
mkdir -p an_base/results/05_arg_prediction/contig_level/summary
cp "${FIX}/stages/assembly/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv" \
    an_base/results/05_arg_prediction/contig_level/summary/
mkdir -p an && cp -r an_base/results an/results
mkdir -p an/results/05_arg_prediction/read_level/args_oap/argnorm
cp "${AN}/args_oap/sampleA.args_oap.argnorm.tsv" an/results/05_arg_prediction/read_level/args_oap/argnorm/
for s in sampleA sampleB; do
    mkdir -p "an/results/05_arg_prediction/contig_level/deeparg/${s}"
    cp "${AN}/deeparg/${s}.deeparg.argnorm.tsv" "an/results/05_arg_prediction/contig_level/deeparg/${s}/"
done
check "summary with the argNorm tables, every column documented" \
    documented an_out --results an/results --batch-labels an --min-clean-pairs 10000 --kmarvel-db "${AN}/card"
check "the same directory without them" \
    py "${SUMMARY}" --results an_base/results --batch-labels an --outdir an_base_out --min-clean-pairs 10000 \
        --no-excel --kmarvel-db "${AN}/card"
check "argNorm: only the comparison, its overlap and samples_qc change; two CARD tables are added" py - <<'PYEOF'
import filecmp, os
base, new = set(os.listdir("an_base_out/tables")), set(os.listdir("an_out/tables"))
assert new - base == {"arg_sarg_card.tsv", "arg_deeparg_card.tsv"}, new - base
changed = sorted(f for f in base if not filecmp.cmp(f"an_base_out/tables/{f}", f"an_out/tables/{f}", shallow=False))
# ARGs-OAP's depth values come from the same per-hit table (roadmap Phase 34e)
assert changed == ["arg_method_comparison.tsv", "arg_method_overlap.tsv", "arg_rarefaction.tsv", "diversity.tsv",
                   "samples_qc.tsv", "sequencing_depth.tsv"], changed
PYEOF
check "argNorm: ARGs-OAP in the comparison by strong hits >= the minimum, CARD tiers, NA codes" py - <<'PYEOF'
import pandas as pd
c = pd.read_csv("an_out/tables/arg_method_comparison.tsv", sep="\t", dtype=str, keep_default_na=False)
b = pd.read_csv("an_base_out/tables/arg_method_comparison.tsv", sep="\t", dtype=str, keep_default_na=False)
a = c[c["sample"] == "sampleA"].set_index("gene")
# shared genes, the ARGs-OAP-only tier 1 gene, and what never counts
assert a.at["KPC", "detected_args_oap"] == "True" and a.at["KPC", "args_oap_read_hits"] == "3"
assert a.at["mecA", "args_oap_read_hits"] == "3"  # the Loose hit does not count
assert a.at["TEM", "detected_args_oap"] == "True" and a.at["TEM", "args_oap_read_hits"] == "4"
assert a.at["mecA", "detected_by"] == "ARGs-OAP only" and a.at["mecA", "tier"] == "1", a.loc["mecA"]
for g in ("vanA", "rosB", "tetA(58)"):
    assert g not in a.index, g
# the K-MARVEL / RGI rows keep every column they had
m = b.merge(c, on=["sample", "gene"], suffixes=("_b", "_n"))
assert len(m) == len(b)
for col in b.columns:
    if col not in ("sample", "gene", "detected_by"):
        assert (m[f"{col}_b"] == m[f"{col}_n"]).all(), col
# sampleB has no ARGs-OAP table: blank count, NA_not_run in any comparison row
q = pd.read_csv("an_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
# sampleB: ARGs-OAP ran and found no SARG hit (no argNorm table): 0 genes and not detected, not NA_not_run
assert q.at["sampleA", "n_genes_args_oap"] == "3" and q.at["sampleB", "n_genes_args_oap"] == "0", q["n_genes_args_oap"]
assert set(c.loc[c["sample"] == "sampleB", "detected_args_oap"]) <= {"False"}  # no CARD gene in sampleB's fixtures
sc = pd.read_csv("an_out/tables/arg_sarg_card.tsv", sep="\t", dtype=str, keep_default_na=False)
# one row per cut-off: mecA's subtype has 3 Strict hits (a detection, tier 1) and 1 Loose hit (neither)
mec = sc[sc["aro_name"] == "mecA"].set_index("cut_off")
assert mec.at["Strict", "read_hits"] == "3" and mec.at["Strict", "tier"] == "1" and mec.at["Strict", "in_comparison"] == "True"
assert mec.at["Loose", "read_hits"] == "1" and mec.at["Loose", "tier"] == "NA_loose_mapping"
assert mec.at["Loose", "in_comparison"] == "False"
s = sc[sc["aro_name"] != "mecA"].set_index("aro_name")
assert s.at["vanA", "tier"] == "1" and s.at["vanA", "in_comparison"] == "False"
assert s.at["rosB", "tier"] == "NA_loose_mapping" and s.at["rosB", "cut_off"] == "Loose"
assert s.at["tetA(58)", "tier"] == "NA_aro_not_in_card_metadata" and s.at["tetA(58)", "gene"] == "tetA(58)"
assert s.at["KPC-2", "gene"] == "KPC" and s.at["KPC-2", "drug_classes"] == "beta-lactam antibiotic"
d = pd.read_csv("an_out/tables/arg_deeparg_card.tsv", sep="\t", dtype=str, keep_default_na=False)
lnu = d[d["gene_id"] == "k141_38188_192"].iloc[0]
assert lnu["gene"] == "lnuA" and lnu["cut_off"] == "Strict" and lnu["tier"] == "2" and lnu["bin"] == "binette_bin2"
assert set(d.loc[d["cut_off"] == "Loose", "tier"]) == {"NA_loose_mapping"}
assert set(d["assembly"]) == {"sampleA", "sampleB"}
PYEOF
check "argNorm: an ARGs-OAP-only tier 1 gene is on the comparison page, not in Attention or the tier 1 table" py - <<'PYEOF'
import html, re
def text(p):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(p).read())))
assert "mecA" in text("an_out/report/compare.html") and "argNorm" in text("an_out/report/compare.html")
# the overview (Attention, cards) and the ARG page (tier 1 table) follow K-MARVEL and RGI only
for page in ("index.html", "args.html"):
    assert "mecA" not in text(f"an_out/report/{page}"), page
assert text("an_base_out/report/args.html") == text("an_out/report/args.html")
assert "argNorm maps each hit" in text("an_out/report/sarg.html")
PYEOF
# --arg_bin_clustering without --contig_tax_and_arg: no contig table, so a DeepARG hit's bin comes from the bin
# ARG clusters (arg_mag_long, keyed by assembly and gene id)
mkdir -p an_bin && cp -r an/results an_bin/results
rm -r an_bin/results/05_arg_prediction/contig_level/summary
mkdir -p an_bin/results/05_arg_prediction/bin_level
cp -r "${FIX}/stages/assembly/05_arg_prediction/bin_level/clustering" an_bin/results/05_arg_prediction/bin_level/
check "summary of argNorm's DeepARG table with bin ARG clusters and no contig table" \
    py "${SUMMARY}" --results an_bin/results --outdir an_bin_out --min-clean-pairs 10000 --no-excel \
        --kmarvel-db "${AN}/card"
check "argNorm: a DeepARG hit's bin from the bin ARG clusters, and the bin page's CARD sentence" py - <<'PYEOF'
import html, re
import pandas as pd
d = pd.read_csv("an_bin_out/tables/arg_deeparg_card.tsv", sep="\t", dtype=str, keep_default_na=False)
lsa = d[d["gene_id"] == "k141_66351_32"].iloc[0]
assert lsa["gene"] == "lsaE" and lsa["bin"] == "binette_bin10", lsa.to_dict()
assert set(d.loc[d["gene_id"] == "k141_38358_1", "bin"]) == {""}  # not in a cluster file: not on a MAG
page = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open("an_bin_out/report/bin_args.html").read())))
assert "argNorm maps the MAGs' DeepARG hits to CARD" in page, page[:400]
PYEOF
py "${SUMMARY}" --results an/results --outdir an_min2_out --min-clean-pairs 10000 --no-excel \
    --kmarvel-db "${AN}/card" --args-oap-min-hits 2 > an_min2_out.log 2>&1 || true
check "argNorm: --args-oap-min-hits 2 lets vanA in" bash -c \
    "awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[\$i] = i } NR > 1 && \$h[\"gene\"] == \"vanA\" && \$h[\"detected_args_oap\"] == \"True\"' \
         an_min2_out/tables/arg_method_comparison.tsv | grep -q ."
py "${SUMMARY}" --results an/results --outdir an_nocard_out --min-clean-pairs 10000 --no-excel \
    > an_nocard_out.log 2>&1 || true
check "argNorm without CARD metadata: no tier, ARGs-OAP left out of the comparison, a warning" bash -c \
    "grep -q 'no --kmarvel-db (CARD metadata)' an_nocard_out.log &&
     ! head -1 an_nocard_out/tables/arg_method_comparison.tsv | grep -q detected_args_oap &&
     cut -f\$(head -1 an_nocard_out/tables/arg_sarg_card.tsv | tr '\t' '\n' | grep -nx tier | cut -d: -f1) \
         an_nocard_out/tables/arg_sarg_card.tsv | tail -n +2 | sort -u | grep -qx NA_no_card_metadata"
check "argNorm: --args-oap-min-hits 0 is refused" \
    stops_with "must be at least 1" \
        py "${SUMMARY}" --results an/results --outdir an_bad_out --no-excel --args-oap-min-hits 0
# a not_normalised sample has no hit table either: it stays NA_not_run in the comparison
mkdir -p an_nn && cp -r an/results an_nn/results
sed -i 's/\tno_sarg_hit$/\tnot_normalised/' an_nn/results/05_arg_prediction/read_level/args_oap_summary/args_oap_cells.tsv
check "summary with a not_normalised ARGs-OAP sample" \
    py "${SUMMARY}" --results an_nn/results --outdir an_nn_out --min-clean-pairs 10000 --no-excel --kmarvel-db "${AN}/card"
check "argNorm: a not_normalised sample (no hit table) is NA_not_run, a no_sarg_hit sample is not" py - <<'PYEOF'
import pandas as pd
q = pd.read_csv("an_nn_out/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("sample")
assert q.at["sampleB", "n_genes_args_oap"] == "" and q.at["sampleA", "n_genes_args_oap"] == "3", q["n_genes_args_oap"]
PYEOF
# ARGs-OAP ran but argNorm gave no count (roadmap Phase 38a, RW2; review W5-01): (a) a results directory with no
# argNorm table (an_base: sampleA has SARG hits, as a directory made before argNorm), (b) a not_normalised sample
# (an_nn), (c) a merge of a directory with argNorm tables and one without. The ARGs-OAP depth columns are there and
# blank (never 0), the no_sarg_hit 0 of a directory with argNorm tables stays, and neither the page nor the guide
# says ARGs-OAP did not run
make_results an_onlyB/results sampleB
make_results an_onlyA/results sampleA
mkdir -p an_onlyA/results/05_arg_prediction/read_level/args_oap/argnorm
cp "${AN}/args_oap/sampleA.args_oap.argnorm.tsv" an_onlyA/results/05_arg_prediction/read_level/args_oap/argnorm/
check "ARGs-OAP without argNorm: a merge of a directory with argNorm tables and one without" \
    py "${SUMMARY}" --results an_onlyA/results an_onlyB/results --batch-labels withAN noAN --outdir an_mix_out \
        --min-clean-pairs 10000 --no-excel --kmarvel-db "${AN}/card"
check "ARGs-OAP ran with no argNorm count: blank depth values, three wordings on the page, no 'did not run'" py - <<'PYEOF'
import html, re
import pandas as pd
def tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).set_index("sample")
def page(out, sample):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(f"{out}/report/samples/{sample}.html").read())))
cols = ["arg_richness_args_oap", "arg_saturation_args_oap", "arg_detection_reads_args_oap"]
# (a) no argNorm table in the directory: the columns exist and are blank for both samples; no diversity row
d = tsv("an_base_out/tables/sequencing_depth.tsv")
assert all(c in d.columns for c in cols), list(d.columns)
assert (d[cols] == "").all().all(), d[cols]
assert "args_oap" not in set(pd.read_csv("an_base_out/tables/diversity.tsv", sep="\t", dtype=str)["method"])
sat = [l for l in open("an_base_out/LLM_GUIDE.md").read().splitlines() if l.startswith("low_arg_saturation_samples")]
assert len(sat) == 1 and "ARGs-OAP did not run" not in sat[0] and "no sample has an ARGs-OAP gene count" in sat[0], sat
for s in ("sampleA", "sampleB"):
    t = page("an_base_out", s)
    assert "arg_richness_args_oap ran; no argNorm table for this sample, so no SARG gene counted" in t, s
    assert "arg_richness_args_oap not run" not in t, s
# with the tables: 5 / 0, as before (sampleB found no SARG hit in a directory where argNorm ran)
d = tsv("an_out/tables/sequencing_depth.tsv")
assert d.at["sampleA", "arg_richness_args_oap"] == "5" and d.at["sampleB", "arg_richness_args_oap"] == "0", d[cols]
# (b) not normalised: blank, and the page says so
d = tsv("an_nn_out/tables/sequencing_depth.tsv")
assert d.at["sampleB", "arg_richness_args_oap"] == "" and d.at["sampleA", "arg_richness_args_oap"] == "5"
assert "arg_richness_args_oap ran; not normalised (no 16S or cell estimate), so no gene count" in page("an_nn_out", "sampleB")
# (c) the merge: sampleB's directory has no argNorm table, so it is blank (not 0, not "not run")
d = tsv("an_mix_out/tables/sequencing_depth.tsv")
assert d.at["sampleA", "arg_richness_args_oap"] == "5" and d.at["sampleB", "arg_richness_args_oap"] == "", d[cols]
q = tsv("an_mix_out/tables/samples_qc.tsv")
assert q.at["sampleB", "args_oap_n16S"] != "" and q.at["sampleB", "n_genes_args_oap"] == ""
t = page("an_mix_out", "sampleB")
assert "ran; no argNorm table for this sample, so no SARG gene counted" in t and "arg_richness_args_oap not run" not in t
PYEOF
# ARGs-OAP the only read-level ARG method, with no argNorm table: the guide still says why nothing was evaluated
mkdir -p an_base_oap && cp -r an_base/results an_base_oap/results
rm -rf an_base_oap/results/05_arg_prediction/read_level/{kmarvel,rgi,rgi_kmer,kmarvel_summary,rgi_summary}
check "ARGs-OAP alone without argNorm: summary" \
    py "${SUMMARY}" --results an_base_oap/results --outdir an_base_oap_out --min-clean-pairs 10000 --no-excel --no-pdf
check "ARGs-OAP alone without argNorm: the guide says ARGs-OAP ran and no sample has a gene count" bash -c \
    'grep -qx "low_arg_saturation_samples: not evaluated (ARGs-OAP ran, but no sample has an ARGs-OAP gene count: no argNorm table)" an_base_oap_out/LLM_GUIDE.md'
check "ARGs-OAP alone without argNorm: the page says it ran; K-MARVEL and RGI, which did not run, have no line" py - <<'PYEOF'
import html, re
t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open("an_base_oap_out/report/samples/sampleB.html").read())))
assert "arg_richness_args_oap ran; no argNorm table for this sample, so no SARG gene counted" in t
assert "arg_richness_rgi" not in t and "arg_richness_kmarvel" not in t
PYEOF
# ARGs-OAP and contig DeepARG with neither K-MARVEL nor RGI: CARD tables, no comparison, and no text claiming one
mkdir -p an_only && cp -r an/results an_only/results
rm -rf an_only/results/05_arg_prediction/read_level/{kmarvel,rgi,rgi_kmer,kmarvel_summary,rgi_summary}
check "summary of argNorm tables without K-MARVEL or RGI" \
    py "${SUMMARY}" --results an_only/results --outdir an_only_out --min-clean-pairs 10000 --no-excel \
        --kmarvel-db "${AN}/card"
check "argNorm without a CARD method: no comparison, and the methods text does not claim one" py - <<'PYEOF'
import html, os, re
assert os.path.exists("an_only_out/tables/arg_sarg_card.tsv")
assert not os.path.exists("an_only_out/tables/arg_method_comparison.tsv")
for f in ("an_only_out/README.md", "an_only_out/report/methods.html"):
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(f).read())))
    assert "method comparison by detection" not in t and "compared with the CARD-based methods by" not in t, f
    if f.endswith(".html"):
        assert "there is no method comparison" in t, t[:300]
PYEOF
check "argNorm: one tier per gene, from K-MARVEL / RGI first, then argNorm's lowest" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
import pandas as pd
from summary_argnorm import align_tiers
card = pd.DataFrame({"gene": ["KPC"], "tier": [1], "category": ["carbapenemase"], "tier_note": ["k"]})
hits = pd.DataFrame({"gene": ["KPC", "KPC", "X", "X", "Y"], "tier": [2, "NA_loose_mapping", 3, 2, "NA_no_aro_mapping"],
                     "category": ["a", "", "c3", "c2", ""], "tier_note": ["", "", "n3", "n2", ""]})
hits["tier"] = hits["tier"].astype(object)
align_tiers([hits], [card])
assert list(hits["tier"]) == [1, "NA_loose_mapping", 2, 2, "NA_no_aro_mapping"], list(hits["tier"])
assert list(hits["category"]) == ["carbapenemase", "", "c2", "c2", ""], list(hits["category"])
# AMRFinderPlus' hits follow the tiers but never set one (Phase 32b): DeepARG's Z keeps tier 3 although
# AMRFinderPlus maps Z to tier 1; AMRFinderPlus' Z takes tier 3, and its W (no other tool) its own lowest
deep = pd.DataFrame({"gene": ["Z"], "tier": [3], "category": ["d"], "tier_note": [""]}).astype({"tier": object})
amr = pd.DataFrame({"gene": ["Z", "W", "W", "KPC"], "tier": [1, 4, 2, 3], "category": ["a", "w4", "w2", "a"],
                    "tier_note": ["", "", "", ""]}).astype({"tier": object})
align_tiers([deep], [card], [amr])
assert list(deep["tier"]) == [3] and list(deep["category"]) == ["d"], deep
assert list(amr["tier"]) == [3, 2, 2, 1], list(amr["tier"])
assert list(amr["category"]) == ["d", "w2", "w2", "carbapenemase"], list(amr["category"])
PYEOF

# no counted call has a drug class: the drug-class tables are empty but keep their header (R5-09)
make_results nodc/results sampleA
rm -rf nodc/results/05_arg_prediction/read_level/{rgi,rgi_kmer}
awk -F'\t' 'BEGIN{OFS="\t"} NR > 1 {$4 = ""; $18 = ""} {print}' "${KM}/sampleA_kmarvel.tsv" \
    > nodc/results/05_arg_prediction/read_level/kmarvel/sampleA/sampleA_kmarvel.tsv
check "summary of calls without a drug class" \
    py "${SUMMARY}" --results nodc/results --outdir nodc_out --min-clean-pairs 10000 --no-excel
check "empty drug-class tables keep their header" bash -c \
    "head -1 nodc_out/tables/arg_drug_class_rpkm.tsv | grep -qx \$'tier_group\tdrug_class\tsampleA' &&
     [ \$(wc -l < nodc_out/tables/arg_drug_class_rpkm.tsv) -eq 1 ]"
check "Methods: stage methods in their own list, not under Caveats; ARG methods once (R5-23)" py - <<'PYEOF'
import html, re
page = html.unescape(open("out/report/methods.html").read())
cav = page[page.index("<h2>Caveats</h2>"):page.index("<h2>Inputs</h2>")]
stage = page[page.index("<h2>Stage methods</h2>"):page.index("<h2>Caveats</h2>")]
assert "Taxonomy: sylph against genome sketches" in stage and "Taxonomy: sylph" not in cav
for arg_line in ("K-MARVEL assembles resistance genes from the reads and reports calls against CARD",
                 "ARGs-OAP searches ARG-like reads against SARG and divides"):
    assert arg_line not in page, arg_line            # described once, in the ARG methods list
    assert arg_line in open("out/README.md").read()   # the README has no ARG methods list: kept in its Methods
assert page.count("<h2>Stage methods</h2>") == 1
PYEOF
check "CPGE described as reads per kb per genome equivalent, not copies per community member (RV22)" py - <<'PYEOF'
import glob, html
docs = [open("out/README.md").read(), open("out/LLM_GUIDE.md").read()]
docs += [html.unescape(open(p).read()) for p in glob.glob("out/report/*.html")]
assert not any("copies of that gene per community member" in t for t in docs)
assert "a single-copy gene recovered in full is about 1000 / read length" in docs[1]
assert any("CPGE (reads per kb per genome equivalent)" in t for t in docs[2:])
assert not any("per MicrobeCensus genome equivalent" in t for t in docs)  # the unit, not the estimator
assert any("genome equivalents estimated with MicrobeCensus" in t for t in docs[2:])
PYEOF
check "fmt() rounds before choosing the format (no 1e+03)" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
from summary_report import fmt
assert [fmt(v) for v in (999.4, 999.6, 1000.0, 12.345, 0.0001234)] == ["999", "1,000", "1,000", "12.3", "0.000123"]
PYEOF
# the watchlist figure explains hollow dots only where the profile has sylph's ANI interval (R5-06): a watchlist
# with a fixture species, and the same directory without sylph's per-sample tables (no ANI interval)
printf 'taxon\trank\tnote\nBacillus subtilis\tspecies\ttest\n' > wl_bsub.tsv
make_results wl_ani/results sampleA
cp -r wl_ani wl_noani
rm -f wl_noani/results/02_taxonomy/sylph/*.tsv
check "watchlist figure with sylph's ANI interval" py "${SUMMARY}" --results wl_ani/results --outdir wl_ani_out \
    --watchlist wl_bsub.tsv --min-clean-pairs 10000 --no-excel
check "watchlist figure without it" py "${SUMMARY}" --results wl_noani/results --outdir wl_noani_out \
    --watchlist wl_bsub.tsv --min-clean-pairs 10000 --no-excel
check "hollow dots explained with sylph's ANI interval only" py - <<'PYEOF'
import html, os
for d, ani in (("wl_ani_out", True), ("wl_noani_out", False)):
    assert os.path.exists(f"{d}/figures/watchlist.svg"), d
    page = html.unescape(open(f"{d}/report/taxonomy.html").read())
    assert ("Hollow dots: sylph's ANI interval" in page) == ani, d
    assert ("species call uncertain" in open(f"{d}/figures/watchlist.svg").read()) == ani, d
PYEOF

# ---- stage tables: assembly, MAGs, contig ARGs, bin ARG clusters, contig functions (tests/data/summary/stages)
STG="${FIX}/stages"
make_results st_asm/results sampleA sampleB
cp -r "${STG}/assembly/." st_asm/results/
cp -r "${STG}/coassembly" st_co
check "per-sample assembly tree: every column documented" \
    documented st_asm_out --results st_asm/results --min-clean-pairs 10000
check "co-assembly tree: every column documented" documented st_co_out --results st_co --min-clean-pairs 10000
check "both trees merged (disjoint samples)" \
    documented st_merge --results st_asm/results st_co --batch-labels asm co --min-clean-pairs 10000
check "stage tables against their stage files" py - "${STG}" <<'PYEOF'
import sys
import pandas as pd
stg = sys.argv[1]
t = lambda out, name: pd.read_csv(f"{out}/tables/{name}.tsv", sep="\t", keep_default_na=False)  # noqa: E731
# assembly statistics: BBMap's 'contig N/L50: 1683/8.588 Kbp' is count / length
a = t("st_asm_out", "assembly_stats").set_index("assembly")
assert a.at["sampleA", "l50"] == 1683 and a.at["sampleA", "n50_kb"] == 8.588, a.loc["sampleA"]
assert a.at["sampleA", "contigs"] == 86387 and a.at["sampleA", "contigs_kept"] == 16094
assert a.at["sampleA", "pct_contigs_kept"] == round(16094 / 86387 * 100, 2)
assert a.at["sampleA", "assembly_length_mb"] == 129.856 and a.at["sampleA", "assembly_mode"] == "assembly"
# reads on contigs and genes from the featureCounts summary
fc = pd.read_csv(f"{stg}/assembly/07_functional_annotation/gene_abundance/sampleA/sampleA.featureCounts.txt.summary",
                 sep="\t", index_col=0).iloc[:, 0]
u = t("st_asm_out", "assembly_read_use").set_index("sample")
assert u.at["sampleA", "pct_reads_on_genes"] == round(fc["Assigned"] / fc.sum() * 100, 2)
assert u.at["sampleA", "pct_reads_on_contigs"] == round((1 - fc["Unassigned_Unmapped"] / fc.sum()) * 100, 2)
qc = t("st_asm_out", "samples_qc").set_index("sample")
assert qc.columns[-3:].tolist() == ["pct_reads_on_genes", "func_contig_genes_annotated_pct",
                                    "func_contig_annotated_by_abundance_pct"], qc.columns[-3:]
assert float(qc.at["sampleA", "pct_reads_on_genes"]) == u.at["sampleA", "pct_reads_on_genes"]
# MIMAG: bin10 has 23S + 16S + 5S and >= 18 tRNA amino acids in Bakta; bin2 (100 % / 0.44 %) has no Bakta, so at
# most medium; the co-assembly's bin17 likewise; sampleB's assembly has no MAG
m = t("st_merge", "mags").set_index(["batch", "assembly", "bin"])
assert m.loc[("asm", "sampleA", "binette_bin10"), "quality_tier"] == "high"
assert m.loc[("asm", "sampleA", "binette_bin10"), "tier_basis"] == "checkm2_rrna_trna"
assert m.loc[("asm", "sampleA", "binette_bin2"), ["quality_tier", "tier_basis"]].tolist() == ["medium", "checkm2_only"]
assert m.loc[("co", "coassembly", "binette_bin17"), "tier_basis"] == "checkm2_only"
assert m.loc[("co", "coassembly", "binette_bin1"), "quality_tier"] == "high"
assert m.loc[("asm", "sampleA", "binette_bin10"), "genus"] == "Senimuribacter"
assert int(m.loc[("asm", "sampleA", "binette_bin10"), "cds"]) == 2291
assert len(m) == 4 and "sampleB" not in m.index.get_level_values("assembly")
# MAG depth: per-sample assembly without a bin depth table (results before roadmap Phase 15) = length-weighted
# contig coverage of the bin; co-assembly = the bin depth file (sampleC's has the padded fields BEDTOOLS_BIN_DEPTH
# wrote before Phase 11b)
ct = pd.read_csv(f"{stg}/assembly/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv",
                 sep="\t", keep_default_na=False)
# one row per contig: the table repeats a contig per ARG hit
ct = ct[(ct["Sample"] == "sampleA") & (ct["bin"] == "binette_bin10")].drop_duplicates("contig_name")
want = round((ct["coverage"] * ct["contig_length"]).sum() / ct["contig_length"].sum(), 4)
ab = t("st_merge", "mag_abundance").set_index(["batch", "bin", "sample"])
assert ab.at[("asm", "binette_bin10", "sampleA"), "mean_depth_x"] == want, (ab, want)
# bin2 holds a contig with two ARG hits (two rows): counted once
c2 = pd.read_csv(f"{stg}/assembly/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv",
                 sep="\t", keep_default_na=False)
c2 = c2[(c2["Sample"] == "sampleA") & (c2["bin"] == "binette_bin2")]
assert c2["contig_name"].duplicated().any()
c2 = c2.drop_duplicates("contig_name")
assert ab.at[("asm", "binette_bin2", "sampleA"), "mean_depth_x"] == round(
    (c2["coverage"] * c2["contig_length"]).sum() / c2["contig_length"].sum(), 4)
assert ab.at[("co", "binette_bin1", "sampleC"), "mean_depth_x"] == 0.138756
assert ab.at[("co", "binette_bin1", "sampleD"), "mean_depth_x"] == 0.0519836
ags = pd.read_csv(f"{stg}/coassembly/07_functional_annotation/microbecensus/sampleC/sampleC.ags.tsv", sep="\t")
size = m.loc[("co", "coassembly", "binette_bin1"), "genome_size_mb"] * 1e6
assert ab.at[("co", "binette_bin1", "sampleC"), "pct_sample_bases"] == round(
    0.138756 * size / ags.at[0, "total_bases"] * 100, 4)
# contig ARGs: one row per ARG hit, the bin's tier, the host at the lowest rank Metabuli reached
cl = t("st_asm_out", "arg_contig_long")
src = pd.read_csv(f"{stg}/assembly/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv",
                  sep="\t", keep_default_na=False)
assert len(cl) == (src["ARG_gene"] != "").sum()
assert set(cl.loc[cl["bin"] == "binette_bin10", "mag_tier"]) == {"high"}
assert set(cl.loc[cl["bin"] == "", "mag_tier"]) <= {""}
assert ((cl["host_rank"] == "unclassified") == (cl["host_taxon"] == "")).all()
h = t("st_asm_out", "arg_contig_hosts")
assert h["arg_genes"].sum() == len(cl)
# a species call counts at its genus
assert "species" not in set(h["host_rank"]) or (cl.loc[cl["host_rank"] == "species", "genus"] == "").any()
# ARG gene abundance: per-sample assemblies repeat gene ids; sampleB's row with a sampleA gene id is not joined
ga = t("st_merge", "arg_contig_abundance")
assert 999 not in set(ga["count"]), ga[ga["count"] == 999]
assert set(ga.loc[ga["assembly"] == "sampleA", "sample"]) == {"sampleA"}
co = ga[ga["assembly"] == "coassembly"]
assert set(co["sample"]) == {"sampleC", "sampleD"} and len(co) == 2 * co["gene_id"].nunique()
# bin ARG clusters: names with underscores, a cluster shared by sampleA's two MAGs
ml = t("st_asm_out", "arg_mag_long")
r = ml[ml["gene_id"] == "k141_8786_20"].iloc[0]
assert (r["arg_gene"], r["arg_class"], r["bin"]) == ("TRUNCATED_PUTATIVE_RESPONSE_REGULATOR_ARLR", "unclassified",
                                                     "binette_bin10"), r
sh = t("st_asm_out", "arg_cluster_sharing")
assert len(sh) == 1 and sh.at[0, "n_mags"] == 2 and sh.at[0, "mags"] == "sampleA:binette_bin10;sampleA:binette_bin2"
# contig functions: eggNOG CAZy names split from the accession, dbCAN apart, COG named; CPGE (MicrobeCensus ran)
cz = pd.read_csv("st_asm_out/tables/function_contig_cazy.tsv", sep="\t", index_col=0, keep_default_na=False)
assert not any("|" in a for a in cz.index) and (cz["description"] != "").all(), cz.head()
assert "function_contig_cazy_dbcan" in open("st_asm_out/README.md").read()
cog = pd.read_csv("st_asm_out/tables/function_contig_cog.tsv", sep="\t", index_col=0)
assert cog.at["S", "description"] == "Function unknown"
fa = pd.read_csv(f"{stg}/assembly/07_functional_annotation/summary/function_abundance.tsv", sep="\t")
row = fa[(fa["ontology"] == "cog") & (fa["accession"] == "K") & (fa["sample_id"] == "sampleA")].iloc[0]
assert abs(cog.at["K", "sampleA"] - row["abundance_cpge"]) < 1e-9
fl = t("st_asm_out", "function_contig_long")
assert len(fl) == len(fa) and "abundance_native" not in fl.columns
assert set(fl.loc[fl["backend"] == "run_dbcan", "ontology"]) == {"cazy_dbcan"}
PYEOF
# A run with one binner and no bin (roadmap Phase 41a, RX2): CHECKM2_BATCH's own report has a header row only, taken
# from the module here. It had the 12 columns of an older CheckM2 and the summary stopped on the missing
# Total_Contigs. The stub's rows have as many fields as its header
make_results nobin/results sampleA
mkdir -p nobin/results/04_binning/per_sample/sampleA/quality/checkm2
CKM="${REPO_DIR}/modules/local/checkm2_batch/main.nf"
printf "$(sed -n 's/^.*empty_header = "\(.*\)"$/\1/p' "${CKM}" | sed 's/\\\\/\\/g')" \
    > nobin/results/04_binning/per_sample/sampleA/quality/checkm2/sampleA_metabat_quality_report.tsv
check "CHECKM2_BATCH's report without bins: the summary finishes" \
    documented nobin_out --results nobin/results --min-clean-pairs 10000
stub_fields() {
    [ "$(sed -n "s/^ *printf '\(\(Name\|bin\.[12]\)\\\\\\\\t.*\)' >.*/\1/p" "${CKM}" | sed 's/\\\\t/\t/g' \
        | awk -F'\t' '{print NF}' | tr '\n' ' ')" = "14 14 14 " ]
}
check "CHECKM2_BATCH's stub report has CheckM2's 14 fields in every row" stub_fields

# MAG depth from the per-sample bin depth table (roadmap Phase 15, B1: BIN_DEPTH in both modes), which takes the
# place of the contig-table coverage the run above falls back to (results without that table)
cp -r st_asm st_asm_bd
mkdir -p st_asm_bd/results/04_binning/per_sample/sampleA/coverage
printf 'sample\tbin_id\tTotal_contigs\taverage_cov\nsampleA\tbinette_bin10\t12\t7.25\nsampleA\tbinette_bin2\t3\t0.5\n' \
    > st_asm_bd/results/04_binning/per_sample/sampleA/coverage/sampleA_bin_depth.tsv
check "per-sample MAG depth from the bin depth table" \
    documented st_asm_bd_out --results st_asm_bd/results --min-clean-pairs 10000
check "per-sample bin depth table values reach mag_abundance" py - <<'PYEOF'
import pandas as pd
ab = pd.read_csv("st_asm_bd_out/tables/mag_abundance.tsv", sep="\t").set_index(["bin", "sample"])
assert ab.at[("binette_bin10", "sampleA"), "mean_depth_x"] == 7.25, ab
assert ab.at[("binette_bin2", "sampleA"), "mean_depth_x"] == 0.5, ab
assert len(ab) == 2, ab
PYEOF
# Run-level dereplication (--dereplicate_mags, roadmap Phase 18b, B5): galah's cluster table and CoverM's per-sample
# tables become mag_clusters and mag_cluster_abundance; every other table is unchanged, and a merged batch without
# them adds no rows
cp -r st_asm st_asm_derep
D=st_asm_derep/results/04_binning/dereplicated
mkdir -p "$D/abundance"
printf '%s\n' $'assembly\tbin\tgenome\trepresentative\tani_pct' \
    $'sampleA\tbinette_bin10\tsampleA_binette_bin10\tsampleA_binette_bin10\t95' \
    $'sampleA\tbinette_bin2\tsampleA_binette_bin2\tsampleA_binette_bin10\t95' > "$D/mag_clusters.tsv"
for s in sampleA sampleB; do
    printf '%s\n' $'Genome\tRelative Abundance (%)\tMean\tTrimmed Mean\tCovered Fraction' $'unmapped\t60.5\tNA\tNA\tNA' \
        $'sampleA_binette_bin10\t39.5\t12.25\t12\t0.98' > "$D/abundance/${s}_coverm_genome.tsv"
done
check "dereplicated MAG tables documented" \
    documented st_asm_derep_out --results st_asm_derep/results --min-clean-pairs 10000
check "mag_clusters and mag_cluster_abundance from galah and CoverM, other tables unchanged" py - <<'PYEOF'
import os
import pandas as pd
mc = pd.read_csv("st_asm_derep_out/tables/mag_clusters.tsv", sep="\t")
assert list(mc.columns) == ["batch", "cluster", "assembly", "bin", "is_representative", "cluster_size", "ani_pct"], mc
assert list(mc["bin"]) == ["binette_bin10", "binette_bin2"] and list(mc["is_representative"]) == [True, False], mc
assert (mc["cluster"] == "sampleA_binette_bin10").all() and (mc["cluster_size"] == 2).all() and (mc["ani_pct"] == 95).all()
ab = pd.read_csv("st_asm_derep_out/tables/mag_cluster_abundance.tsv", sep="\t")
assert list(ab.columns[:5]) == ["cluster", "batch", "assembly", "bin", "sample"], ab.columns
assert len(ab) == 2 and set(ab["sample"]) == {"sampleA", "sampleB"} and (ab["bin"] == "binette_bin10").all(), ab
assert (ab["relative_abundance_pct"] == 39.5).all() and (ab["mean_depth_x"] == 12.25).all()
for f in sorted(os.listdir("st_asm_out/tables")):
    a = pd.read_csv(f"st_asm_out/tables/{f}", sep="\t")
    b = pd.read_csv(f"st_asm_derep_out/tables/{f}", sep="\t")
    if "batch" in b.columns:  # the batch label is the results directory's name
        b["batch"] = b["batch"].replace("st_asm_derep", "st_asm")
    assert a.equals(b), f
guide = open("st_asm_derep_out/LLM_GUIDE.md").read()
assert "cover that run's samples only" in guide and "mag_cluster_abundance" in guide
assert "Run-level clusters" in open("st_asm_derep_out/report/mags.html").read()
PYEOF
check "a merged batch without dereplication adds no cluster rows" \
    documented st_derep_merge --results st_asm_derep/results st_co --batch-labels asm co --min-clean-pairs 10000
check "merged: the clusters stay the dereplicated batch's" py - <<'PYEOF'
import pandas as pd
mc = pd.read_csv("st_derep_merge/tables/mag_clusters.tsv", sep="\t")
assert set(mc["batch"]) == {"asm"} and len(mc) == 2, mc
PYEOF
# galah's quality filter kept no MAG: a header-only cluster table and no CoverM tables; the report says so instead of
# describing zero clusters
cp -r st_asm st_asm_derep0
mkdir -p st_asm_derep0/results/04_binning/dereplicated
printf '%s\n' $'assembly\tbin\tgenome\trepresentative\tani_pct' > st_asm_derep0/results/04_binning/dereplicated/mag_clusters.tsv
check "no MAG passes galah's filter: documented" \
    documented st_asm_derep0_out --results st_asm_derep0/results --min-clean-pairs 10000
check "no MAG passes galah's filter: the report has no cluster sentence" py - <<'PYEOF'
html = open("st_asm_derep0_out/report/mags.html").read()
assert "No refined MAG passed galah's quality filter" in html and "clusters at" not in html, html
PYEOF
# Metal / biocide resistance genes per MAG (--metal_biocide_mags, roadmap Phase 36d, MR4): the stage's own table
# (Mag_metal_biocide_genes.tsv) gives metal_biocide_mags and two mags columns. The contig table's bin column alone
# (a run with --contig_tax_and_arg and the contig flag, no MAG flag) gives neither
add_metal_biocide_mags() {
    # add_metal_biocide_mags <results dir>: three genes in sampleA's binette_bin10 (a metal, a metal+biocide and a
    # biocide gene) and none in its other bins
    local d="$1/05_arg_prediction/bin_level/metal_biocide"
    mkdir -p "${d}"
    {
        printf 'Sample\tbin\tcontig_name\tgene_id\tstart\tstop\tgene\tclass\talso_drug\tcompound\tfound_by\tidentity\tmobile_class\tintegron_id\tintegron_type\tis_arg\n'
        printf 'sampleA\tbinette_bin10\tk141_0\tk141_0_3\t2100\t3800\tmerA\tmetal\t0\tMercury\tboth\t99.1\tplasmid\tintegron_01\tcomplete\t0\n'
        printf 'sampleA\tbinette_bin10\tk141_77\tk141_77_2\t300\t900\tsodB\tmetal+biocide\t0\tSelenium;Peroxide\tpanres\t90.2\tchromosome\t\t\t0\n'
        printf 'sampleA\tbinette_bin10\tk141_0\tk141_0_1\t1\t950\tacrA\tbiocide\t1\tDisinfecting_Agents_And_Antiseptics;Tetracycline\tpanres\t93.0\tplasmid\t\t\t1\n'
    } > "${d}/Mag_metal_biocide_genes.tsv"
    printf 'Sample\tbin\tgenes\tmetal_genes\tbiocide_genes\nsampleA\tbinette_bin10\t3\t2\t2\n' > "${d}/Mag_metal_biocide_counts.tsv"
}
cp -r st_asm st_asm_mbc
add_metal_biocide st_asm_mbc/results sampleA
check "metal / biocide MAGs: the contig table with a bin column, no MAG stage: summary" \
    documented st_asm_mbc_out --results st_asm_mbc/results --batch-labels st_asm --min-clean-pairs 10000
check "metal / biocide MAGs: no MAG table and mags unchanged from the contig table's bin column alone" py - <<'PYEOF'
import filecmp, os
assert not os.path.exists("st_asm_mbc_out/tables/metal_biocide_mags.tsv")
assert "bin" in open("st_asm_mbc_out/tables/metal_biocide_contig.tsv").readline().split("\t")
assert filecmp.cmp("st_asm_out/tables/mags.tsv", "st_asm_mbc_out/tables/mags.tsv", shallow=False)
md = open("st_asm_mbc_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Metal and biocide resistance genes per MAG"))
assert "| not run |" in row, row
assert "n_metal_genes" not in open("st_asm_mbc_out/report/dictionary.html").read()
PYEOF
cp -r st_asm_mbc st_asm_mbm
add_metal_biocide_mags st_asm_mbm/results
check "metal / biocide MAGs: every column documented" \
    documented st_asm_mbm_out --results st_asm_mbm/results --batch-labels st_asm --min-clean-pairs 10000
check "metal / biocide MAGs: the MAG table with tier and GTDB-Tk ranks, the mags counts, other tables unchanged" py - <<'PYEOF'
import filecmp, os
import pandas as pd
def t(out, name):
    return pd.read_csv(f"{out}/tables/{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
m = t("st_asm_mbm_out", "metal_biocide_mags")
assert list(m.columns) == ["assembly", "batch", "bin", "mag_tier", "mag_phylum", "mag_family", "mag_genus",
                           "mag_species", "contig", "gene_id", "gene", "class", "also_drug", "compound", "found_by",
                           "identity", "mobile_class", "integron_id", "integron_type", "is_arg"], list(m.columns)
# metal, metal+biocide, biocide within the MAG
assert list(m["gene"]) == ["merA", "sodB", "acrA"] and set(m["bin"]) == {"binette_bin10"}, m
mags = t("st_asm_mbm_out", "mags")
old = t("st_asm_out", "mags")
row = mags[(mags["assembly"] == "sampleA") & (mags["bin"] == "binette_bin10")].iloc[0]
assert (m["mag_tier"] == row["quality_tier"]).all() and row["quality_tier"], row
assert (m["mag_species"] == row["species"]).all() and (m["mag_phylum"] == row["phylum"]).all(), m
assert [c for c in mags.columns if c not in old.columns] == ["n_metal_genes", "n_biocide_genes"], mags.columns
assert mags.drop(columns=["n_metal_genes", "n_biocide_genes"]).equals(old), "mags: an existing column changed"
# the metal+biocide gene counts in both; a MAG without a gene has 0
assert (row["n_metal_genes"], row["n_biocide_genes"]) == ("2", "2"), row
rest = mags[~((mags["assembly"] == "sampleA") & (mags["bin"] == "binette_bin10"))]
assert len(rest) and set(rest["n_metal_genes"]) == {"0"} and set(rest["n_biocide_genes"]) == {"0"}, rest
differ = [x for x in sorted(os.listdir("st_asm_mbc_out/tables")) if x != "mags.tsv"
          and not filecmp.cmp(f"st_asm_mbc_out/tables/{x}", f"st_asm_mbm_out/tables/{x}", shallow=False)]
assert differ == [], differ
extra = sorted(set(os.listdir("st_asm_mbm_out/tables")) - set(os.listdir("st_asm_mbc_out/tables")))
assert extra == ["metal_biocide_mags.tsv"], extra
md = open("st_asm_mbm_out/README.md").read()
row = next(l for l in md.splitlines() if l.startswith("| Metal and biocide resistance genes per MAG"))
assert "| ran |" in row, row
assert "Metal and biocide resistance genes per MAG: no search" in open("st_asm_mbm_out/report/methods.html").read()
assert "n_metal_genes" in open("st_asm_mbm_out/report/dictionary.html").read()
for page in ("st_asm_mbm_out/README.md", "st_asm_mbm_out/LLM_GUIDE.md"):
    assert "metal_biocide_mags" in open(page).read(), page
PYEOF
# with dereplication the table names the MAG's cluster; merged with a batch without the stage, that batch's MAGs
# have blank counts
cp -r st_asm_derep st_asm_derep_mbm
add_metal_biocide st_asm_derep_mbm/results sampleA
add_metal_biocide_mags st_asm_derep_mbm/results
check "metal / biocide MAGs with dereplication: documented" \
    documented st_asm_derep_mbm_out --results st_asm_derep_mbm/results --min-clean-pairs 10000
check "metal / biocide MAGs merged with a batch without the stage: documented" \
    documented st_mbm_merge --results st_asm_mbm/results st_co --batch-labels asm co --min-clean-pairs 10000
check "metal / biocide MAGs: the cluster column with dereplication; blank counts for the batch without the stage" py - <<'PYEOF'
import pandas as pd
def t(out, name):
    return pd.read_csv(f"{out}/tables/{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
m = t("st_asm_derep_mbm_out", "metal_biocide_mags")
assert list(m.columns)[7:10] == ["mag_species", "cluster", "contig"], list(m.columns)
assert set(m["cluster"]) == {"sampleA_binette_bin10"}, m["cluster"]
mags = t("st_mbm_merge", "mags")
assert set(mags.loc[mags["batch"] == "co", "n_metal_genes"]) == {""}, mags
assert "2" in set(mags.loc[mags["batch"] == "asm", "n_metal_genes"])
assert set(t("st_mbm_merge", "metal_biocide_mags")["batch"]) == {"asm"}
PYEOF
# Roadmap Phase 21, RV13 (R5-01): mag_cluster_abundance's columns were not in RESERVED_COLUMNS, so a --metadata
# column named cluster (or relative_abundance_pct, trimmed_mean_x, covered_fraction) stopped the summary with a
# pandas KeyError when dereplication ran. They are renamed meta_<name> now, like every other summary column
printf 'sample\tcluster\tcovered_fraction\tsite\nsampleA\tc1\thalf\tx\nsampleB\tc2\tall\ty\n' > derep_meta.tsv
check "metadata columns named cluster / covered_fraction with dereplication: renamed meta_*" \
    documented st_derep_meta --results st_asm_derep/results --metadata derep_meta.tsv --min-clean-pairs 10000
check "the renamed metadata columns reach mag_cluster_abundance" py - <<'PYEOF'
import pandas as pd
ab = pd.read_csv("st_derep_meta/tables/mag_cluster_abundance.tsv", sep="\t")
assert ["meta_cluster", "meta_covered_fraction", "site"] == [c for c in ab.columns if c in
                                                             ("meta_cluster", "meta_covered_fraction", "site")]
assert {"cluster", "covered_fraction"} <= set(ab.columns)
assert set(ab.loc[ab["sample"] == "sampleA", "meta_cluster"]) == {"c1"}
PYEOF
# Roadmap Phase 21, RV13 (R5-02): merged results directories whose ARG methods ran on disjoint samples (K-MARVEL on
# sampleB in one, RGI on sampleA in the other) have no sample in the method comparison, and RGI's tier 1 genes
# (KPC, cfrE, poxtA in sampleA) were in no Attention item, card or ARG page table. A partial overlap (RGI on both,
# K-MARVEL on sampleB) listed them in Attention but on no card or table
make_results dj_km/results sampleB
rm -rf dj_km/results/05_arg_prediction/read_level/rgi dj_km/results/05_arg_prediction/read_level/rgi_kmer
make_results dj_rgi/results sampleA
rm -rf dj_rgi/results/05_arg_prediction/read_level/kmarvel
make_results pt/results sampleA sampleB
rm -rf pt/results/05_arg_prediction/read_level/kmarvel/sampleA
check "disjoint ARG methods: summary documented" \
    documented dj_out --results dj_km/results dj_rgi/results --batch-labels km rg --min-clean-pairs 10000
check "partial overlap of ARG methods: summary documented" \
    documented pt_out --results pt/results --min-clean-pairs 10000
check "the other method's tier 1 genes reach Attention, the cards and the ARG page" py - <<'PYEOF'
import re
for out, label in (("dj_out", "disjoint"), ("pt_out", "partial")):
    readme = open(f"{out}/README.md").read()
    att = readme[readme.index("## Attention"):].split("\n## ")[0]
    assert re.search(r"KPC: 1 sample \(sampleA\)[^\n]* - found by RGI", att), (label, att)
    index = open(f"{out}/report/index.html").read()
    assert re.search(r"samples? with a tier 1 ARG \(RGI, where K-MARVEL did not run\)", index), label
    args = open(f"{out}/report/args.html").read()
    assert "1 more sample, where K-MARVEL did not run, carries a tier 1 gene found by RGI" in args, label
    assert "KPC" in args and "RGI (not every method ran)" in args, label
# the run where every method ran on every sample keeps its cards and has no such sentence
assert "where K-MARVEL did not run" not in open("out/report/index.html").read()
assert "more sample" not in open("out/report/args.html").read()
PYEOF
# ... and the next table cannot repeat it: in every table of these runs that carries the metadata columns, every other
# column is a summary column named in RESERVED_COLUMNS (or sample)
check "every column of every metadata-joined table is in RESERVED_COLUMNS" py - "${REPO_DIR}/bin" "${FIX}/metadata.tsv" <<'PYEOF'
import os, sys
import pandas as pd
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
from results_summary import RESERVED_COLUMNS
runs = {"docs1": sys.argv[2], "st_derep_meta": "derep_meta.tsv", "np9_out": "np9_meta.tsv"}
checked = set()
for out, meta in runs.items():
    cols = list(pd.read_csv(meta, sep="\t", nrows=0).columns)[1:]
    meta_cols = {f"meta_{c}" if c in RESERVED_COLUMNS else c for c in cols}
    for f in sorted(os.listdir(f"{out}/tables")):
        if not f.endswith(".tsv"):
            continue
        header = list(pd.read_csv(f"{out}/tables/{f}", sep="\t", nrows=0).columns)
        if not meta_cols <= set(header):
            continue
        bad = [c for c in header if c not in meta_cols and c != "sample" and c not in RESERVED_COLUMNS]
        assert not bad, (out, f, bad)
        checked.add(f[:-4])
for t in ("samples_qc", "arg_long", "taxonomy_long", "mag_cluster_abundance", "mag_abundance", "arg_contig_abundance",
          "function_contig_long", "assembly_read_use", "arg_method_comparison", "arg_sarg_long", "function_read_long"):
    assert t in checked, (t, sorted(checked))
PYEOF
# GUNC (--gunc_prediction, roadmap Phase 16 G1): its maxCSS-level table adds four mags columns after tier_basis and
# changes nothing else; bin10 passes, bin2 fails, a third genome GUNC could not score is not a MAG of the run
cp -r st_asm st_asm_gunc
mkdir -p st_asm_gunc/results/04_binning/per_sample/sampleA/quality/gunc
printf '%s\n' \
    $'genome\tn_genes_called\tn_genes_mapped\tn_contigs\ttaxonomic_level\tproportion_genes_retained_in_major_clades\tgenes_retained_index\tclade_separation_score\tcontamination_portion\tn_effective_surplus_clades\tmean_hit_identity\treference_representation_score\tpass.GUNC' \
    $'binette_bin10\t2422\t2101\t174\tkingdom\t0.99\t0.86\t0.0\t0.0\t0.0\t0.82\t0.71\tTrue' \
    $'binette_bin2\t3094\t2950\t68\tgenus\t0.93\t0.89\t0.62\t0.21\t0.35\t0.88\t0.79\tFalse' \
    $'binette_bin99\t40\t8\t3\tkingdom\tnan\tnan\tnan\tnan\tnan\tnan\tnan\tnan' \
    > st_asm_gunc/results/04_binning/per_sample/sampleA/quality/gunc/sampleA_gunc_maxCSS_level.tsv
# the same batch label as the run without GUNC (it is taken from the directory name otherwise)
check "GUNC: every column documented" \
    documented st_asm_gunc_out --results st_asm_gunc/results --batch-labels st_asm --min-clean-pairs 10000
check "GUNC: mags columns after tier_basis, the tier unchanged, every other table identical" \
    py - <<'PYEOF'
import filecmp, os
import pandas as pd
old = pd.read_csv("st_asm_out/tables/mags.tsv", sep="\t", keep_default_na=False)
new = pd.read_csv("st_asm_gunc_out/tables/mags.tsv", sep="\t", keep_default_na=False)
gunc = ["gunc_pass", "clade_separation_score", "contamination_portion", "reference_representation_score"]
assert not set(gunc) & set(old.columns), old.columns
i = list(old.columns).index("tier_basis") + 1
assert list(new.columns) == list(old.columns)[:i] + gunc + list(old.columns)[i:], new.columns
assert new.drop(columns=gunc).equals(old), "GUNC changed another mags column"
g = pd.read_csv("st_asm_gunc_out/tables/mags.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("bin")
assert g.at["binette_bin10", "gunc_pass"] == "True" and g.at["binette_bin2", "gunc_pass"] == "False", g[gunc]
assert g.at["binette_bin2", "clade_separation_score"] == "0.62" and g.at["binette_bin2", "contamination_portion"] == "0.21"
assert g.at["binette_bin10", "reference_representation_score"] == "0.71"
assert "binette_bin99" not in g.index
tables = sorted(os.listdir("st_asm_out/tables"))
assert tables == sorted(os.listdir("st_asm_gunc_out/tables")), "GUNC changed the table list"
differ = [t for t in tables if not filecmp.cmp(f"st_asm_out/tables/{t}", f"st_asm_gunc_out/tables/{t}", shallow=False)]
assert differ == ["mags.tsv"], differ
PYEOF
check "GUNC: its caveat and stage in README / LLM_GUIDE only when it ran" py - <<'PYEOF'
for out, ran in (("st_asm_out", False), ("st_asm_gunc_out", True)):
    for doc in ("README.md", "LLM_GUIDE.md"):
        text = open(f"{out}/{doc}").read()
        assert ("finds chimeras across distant lineages" in text) == ran, (out, doc)
report = "".join(open(p).read() for p in __import__("glob").glob("st_asm_gunc_out/report/*.html"))
assert "finds chimeras across distant lineages" in report, "GUNC caveat not in the HTML report"
assert "finds chimeras across distant lineages" not in "".join(
    open(p).read() for p in __import__("glob").glob("st_asm_out/report/*.html"))
readme = open("st_asm_gunc_out/README.md").read()
row = next(line for line in readme.splitlines() if line.startswith("| MAG chimerism (GUNC)"))
assert "| ran |" in row, row
PYEOF
# co-assembly groups (--coassembly_group_by, roadmap Phase 15): the co-assembly fixture laid out as two groups,
# g1 = sampleC and g2 = sampleD (stages/coassembly_groups, made by tests/bin/make_grouped_summary_tree.py), and a
# second batch of the same groups with other sample names
cp -r "${STG}/coassembly_groups" st_grp
py "${REPO_DIR}/tests/bin/make_grouped_summary_tree.py" "${STG}/coassembly" st_grp2 sampleC=sampleE sampleD=sampleF
check "co-assembly groups: every column documented" documented st_grp_out --results st_grp --min-clean-pairs 10000
check "co-assembly groups of two batches merged" \
    documented st_grp_merge --results st_grp st_grp2 --batch-labels ga gb --min-clean-pairs 10000
check "co-assembly groups: one assembly per group, each sample with its own group" py - "${STG}" <<'PYEOF'
import sys
import pandas as pd
stg = sys.argv[1]
t = lambda out, name: pd.read_csv(f"{out}/tables/{name}.tsv", sep="\t", keep_default_na=False)  # noqa: E731
a = t("st_grp_out", "assembly_stats").set_index("assembly")
assert sorted(a.index) == ["g1", "g2"] and set(a["assembly_mode"]) == {"coassembly"}, a
assert a.at["g1", "contigs_kept"] == 34888, a
u = t("st_grp_out", "assembly_read_use").set_index("sample")
assert u.at["sampleC", "assembly"] == "g1" and u.at["sampleD", "assembly"] == "g2", u
m = t("st_grp_out", "mags")
assert sorted(set(m["assembly"])) == ["g1", "g2"] and len(m) == 2 * len(m[m["assembly"] == "g1"]), m
assert set(m.loc[m["bin"] == "binette_bin1", "quality_tier"]) == {"high"}, m  # Bakta found under mags/coassembly/<g>/
ab = t("st_grp_out", "mag_abundance")
assert set(zip(ab["assembly"], ab["sample"])) == {("g1", "sampleC"), ("g2", "sampleD")}, ab
d = pd.read_csv(f"{stg}/coassembly/04_binning/coassembly/coverage/sampleD_bin_depth.tsv", sep="\t", dtype=str)
d = d.apply(lambda c: c.str.strip())
want = float(d.loc[d["bin_id"] == "binette_bin1", "average_cov"].iloc[0])
assert ab.set_index(["assembly", "bin"]).at[("g2", "binette_bin1"), "mean_depth_x"] == want, (ab, want)
ga = t("st_grp_out", "arg_contig_abundance")
assert set(zip(ga["assembly"], ga["sample"])) == {("g1", "sampleC"), ("g2", "sampleD")}, ga
cl = t("st_grp_out", "arg_contig_long")
assert sorted(set(cl["assembly"])) == ["g1", "g2"], cl
# two batches with groups of the same name stay apart by batch
mm = t("st_grp_merge", "mags").set_index(["batch", "assembly", "bin"])
assert ("ga", "g1", "binette_bin1") in mm.index and ("gb", "g1", "binette_bin1") in mm.index, mm.index
ma = t("st_grp_merge", "mag_abundance")
assert set(zip(ma["batch"], ma["assembly"], ma["sample"])) == {("ga", "g1", "sampleC"), ("ga", "g2", "sampleD"),
                                                              ("gb", "g1", "sampleE"), ("gb", "g2", "sampleF")}, ma
PYEOF
check "ARG RPKG = RPKM x clean pairs / 1e6 / genome equivalents (NA_no_ags without MicrobeCensus)" py - <<'PYEOF'
import pandas as pd
rpkm = pd.read_csv("st_asm_out/tables/arg_gene_rpkm.tsv", sep="\t", index_col=0, keep_default_na=False)
rpkg = pd.read_csv("st_asm_out/tables/arg_gene_rpkg.tsv", sep="\t", index_col=0, keep_default_na=False)
qc = pd.read_csv("st_asm_out/tables/samples_qc.tsv", sep="\t", index_col=0)
f = qc.at["sampleA", "clean_pairs"] / 1e6 / qc.at["sampleA", "mc_genome_equivalents"]
num = pd.to_numeric(rpkm["sampleA"], errors="coerce").dropna()
assert len(num) and ((pd.to_numeric(rpkg.loc[num.index, "sampleA"]) - num * f).abs() < 1e-9).all()
# run1: sampleB has no MicrobeCensus estimate (and is low depth: its codes stay)
r1 = pd.read_csv("out/tables/arg_gene_rpkg.tsv", sep="\t", index_col=0, keep_default_na=False)
assert set(r1["sampleB"]) <= {"NA_no_ags", "NA_low_depth"}, set(r1["sampleB"])
PYEOF

# An assembly the length filter left without contigs (roadmap Phase 21, RV10): the pipeline drops it before the
# contig stages, so the results directory holds its contig statistics and contigs_kept 0, and none of its contig-
# stage outputs. The summary says so in Attention, README.md and on the assembly page; the tables are built as for
# any assembly without those stages
mkdir -p st_empty
cp -r st_asm/results st_empty/results
rm -rf st_empty/results/04_binning/per_sample/sampleB st_empty/results/05_arg_prediction/contig_level/deeparg/sampleB \
    st_empty/results/07_functional_annotation/gene_abundance/sampleB
sed -i 's/^sampleB\t24425\t2078\t1000\tFALSE$/sampleB\t24425\t0\t1000\tTRUE/' \
    st_empty/results/pipeline_info/contig_filtering_summary.txt
for f in st_empty/results/07_functional_annotation/summary/*.tsv \
         st_empty/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv; do
    awk -F '\t' '$1 != "sampleB"' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
done
check "an assembly without contigs: contigs_kept 0, flagged in Attention, README and the assembly page" \
    documented st_empty_out --results st_empty/results --min-clean-pairs 10000
check "an assembly without contigs: the flag names it and its samples" py - <<'PYEOF'
import pandas as pd
a = pd.read_csv("st_empty_out/tables/assembly_stats.tsv", sep="\t").set_index("assembly")
assert a.at["sampleB", "contigs_kept"] == 0 and a.at["sampleA", "contigs_kept"] == 16094
flag = "assembly sampleB (sampleB) kept no contig of at least 1000 bp"
assert flag in open("st_empty_out/README.md").read()
assert "Assemblies without contigs" in open("st_empty_out/report/index.html").read()
asm = open("st_empty_out/report/assembly.html").read()
assert "1 assembly kept no contig after the length filter (sampleB;" in asm
# its sample's reads are on no contig: 0 %, not NA_not_run (featureCounts never ran on it)
u = pd.read_csv("st_empty_out/tables/assembly_read_use.tsv", sep="\t", keep_default_na=False).set_index("sample")
assert u.at["sampleB", "pct_reads_on_contigs"] == 0 and u.at["sampleB", "pct_reads_on_genes"] == 0, u
# the per-sample tree without the empty assembly has none of it
assert "kept no contig" not in open("st_asm_out/README.md").read()
assert "kept no contig" not in open("st_asm_out/report/assembly.html").read()
PYEOF

# An assembly whose contigs pass the length filter but give Pyrodigal no gene (roadmap Phase 29, CL5; design doc
# Q24): its contig-stage tools wrote header-only outputs. DeepARG's table holds its header row alone, featureCounts'
# summary is all zero, AGGREGATE_FUNCTIONS gave the sample no gene row and an annotated-fraction row of 0 genes, and
# the contig report lists its contigs with empty ARG columns. The summary is built as for any assembly
mkdir -p st_nogene
cp -r st_asm/results st_nogene/results
NG=st_nogene/results
f="${NG}/05_arg_prediction/contig_level/deeparg/sampleB/sampleB_contigs_deep_arg.out.mapping.ARG"
head -1 "${f}" > "${f}.tmp" && mv "${f}.tmp" "${f}"
f="${NG}/07_functional_annotation/gene_abundance/sampleB/sampleB.featureCounts.txt.summary"
awk -F '\t' -v OFS='\t' 'NR > 1 { $2 = 0 } { print }' "${f}" > "${f}.tmp" && mv "${f}.tmp" "${f}"
for t in gene_abundance function_abundance; do
    f="${NG}/07_functional_annotation/summary/${t}.tsv"
    awk -F '\t' '$1 != "sampleB"' "${f}" > "${f}.tmp" && mv "${f}.tmp" "${f}"
done
f="${NG}/07_functional_annotation/summary/annotated_fraction.tsv"
awk -F '\t' -v OFS='\t' '$1 == "sampleB" { $3 = 0; $4 = 0; $5 = ""; $6 = "" } { print }' "${f}" > "${f}.tmp" && mv "${f}.tmp" "${f}"
f="${NG}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
awk -F '\t' -v OFS='\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "ARG_gene") first = i; print; next }
    $1 == "sampleB" { for (i = first; i <= NF; i++) $i = ""; if (seen[$0]++) next } { print }' "${f}" > "${f}.tmp" && mv "${f}.tmp" "${f}"
check "an assembly without genes: the summary is built, every column documented" \
    documented st_nogene_out --results st_nogene/results --min-clean-pairs 10000
check "an assembly without genes: no ARG or gene of it, its sample kept" py - <<'PYEOF'
import os
import pandas as pd
t = "st_nogene_out/tables"
checked = []
samples = pd.read_csv(f"{t}/samples_qc.tsv", sep="\t", dtype=str)["sample"].tolist()
assert "sampleB" in samples, samples
for name in sorted(os.listdir(t)):
    if not name.endswith(".tsv") or not (name.startswith("arg_contig") or name.startswith("function_contig")):
        continue
    d = pd.read_csv(f"{t}/{name}", sep="\t", dtype=str, keep_default_na=False)
    key = "sample" if "sample" in d.columns else "assembly" if "assembly" in d.columns else None
    if key:
        assert "sampleB" not in set(d[key]), (name, d[d[key] == "sampleB"].head())
        checked.append(name)
    elif "sampleB" in d.columns:  # a wide matrix: no positive value for sampleB (0, empty or an NA_ code)
        values = pd.to_numeric(d["sampleB"], errors="coerce").dropna()
        assert (values == 0).all(), (name, values[values != 0].head())
        checked.append(name)
assert {"arg_contig_long.tsv", "arg_contig_mobile.tsv", "arg_contig_abundance.tsv", "function_contig_long.tsv"} <= set(checked), checked
PYEOF

# ---- the report documents (roadmap Phase 11d): a PDF and an HTML site with a page per section that ran
pages() { (cd "$1/report" && ls -- *.html | sort | tr '\n' ' '); }
check "QC only: the report has the overview, methods, dictionary and sample index pages only" \
    test "$(pages qc)" = "dictionary.html index.html methods.html samples.html "
check "run1: a page per stage that ran (taxonomy, ARGs, comparison, SARG, read functions, contig ARGs)" \
    test "$(pages out)" = "args.html compare.html contig_args.html depth.html dictionary.html functional.html index.html methods.html samples.html sarg.html taxonomy.html "
check "RGI only: no comparison page" fails test -e rgi1/report/compare.html
has_pages() {
    # has_pages <summary dir> <page...>: every page is in the report
    local d="$1" p; shift
    for p in "$@"; do [ -s "$d/report/$p" ] || { echo "    missing: $d/report/$p"; return 1; }; done
}
check "per-sample assembly tree: assembly, MAG, contig ARG, bin ARG and contig function pages" \
    has_pages st_asm_out assembly.html mags.html contig_args.html bin_args.html contig_functional.html
check "co-assembly tree: the same pages" \
    has_pages st_co_out assembly.html mags.html contig_args.html bin_args.html contig_functional.html
check "merged trees (batch mode): PDF and site" test -s st_merge/results_summary.pdf -a -s st_merge/report/mags.html
check "merged trees: MAG figures drawn" test -s st_merge/figures/mag_quality.svg -a -s st_merge/figures/mag_abundance_heatmap.pdf
check "every figure has its PDF, SVG, PNG and source CSV" py - <<'PYEOF'
import glob, os
for d in ("out", "st_merge", "st_asm_out"):
    keys = {os.path.basename(p)[:-4] for p in glob.glob(f"{d}/figures/*.pdf")}
    assert keys, d
    for k in keys:
        for ext in ("svg", "png", "csv"):
            assert os.path.getsize(f"{d}/figures/{k}.{ext}") > 0, (d, k, ext)
PYEOF
check "figure PNGs at 600 dpi and 89 or 183 mm wide" py - <<'PYEOF'
import glob, struct
for p in glob.glob("out/figures/*.png") + glob.glob("st_merge/figures/*.png"):
    data = open(p, "rb").read()
    width = struct.unpack(">I", data[16:20])[0]
    i = data.index(b"pHYs")
    ppm = struct.unpack(">I", data[i + 4:i + 8])[0]
    dpi = round(ppm * 0.0254)
    mm = width / dpi * 25.4
    assert dpi == 600, (p, dpi)
    assert min(abs(mm - 89), abs(mm - 183)) < 0.2, (p, mm)
PYEOF
POPPLER_IMG=community.wave.seqera.io/library/poppler:26.10.0--96c1e0f2336a684e
poppler() {
    docker run --rm -i -u "$(id -u):$(id -g)" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" "${POPPLER_IMG}" "$@"
}
fonts_embedded() {
    # fonts_embedded <pdf...>: every font of every PDF is embedded (pdffonts' emb column), and the text is Inter
    # (Typst's own DejaVu Sans Mono for the inputs block)
    local f
    for f in "$@"; do
        poppler pdffonts "$f" | awk 'NR > 2 { n++; if ($(NF-4) != "yes") bad = 1; if ($1 !~ /Inter|DejaVuSansMono/) bad = 1 }
                                    END { exit (bad || n == 0) }' || { echo "    not embedded or not Inter: $f"; return 1; }
    done
}
check "fonts embedded in the report PDF (Inter)" fonts_embedded out/results_summary.pdf st_merge/results_summary.pdf
check "fonts embedded in every figure PDF (Inter, TrueType)" fonts_embedded out/figures/*.pdf st_merge/figures/*.pdf
poppler pdftotext -layout out/results_summary.pdf out/report.txt
poppler pdftotext -layout st_merge/results_summary.pdf st_merge/report.txt
# Bracken at genus level (genus_out, above): the PDF says so too
poppler pdftotext -layout genus_out/results_summary.pdf genus_out/report.txt
check "kraken2 at genus level: the PDF names the level" py - <<'PYEOF'
import re
text = re.sub(r"\s+", " ", open("genus_out/report.txt").read())
assert "The profile stops at genus level" in text and "species were detected" not in text, text[:3000]
PYEOF
check "figure and table numbers and titles are the same in the PDF and the HTML" py - <<'PYEOF'
import glob, html, re, subprocess
def labels(text):
    text = re.sub(r"\s+", " ", text)
    return {(k, int(n)): t[:10] for k, n, t in re.findall(r"\b(Figure|Table) (\d+)\. (\S[^.]{0,40})", text)}
for d in ("out", "st_merge"):
    pdf = open(f"{d}/report.txt").read()
    site = html.unescape(re.sub(r"<[^>]+>", " ", "".join(open(p).read() for p in glob.glob(f"{d}/report/*.html"))))
    a, b = labels(pdf), labels(site)
    assert a and a == b, (d, set(a.items()) ^ set(b.items()))
PYEOF

check "inline Vega-Lite specs escape '<', '>' and '&' (a label with </script> cannot end the block)" py - "${REPO_DIR}" <<'PYEOF'
import json, sys
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1] + "/bin")
import pandas as pd
import summary_interactive as si
label = "a</script><b>&"
f = pd.DataFrame({"feature": [label], "sample": ["s1"], "group": [""], "low_depth": [False], "hatched": [False],
                  "value": [1.0]})
spec = si.spec_json("k", {"kind": "heatmap", "frame": f, "feature": "feature", "value": "value", "features": [label],
                          "samples": ["s1"], "groups": [""], "low": [], "domain": [-1, 1], "legend": "x",
                          "row_group": None})
assert spec and not set("<>&") & set(spec), spec[:200]
assert label in json.dumps(json.loads(spec))
PYEOF
rerun_identical() {
    # two runs with SOURCE_DATE_EPOCH set: the same bytes in every file (no Excel: openpyxl stamps the time)
    local o
    for o in det1 det2; do
        SOURCE_DATE_EPOCH=1700000000 py "${SUMMARY}" --results run1/results --outdir "$o" --metadata "${FIX}/metadata.tsv" \
            --group-by subject --order-by visit --min-clean-pairs 10000 --no-excel > "$o.log" 2>&1 || return 1
    done
    diff -r det1 det2 > det.diff || { head -5 det.diff; return 1; }
}
check "a rerun with SOURCE_DATE_EPOCH writes the same bytes (tables, figures, PDF, site)" rerun_identical
check "every process of summary_catalog.py exists in the pipeline" py - "${REPO_DIR}" <<'PYEOF'
import re, sys
from pathlib import Path
sys.dont_write_bytecode = True
repo = Path(sys.argv[1])
sys.path.insert(0, str(repo / "bin"))
from summary_catalog import STAGES
text = "\n".join(p.read_text() for p in [repo / "main.nf", *repo.glob("subworkflows/local/*.nf"),
                                         *repo.glob("modules/**/main.nf")])
known = set(re.findall(r"^\s*process\s+(\w+)", text, re.M)) | set(re.findall(r"\bas\s+(\w+)", text))
missing = [p for st in STAGES for p in st["processes"] if p not in known]
assert not missing, missing
PYEOF

# the "near an IS element" distance in the catalog, the column docs and the report templates follows
# summary_common.IS_NEAR_BP / IS_NEAR_KB (the arg_genes_near_is count reads IS_NEAR_BP), never a typed "5 kb"
check "the IS distance in the catalog, column docs and report text follows IS_NEAR_KB" py - "${REPO_DIR}" <<'PYEOF'
import sys
from pathlib import Path
sys.dont_write_bytecode = True
repo = Path(sys.argv[1])
sys.path.insert(0, str(repo / "bin"))
import summary_common
assert summary_common.IS_NEAR_KB == f"{summary_common.IS_NEAR_BP // 1000} kb"
summary_common.IS_NEAR_KB = "7 kb"
import summary_catalog
import summary_docs
import summary_contigs
assert summary_contigs.IS_NEAR_BP is summary_common.IS_NEAR_BP
isescan = [st for st in summary_catalog.STAGES if st["key"] == "isescan"][0]
assert "within 7 kb of an IS element" in isescan["summary"], isescan["summary"]
assert "genes within 7 kb of an IS element" in str(summary_docs.TABLE_DOCS)
for t in ("html/contig_args.html", "typst/contig_args.typ"):
    text = (repo / "assets" / "report" / t).read_text()
    assert "near_is_kb" in text and "5 kb" not in text, t
assert '"near_is_kb": IS_NEAR_KB' in (repo / "bin" / "summary_report.py").read_text()
PYEOF

# roadmap Phase 19 (R8-R10): the report text and Methods lines of the Phase 15-18 tools appear only when the tool
# ran, and change no table. BBNorm and multi-sample binning have no table of their own: a software_versions.yml
# block is how the summary knows they ran
add_versions() {
    # add_versions <results dir> <process> <tool> <version>: a process block appended to software_versions.yml
    printf '"%s":\n    %s: %s\n' "$2" "$3" "$4" >> "$1/pipeline_info/software_versions.yml"
}
cp -r st_asm st_asm_bbn
add_versions st_asm_bbn/results BBNORM bbmap 40.05
cp -r st_asm st_asm_ms
add_versions st_asm_ms/results MULTISAMPLE_SPLIT_DEPTH busybox 1.36.1
# without software_versions.yml blocks, the files the stages publish say they ran
cp -r st_asm st_asm_files
mkdir -p st_asm_files/results/03_assembly/per_sample/sampleA
printf 'sample\treads_in\treads_out\n' > st_asm_files/results/03_assembly/per_sample/sampleA/sampleA_read_reduction.tsv
printf 'sample\tgroup\nsampleA\tg1\nsampleB\tg1\n' > st_asm_files/results/pipeline_info/multisample_groups.tsv
check "BBNorm (versions only): every column documented" \
    documented st_asm_bbn_out --results st_asm_bbn/results --batch-labels st_asm --min-clean-pairs 10000
check "multi-sample binning (versions only): every column documented" \
    documented st_asm_ms_out --results st_asm_ms/results --batch-labels st_asm --min-clean-pairs 10000
check "BBNorm and multi-sample binning from their published files" \
    documented st_asm_files_out --results st_asm_files/results --batch-labels st_asm --min-clean-pairs 10000
check "GUNC: a batch with GUNC merged with one without" \
    documented gunc_merge_out --results st_asm_gunc/results st_co --batch-labels asm co --min-clean-pairs 10000
# GUNC with no fail: no circles, no "circled in"
cp -r st_asm_gunc st_asm_gunc0
sed -i 's/\tFalse$/\tTrue/' st_asm_gunc0/results/04_binning/per_sample/sampleA/quality/gunc/sampleA_gunc_maxCSS_level.tsv
check "GUNC with no fail" \
    documented st_asm_gunc0_out --results st_asm_gunc0/results --batch-labels st_asm --min-clean-pairs 10000
# merged results directories where a stage ran in only one: the sentences say so
check "BBNorm in one of two merged results directories" \
    documented bbn_merge_out --results st_asm_bbn/results st_co --batch-labels asm co --min-clean-pairs 10000
check "multi-sample binning in one of two merged results directories" \
    documented ms_merge_out --results st_asm_ms/results st_co --batch-labels asm co --min-clean-pairs 10000
check "co-assembly groups in one of two merged results directories" \
    documented grp_merge_out --results st_grp st_asm/results --batch-labels grp asm --min-clean-pairs 10000
# a co-assembly batch without geNomad's columns merged with one with them
cp -r co2 co2_ng
py - co2_ng/results/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv <<'PYEOF'
import sys
import pandas as pd
p = sys.argv[1]
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
t.drop(columns=["mobile_class", "plasmid_score", "virus_score", "provirus", "virus_taxonomy",
                "plasmid_conjugation_genes"]).to_csv(p, sep="\t", index=False)
PYEOF
check "geNomad in one of two merged results directories" \
    documented ng_merge_out --results co1/results co2_ng/results --batch-labels gn plain --min-clean-pairs 10000
PDF_DIRS="st_asm_out st_asm_gunc_out st_asm_gunc0_out gunc_merge_out st_asm_bbn_out st_asm_ms_out run1_cv_out docs_plain_out
          cv_merge_out ng_merge_out st_grp_out st_co_out bbn_merge_out ms_merge_out grp_merge_out"
check "a report PDF for every Phase 19 fixture (typst only warns when it fails)" \
    bash -c 'for d in '"$(echo ${PDF_DIRS})"'; do [ -s "$d/results_summary.pdf" ] || { echo "    no PDF: $d"; exit 1; }; done'
for d in ${PDF_DIRS}; do
    poppler pdftotext -layout "$d/results_summary.pdf" "$d/report.txt"
done
check "report text of the Phase 15-18 tools only when they ran, in the HTML and the PDF; tables unchanged" py - <<'PYEOF'
import filecmp, html, os, re


def flat(text):
    return re.sub(r"\s+", " ", text)


def page(d, name):
    return flat(html.unescape(re.sub(r"<[^>]+>", " ", open(f"{d}/report/{name}").read())))


def bare(text):
    # the PDF text without spaces and hyphens: line breaks and hyphenation do not matter
    return re.sub(r"[\s\-\u2010\u00ad\u200b]", "", text)


def pdf(d):
    return bare(open(f"{d}/report.txt").read())


def in_pdf(phrase, d):
    return bare(phrase) in pdf(d)


def same_tables(a, b):
    names = sorted(os.listdir(f"{a}/tables"))
    assert names == sorted(os.listdir(f"{b}/tables")), (a, b)
    differ = [t for t in names if not filecmp.cmp(f"{a}/tables/{t}", f"{b}/tables/{t}", shallow=False)]
    assert not differ, (b, differ)


# BBNorm, multi-sample binning: text only
for d in ("st_asm_bbn_out", "st_asm_ms_out"):
    same_tables("st_asm_out", d)
bbn = "BBNorm normalised the reads given to MEGAHIT"
ms = ("MetaBAT2 binned each assembly of a group of two or more samples with one depth column per sample of the "
      "group")
assert bbn in page("st_asm_bbn_out", "assembly.html") and in_pdf(bbn, "st_asm_bbn_out")
assert bbn not in page("st_asm_out", "assembly.html") and not in_pdf(bbn, "st_asm_out")
assert ms in page("st_asm_ms_out", "mags.html") and in_pdf(ms, "st_asm_ms_out")
assert ms not in page("st_asm_out", "mags.html") and not in_pdf(ms, "st_asm_out")

# GUNC: bin10 passes, bin2 fails; the other MAGs have no GUNC row
g = page("st_asm_gunc_out", "mags.html")
# every MAG of the GUNC batch is scored; merged with the co-assembly batch (no GUNC), its MAGs have no result
assert re.search(r"GUNC flags 1 of 2 MAGs as a likely chimera .*?; 1 passes\. A fail", g), g[:600]
gm = page("gunc_merge_out", "mags.html")
n = len(open("gunc_merge_out/tables/mags.tsv").read().splitlines()) - 1
assert f"GUNC flags 1 of {n} MAGs" in gm and f"1 passes, and {n - 2} {'has' if n == 3 else 'have'} no GUNC result" in gm, gm[:600]
assert in_pdf(f"1 passes, and {n - 2} {'has' if n == 3 else 'have'} no GUNC result", "gunc_merge_out")
# no fail: no circles and no "circled in"
g0 = page("st_asm_gunc0_out", "mags.html")
assert "GUNC flags 0 of 2 MAGs" in g0 and "circled in" not in g0 and "No MAG failed GUNC." in g0, g0[:600]
assert in_pdf("GUNC flags 0 of 2 MAGs", "st_asm_gunc0_out") and in_pdf("No MAG failed GUNC.", "st_asm_gunc0_out")
assert not in_pdf("circled in", "st_asm_gunc0_out")
assert "circled in Figure" in g and "Open circles: MAGs that fail GUNC" in g
assert in_pdf("GUNC flags 1 of", "st_asm_gunc_out")
# the PDF's mags table gains the column after quality_tier
assert in_pdf("quality_tier gunc_pass genome_size_mb", "st_asm_gunc_out")
for d in ("st_asm_out", "st_asm_bbn_out"):
    assert "GUNC flags" not in page(d, "mags.html") and not in_pdf("GUNC flags", d)
    assert "Open circles" not in page(d, "mags.html") and not in_pdf("quality_tier gunc_pass", d)
    assert "gunc_pass" not in open(f"{d}/figures/mag_quality.csv").readline()
src = open("st_asm_gunc_out/figures/mag_quality.csv").read().splitlines()
assert src[0].endswith(",gunc_pass") and sum(1 for line in src[1:] if line.endswith(",False")) == 1, src[:3]

# geNomad and CheckV on the contig ARG page: tetracycline 2 genes (1 on a plasmid), bacitracin 1 (virus, CheckV
# high quality), multidrug 1 (provirus, medium)
genomad = "Of the 4 ARG genes, geNomad places 1 on a plasmid contig, 1 on a virus contig and 1 in a provirus"
checkv = ("Of the ARG genes on virus contigs or in proviruses (2), CheckV rates the virus complete or high quality "
          "for 1, medium for 1, low for 0 and not determined for 0")
for d, with_checkv in (("run1_cv_out", True), ("docs_plain_out", False)):
    p = page(d, "contig_args.html")
    assert genomad in p and in_pdf(genomad, d), d
    assert (checkv in p) == with_checkv and in_pdf(checkv, d) == with_checkv, d
assert ", in the results directories where CheckV ran)" in page("cv_merge_out", "contig_args.html")
assert ", in the results directories where CheckV ran)" not in page("run1_cv_out", "contig_args.html")
ng = "ARG genes in the results directories where geNomad ran, geNomad places"
assert ng in page("ng_merge_out", "contig_args.html") and in_pdf(ng, "ng_merge_out")
assert ng not in page("cv_merge_out", "contig_args.html")

# a stage that ran in one of two merged results directories
for d, name, phrase in (("bbn_merge_out", "assembly.html", "normalize , in the results directories where it ran"),
                        ("ms_merge_out", "mags.html", "Multi-sample binning (in the results directories where it ran)"),
                        ("grp_merge_out", "assembly.html", "The co-assemblies of the results directories with groups")):
    assert phrase in page(d, name) and in_pdf(phrase, d), (d, phrase)
for d, name, phrase in (("st_asm_bbn_out", "assembly.html", "in the results directories where it ran"),
                        ("st_asm_ms_out", "mags.html", "in the results directories where it ran"),
                        ("st_grp_out", "assembly.html", "of the results directories with groups")):
    assert phrase not in page(d, name), (d, phrase)

# co-assembly groups on the Assembly page
grp = "The co-assemblies are one per --coassembly_group_by group (2 groups)"
assert grp in page("st_grp_out", "assembly.html") and in_pdf(grp, "st_grp_out")
assert "--coassembly_group_by group" not in page("st_co_out", "assembly.html")
assert not in_pdf("coassembly_group_by group", "st_co_out")
PYEOF
check "Methods lines of the Phase 15-18 tools only when they ran (README, LLM guide, report)" py - <<'PYEOF'
import html, os
lines = {
    "Sequencing coverage: Nonpareil in k-mer mode": {"run1_np_out"},
    "Co-assembly: one per --coassembly_group_by group (2 groups": {"st_grp_out"},
    "BBNorm normalised the assembler input only": {"st_asm_bbn_out", "st_asm_files_out"},
    "GUNC checks each MAG for chimerism": {"st_asm_gunc_out"},
    "Multi-sample binning: MetaBAT2 binned each assembly of a group of two or more samples": {"st_asm_ms_out",
                                                                                              "st_asm_files_out"},
    "MAG clusters: galah at 95 % ANI": {"st_asm_derep_out"},
    "CheckV rates geNomad's viruses and proviruses": {"run1_cv_out"},
}
dirs = ["run1_np_out", "docs_plain_out", "st_grp_out", "st_co_out", "st_asm_out", "st_asm_bbn_out", "st_asm_gunc_out",
        "st_asm_ms_out", "st_asm_files_out", "st_asm_derep_out", "st_asm_derep0_out", "run1_cv_out"]
for d in dirs:
    docs = {doc: open(f"{d}/{doc}").read() for doc in ("README.md", "LLM_GUIDE.md")}
    docs["methods"] = html.unescape(open(f"{d}/report/methods.html").read())
    for line, where in lines.items():
        for doc, text in docs.items():
            assert (line in text) == (d in where), (d, doc, line)
    # the MAG ARG line follows the arg_mag_long table
    has = os.path.exists(f"{d}/tables/arg_mag_long.tsv")
    assert ("MAG ARGs: the contig DeepARG hits" in docs["README.md"]) == has, d
# merged results directories: the Methods line says the stage ran in only some
for d, line in (("bbn_merge_out", "BBNorm (in the results directories where it ran) normalised"),
                ("ms_merge_out", "Multi-sample binning (in the results directories where it ran): MetaBAT2"),
                ("grp_merge_out", "Co-assembly (in the results directories where it ran): one per"),
                ("gunc_merge_out", "GUNC (in the results directories where it ran) checks each MAG")):
    for doc in ("README.md", "LLM_GUIDE.md"):
        assert line in open(f"{d}/{doc}").read(), (d, doc, line)
PYEOF

check "figure captions: the RPKM + 0.001 offset and the host count (R5-10, R5-11)" py - <<'PYEOF'
import html, re
import pandas as pd
args = html.unescape(open("out/report/args.html").read())
assert "plotted as RPKM + 0.001" in args and "the source data hold the unshifted values" in args
src = pd.read_csv("st_asm_out/figures/arg_contig_hosts.csv")
hosts = [h for h in src["host"].unique() if h != "unclassified"]
cap = re.sub(r"\s+", " ", html.unescape(open("st_asm_out/report/contig_args.html").read()))
word = "host" if len(hosts) == 1 else "hosts"
assert f"the {len(hosts)} {word} with the most genes" in cap, (len(hosts), cap[:2000])
assert ("plus contigs without a classification" in cap) == ("unclassified" in set(src["host"]))
PYEOF

check "README.md and LLM_GUIDE.md: no bare <placeholder> a Markdown viewer would hide (R5-12)" py - <<'PYEOF'
import glob, re
docs = glob.glob("*/README.md") + glob.glob("*/LLM_GUIDE.md")
assert len(docs) > 40, len(docs)
for p in docs:
    outside = "".join(open(p).read().split("`")[0::2])  # text outside code spans
    bare = re.findall(r"<[A-Za-z_][^<>]*>", outside)
    assert not bare, (p, bare[:5])
for doc in ("README.md", "LLM_GUIDE.md"):
    assert "`taxonomy_<rank>_wide`" in open(f"out/{doc}").read(), doc
PYEOF

check "Methods: no ARG-method sentence without a CARD method; the stage table sentence only with the table" py - <<'PYEOF'
import glob, re
pages = glob.glob("*/report/methods.html") + glob.glob("*/report/index.html") + glob.glob("*_out/results_summary.txt")
assert len(pages) > 20, len(pages)
for p in pages:
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", open(p).read()))
    assert not re.search(r"matrices use \s*\.", t), p
    assert "The stage table lists" not in t, p
PYEOF
check "assemblies and bins in natural order in every stage table (R5-14)" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
import pandas as pd
sys.path.insert(0, sys.argv[1])
from summary_common import sort_natural
df = pd.DataFrame({"batch": ["a"] * 4, "assembly": ["sample10", "sample2", "sample2", "sample1"],
                   "bin": ["binette_bin1", "binette_bin10", "binette_bin2", "binette_bin3"], "n": [1, 2, 3, 4]})
out = sort_natural(df, ["batch", "assembly", "bin"])
assert list(zip(out["assembly"], out["bin"])) == [("sample1", "binette_bin3"), ("sample2", "binette_bin2"),
                                                  ("sample2", "binette_bin10"), ("sample10", "binette_bin1")]
na = pd.DataFrame({"assembly": ["s10", "s2", None, "s1"]})
for up, want in ((True, ["s1", "s2", "s10", "NA"]), (False, ["s10", "s2", "s1", "NA"])):
    got = sort_natural(na, ["assembly"], ascending=up)["assembly"].fillna("NA").tolist()  # pandas 3: None is NaN
    assert got == want, (up, got)  # missing values last
for d in ("st_asm_out", "st_merge"):
    for name, keys in (("assembly_stats", ["batch", "assembly"]), ("mags", ["batch", "assembly", "bin"]),
                       ("arg_mag_long", ["batch", "assembly", "bin"]), ("arg_contig_long", ["batch", "assembly"]),
                       ("arg_contig_hosts", ["batch", "assembly"])):
        t = pd.read_csv(f"{d}/tables/{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
        # rows already in natural order of their leading keys: a stable natural sort leaves them in place
        assert sort_natural(t[keys].reset_index(), keys)["index"].tolist() == list(range(len(t))), (d, name)
PYEOF

check "documents name the pipeline's params, the script's flags only in the Inputs block (R5-18)" py - <<'PYEOF'
import glob, html, re
flags = re.compile(r"(?<![\w-])--(min-clean-pairs|depth-marks|min-nonpareil-coverage|group-by|order-by|"
                   r"rgi-min-coverage|metadata|watchlist|kmarvel-db|card-prevalence|top-n|taxa-per-sample)(?![\w-])")
for d in ("out", "st_asm_out", "mixed_out"):
    docs = [open(f"{d}/README.md").read(), open(f"{d}/LLM_GUIDE.md").read()]
    docs += [html.unescape(open(p).read()) for p in glob.glob(f"{d}/report/*.html")]
    for text in docs:
        text = re.sub(r"```.*?```", "", text, flags=re.S)       # the Inputs block: the command as given
        text = re.sub(r"<pre>.*?</pre>", "", text, flags=re.S)
        found = flags.findall(text)
        assert not found, (d, sorted(set(found)), text[:200])
assert "--summary_min_clean_pairs" in open("out/LLM_GUIDE.md").read()
PYEOF

# ---- no sentence keeps an empty figure or table reference (R5-05): a read profile without a COG table
# (SUPER-FOCUS's seed levels, HUMAnN's ko / ec / metacyc) and MAGs without bin depth (no abundance figure)
make_results nocog/results sampleA sampleB
awk -F'\t' '$4 != "cog"' "${FIX}/functional/read_function_abundance.tsv" \
    > nocog/results/07_functional_annotation/summary/read_function_abundance.tsv
cp -r st_asm st_asm_nobd
# no bin depth and no contig table (the depth fallback of per-sample assemblies from older releases)
find st_asm_nobd -name '*_bin_depth.tsv' -delete
rm -rf st_asm_nobd/results/05_arg_prediction/contig_level
check "summary of a read profile without a COG table" \
    py "${SUMMARY}" --results nocog/results --outdir nocog_out --min-clean-pairs 10000 --no-excel
check "summary of MAGs without bin depth" \
    py "${SUMMARY}" --results st_asm_nobd/results --outdir st_asm_nobd_out --min-clean-pairs 10000 --no-excel
check "the two fixtures lack the COG / MAG abundance figure" \
    test ! -e nocog_out/figures/function_cog_heatmap.svg -a ! -e st_asm_nobd_out/figures/mag_abundance_heatmap.svg
for d in nocog_out st_asm_nobd_out; do
    poppler pdftotext -layout "${d}/results_summary.pdf" "${d}/results_summary.txt"
done
check "no empty figure or table reference in any report page or PDF" py - <<'PYEOF'
import glob, html, re
bad = re.compile(r"\(\s*[,;)]|,\s*\)|(^|[.:;]\s+)(shows|gives) ")
def page_text(p):
    t = re.sub(r"<script.*?</script>", " ", open(p).read(), flags=re.S)  # the inline Vega code is not prose
    return re.sub(r"<[^>]+>", " ", html.unescape(t))
texts = {p: page_text(p) for p in glob.glob("*/report/*.html")}
texts.update({p: open(p).read() for p in glob.glob("*_out/results_summary.txt")})
assert len(texts) > 100, len(texts)
found = [(p, m.group(0)) for p, t in texts.items() for m in [bad.search(re.sub(r"\s+", " ", t))] if m]
assert not found, found[:10]
for d in ("nocog_out", "st_asm_nobd_out"):
    assert "Figure" in open(f"{d}/results_summary.txt").read()
# Typst ends an embedded expression at a ';', which it then drops: the taxonomy sentence keeps it (escaped)
pdf = re.sub(r"\s+", " ", open("nocog_out/results_summary.txt").read())
assert re.search(r"log scale \(Figure \d+, Figure \d+\); the bars show", pdf), pdf[pdf.find("log scale"):][:120]
fn = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", open("nocog_out/report/functional.html").read()))
assert re.search(r"reported apart from the contig-level one \(\s*Table \d+\s*\)", fn), fn[:600]
mg = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", open("st_asm_nobd_out/report/mags.html").read()))
assert "shows the share of each sample's sequenced bases" not in mg
PYEOF

# ---- several taxonomic profilers (--taxonomic_profiler sylph,kraken2; roadmap Phase 34c, TP1). The first listed
# is the primary one and keeps every name of a one-profiler run; a further profiler p gets taxonomy_<p>_*,
# watchlist_<p>, four samples_qc columns ending in _<p> and its own report section. Nothing is combined.
add_kraken2() {
    # add_kraken2 <results dir> <label> <samples...>: Kraken2 as a further profiler of a sylph run, its tables
    # and reads report holding the directory's samples only
    local dir="$1" label="$2" s
    shift 2
    local keep="^\$" rows=""
    for s in "$@"; do keep="${keep}|^${s}\$"; rows="${rows}|^${s},"; done
    awk -F '\t' -v OFS='\t' -v keep="${keep}" 'NR == 1 { for (i = 2; i <= NF; i++) if ($i ~ keep) cols[i] = 1 }
        { line = $1; for (i = 2; i <= NF; i++) if (i in cols) line = line OFS $i; print line }' \
        "${FIX}/kraken2/kraken2_std8_otu_table.tsv" > "${dir}/02_taxonomy/tables/kraken2_${label}_otu_table.tsv"
    cp "${FIX}/kraken2/kraken2_std8_tax_table.tsv" "${dir}/02_taxonomy/tables/kraken2_${label}_tax_table.tsv"
    grep -E "^Id,${rows}" "${FIX}/kraken2/Reads_report_taxonomy_kraken2.csv" \
        > "${dir}/02_taxonomy/tables/Reads_report_taxonomy_kraken2.csv"
    printf 'profiler\tdatabase\tprimary\nsylph\tgtdb\ttrue\nkraken2\t%s\tfalse\n' "${label}" \
        > "${dir}/pipeline_info/taxonomic_profilers.tsv"
}
make_results two/results sampleA sampleB
TWO_ARGS=(--metadata "${FIX}/metadata.tsv" --group-by subject --order-by visit --min-clean-pairs 10000)
check "one profiler (the run the two-profiler one is compared with)" \
    documented one_out --results two/results "${TWO_ARGS[@]}"
add_kraken2 two/results std8 sampleA sampleB
check "two profilers: the summary runs and every column is documented" \
    documented two_out --results two/results "${TWO_ARGS[@]}"
check "two profilers: the primary's tables, figures and sample columns equal the one-profiler run's" py - <<'PYEOF'
import filecmp, os
import pandas as pd
one, two = "one_out", "two_out"
# diversity has one row per sample and profiler: the primary's rows are compared below
names = sorted(f for f in os.listdir(f"{one}/tables") if f not in ("samples_qc.tsv", "diversity.tsv"))
assert "taxonomy_long.tsv" in names and "watchlist.tsv" in names
for f in names:
    assert filecmp.cmp(f"{one}/tables/{f}", f"{two}/tables/{f}", shallow=False), f
a = pd.read_csv(f"{one}/tables/samples_qc.tsv", sep="\t", dtype=str)
b = pd.read_csv(f"{two}/tables/samples_qc.tsv", sep="\t", dtype=str)
extra = [c for c in b.columns if c not in a.columns]
assert extra == ["taxonomy_db_kraken2", "n_species_kraken2", "shannon_kraken2", "classified_fraction_kraken2"], extra
pd.testing.assert_frame_equal(a, b[a.columns])
d1 = pd.read_csv(f"{one}/tables/diversity.tsv", sep="\t", dtype=str)
d2 = pd.read_csv(f"{two}/tables/diversity.tsv", sep="\t", dtype=str)
assert "kraken2" not in set(d1["method"]) and set(d2["method"]) - set(d1["method"]) == {"kraken2"}, d2["method"]
pd.testing.assert_frame_equal(d1, d2[d2["method"] != "kraken2"].reset_index(drop=True))
k = d2[d2["method"] == "kraken2"].set_index("sample")
bq = b.set_index("sample")
for s in k.index:
    assert k.at[s, "richness"] == bq.at[s, "n_species_kraken2"] and k.at[s, "shannon"] == bq.at[s, "shannon_kraken2"], s
figs = sorted(f for f in os.listdir(f"{one}/figures") if f.endswith((".csv", ".svg")))
assert "taxonomy_species_heatmap.csv" in figs and "taxonomy_genus_bars.svg" in figs, figs
for f in figs:
    assert filecmp.cmp(f"{one}/figures/{f}", f"{two}/figures/{f}", shallow=False), f
PYEOF
check "two profilers: the further profiler's tables and sample columns" py - <<'PYEOF'
import math, os
import pandas as pd
t = "two_out/tables"
new = sorted(f[:-4] for f in os.listdir(t) if f not in os.listdir("one_out/tables"))
ranks = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
assert new == sorted(["taxonomy_kraken2_long", "taxonomy_kraken2_species_prevalence", "watchlist_kraken2"]
                     + [f"taxonomy_kraken2_{r}_wide" for r in ranks]), new
long = pd.read_csv(f"{t}/taxonomy_kraken2_long.tsv", sep="\t", dtype={"taxon_id": str})
a = long[long["sample"] == "sampleA"].set_index("Species")["relative_abundance"]
# sampleA: 610 E. coli and 265 B. subtilis Bracken reads
assert math.isclose(a["Escherichia coli"], 610 / 875 * 100, rel_tol=1e-9), a
assert math.isclose(a.sum(), 100, rel_tol=1e-9)
assert "est_read_pairs" not in long.columns and "adjusted_ani" not in long.columns  # sylph's columns
qc = pd.read_csv(f"{t}/samples_qc.tsv", sep="\t").set_index("sample")
# sampleB has no sylph genome, so no primary label; Kraken2 found species in both
assert list(qc["taxonomy_db_kraken2"]) == ["kraken2_std8"] * 2 and qc.at["sampleA", "taxonomy_db"] == "sylph_gtdb"
assert pd.isna(qc.at["sampleB", "taxonomy_db"])
assert qc.at["sampleA", "n_species_kraken2"] == 2 and qc.at["sampleB", "n_species_kraken2"] == 2
# Kraken2's Classified is a percentage in its reads report: a fraction here, as for the primary
assert qc.at["sampleA", "classified_fraction_kraken2"] == 0.375 and qc.at["sampleB", "classified_fraction_kraken2"] == 0.1
assert qc.at["sampleA", "classified_fraction"] == 1.0  # sylph's, from the primary reads report
p = [610 / 875, 265 / 875]
assert math.isclose(qc.at["sampleA", "shannon_kraken2"], -sum(x * math.log(x) for x in p), rel_tol=1e-9)
wl = pd.read_csv(f"{t}/watchlist_kraken2.tsv", sep="\t").set_index("taxon")
assert wl.at["Escherichia coli", "n_samples_detected"] >= 1, wl
PYEOF
check "two profilers: a report section, page and figures per profiler, the primary named" py - <<'PYEOF'
import html, os, re
def text(p):
    t = re.sub(r"<script.*?</script>", " ", open(p).read(), flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(t)))
pages = sorted(os.listdir("two_out/report"))
assert "taxonomy.html" in pages and "taxonomy_kraken2.html" in pages, pages
assert "taxonomy_kraken2.html" not in os.listdir("one_out/report")
prim, other = text("two_out/report/taxonomy.html"), text("two_out/report/taxonomy_kraken2.html")
assert "Taxonomy (sylph)" in prim and "sylph is the primary profiler of this summary" in prim, prim[:400]
assert "Taxonomy (kraken2)" in other and "kraken2 is a further profiler of this run; the primary one is sylph" in other
assert "Community composition from kraken2_std8" in other and "never combined" in other
assert "taxonomy_kraken2_species_heatmap" in open("two_out/report/taxonomy_kraken2.html").read()
# both pages in the navigation, in list order; the one-profiler page keeps its plain title
nav = open("two_out/report/index.html").read()
assert nav.index("taxonomy.html") < nav.index("taxonomy_kraken2.html")
assert "Taxonomy (sylph)" not in text("one_out/report/taxonomy.html") and "primary profiler" not in text("one_out/report/taxonomy.html")
for f in ("taxonomy_kraken2_species_heatmap.svg", "taxonomy_kraken2_genus_bars.csv", "watchlist_kraken2.png"):
    assert os.path.getsize(f"two_out/figures/{f}") > 0, f
ov = text("two_out/report/index.html")
assert "species detected (any sample; sylph)" in ov and "species detected (any sample; kraken2)" in ov
# figures are numbered once across both sections
nums = re.findall(r"Figure (\d+)\. ", prim + other)
assert len(nums) == len(set(nums)) >= 6, nums
dic = text("two_out/report/dictionary.html")
assert "taxonomy_kraken2_long" in dic and "classified_fraction_kraken2" in dic
assert "taxonomy_kraken2" not in text("one_out/report/dictionary.html")
guide = open("two_out/LLM_GUIDE.md").read()
assert "taxonomic_profilers: [sylph, kraken2]" in guide and "primary_taxonomic_profiler: sylph" in guide
assert "Never sum, average or join abundances across profilers" in guide
assert "taxonomic_profilers:" not in open("one_out/LLM_GUIDE.md").read()
readme = open("two_out/README.md").read()
assert "Taxonomy (sylph; primary profiler" in readme and "Taxonomy (kraken2; tables taxonomy_kraken2_*)" in readme
PYEOF
poppler pdftotext -layout two_out/results_summary.pdf two_out/results_summary.txt
check "two profilers: both taxonomy sections in the PDF" py - <<'PYEOF'
import re
pdf = re.sub(r"\s+", " ", open("two_out/results_summary.txt").read())
assert "Taxonomy (sylph)" in pdf and "Taxonomy (kraken2)" in pdf
assert "kraken2 is a further profiler of this run; the primary one is sylph" in pdf, pdf[pdf.find("Taxonomy (kraken2)"):][:500]
assert len(re.findall(r"log scale \(Figure \d+, Figure \d+\); the bars show", pdf)) == 2
PYEOF
check "two profilers: metadata-joined tables of the further profiler stay inside RESERVED_COLUMNS" py - "${REPO_DIR}/bin" "${FIX}/metadata.tsv" <<'PYEOF'
import sys
import pandas as pd
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
from results_summary import RESERVED_COLUMNS
cols = list(pd.read_csv(sys.argv[2], sep="\t", nrows=0).columns)[1:]
meta_cols = {f"meta_{c}" if c in RESERVED_COLUMNS else c for c in cols}
for f in ("samples_qc", "taxonomy_kraken2_long"):
    header = list(pd.read_csv(f"two_out/tables/{f}.tsv", sep="\t", nrows=0).columns)
    assert meta_cols <= set(header), (f, header)
    bad = [c for c in header if c not in meta_cols and c != "sample" and c not in RESERVED_COLUMNS]
    assert not bad, (f, bad)
PYEOF
# the primary is the one taxonomic_profilers.tsv names, not the first in file-name order: kraken2 first
cp -r two/results two_k2first
printf 'profiler\tdatabase\tprimary\nkraken2\tstd8\ttrue\nsylph\tgtdb\tfalse\n' > two_k2first/pipeline_info/taxonomic_profilers.tsv
mv two_k2first/02_taxonomy/tables/Reads_report_taxonomy_kraken2.csv two_k2first/02_taxonomy/tables/Reads_report_taxonomy.csv
cp "${FIX}/Reads_report.csv" two_k2first/02_taxonomy/tables/Reads_report_taxonomy_sylph.csv
check "kraken2,sylph: the summary runs with Kraken2 as the primary profiler" \
    documented k2first_out --results two_k2first "${TWO_ARGS[@]}"
check "kraken2,sylph: taxonomy_* is Kraken2's and taxonomy_sylph_* sylph's, with the same numbers as the other order" py - <<'PYEOF'
import os
import pandas as pd
a, b = "two_out/tables", "k2first_out/tables"
def same(x, y, drop=("batch", "subject", "visit")):
    x, y = pd.read_csv(x, sep="\t", dtype=str), pd.read_csv(y, sep="\t", dtype=str)
    cols = [c for c in x.columns if c not in drop]
    pd.testing.assert_frame_equal(x[cols], y[cols])
for kind in ("long", "species_wide", "genus_wide", "species_prevalence"):
    same(f"{a}/taxonomy_kraken2_{kind}.tsv", f"{b}/taxonomy_{kind}.tsv")
    same(f"{a}/taxonomy_{kind}.tsv", f"{b}/taxonomy_sylph_{kind}.tsv")
same(f"{a}/watchlist.tsv", f"{b}/watchlist_sylph.tsv")
qa = pd.read_csv(f"{a}/samples_qc.tsv", sep="\t").set_index("sample")
qb = pd.read_csv(f"{b}/samples_qc.tsv", sep="\t").set_index("sample")
for col in ("taxonomy_db", "n_species", "shannon", "classified_fraction"):
    pd.testing.assert_series_equal(qa[col], qb[f"{col}_sylph"], check_names=False)
    pd.testing.assert_series_equal(qa[f"{col}_kraken2"], qb[col], check_names=False)
assert "taxonomy_sylph.html" in os.listdir("k2first_out/report")
# sylph's caveat is kept when sylph is a further profiler
assert "The sylph classified fraction is skewed upward" in open("k2first_out/report/methods.html").read()
PYEOF
# without taxonomic_profilers.tsv two profilers' tables are the tables of different runs (an earlier run with
# another profiler into the same --output): the summary stops, as before the option took a list
cp -r two/results two_notsv
rm two_notsv/pipeline_info/taxonomic_profilers.tsv
check "several profilers' tables without taxonomic_profilers.tsv stop the summary, with the reason" py - "${SUMMARY}" <<'PYEOF'
import subprocess, sys
r = subprocess.run([sys.executable, sys.argv[1], "--results", "two_notsv", "--outdir", "bad_notsv", "--no-excel",
                    "--no-pdf"], capture_output=True, text=True)
assert r.returncode != 0 and "tables of different runs" in r.stdout + r.stderr, r.stdout + r.stderr
PYEOF
# ... and tables of a profiler the file does not list are not read (sylph,kraken2 after a sourmash run)
cp -r two/results two_stale
for t in otu_table tax_table; do
    cp "two_stale/02_taxonomy/tables/kraken2_std8_${t}.tsv" "two_stale/02_taxonomy/tables/sourmash_old_${t}.tsv"
done
check "tables of a profiler taxonomic_profilers.tsv does not list are left out, with a warning" py - "${SUMMARY}" <<'PYEOF'
import os, subprocess, sys
r = subprocess.run([sys.executable, sys.argv[1], "--results", "two_stale", "--outdir", "stale_out", "--no-excel",
                    "--no-pdf", "--min-clean-pairs", "10000"], capture_output=True, text=True)
assert r.returncode == 0, r.stdout + r.stderr
assert "sourmash_old_otu_table.tsv not read" in r.stdout + r.stderr, r.stdout + r.stderr
assert not [f for f in os.listdir("stale_out/tables") if "sourmash" in f]
tax = lambda d: sorted(f for f in os.listdir(d) if f.startswith(("taxonomy_", "watchlist")))  # noqa: E731
assert tax("stale_out/tables") == tax("two_out/tables")
PYEOF
# the primary's tables are missing (its TAXONOMY_PHYLOSEQ task failed): no other profiler takes its place, which
# would pair its tables with the primary's classified fraction
cp -r two/results two_noprimary
rm two_noprimary/02_taxonomy/tables/sylph_gtdb_*.tsv
check "a primary profiler without tables stops the summary" py - "${SUMMARY}" <<'PYEOF'
import subprocess, sys
r = subprocess.run([sys.executable, sys.argv[1], "--results", "two_noprimary", "--outdir", "bad_noprimary",
                    "--no-excel", "--no-pdf"], capture_output=True, text=True)
assert r.returncode != 0 and "names sylph as the primary profiler" in r.stdout + r.stderr, r.stdout + r.stderr
PYEOF
# one profiler's tables next to another profiler's reads report (no taxonomic_profilers.tsv)
rm two_noprimary/pipeline_info/taxonomic_profilers.tsv
check "one profiler's tables with another profiler's reads report stop the summary" py - "${SUMMARY}" <<'PYEOF'
import subprocess, sys
r = subprocess.run([sys.executable, sys.argv[1], "--results", "two_noprimary", "--outdir", "bad_mixed",
                    "--no-excel", "--no-pdf"], capture_output=True, text=True)
assert r.returncode != 0 and "they are from different runs" in r.stdout + r.stderr, r.stdout + r.stderr
PYEOF
# two tables of one profiler in a directory cannot be told apart
cp -r two/results two_dup
cp two_dup/02_taxonomy/tables/kraken2_std8_otu_table.tsv two_dup/02_taxonomy/tables/kraken2_other_otu_table.tsv
cp two_dup/02_taxonomy/tables/kraken2_std8_tax_table.tsv two_dup/02_taxonomy/tables/kraken2_other_tax_table.tsv
check "two databases of one profiler in a results directory stop the summary" \
    stops_with "holds more than one *_otu_table.tsv of kraken2" \
        py "${SUMMARY}" --results two_dup --outdir bad_dup --no-excel --no-pdf
# merging: a further profiler in one batch only covers that batch's samples
make_results mergeA/results sampleA
add_kraken2 mergeA/results std8 sampleA
check "merge: a further profiler that ran in one results directory only" \
    documented merge1_out --results mergeA/results batchB/results --min-clean-pairs 10000
check "merge: its columns are blank for the other directory's samples, and the primary is as in the plain merge" py - <<'PYEOF'
import pandas as pd
qc = pd.read_csv("merge1_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "taxonomy_db_kraken2"] == "kraken2_std8" and qc.at["sampleA", "classified_fraction_kraken2"] == 0.375
for col in ("taxonomy_db_kraken2", "n_species_kraken2", "shannon_kraken2", "classified_fraction_kraken2"):
    assert pd.isna(qc.at["sampleB", col]), col
long = pd.read_csv("merge1_out/tables/taxonomy_kraken2_long.tsv", sep="\t")
assert set(long["sample"]) == {"sampleA"}
m = pd.read_csv("merged/tables/taxonomy_long.tsv", sep="\t", dtype=str)
n = pd.read_csv("merge1_out/tables/taxonomy_long.tsv", sep="\t", dtype=str)
cols = [c for c in m.columns if c != "batch"]
pd.testing.assert_frame_equal(m[cols], n[cols])
PYEOF
# merging: a further profiler run against two databases is left out, with an Attention item (owner 2026-12-10)
make_results mergeC/results sampleB
# sampleB has no sylph genome in the fixture: give its directory sylph tables under its own name
for t in otu_table tax_table read_counts; do
    sed '1s/sampleA/sampleB/' "${FIX}/sylph_gtdb_${t}.tsv" > "mergeC/results/02_taxonomy/tables/sylph_gtdb_${t}.tsv"
done
add_kraken2 mergeC/results other_db sampleB
check "merge: a further profiler with different databases is left out and the merge finishes" \
    documented merge2_out --results mergeA/results mergeC/results --min-clean-pairs 10000
check "merge: the left-out profiler has no table, column or page; Attention and the log say why" py - <<'PYEOF'
import html, os, re
import pandas as pd
assert not [f for f in os.listdir("merge2_out/tables") if "kraken2" in f]
assert not [c for c in pd.read_csv("merge2_out/tables/samples_qc.tsv", sep="\t", nrows=0).columns if "kraken2" in c]
assert "taxonomy_kraken2.html" not in os.listdir("merge2_out/report")
assert os.path.exists("merge2_out/tables/taxonomy_long.tsv")
log = open("merge2_out.log").read()
assert "kraken2 was run against different databases" in log and "kraken2_other_db, kraken2_std8" in log, log
ov = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open("merge2_out/report/index.html").read())))
assert "Taxonomic profilers left out" in ov and "kraken2 taxonomy left out" in ov, ov[:600]
# one profiler left: the taxonomy page is the plain one
assert "Taxonomy (sylph)" not in open("merge2_out/report/taxonomy.html").read()
PYEOF
# merging: directories whose primary profiler differs cannot be merged
make_results mergeD/results sampleB
add_kraken2 mergeD/results std8 sampleB
rm mergeD/results/pipeline_info/taxonomic_profilers.tsv
mv mergeD/results/02_taxonomy/tables/Reads_report_taxonomy_kraken2.csv mergeD/results/02_taxonomy/tables/Reads_report_taxonomy.csv
check "merge: a different primary profiler stops the merge, with the message" py - "${SUMMARY}" <<'PYEOF'
import subprocess, sys
r = subprocess.run([sys.executable, sys.argv[1], "--results", "mergeA/results", "mergeD/results", "--outdir",
                    "bad_primary", "--no-excel", "--no-pdf"], capture_output=True, text=True)
assert r.returncode != 0
assert "different taxonomy profilers/databases" in r.stdout + r.stderr, r.stdout + r.stderr
PYEOF

# ---- mOTUs (--taxonomic_profiler with motus; roadmap Phase 34d, TP2). Its classified fraction is a share of
# marker-gene inserts, its counts are not read pairs, and all its wording appears only when it ran
add_motus() {
    # add_motus <results dir>: mOTUs as a further profiler of the sylph run in <results dir>
    local dir="$1"
    cp "${FIX}"/motus/motus_4.1_*.tsv "${dir}/02_taxonomy/tables/"
    cp "${FIX}/motus/Reads_report_taxonomy_motus.csv" "${dir}/02_taxonomy/tables/"
    # two mOTUs with one species name, as the full database has (the captures have none): mOTUv4.0_005937
    # gets the name of mOTUv4.0_005936
    sed -i '/^mOTUv4.0_005937\t/s/Turicimonas sp900542195$/Turicimonas muris/' "${dir}/02_taxonomy/tables/motus_4.1_tax_table.tsv"
    printf 'profiler\tdatabase\tprimary\nsylph\tgtdb\ttrue\nmotus\t4.1\tfalse\n' > "${dir}/pipeline_info/taxonomic_profilers.tsv"
    printf '"TAXONOMY:MOTUS_PROFILE":\n    motus: 4.1.0\n    motus_db: 4.1\n' >> "${dir}/pipeline_info/software_versions.yml"
}
make_results mo/results sampleA sampleB
add_motus mo/results
# the batch label of the one-profiler run it is compared with (the results directory's parent)
check "sylph,motus: the summary runs and every column is documented" \
    documented mo_out --results mo/results --batch-labels two "${TWO_ARGS[@]}"
poppler pdftotext -layout mo_out/results_summary.pdf mo_out/results_summary.txt
check "sylph,motus: the primary's tables equal the one-profiler run's; mOTUs gets its tables, columns and section" py - <<'PYEOF'
import filecmp, html, os, re
import pandas as pd
one, mo = "one_out", "mo_out"
for f in sorted(f for f in os.listdir(f"{one}/tables") if f not in ("samples_qc.tsv", "diversity.tsv")):
    assert filecmp.cmp(f"{one}/tables/{f}", f"{mo}/tables/{f}", shallow=False), f
# diversity: sylph's rows as in the one-profiler run; mOTUs' richness and Shannon are its samples_qc columns
d1 = pd.read_csv(f"{one}/tables/diversity.tsv", sep="\t", dtype=str)
d2 = pd.read_csv(f"{mo}/tables/diversity.tsv", sep="\t", dtype=str)
pd.testing.assert_frame_equal(d1, d2[d2["method"] != "motus"].reset_index(drop=True))
dm = d2[d2["method"] == "motus"].set_index("sample")
qm = pd.read_csv(f"{mo}/tables/samples_qc.tsv", sep="\t", dtype=str).set_index("sample")
assert len(dm) == 2 and set(dm["counted_unit"]) == {"species"}, dm
for s in dm.index:
    assert dm.at[s, "richness"] == qm.at[s, "n_species_motus"] and dm.at[s, "shannon"] == qm.at[s, "shannon_motus"], s
q1 = pd.read_csv(f"{one}/tables/samples_qc.tsv", sep="\t")
q2 = pd.read_csv(f"{mo}/tables/samples_qc.tsv", sep="\t")
extra = [c for c in q2.columns if c not in q1.columns]
assert extra == ["taxonomy_db_motus", "n_species_motus", "shannon_motus", "classified_fraction_motus",
                 "motus_marker_inserts"], extra
pd.testing.assert_frame_equal(q1, q2[q1.columns])
q2 = q2.set_index("sample")
assert list(q2["motus_marker_inserts"]) == [50690, 10427] and list(q2["taxonomy_db_motus"]) == ["motus_4.1"] * 2
assert q2.at["sampleA", "classified_fraction_motus"] == 0.98586
# the species count is by name: sampleA's two mOTUs named Turicimonas muris are one species
long = pd.read_csv(f"{mo}/tables/taxonomy_motus_long.tsv", sep="\t")
assert "motus_count" in long.columns and "est_read_pairs" not in long.columns, list(long.columns)
a, b = long[long["sample"] == "sampleA"], long[long["sample"] == "sampleB"]
assert len(a) == 22 and a["Species"].nunique() == 21 and q2.at["sampleA", "n_species_motus"] == 21, (len(a), q2.at["sampleA", "n_species_motus"])
assert set(a.loc[a["Species"] == "Turicimonas muris", "taxon_id"]) == {"mOTUv4.0_005936", "mOTUv4.0_005937"}
assert len(b) == 17
assert not long["taxon_id"].str.contains("unassigned").any()
for s, g in long.groupby("sample"):
    assert abs(g["relative_abundance"].sum() - 100) < 1e-6, s
assert int(b.loc[b["taxon_id"] == "mOTUv4.0_008519", "motus_count"].iloc[0]) == 390
def text(p):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", open(p).read())))
sec = text(f"{mo}/report/taxonomy_motus.html")
assert "mOTUs profiles the reads that fall on its marker genes" in sec and "Its taxonomy is GTDB R226" in sec, sec[:900]
assert "rest on 10,427 to 50,690 marker-gene inserts per sample" in sec and "96.5 to 98.6 % were assigned" in sec, sec[:1500]
assert "low-confidence" in sec
# sylph's own section says nothing of mOTUs
assert "marker-gene" not in text(f"{mo}/report/taxonomy.html")
dic = text(f"{mo}/report/dictionary.html")
assert "motus_marker_inserts" in dic and "motus_count" in dic and "share of the marker-gene inserts" in dic
meth = text(f"{mo}/report/methods.html")
assert "low-confidence" in meth and "not a share of reads" in meth
pdf = re.sub(r"\s+", " ", open(f"{mo}/results_summary.txt").read())
assert "Taxonomy (motus)" in pdf and "rest on 10427 to 50690 marker-gene inserts" in pdf.replace(",", ""), pdf[pdf.find("Taxonomy (motus)"):][:900]
# the read fate keeps sylph's classified panel
assert "pct_classified" in open(f"{mo}/figures/qc_read_fate.csv").readline()
PYEOF
check "a run without mOTUs names it only in the catalog's list of --taxonomic_profiler values" py - <<'PYEOF'
import glob, re
hits = []
for p in glob.glob("one_out/**/*", recursive=True) + glob.glob("two_out/**/*", recursive=True):
    if not p.endswith((".md", ".html", ".tsv", ".csv", ".txt")):
        continue
    for line in open(p, errors="replace"):
        if re.search(r"motus|marker-gene insert", line, flags=re.I) and "sylph | kraken2 | sourmash | motus" not in line:
            hits.append((p, line[:160]))
assert not hits, hits[:5]
assert any("sylph | kraken2 | sourmash | motus" in line for line in open("one_out/LLM_GUIDE.md"))
PYEOF
# mOTUs as the primary (and only) profiler
make_results mo1/results sampleA sampleB
rm mo1/results/02_taxonomy/tables/sylph_gtdb_*.tsv mo1/results/02_taxonomy/sylph/*
cp "${FIX}"/motus/motus_4.1_*.tsv mo1/results/02_taxonomy/tables/
cp "${FIX}/motus/Reads_report_taxonomy_motus.csv" mo1/results/02_taxonomy/tables/Reads_report_taxonomy.csv
sed -i '/^mOTUv4.0_005937\t/s/Turicimonas sp900542195$/Turicimonas muris/' mo1/results/02_taxonomy/tables/motus_4.1_tax_table.tsv
printf '"TAXONOMY:MOTUS_PROFILE":\n    motus: 4.1.0\n    motus_db: 4.1\n' >> mo1/results/pipeline_info/software_versions.yml
sed -i '/SYLPH_PROFILE/,+1d' mo1/results/pipeline_info/software_versions.yml
check "motus alone: the summary runs and every column is documented" \
    documented mo1_out --results mo1/results "${TWO_ARGS[@]}"
poppler pdftotext -layout mo1_out/results_summary.pdf mo1_out/results_summary.txt
check "motus alone: taxonomy_* is mOTUs', the read fate has no classified panel, the report says inserts" py - <<'PYEOF'
import html, json, os, re
import pandas as pd
t = "mo1_out/tables"
def same(x, y, drop=("batch", "subject", "visit")):
    x, y = pd.read_csv(x, sep="\t", dtype=str), pd.read_csv(y, sep="\t", dtype=str)
    cols = [c for c in x.columns if c not in drop]
    pd.testing.assert_frame_equal(x[cols], y[cols])
for kind in ("long", "species_wide", "genus_wide", "species_prevalence"):
    same(f"mo_out/tables/taxonomy_motus_{kind}.tsv", f"{t}/taxonomy_{kind}.tsv")
assert not [f for f in os.listdir(t) if "motus" in f or "sylph" in f]
qc = pd.read_csv(f"{t}/samples_qc.tsv", sep="\t").set_index("sample")
assert list(qc["motus_marker_inserts"]) == [50690, 10427] and qc.at["sampleB", "classified_fraction"] == 0.964966
assert list(qc["taxonomy_db"]) == ["motus_4.1"] * 2
head = open("mo1_out/figures/qc_read_fate.csv").readline()
assert "pct_classified" not in head and "pct_clean" in head, head
def text(p):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", open(p).read())))
ov = text("mo1_out/report/index.html")
# two panels: the caption names the right one, and no panel of classified reads
assert "Right: clean read pairs (log scale)" in ov and "Middle: clean read pairs" not in ov, ov[ov.find("Read fate"):][:400]
assert "of reads the taxonomic profiler classified" not in ov
assert "Middle: clean read pairs" in text("mo_out/report/index.html")
sec = text("mo1_out/report/taxonomy.html")
assert "mOTUs profiles the reads that fall on its marker genes" in sec and "GTDB R226" in sec
dic = text("mo1_out/report/dictionary.html")
assert "mOTUs (the primary profiler): share of the marker-gene inserts" in dic and "motus_count" in dic
pdf = re.sub(r"\s+", " ", open("mo1_out/results_summary.txt").read())
assert "marker-gene inserts" in pdf and "GTDB R226" in pdf
PYEOF

# motus,sylph: mOTUs first. The further profiler's tables are documented as its own (sylph's long table has
# no motus_count and is not described as a mOTUs table)
mkdir -p ms && cp -r mo/results ms/results
mv ms/results/02_taxonomy/tables/Reads_report_taxonomy_motus.csv ms/results/02_taxonomy/tables/Reads_report_taxonomy.csv
printf 'profiler\tdatabase\tprimary\nmotus\t4.1\ttrue\nsylph\tgtdb\tfalse\n' > ms/results/pipeline_info/taxonomic_profilers.tsv
check "motus,sylph: the summary runs and every column is documented" \
    documented ms_out --results ms/results "${TWO_ARGS[@]}"
check "motus,sylph: taxonomy_* is mOTUs', taxonomy_sylph_* is sylph's and documented as sylph's" py - <<'PYEOF'
import pandas as pd
t = "ms_out/tables"
long, other = pd.read_csv(f"{t}/taxonomy_long.tsv", sep="\t"), pd.read_csv(f"{t}/taxonomy_sylph_long.tsv", sep="\t")
assert "motus_count" in long.columns and "est_read_pairs" not in long.columns, list(long.columns)
assert "est_read_pairs" in other.columns and "motus_count" not in other.columns, list(other.columns)
assert long["taxon_id"].str.startswith("mOTUv4.0_").all()
qc = pd.read_csv(f"{t}/samples_qc.tsv", sep="\t")
assert list(qc["taxonomy_db"]) == ["motus_4.1"] * 2
assert list(qc["motus_marker_inserts"]) == [50690, 10427]
rows = {l.split("|")[1].strip(): l for l in open("ms_out/README.md") if l.startswith("| `tables/")}
sy, mo = rows["`tables/taxonomy_sylph_long.tsv`"], rows["`tables/taxonomy_long.tsv`"]
assert "one row per mOTU" not in sy and "one row per mOTU" in mo, sy
guide = open("ms_out/LLM_GUIDE.md").read() + open("ms_out/README.md").read()
assert "motus_count" in guide
PYEOF
# a merge of two mOTUs batches keeps the insert counts of both
make_results moA/results sampleA
make_results moB/results sampleB
# sampleB has no sylph genome in the fixture: give its directory sylph tables under its own name
for t in otu_table tax_table read_counts; do
    sed '1s/sampleA/sampleB/' "${FIX}/sylph_gtdb_${t}.tsv" > "moB/results/02_taxonomy/tables/sylph_gtdb_${t}.tsv"
done
for d in moA moB; do add_motus "${d}/results"; done
for pair in "moA sampleB" "moB sampleA"; do
    set -- ${pair}
    py - "$1/results/02_taxonomy/tables" "$2" <<'PYEOF'
import sys
import pandas as pd
d, drop = sys.argv[1], sys.argv[2]
for t in ("otu_table", "read_counts"):
    x = pd.read_csv(f"{d}/motus_4.1_{t}.tsv", sep="\t", dtype=str).drop(columns=[drop])
    x.to_csv(f"{d}/motus_4.1_{t}.tsv", sep="\t", index=False)
r = pd.read_csv(f"{d}/Reads_report_taxonomy_motus.csv", dtype=str)
r[r["Id"] != drop].to_csv(f"{d}/Reads_report_taxonomy_motus.csv", index=False)
PYEOF
done
check "merge: two sylph,motus batches keep mOTUs' columns and insert counts" py - "${SUMMARY}" <<'PYEOF'
import subprocess, sys
import pandas as pd
r = subprocess.run([sys.executable, sys.argv[1], "--results", "moA/results", "moB/results", "--batch-labels", "a", "b",
                    "--outdir", "momerge_out", "--no-excel", "--no-pdf"], capture_output=True, text=True)
assert r.returncode == 0, r.stdout + r.stderr
qc = pd.read_csv("momerge_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert qc.at["sampleA", "motus_marker_inserts"] == 50690 and qc.at["sampleB", "motus_marker_inserts"] == 10427, qc
assert qc.at["sampleB", "classified_fraction_motus"] == 0.964966
long = pd.read_csv("momerge_out/tables/taxonomy_motus_long.tsv", sep="\t")
assert set(long["sample"]) == {"sampleA", "sampleB"} and "motus_count" in long.columns
PYEOF

# ---- diversity and ARG sequencing depth (roadmap Phase 34e; estimators in test_summary_depth.sh). an_out: K-MARVEL,
# RGI and ARGs-OAP's per-hit table on sampleA; sampleB has no gene from any method
check "depth: sequencing_depth, diversity and arg_rarefaction on the three read-level ARG methods" py - <<'PYEOF'
import math
import pandas as pd
d = pd.read_csv("an_out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
assert list(d.columns) == ["batch", "clean_pairs"] + [f"arg_{k}_{m}" for m in ("kmarvel", "rgi", "args_oap")
                                                      for k in ("richness", "saturation", "detection_reads")], list(d.columns)
assert [d.at["sampleA", f"arg_richness_{m}"] for m in ("kmarvel", "rgi", "args_oap")] == [2, 4, 5]
assert [d.at["sampleA", f"arg_saturation_{m}"] for m in ("kmarvel", "rgi", "args_oap")] == [0.5, 0.75, 0.2]
# no fastp report in the fixture: 150 bp; K-MARVEL's 90 % and RGI's 80 % coverage, ARGs-OAP's 3 hits at 95 %
assert [round(d.at["sampleA", f"arg_detection_reads_{m}"], 2) for m in ("kmarvel", "rgi", "args_oap")] == [15.35, 10.73, 6.3]
# a method that ran and found nothing: 0 genes and no ratio, never a flag
for m in ("kmarvel", "rgi", "args_oap"):
    assert d.at["sampleB", f"arg_richness_{m}"] == 0 and pd.isna(d.at["sampleB", f"arg_saturation_{m}"]), m
q = pd.read_csv("an_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
assert d["clean_pairs"].equals(q["clean_pairs"])
v = pd.read_csv("an_out/tables/diversity.tsv", sep="\t")
assert list(v.columns) == ["sample", "batch", "method_kind", "method", "counted_unit", "counting_rule", "richness", "shannon", "simpson",
                           "hill_q1", "hill_q2", "pielou"], list(v.columns)
assert list(zip(v["sample"], v["method"])) == [("sampleA", "sylph"), ("sampleA", "kmarvel"), ("sampleA", "rgi"),
                                               ("sampleA", "args_oap"), ("sampleB", "kmarvel"), ("sampleB", "rgi"),
                                               ("sampleB", "args_oap")], list(zip(v["sample"], v["method"]))
tx = v[v["method_kind"] == "taxonomy"].iloc[0]
# a profiler's richness and Shannon are samples_qc's n_species and shannon, to the last digit
assert tx["richness"] == q.at["sampleA", "n_species"] and tx["shannon"] == q.at["sampleA", "shannon"], tx
assert abs(tx["hill_q1"] - math.exp(tx["shannon"])) < 1e-12 and tx["counted_unit"] == "species"
a = v[v["method_kind"] == "arg"].set_index(["sample", "method"])
assert a.at[("sampleA", "args_oap"), "counting_rule"] == "SARG subtypes with >= 3 read hits"
assert a.at[("sampleA", "rgi"), "counting_rule"] == "ARO terms with coverage >= 80 %"
for m in ("kmarvel", "rgi", "args_oap"):
    assert a.at[("sampleA", m), "richness"] == d.at["sampleA", f"arg_richness_{m}"]
    assert a.at[("sampleB", m), "richness"] == 0 and pd.isna(a.at[("sampleB", m), "shannon"])
    assert 0 < a.at[("sampleA", m), "simpson"] < 1 and a.at[("sampleA", m), "hill_q2"] <= a.at[("sampleA", m), "hill_q1"]
c = pd.read_csv("an_out/tables/arg_rarefaction.tsv", sep="\t")
assert len(c) == 2 * 3 * 14 and set(c["method"]) == {"kmarvel", "rgi", "args_oap"}
for m in ("kmarvel", "rgi", "args_oap"):
    cur = c[(c["sample"] == "sampleA") & (c["method"] == m)].set_index("read_fraction")
    assert cur["expected_richness"].is_monotonic_increasing and cur.at[1.0, "read_pairs_kept"] == 60000, m
    assert abs(cur.at[0.5, "expected_richness"] / cur.at[1.0, "expected_richness"] - d.at["sampleA", f"arg_saturation_{m}"]) < 1e-12
assert c[(c["sample"] == "sampleA") & (c["method"] == "args_oap") & (c["read_fraction"] == 1)]["expected_richness"].iloc[0] == 5
PYEOF
check "depth: Attention item per method, the report section with both tables and the rarefaction figure" py - <<'PYEOF'
import os
md = open("an_out/README.md").read()
# only the ARGs-OAP ratio raises the item (owner decision, roadmap Phase 35), though all three are below 0.8
assert "- ARGs-OAP: 1 sample with an ARG half-depth ratio below 0.8: sampleA (" in md
for name in ("K-MARVEL", "RGI"):
    assert f"- {name}: 1 sample with an ARG half-depth ratio" not in md, name
assert "--min-arg-saturation 0.8" in md and "--kmarvel-min-coverage 90" in md
guide = open("an_out/LLM_GUIDE.md").read()
assert "min_arg_saturation: 0.8" in guide
assert "low_arg_saturation_samples: {args_oap: [sampleA]}" in guide
index, page = open("an_out/report/index.html").read(), open("an_out/report/depth.html").read()
assert "ARG sequencing depth" in index and 'href="depth.html' in index
assert "<h1>Sequencing depth</h1>" in page and "Resistance genes against depth" in page and "Alpha diversity" in page
assert "arg_rarefaction_curves.svg" in page and "tables/sequencing_depth.tsv" in page and "tables/diversity.tsv" in page
# no Nonpareil in this fixture: its part of the section is absent
assert "Coverage of the community (Nonpareil)" not in page
for ext in ("pdf", "svg", "png", "csv"):
    assert os.path.getsize(f"an_out/figures/arg_rarefaction_curves.{ext}") > 0, ext
try:
    import altair  # noqa: F401
    assert 'id="vis-arg_rarefaction_curves"' in page
except ImportError:
    pass
assert os.path.getsize("an_out/results_summary.pdf") > 0
PYEOF
check "depth: summaries at other cutoffs" py - "${SUMMARY}" "${AN}/card" <<'PYEOF'
import subprocess, sys
import pandas as pd
def run(out, *extra):
    r = subprocess.run([sys.executable, sys.argv[1], "--results", "an/results", "--batch-labels", "an", "--outdir", out,
                        "--min-clean-pairs", "10000", "--no-excel", "--no-pdf", "--kmarvel-db", sys.argv[2], *extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    return open(f"{out}/README.md").read(), open(f"{out}/report/index.html").read()
# 0.3: only ARGs-OAP's 0.2 is below
md, index = run("an_sat03", "--min-arg-saturation", "0.3")
assert "- ARGs-OAP: 1 sample with an ARG half-depth ratio below 0.3: sampleA (" in md
assert "K-MARVEL: 1 sample with an ARG half-depth ratio" not in md and "RGI: 1 sample with an ARG half-depth" not in md
# 0 turns the item off; the tables stay
md, index = run("an_sat0", "--min-arg-saturation", "0")
assert "half-depth ratio below" not in md and "ARG sequencing depth" not in index
a = pd.read_csv("an_out/tables/sequencing_depth.tsv", sep="\t")
pd.testing.assert_frame_equal(a, pd.read_csv("an_sat0/tables/sequencing_depth.tsv", sep="\t"))
# the gene rules follow the summary's own cutoffs
md, index = run("an_cut", "--args-oap-min-hits", "4", "--rgi-min-coverage", "95")
d = pd.read_csv("an_cut/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
assert d.at["sampleA", "arg_richness_args_oap"] < 5 and d.at["sampleA", "arg_richness_rgi"] <= 4, d.loc["sampleA"]
assert round(d.at["sampleA", "arg_detection_reads_args_oap"], 2) == 7.75, d.at["sampleA", "arg_detection_reads_args_oap"]
assert round(d.at["sampleA", "arg_detection_reads_rgi"], 2) == 19.97
v = pd.read_csv("an_cut/tables/diversity.tsv", sep="\t")
assert {"SARG subtypes with >= 4 read hits", "ARO terms with coverage >= 95 %"} <= set(v["counting_rule"]), set(v["counting_rule"])
# cutoffs of 100 %: no crash, a finite detection limit, and the curve's full-depth value is the richness
md, index = run("an_cut100", "--rgi-min-coverage", "100", "--kmarvel-min-coverage", "100")
d = pd.read_csv("an_cut100/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
c = pd.read_csv("an_cut100/tables/arg_rarefaction.tsv", sep="\t")
full = c[(c["sample"] == "sampleA") & (c["method"] == "rgi") & (c["read_fraction"] == 1)]["expected_richness"].iloc[0]
assert full == d.at["sampleA", "arg_richness_rgi"], (full, d.at["sampleA", "arg_richness_rgi"])
assert round(d.at["sampleA", "arg_detection_reads_rgi"], 2) == round(d.at["sampleA", "arg_detection_reads_kmarvel"], 2) == 46.05
r = subprocess.run([sys.executable, sys.argv[1], "--results", "an/results", "--outdir", "an_bad", "--no-excel", "--no-pdf",
                    "--min-arg-saturation", "1.5"], capture_output=True, text=True)
assert r.returncode != 0 and "--min-arg-saturation" in r.stdout + r.stderr, r.stdout + r.stderr
PYEOF
# out: K-MARVEL and RGI without ARGs-OAP's per-hit table. Only an ARGs-OAP ratio raises the Attention item (owner
# decision, roadmap Phase 35), so this run has none, and no text or figure says that a ratio was checked
check "depth: without ARGs-OAP no ratio is flagged, and the texts say so" py - <<'PYEOF'
import html, re
import pandas as pd
sd = pd.read_csv("out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
# ARGs-OAP ran without an argNorm table: its columns are there and blank (roadmap Phase 38a, RW2)
assert sd["arg_saturation_args_oap"].isna().all(), sd["arg_saturation_args_oap"]
assert sd[["arg_saturation_kmarvel", "arg_saturation_rgi"]].min().min() < 0.8, sd
md = open("out/README.md").read()
assert "with an ARG half-depth ratio below" not in md and "ARGs-OAP ratio is below" not in md
assert "the K-MARVEL and RGI ratios are model estimates and raise no Attention item." in md
guide = open("out/LLM_GUIDE.md").read()
assert "low_arg_saturation_samples: not evaluated (only the ARGs-OAP ratio is checked" in guide, guide[:1500]
page = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open("out/report/depth.html").read())))
assert "The K-MARVEL and RGI ratios therefore raise no Attention item." in page
assert "is listed under Attention" not in page and "ringed point" not in page and "provisional" not in page
assert "ARG sequencing depth" not in open("out/report/index.html").read()
fig = pd.read_csv("out/figures/arg_rarefaction_curves.csv")
assert not fig["below_cutoff"].astype(bool).any()
assert "half-depth ratio &lt;" not in open("out/figures/arg_rarefaction_curves.svg").read()
PYEOF
# merged directories whose methods ran on different samples (dj_out: K-MARVEL on sampleB, RGI on sampleA): a sample
# a method did not run on is blank, and each sample's values are those of the run with both samples (out)
check "depth: a merge gives each sample its own values; blank where the method did not run" py - <<'PYEOF'
import pandas as pd
m = pd.read_csv("dj_out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
o = pd.read_csv("out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
for k in ("richness", "saturation", "detection_reads"):
    assert pd.isna(m.at["sampleA", f"arg_{k}_kmarvel"]) and pd.isna(m.at["sampleB", f"arg_{k}_rgi"]), k
    for s, meth in (("sampleB", "kmarvel"), ("sampleA", "rgi")):
        a, b = m.at[s, f"arg_{k}_{meth}"], o.at[s, f"arg_{k}_{meth}"]
        assert (pd.isna(a) and pd.isna(b)) or a == b, (s, meth, k, a, b)
v = pd.read_csv("dj_out/tables/diversity.tsv", sep="\t")
assert set(zip(v["sample"], v["method"])) == {("sampleA", "sylph"), ("sampleA", "rgi"), ("sampleB", "kmarvel")}, v
vo = pd.read_csv("out/tables/diversity.tsv", sep="\t")
key = ["sample", "method"]
cols = ["richness", "shannon", "simpson", "hill_q1", "hill_q2", "pielou"]
both = v.merge(vo, on=key, suffixes=("", "_one"))
assert len(both) == 3
for c in cols:
    assert (both[c].eq(both[f"{c}_one"]) | (both[c].isna() & both[f"{c}_one"].isna())).all(), c
c = pd.read_csv("dj_out/tables/arg_rarefaction.tsv", sep="\t")
assert set(zip(c["sample"], c["method"])) == {("sampleA", "rgi"), ("sampleB", "kmarvel")}
PYEOF
# without Nonpareil and without a read-level ARG method there is no depth table, figure or section; diversity still
# has the profiler's rows
mkdir -p tax_only && cp -r run1/results tax_only/results
rm -rf tax_only/results/05_arg_prediction
check "depth: a taxonomy-only directory" \
    documented tax_only_out --results tax_only/results --min-clean-pairs 10000 --no-pdf
check "depth: taxonomy only gives the diversity table and nothing else of the section" py - <<'PYEOF'
import os
import pandas as pd
t = set(os.listdir("tax_only_out/tables"))
assert "diversity.tsv" in t and not {"sequencing_depth.tsv", "arg_rarefaction.tsv"} & t, sorted(t)
v = pd.read_csv("tax_only_out/tables/diversity.tsv", sep="\t")
assert set(v["method_kind"]) == {"taxonomy"} and set(v["method"]) == {"sylph"}
assert not os.path.exists("tax_only_out/report/depth.html")
assert not os.path.exists("tax_only_out/figures/arg_rarefaction_curves.png")
md = open("tax_only_out/README.md").read()
assert "--min-arg-saturation" not in md and "ARG sequencing depth (" not in md
PYEOF
# the read length of the coverage model is the sample's (fastp report); a metadata column named like an ordinary
# word (source, kind, unit, fraction) keeps its name in every table
mkdir -p rl && cp -r an/results rl/results
for s in sampleA sampleB; do
    mkdir -p "rl/results/01_quality_control/fastp/${s}"
    echo '{"summary": {"after_filtering": {"read1_mean_length": 100, "read2_mean_length": 100}}}' \
        > "rl/results/01_quality_control/fastp/${s}/${s}.fastp.json"
done
printf 'sample\tsource\tkind\tunit\tfraction\nsampleA\tgut\ta\tu1\t0.5\nsampleB\tsoil\tb\tu2\t0.1\n' > rl_meta.tsv
check "depth: summary with a fastp report and metadata columns named source / kind / unit / fraction" \
    documented rl_out --results rl/results --batch-labels an --metadata rl_meta.tsv --min-clean-pairs 10000 \
        --no-pdf --kmarvel-db "${AN}/card"
check "depth: the coverage rules use the sample's read length; ARGs-OAP's hit rule does not" py - <<'PYEOF'
import pandas as pd
d = pd.read_csv("rl_out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
o = pd.read_csv("an_out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
for m in ("kmarvel", "rgi"):
    assert abs(d.at["sampleA", f"arg_detection_reads_{m}"] - 1.5 * o.at["sampleA", f"arg_detection_reads_{m}"]) < 1e-9, m
assert d.at["sampleA", "arg_detection_reads_args_oap"] == o.at["sampleA", "arg_detection_reads_args_oap"]
assert d.at["sampleA", "arg_saturation_args_oap"] == o.at["sampleA", "arg_saturation_args_oap"]
assert [d.at["sampleA", f"arg_richness_{m}"] for m in ("kmarvel", "rgi", "args_oap")] == [2, 4, 5]
meta = ["source", "kind", "unit", "fraction"]
for name in ("samples_qc", "sequencing_depth", "diversity", "arg_rarefaction", "arg_long"):
    t = pd.read_csv(f"rl_out/tables/{name}.tsv", sep="\t")
    assert [c for c in t.columns if c in meta] == meta and not [c for c in t.columns if c.startswith("meta_")], (name, list(t.columns))
    assert set(t.loc[t["sample"] == "sampleA", "source"]) == {"gut"}, name
PYEOF
check "depth: QC only has none of the three tables" py - <<'PYEOF'
import os
t = set(os.listdir("qc/tables"))
assert not {"diversity.tsv", "sequencing_depth.tsv", "arg_rarefaction.tsv"} & t, sorted(t)
PYEOF

# ---- one report page per sample (roadmap Phase 34f, SP1): report/samples.html and report/samples/<sample>.html,
# HTML only; every value is a cell of a table, the Attention items are the run-level ones that name the sample
cat > site_check.py <<'PYEOF'
"""site_check.py <summary dir>...: every href and src of every page resolves, each against its own file's
directory, and stays inside the summary folder; every sample of samples_qc has a page the index links to."""
import csv, re, sys, urllib.parse
from pathlib import Path
for out in map(Path, sys.argv[1:]):
    site = out / "report"
    for p in sorted(site.rglob("*.html")):
        for u in re.findall(r'(?:href|src)="([^"]*)"', p.read_text()):
            if u.startswith(("#", "data:")):
                continue
            assert not re.match(r"[a-z]+:", u), (p, u)
            target = (p.parent / urllib.parse.unquote(u.split("#")[0])).resolve()
            assert target.exists(), f"{p}: {u} does not resolve"
            assert out.resolve() in target.parents, f"{p}: {u} leaves the summary folder"
    samples = [r["sample"] for r in csv.DictReader(open(out / "tables" / "samples_qc.tsv"), delimiter="\t")]
    pages = sorted((site / "samples").glob("*.html"))
    assert len(pages) == len(samples) == len({p.name.lower() for p in pages}), (out, len(pages), len(samples))
    index = (site / "samples.html").read_text()
    for p in pages:
        assert f'href="samples/{urllib.parse.quote(p.name)}"' in index, (out, p.name)
        text = p.read_text()
        assert 'href="../assets/site.css"' in text and 'href="../index.html"' in text, p
PYEOF
check "sample pages: one per sample, every link of every page resolves (QC only, ARG methods, two profilers, merges)" \
    py site_check.py out qc an_out two_out merged mixed_out
check "sample pages: the page shows the tables' values" py - <<'PYEOF'
import html, re
import pandas as pd
def page(d, s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(f"{d}/report/samples/{s}.html").read())))
a = page("an_out", "sampleA")
qc = pd.read_csv("an_out/tables/samples_qc.tsv", sep="\t").set_index("sample")
sd = pd.read_csv("an_out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
assert f"{int(qc.at['sampleA', 'clean_pairs']):,} clean read pairs" in a, a[:400]
for m in ("kmarvel", "rgi", "args_oap"):
    assert f"arg_richness_{m} {int(sd.at['sampleA', f'arg_richness_{m}'])} " in a, m
    ratio = sd.at["sampleA", f"arg_saturation_{m}"]
    assert f"arg_saturation_{m} {float(format(ratio, '.3g')):.3g} " in a, m
al = pd.read_csv("an_out/tables/arg_long.tsv", sep="\t")
t1 = al[(al["sample"] == "sampleA") & (al["tier"] == 1)]
assert len(t1) and all(g in a for g in t1["gene"]), list(t1["gene"])
# tier 1 rows come before the others
first = a.index("Resistance genes (read level)")
assert all(a.index(f" 1 {c} ", first) < a.index(" 2 ", first) for c in set(t1["category"]))
tx = pd.read_csv("out/tables/taxonomy_long.tsv", sep="\t")
top = tx[tx["sample"] == "sampleA"].sort_values("relative_abundance", ascending=False).iloc[0]["Species"]
o = page("out", "sampleA")
assert top in o and "most abundant taxa" in o
# the two graphics are inline: no file per sample in figures/
raw = open("an_out/report/samples/sampleA.html").read()
assert raw.count("<svg") == 2 and "<img" not in raw and "<script" not in raw.split("<main>")[1].split("</main>")[0]
import os
assert not [f for f in os.listdir("an_out/figures") if "sampleA" in f]
PYEOF
check "sample pages: sample names in the tables link to the pages; the PDF has no sample part" py - <<'PYEOF'
import glob, json, re
index = open("an_out/report/index.html").read()
assert '<a href="samples/sampleA.html">sampleA</a>' in index and '<a href="samples.html"' in index
assert '<a href="samples/sampleA.html">sampleA</a>' in open("an_out/report/depth.html").read()
# cells only: a header or a list of samples inside a cell is not linked
for p in glob.glob("an_out/report/*.html"):
    for cell in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", open(p).read()):
        if "samples/" in cell:
            assert re.fullmatch(r'<a href="samples/[^"]+">[^<]+</a>', cell), (p, cell)
PYEOF
check "sample pages: the Attention items of a page are those that name the sample" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
import pandas as pd
import results_summary as rs
named = []
flags = rs.attention_flags(None, None, ["A1"], low_coverage_samples=["A10", "A1"], min_coverage=0.6, named=named)
assert len(flags) == len(named) == 2 and named == [["A1"], ["A10", "A1"]], named
# every kind of finding gives its sample list, in the order of the findings
every = []
t1 = pd.DataFrame({"sample": ["A10", "A1", "A10"], "gene": ["vanA", "vanA", "mecA"]})
many = rs.attention_flags(t1, None, ["A1"], low_coverage_samples=["A10"], min_coverage=0.6,
                          empty_asm=[("asmX", ["A1", "A10"], 1000)],
                          dropped_profilers=[{"profiler": "kraken2", "labels": ["a", "b"]}],
                          arg_depth={"low": {"args_oap": ["A10"]}, "threshold": 0.8}, named=every)
assert [k for k, _, _ in many] == ["tier1", "tier1", "low_depth", "low_coverage", "low_arg_saturation",
                                   "empty_assembly", "profiler_left_out"], many
assert every == [["A10"], ["A10", "A1"], ["A1"], ["A10"], ["A10"], ["A1", "A10"], []], every
assert all(all(s in text for s in names) for (_, text, _), names in zip(many, every))
import summary_samples as ss
qc = pd.DataFrame({"sample": ["A1", "A10"], "batch": ["b", "b"], "clean_pairs": [5, 50000], "low_depth": [True, False]})
ctx = {"tables": {"samples_qc": (qc, False)}, "order": ["A1", "A10"], "key_meta": [], "meta_cols": [],
       "summary": {"attention": flags, "attention_samples": named}}
index, entries = ss.sample_pages(ctx, {"overview": "index.html", "depth": "depth.html"}, str,
                                 {"low_depth": "Depth", "low_coverage": "Sequencing coverage (Nonpareil)"},
                                 {"qc": "overview", "depth": "depth"})
got = {e["sample"]: [(a["kind"], a["page"]) for a in e["attention"]] for e in entries}
assert got == {"A1": [("low_depth", "index.html"), ("low_coverage", "depth.html")],
               "A10": [("low_coverage", "depth.html")]}, got
assert [r[-1] for r in index["rows"]] == ["2", "1"]
try:  # a finding without its sample list is an error, not a shift of the later ones
    ss.sample_pages(dict(ctx, summary={"attention": flags, "attention_samples": named[:1]}),
                    {"overview": "index.html"}, str, {}, {})
    raise SystemExit("no error for unequal Attention lists")
except ValueError:
    pass
PYEOF
check "sample pages: 'not run' only where the method did not run (primary method absent, ARGs-OAP not normalised)" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
import numpy as np
import pandas as pd
import summary_samples as ss
nan = np.nan
# r1: RGI ran and found nothing where K-MARVEL (the primary method) did not run; ARGs-OAP ran, found no 16S or
# cell (not normalised) and no subtype. r2: none of them ran. r3: genes of both kinds
qc = pd.DataFrame({"sample": ["r1", "r2", "r3"], "batch": ["b", "c", "c"], "clean_pairs": [50000] * 3,
                   "low_depth": [False] * 3, "arg_status": ["NA_not_run", "NA_not_run", "ok"],
                   "args_oap_n16S": [0.0, nan, 5.0], "args_oap_ncell": [0.0, nan, 2.0],
                   "sarg_n_subtypes": [nan, nan, 1]})
sd = pd.DataFrame({"sample": ["r1", "r2", "r3"], "batch": ["b", "c", "c"], "clean_pairs": [50000] * 3,
                   "arg_richness_kmarvel": [nan, nan, 1], "arg_saturation_kmarvel": [nan, nan, 1.0],
                   "arg_detection_reads_kmarvel": [nan, nan, 15.4],
                   "arg_richness_rgi": [0, nan, nan], "arg_saturation_rgi": [nan] * 3,
                   "arg_detection_reads_rgi": [10.7, nan, nan]})
arg = pd.DataFrame({"sample": ["r3"], "method": ["kmarvel"], "tier": [1], "gene": ["vanA"], "rpkm": [2.0]})
sarg = pd.DataFrame({"sample": ["r3"], "sarg_type": ["x"], "sarg_subtype": ["x__y"], "read_count": [4.0],
                     "copies_per_cell": [0.5]})
ctx = {"tables": {"samples_qc": (qc, False), "sequencing_depth": (sd, False), "arg_long": (arg, False),
                  "arg_sarg_long": (sarg, False)},
       "order": ["r1", "r2", "r3"], "key_meta": [], "meta_cols": [], "summary": {}}
_, entries = ss.sample_pages(ctx, {"overview": "index.html"}, str, {}, {})
got = {e["sample"]: {b["id"]: (b["not_run"], len(b["rows"])) for b in e["blocks"] if b["id"] in ("args", "sarg")}
       for e in entries}
assert got == {"r1": {"args": (False, 0), "sarg": (False, 0)}, "r2": {"args": (True, 0), "sarg": (True, 0)},
               "r3": {"args": (False, 1), "sarg": (False, 1)}}, got
depth = {e["sample"]: dict(next(b for b in e["blocks"] if b["id"] == "depth")["rows"]) for e in entries}
assert depth["r1"]["arg_richness_kmarvel"] == "not run" and depth["r1"]["arg_richness_rgi"] in ("0", "0.0")
PYEOF
check "sample pages: file names keep the id as text, escape other characters and never collide" py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
import summary_samples as ss
ids = ["001", "1e5", "NA", "True", "a.b-c_d", "A1", "a1", "index", "x/y", "a b", "..", "é"]
f = ss.sample_files(ids)
assert [f[i] for i in ids[:5]] == ["001.html", "1e5.html", "NA.html", "True.html", "a.b-c_d.html"], f
assert f["A1"] == "A1.html" and f["a1"] == "a1~2.html" and f["index"] == "index.html"
assert f["x/y"] == "x%2Fy.html" and f["a b"] == "a%20b.html" and f[".."] == "%2E%2E.html" and f["é"] == "%C3%A9.html"
assert len({v.lower() for v in f.values()}) == len(ids)
assert ss.href(f["x/y"]) == "x%252Fy.html"
PYEOF
mkdir -p ids/results/01_quality_control/summary
printf 'Id,Raw reads,Fastp,Clean reads (contaminants removed)\n001,130000,124000,120000\n1e5,130000,124000,120000\nNA,130000,124000,120000\nA1,130000,124000,120000\na1,5000,4400,4000\nindex,130000,124000,120000\n' \
    > ids/results/01_quality_control/summary/Reads_report.csv
check "sample pages: ids that read as numbers or missing values, ids differing by case, a sample named index" \
    py "${SUMMARY}" --results ids/results --outdir ids_out --no-excel --no-pdf
check "sample pages: those ids each have their page and every link resolves" py - <<'PYEOF'
import os, subprocess, sys
assert sorted(os.listdir("ids_out/report/samples")) == ["001.html", "1e5.html", "A1.html", "NA.html", "a1~2.html", "index.html"]
assert '<a href="samples/a1~2.html">a1</a>' in open("ids_out/report/index.html").read()
assert "<h1>a1</h1>" in open("ids_out/report/samples/a1~2.html").read()
subprocess.run([sys.executable, "site_check.py", "ids_out"], check=True)
PYEOF
check "sample pages: a method or profiler that did not run on the sample says so; QC only has the reads block" py - <<'PYEOF'
import html, re
import pandas as pd
def page(path):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(path).read())))
sd = pd.read_csv("mixed_out/tables/sequencing_depth.tsv", sep="\t").set_index("sample")
no_rgi = [s for s in sd.index if pd.isna(sd.at[s, "arg_richness_rgi"])]
with_rgi = [s for s in sd.index if pd.notna(sd.at[s, "arg_richness_rgi"])]
assert no_rgi and with_rgi, sd
for s in no_rgi:
    p = page(f"mixed_out/report/samples/{s}.html")
    assert "arg_richness_rgi not run" in p and "arg_saturation_rgi" not in p, s
for s in with_rgi:
    p = page(f"mixed_out/report/samples/{s}.html")
    assert "arg_richness_rgi not run" not in p and "arg_saturation_rgi" in p, s
q = open("qc/report/samples/sampleA.html").read()
assert re.findall(r'<h2 id="([^"]+)"', q) == ["reads"], re.findall(r'<h2 id="([^"]+)"', q)
# sampleB has no sylph genome, so the tables hold no profile of it: the block says so, with no table
b = page("out/report/samples/sampleB.html")
assert "Taxonomy: most abundant taxa No profile of this sample" in b and "watchlist taxa detected" not in b, b[:600]
assert "Taxonomy: most abundant taxa No profile" not in page("out/report/samples/sampleA.html")
PYEOF
check "sample pages: two profilers give a block per profiler, each linking to its section" py - <<'PYEOF'
import re
t = open("two_out/report/samples/sampleA.html").read()
ids = re.findall(r'<h2 id="([^"]+)"', t)
assert "taxonomy" in ids and "taxonomy_kraken2" in ids and ids.index("taxonomy") < ids.index("taxonomy_kraken2"), ids
assert 'href="../taxonomy.html"' in t and 'href="../taxonomy_kraken2.html"' in t
assert "Taxonomy (sylph): most abundant taxa" in t and "Taxonomy (kraken2): most abundant taxa" in t
one = open("one_out/report/samples/sampleA.html").read()
assert "Taxonomy: most abundant taxa" in one and "taxonomy_kraken2" not in one
PYEOF
check "sample pages: README and LLM guide describe them" py - <<'PYEOF'
readme, guide = open("out/README.md").read(), open("out/LLM_GUIDE.md").read()
assert "report/samples.html" in readme and "report/samples/" in readme, "README"
assert "report/samples/" in guide, "LLM guide"
PYEOF
check "sample pages: none in the PDF's data; the PDF templates skip the index and name the pages" py - "${REPO_DIR}/bin" "${REPO_DIR}/assets/report/typst" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
import summary_pdf
model = {"run": {}, "samples": [{"sample": "x"}],
         "sections": [{"id": "overview", "figures": {}, "tables": {}}, {"id": "samples", "figures": {}, "tables": {}}]}
view = summary_pdf.pdf_view(model)
assert "samples" not in view and [s["id"] for s in view["sections"]] == ["overview"], view
assert 'raw("report/samples.html")' in open(f"{sys.argv[2]}/overview.typ").read()
assert 's.id == "samples"' in open(f"{sys.argv[2]}/report.typ").read()
PYEOF

# ---- the report section "Metal and biocide resistance" (roadmap Phase 36d, MR5): each part only for a level that
# ran, the two compound figures, the sample page blocks, README / LLM_GUIDE; nothing of it without the flags
cp -r st_asm_mbm st_all3
add_metal_biocide_reads st_all3/results not_normalised
{
    # an acid-resistance gene PanRes classes as biocide, and a multidrug pump with two drug classes
    printf 'sampleA\tPAN50\tgadA\tbiocide\t0\tAcid\t3\t0.8\t0.2\t0.08\n'
    printf 'sampleA\tPAN60\tacrB\tbiocide\t1\tDisinfecting_Agents_And_Antiseptics;Tetracycline;Beta_Lactam\t5\t1.2\t0.3\t0.12\n'
} >> st_all3/results/05_arg_prediction/read_level/metal_biocide_summary/metal_biocide_read_genes.tsv
check "metal / biocide report: the three levels: summary" \
    documented st_all3_out --results st_all3/results --batch-labels st_asm --min-clean-pairs 10000
poppler pdftotext -layout st_all3_out/results_summary.pdf st_all3_out/results_summary.txt
cat > mb_page.py <<'PYEOF'
import html, re
def page(path):
    """A report page as text, without the scripts of its interactive figures."""
    s = re.sub(r"<script>.*?</script>", " ", open(path).read(), flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(s)))
PYEOF
check "metal / biocide report: the section's three parts, its numbers and the documents" py - <<'PYEOF'
import glob, os, re
import pandas as pd
from mb_page import page
p = page("st_all3_out/report/metal_biocide.html")
for part in ("In the reads", "On the contigs", "In the MAGs", "Mobile context"):
    assert part in p, part
assert "reported in the reads, on the contigs and per MAG" in p
assert "The stage ran on 2 of 2 samples. 1 sample has reads on these proteins and a cell estimate; 1 sample could " \
       "not be normalised by ARGs-OAP" in p, p[:1500]
assert "6 PanRes proteins have reads in some sample ( Figure" in p
assert "PanRes classes acid-resistance genes" in p
assert "3 genes in 1 assembly: 2 metal and 2 biocide" in p
assert "Found by both sources: 1; by AMRFinderPlus only: 0; by the PanRes search only: 2" in p
assert "Bins: 2 of the 3 genes are on a contig of a refined bin" in p
assert "2 genes on a plasmid contig, 0 on a virus contig, 1 on a chromosome contig." in p
assert "Integrons (IntegronFinder): 1 gene in an integron (1 complete): merA." in p
assert "2 genes on a contig with an IS element, 2 within 5 kb of one" in p
assert "1 gene is on a contig that also carries an ARG gene and is not called an ARG by any tool" in p
# the identity bands are per class (a metal+biocide protein is in both rows), never added over the classes
b = pd.read_csv("st_all3_out/tables/metal_biocide_contig_identity.tsv", sep="\t")
n = {(c, k): int(v) for (c, k), v in b.groupby(["class", "identity_band"])["genes"].sum().items()}
for c in ("metal", "biocide"):
    text = f"{c}: {n.get((c, '>=90'), 0)} at 90 % or more, {n.get((c, '70-90'), 0)} at 70-90 % and " \
           f"{n.get((c, '50-70'), 0)} at 50-70 %"
    assert text in p, text
assert "per class (a metal+biocide protein counts in both)" in p
assert "3 genes in 1 of the 2 MAGs of the assemblies where the stage ran" in p
assert "1 gene of the contig table is on an unbinned contig and appears in the contig table only" in p
assert not re.search(r"\(\s*[,)]|,\s*\)", p), "an empty reference"
# figure and table numbers are unique over the report
figs = [n for f in glob.glob("st_all3_out/report/*.html") for n in re.findall(r'id="fig-(\d+)"', open(f).read())]
tabs = [n for f in glob.glob("st_all3_out/report/*.html") for n in re.findall(r'id="tab-(\d+)"', open(f).read())]
assert len(figs) == len(set(figs)) and len(tabs) == len(set(tabs)), (figs, tabs)
# the section sits after the bin ARG section in the navigation
nav = open("st_all3_out/report/index.html").read()
assert nav.index("bin_args.html") < nav.index("metal_biocide.html") < nav.index("contig_functional.html")
md, guide = open("st_all3_out/README.md").read(), open("st_all3_out/LLM_GUIDE.md").read()
assert "## Metal and biocide resistance" in md and "- MAGs: 3 genes in 1 MAG (" in md
assert "- Contigs: 3 genes in 1 assembly (" in md, md
assert re.search(r"\(all \d+ rows of metal_biocide_read_long\)", p), "the read genes caption"
assert "the first 50 of" not in p
for recipe in ("Metal / biocide resistance genes of a sample (reads)", "Metal / biocide genes on plasmids",
               "Which genomes carry metal / biocide genes", "Metal / biocide genes by compound"):
    assert recipe in guide, recipe
for key in ("metal_biocide_read_heatmap", "metal_biocide_contig_heatmap"):
    assert f"figures/{key}.png" in guide and f"figures/{key}.*" in md, key
    for ext in ("svg", "pdf", "png", "csv"):
        assert os.path.exists(f"st_all3_out/figures/{key}.{ext}"), (key, ext)
here = os.getcwd()
for f in ["st_all3_out/README.md", "st_all3_out/LLM_GUIDE.md"] + glob.glob("st_all3_out/report/**/*.html", recursive=True):
    assert here not in open(f).read(), f"{f}: a local path"
pdf = re.sub(r"\s+", " ", open("st_all3_out/results_summary.txt").read())
for text in ("Metal and biocide resistance", "In the reads", "On the contigs", "In the MAGs",
             "1 gene in an integron (1 complete): merA"):
    assert text in pdf, text
# no Attention item
assert "biocide" not in md.split("## Attention")[1].split("\n## ")[0] if "## Attention" in md else True
PYEOF
check "metal / biocide report: the compound rows (a gene under each compound, no drug class, Acid shown)" py - <<'PYEOF'
import pandas as pd
r = pd.read_csv("st_all3_out/figures/metal_biocide_read_heatmap.csv")
a = r[r["sample"] == "sampleA"].set_index("compound")["copies_per_cell"]
# qacE 0.25 + czcA 0.5 (AMRFinderPlus's and PanRes's names of the quaternary ammonium compounds are one row)
assert abs(a["Quaternary ammonium compounds"] - 0.75) < 1e-9, a
assert abs(a["Mercury"] - 0.85) < 1e-9 and abs(a["Cadmium"] - 0.5) < 1e-9 and abs(a["Zinc"] - 0.5) < 1e-9, a
assert abs(a["Acid"] - 0.2) < 1e-9 and abs(a["Disinfecting agents and antiseptics"] - 0.3) < 1e-9, a
assert not {"Tetracycline", "Beta lactam"} & set(r["compound"]), set(r["compound"])
groups = r.drop_duplicates("compound").set_index("compound")["row_group"]
assert groups["Mercury"] == "metal" and groups["Acid"] == "biocide", groups
# metals first, each group by its highest value
assert list(r["compound"].drop_duplicates()) == ["Mercury", "Cadmium", "Zinc", "Quaternary ammonium compounds",
                                                 "Disinfecting agents and antiseptics", "Acid"], r["compound"]
# hatched: the sample ARGs-OAP could not normalise
assert set(r.loc[r["hatched"], "sample"]) == {"sampleB"}, r
c = pd.read_csv("st_all3_out/figures/metal_biocide_contig_heatmap.csv")
assert dict(zip(c["compound"], c["genes"])) == {"Mercury": 1.0, "Selenium": 1.0, "Peroxide": 1.0,
                                                "Disinfecting agents and antiseptics": 1.0}, c
assert set(c["sample"]) == {"sampleA"} and not c["hatched"].any()
PYEOF
check "metal / biocide report: the sample page blocks (totals, status, genes; the not-normalised sample says so)" py - <<'PYEOF'
from mb_page import page
a, b = page("st_all3_out/report/samples/sampleA.html"), page("st_all3_out/report/samples/sampleB.html")
assert "Metal and biocide resistance (read level) samples_qc column value metal_copies_per_cell 1.35 " \
       "biocide_copies_per_cell 1.25 " in a, a[a.index("Metal and biocide resistance (read level)"):][:400]
assert "metal_biocide_read_status ok" in a
assert "Metal and biocide resistance genes gene panres_id class compound hits copies_per_cell copies_per_16S " \
       "merA PAN10 metal Mercury 12 0.75 0.3" in a
assert "metal_biocide_read_status not_normalised ARGs-OAP had no 16S or no cell estimate for this sample" in b
assert "Metal and biocide resistance genes gene" not in b
assert 'href="../metal_biocide.html"' in open("st_all3_out/report/samples/sampleA.html").read()
PYEOF
check "metal / biocide report: reads alone: only that part, a no-hit sample is not hatched, no acid paragraph" py - <<'PYEOF'
import os
import pandas as pd
from mb_page import page
p = page("mbr_out/report/metal_biocide.html")
assert "In the reads" in p and "On the contigs" not in p and "In the MAGs" not in p
assert "reported in the reads. They are kept apart" in p
assert "1 sample has no read on them" in p and "acid-resistance" not in p
assert "AMRFinderPlus" not in p
r = pd.read_csv("mbr_out/figures/metal_biocide_read_heatmap.csv")
assert not r["hatched"].any(), r
assert not os.path.exists("mbr_out/figures/metal_biocide_contig_heatmap.svg")
b = page("mbr_out/report/samples/sampleB.html")
assert "metal_copies_per_cell 0 biocide_copies_per_cell 0" in b and "metal_biocide_read_status no_hit" in b
PYEOF
check "metal / biocide report: contigs alone, no other tool: 'did not run' for geNomad, IntegronFinder and ISEScan" py - <<'PYEOF'
from mb_page import page
p = page("mb_core_out/report/metal_biocide.html")
assert "On the contigs" in p and "In the reads" not in p and "In the MAGs" not in p
for text in ("Bins: no bin labels in this run", "geNomad did not run", "IntegronFinder did not run, so it is not "
             "known whether any of these genes is in an integron", "Insertion sequences: ISEScan did not run"):
    assert text in p, text
assert "Metal and biocide resistance (read level)" not in page("mb_core_out/report/samples/sampleA.html")
PYEOF
cp -r st_all3 st_all3_noint
py - <<'PYEOF'
import pandas as pd
f = "st_all3_noint/results/05_arg_prediction/contig_level/summary/Contig_metal_biocide_genes.tsv"
d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
d[["integron_id", "integron_type"]] = ""
d.to_csv(f, sep="\t", index=False)
PYEOF
check "metal / biocide report: IntegronFinder ran and no gene is in an integron: summary" \
    documented st_all3_noint_out --results st_all3_noint/results --batch-labels st_asm --min-clean-pairs 10000
check "metal / biocide report: 'ran and none' is not 'did not run'" py - <<'PYEOF'
from mb_page import page
p = page("st_all3_noint_out/report/metal_biocide.html")
assert "Integrons (IntegronFinder): it ran, and none of these genes is in an integron it reported." in p
assert "IntegronFinder did not run" not in p and "in an integron (" not in p
PYEOF
check "metal / biocide report: merged with a results directory without the stages: summary" \
    documented st_all3_merge --results st_all3/results st_co --batch-labels asm co --min-clean-pairs 10000
check "metal / biocide report: the merge says where the stages ran; the other batch's samples read 'not run'" py - <<'PYEOF'
import pandas as pd
from mb_page import page
p = page("st_all3_merge/report/metal_biocide.html")
qc = pd.read_csv("st_all3_merge/tables/samples_qc.tsv", sep="\t", dtype=str, keep_default_na=False)
other = list(qc.loc[qc["batch"] == "co", "sample"])
assert other, qc
assert f"The stage ran on 2 of {len(qc)} samples." in p
assert "3 genes in 1 assembly in the results directories where the stage ran" in p
r = pd.read_csv("st_all3_merge/figures/metal_biocide_read_heatmap.csv")
assert set(r.loc[r["hatched"], "sample"]) == {"sampleB"} | set(other), r
o = page(f"st_all3_merge/report/samples/{other[0]}.html")
at = o.index("Metal and biocide resistance (read level)")
assert "Not run in this sample's results directory." in o[at:at + 200], o[at:at + 300]
PYEOF
cp -r st_co st_co_core
add_metal_biocide st_co_core coassembly core
check "metal / biocide report: merged with a directory whose contig stage had no bins, integrons or IS: summary" \
    documented st_all3_ctx --results st_all3/results st_co_core --batch-labels asm core \
    --min-clean-pairs 10000
check "metal / biocide report: a tool that did not run in one directory is named, its genes not counted as none" py - <<'PYEOF'
import pandas as pd
from mb_page import page
p = page("st_all3_ctx/report/metal_biocide.html")
c = pd.read_csv("st_all3_ctx/tables/metal_biocide_contig.tsv", sep="\t", dtype=str, keep_default_na=False)
k = int((c["batch"] == "core").sum())
assert k, c
genes = f"{k} gene{'' if k == 1 else 's'} of that directory {'is' if k == 1 else 'are'} not counted here."
assert f"Bins: 2 of the 3 genes are on a contig of a refined bin. Bin labelling did not run in core: {genes}" in p, p
assert f"IntegronFinder did not run in core: {genes}" in p
assert f"ISEScan did not run in core: {genes}" in p
assert "1 gene of the contig table is on an unbinned contig" in p
PYEOF
cp -r st_all3 st_mag_only
rm st_mag_only/results/05_arg_prediction/contig_level/summary/Contig_metal_biocide_*.tsv
rm -r st_mag_only/results/05_arg_prediction/read_level/metal_biocide_summary
check "metal / biocide report: a directory with the MAG table alone gives a summary, not an error" \
    documented st_mag_only_out --results st_mag_only/results --batch-labels st_asm --min-clean-pairs 10000
check "metal / biocide report: compound groups (a metal gene's AMRFinderPlus class, chromate with chromium)" \
    py - "${REPO_DIR}/bin" <<'PYEOF'
import sys
sys.path.insert(0, sys.argv[1])
from summary_metal_biocide import gene_compounds
assert gene_compounds("Chromate", "metal") == [("Chromium", "metal")]
assert gene_compounds("Efflux", "biocide") == [("Efflux", "biocide")]
assert gene_compounds("Unlisted_Name", "metal") == [("Unlisted_Name", "metal")]
assert gene_compounds("Copper;Peroxide", "metal+biocide") == [("Copper", "metal"), ("Peroxide", "biocide")]
assert gene_compounds("Copper;Tetracycline", "biocide") == [("Copper", "metal")]
PYEOF
check "metal / biocide report: a compound name of a metal-only and a biocide-only gene is two rows, in either order" \
    py - "${REPO_DIR}/bin" <<'PYEOF'
# roadmap Phase 38a, RW4 (review W5-04; owner 2026-12-21): rows keyed on compound and group, so the group shown
# does not depend on which gene comes first
import sys
sys.path.insert(0, sys.argv[1])
import pandas as pd
from summary_metal_biocide import compound_matrix
genes = pd.DataFrame({"compound": ["Fluoride", "Fluoride", "Copper"], "class": ["metal", "biocide", "metal"],
                      "sample": ["s1", "s1", "s2"], "value": [1.0, 2.0, 3.0]})
for df in (genes, genes.iloc[[1, 0, 2]]):
    mat, groups = compound_matrix(df, "sample", "value")
    assert list(mat.index) == ["Copper", "Fluoride (metal genes)", "Fluoride (biocide genes)"] and \
        groups == ["metal", "metal", "biocide"], (mat, groups)
    assert mat.fillna(0).values.tolist() == [[0.0, 3.0], [1.0, 0.0], [2.0, 0.0]], mat
PYEOF
# the same name in both groups in a figure: merA (metal only) and sodB (metal+biocide) carry Peroxide, a name outside
# METALS, so it is a metal row for one and a biocide row for the other; each row keeps its group in the figure data
cp -r run1_mb run1_mb_both
sed -i 's/\tmetal\t0\tMercury\t/\tmetal\t0\tPeroxide\t/' run1_mb_both/results/05_arg_prediction/contig_level/summary/Contig_metal_biocide_genes.tsv
check "metal / biocide report: a compound in both groups" \
    py "${SUMMARY}" --results run1_mb_both/results --outdir mb_both_out --min-clean-pairs 10000 --no-excel --no-pdf
check "metal / biocide report: a compound in both groups is two labelled rows of the figure, each in its group" py - <<'PYEOF'
import pandas as pd
f = pd.read_csv("mb_both_out/figures/metal_biocide_contig_heatmap.csv", dtype=str, keep_default_na=False)
rows = f.drop_duplicates("compound").set_index("compound")["row_group"].to_dict()
assert str(rows.get("Peroxide (metal genes)")).lower() == "metal" and str(rows.get("Peroxide (biocide genes)")).lower() == "biocide", rows
PYEOF
check "metal / biocide report: every link of the pages resolves" \
    py site_check.py st_all3_out st_all3_merge mbr_out mb_core_out
check "metal / biocide report: nothing of it without the flags" py - <<'PYEOF'
import glob, os
assert not os.path.exists("docs_plain_out/report/metal_biocide.html")
assert not glob.glob("docs_plain_out/figures/metal_biocide_*")
for f in glob.glob("docs_plain_out/report/**/*.html", recursive=True):
    assert "metal_biocide.html" not in open(f).read(), f
assert "## Metal and biocide resistance" not in open("docs_plain_out/README.md").read()
assert "Metal / biocide" not in open("docs_plain_out/LLM_GUIDE.md").read()
PYEOF

# summary and report text (roadmap Phase 38a, RW6; review W5-02, W5-06, W5-07, W5-08, W5-10, W5-11)
py "${SUMMARY}" --help > summary_help.txt 2>&1 || true
check "text: the read-pairs exceptions, the depth pointers, no measured bounds, units of the detection limits" \
    py - "${REPO_DIR}/bin" <<'PYEOF'
import glob, html, re, sys
sys.path.insert(0, sys.argv[1])
from summary_docs import NOT_READ_COUNTS, SINGLE_READ_COLUMNS, SINGLE_READ_SCALE
def text(p):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.unescape(open(p).read())))
# W5-02: one list, in the README / LLM guide units and pitfalls and in the report's methods and caveats
for col, out in (("read_hits (arg_sarg_card)", "out"), ("args_oap_read_hits", "out"),
                 ("arg_detection_reads_rgi", "out"), ("arg_detection_reads_args_oap", "out"),
                 ("hits (metal_biocide_read_long)", "mbr_out"), ("motus_count", "mo1_out")):
    assert any(col in x for x in SINGLE_READ_COLUMNS + SINGLE_READ_SCALE + NOT_READ_COUNTS), col
    for f in (f"{out}/README.md", f"{out}/LLM_GUIDE.md", f"{out}/report/methods.html"):
        assert col in text(f), (col, f)
# named in the units and pitfall lines only where the stage ran (the catalog's stage list names every stage)
for f in ("out/README.md", "out/LLM_GUIDE.md"):
    units = [l for l in open(f).read().splitlines() if "count single reads" in l]
    assert units, f
    for col in ("motus_count", "metal_biocide_read_long"):
        assert not any(col in l for l in units), (col, f)
# W5-06: the ARG load pointer names what the run has: K-MARVEL / RGI and ARGs-OAP (out); ARGs-OAP alone (an_only_out)
d = text("out/report/depth.html")
assert "ARG load is in samples_qc (acquired_rpkm, sarg_copies_per_cell)" in d, d[:300]
a = text("an_only_out/report/depth.html")
assert "ARG load is in samples_qc (sarg_copies_per_cell)" in a and "acquired_rpkm" not in a
# W5-10: K-MARVEL's detection limit is in supporting read pairs, RGI's in mapped reads
assert "supporting read pairs to reach the coverage cutoff" in d and "mapped reads to reach the coverage cutoff" in d
# W5-07: no measured bound on unnamed samples in any generated text
for f in glob.glob("*_out/README.md") + glob.glob("*_out/LLM_GUIDE.md") + glob.glob("*_out/report/*.html") + \
        ["out/README.md", "out/LLM_GUIDE.md"] + glob.glob("out/report/*.html"):
    t = text(f)
    for bound in ("within about 8 %", "off by up to", "0.63 predicted", "2.8 % of the biocide", "three metagenomes",
                  "1,800 on a 2 M-pair"):
        assert bound not in t, (bound, f)
# W5-08: in a merged summary a blank context column can mean the tool did not run for that batch
assert "a blank in a present column can also mean the tool did not run for that batch" in text("mb_merge_out/LLM_GUIDE.md")
# W5-11: --help names the inputs added since Phase 27b
h = open("summary_help.txt").read()
for path in ("args_oap/argnorm/", "deeparg.argnorm.tsv", "amrfinderplus.argnorm.tsv", "integronfinder,isescan",
             "metal_biocide_read_{genes,cells}.tsv", "Contig_metal_biocide_{genes,identity_bands}.tsv",
             "Mag_metal_biocide_genes.tsv", "taxonomic_profilers.tsv", "Reads_report_taxonomy_<profiler>.csv"):
    assert path in h, path
PYEOF

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
