#!/bin/bash
#
# What the results summary's figures and report pages show (roadmap Phase 45a):
# the defects a check of the tables does not see.
#   - figures: text inside the figure, labels that do not overlap, counts that
#     are readable, no table codes (mutation_dependent) as labels
#   - report tables: the sample metadata only as the grouping columns, one row
#     per gene in the tier 2 table, no ARG method cut from the PDF's depth table
#   - report text: "1 gene", not "1 genes", in the HTML and the PDF; no
#     semicolon lost after a Typst expression; the PDF's contents on its first
#     page and no table cell printed over the next one
#   - the module's stage file layout: every co-assembly group is found in a
#     long coassembly_groups.tsv
#
# Python runs inside the image pinned in modules/local/results_summary/main.nf.
# BB_REPO=<checkout>: test that checkout's bin/ and assets/ instead of this
# one's (to see a check fail on an older version).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
CODE_DIR="$( cd "${BB_REPO:-${REPO_DIR}}" && pwd )"

TMP_DIR=$(mktemp -d)
trap 'rm -rf "${TMP_DIR}"' EXIT

SUMMARY_IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" \
    "${REPO_DIR}/modules/local/results_summary/main.nf" | tr -d "'" | head -1)
py() {
    docker run --rm -i -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
        -e XDG_CACHE_HOME=/tmp -e PYTHONPATH="${CODE_DIR}/bin" -e CODE_DIR="${CODE_DIR}" \
        -v "${REPO_DIR}:${REPO_DIR}:ro" -v "${CODE_DIR}:${CODE_DIR}:ro" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" \
        "${SUMMARY_IMG}" python3 "$@"
}

PASS=0
FAIL=0
# The checks of one part do not depend on each other and run side by side, each in its own container:
#   queue <description> <<'PYEOF'   a Python script (from stdin), started in the background
#   start <description> <command>   a command, started in the background
#   join                            wait for the part and report it, in order
DESC=() PID=() N=0
start() {
    DESC[N]="$1"
    shift
    "$@" > "check${N}.log" 2>&1 &
    PID[N]=$!
    N=$((N + 1))
}
queue() {
    cat > "check${N}.py"
    start "$1" py "check${N}.py"
}
join() {
    local i
    for i in "${!PID[@]}"; do
        if wait "${PID[i]}"; then
            echo "✓ ${DESC[i]}"
            PASS=$((PASS + 1))
        else
            sed 's/^/  | /' "check${i}.log"
            echo "✗ ${DESC[i]}"
            FAIL=$((FAIL + 1))
        fi
    done
    PID=()
}
POPPLER_IMG=community.wave.seqera.io/library/poppler:26.10.0--96c1e0f2336a684e
poppler() {
    docker run --rm -i -u "$(id -u):$(id -g)" -v "${TMP_DIR}:${TMP_DIR}" -w "$(pwd)" "${POPPLER_IMG}" "$@"
}

echo "=== summary report pages test suite ==="
echo "image: ${SUMMARY_IMG}"
cd "${TMP_DIR}"

# ---- figures: drawn with the scripts' own functions, and their text measured before they are written
cat > figs.py <<'PYEOF'
from pathlib import Path
import pandas as pd
import figure_style as fs
import summary_figures as sf

drawn = {}


def keep(fig, outdir, key, source=None, formats=()):
    drawn[key] = (fig, source)


fs.save = keep
fw = sf.FigureWriter(Path("."), 1_000_000)


def texts(fig):
    """[(text, box in pixels, Text)] of every visible text of a figure, as it is laid out when saved."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    import matplotlib.text as mt
    off = set()  # labels of ticks beyond the axis limits: matplotlib keeps them and does not draw them
    for axis in (x for ax in fig.axes for x in (ax.xaxis, ax.yaxis)):
        lo, hi = sorted(axis.get_view_interval())
        off |= {lab for t in axis.get_major_ticks() + axis.get_minor_ticks() if not lo <= t.get_loc() <= hi
                for lab in (t.label1, t.label2)}
    return [(t.get_text(), t.get_window_extent(r), t) for t in fig.findobj(mt.Text)
            if t.get_visible() and t.get_text().strip() and t not in off]


def outside(fig):
    """The texts that reach over the edge of the figure."""
    w, h = fig.canvas.get_width_height()
    return [s for s, b, _ in texts(fig) if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > w + 0.5 or b.y1 > h + 0.5]


def qc(pairs):
    return pd.DataFrame({"raw_pairs": [p * 1.25 for p in pairs], "qc_pass_pairs": [p * 1.1 for p in pairs],
                         "clean_pairs": pairs, "low_depth": [p < 1e6 for p in pairs],
                         "classified_fraction": [0.8] * len(pairs)}, index=[f"sample{i:02d}" for i in range(len(pairs))])


def comparison(methods=("kmarvel", "rgi", "args_oap")):
    cats = ["mutation_dependent", "glycopeptide_VRE", "tetracycline"]
    rows = []
    for i in range(140):
        rows.append({"gene": f"g{i}", "tier": (4, 1, 2)[i % 3], "category": cats[i % 3], "rgi_below_cutoff": False,
                     **{f"detected_{m}": i % (j + 1) == 0 or i < 5 for j, m in enumerate(methods)}})
    comp = pd.DataFrame(rows)
    sets = {r["gene"]: frozenset(m for m in methods if r[f"detected_{m}"]) for r in rows}
    return comp, sets, list(methods)
PYEOF
queue "read fate: the depth marks' labels do not overlap, at any spacing" <<'PYEOF'
import sys
sys.path.insert(0, ".")
from figs import drawn, fw, outside, qc, sf, texts
for pairs in ([9.7e7, 6.9e7, 3.5e7, 5.1e7, 7.6e7], [2e5, 3e8], [3e6] * 20):
    for marks in ([10_000_000, 20_000_000], [5_000_000, 10_000_000, 12_000_000, 20_000_000], [10_000]):
        for cls in (True, False):
            q = qc(pairs)
            sf.fig_qc(fw, q, list(q.index), [""] * len(q), set(), 1_000_000, marks, cls)
            fig, _ = drawn["qc_read_fate"]
            names = [sf.fs.short_count(m) for m in marks]
            ax = fig.axes[1]
            lab = [(s, b) for s, b, t in texts(fig) if s.strip() in names and t in ax.texts]
            assert len(lab) == len(marks), (names, lab)
            for i, (s, a) in enumerate(lab):
                for o, b in lab[i + 1:]:
                    assert not a.overlaps(b), (s, o, a.extents, b.extents)
            top = ax.get_window_extent().y1
            assert all(b.y0 >= top - 1 for _, b in lab), "a label lies on the bars"
            assert not outside(fig), outside(fig)
PYEOF
queue "read fate, interactive: the depth marks of the caption are drawn" <<'PYEOF'
import json, sys
sys.path.insert(0, ".")
from figs import fw, qc, sf
import summary_interactive as si
q = qc([9.7e7, 3.5e7])
sf.fig_qc(fw, q, list(q.index), ["a", "b"], set(), 1_000_000, [10_000_000, 200_000_000], True)
spec = json.loads(si.spec_json("qc_read_fate", fw.records[-1]["interactive"]))
marks = [r for rows in spec["datasets"].values() for r in rows if "mark" in r]
assert [(r["mark"], r["label"]) for r in marks] == [(10_000_000, "10M"), (200_000_000, "200M")], marks
# a mark above every sample is inside the axis
dom = [layer["encoding"]["x"]["scale"]["domain"] for p in spec["hconcat"] for layer in p.get("layer", [])
       if "scale" in layer["encoding"].get("x", {}) and "domain" in layer["encoding"]["x"]["scale"]]
assert dom and all(lo <= 10_000_000 and hi >= 200_000_000 for lo, hi in dom), dom
PYEOF
queue "method UpSet: the counts per method are readable and no text is cut" <<'PYEOF'
import sys
sys.path.insert(0, ".")
from figs import comparison, drawn, fw, outside, sf, texts
from matplotlib.colors import to_rgb
for methods in (("kmarvel", "rgi"), ("kmarvel", "rgi", "args_oap")):
    comp, sets, ms = comparison(methods)
    sf.fig_method_upset(fw, comp, sets, ms)
    fig, _ = drawn["arg_method_upset"]
    assert not outside(fig), outside(fig)
    sizes = fig.axes[2]
    bars = [p.get_window_extent() for p in sizes.patches]
    totals = [str(sum(1 for s in sets.values() if m in s)) for m in ms]
    found = {s.strip(): (b, t) for s, b, t in texts(fig) if t in sizes.texts}
    assert sorted(found) == sorted(set(totals)), (found, totals)
    for s, (b, t) in found.items():
        inside = any(p.x0 <= b.x0 and b.x1 <= p.x1 and p.y0 <= (b.y0 + b.y1) / 2 <= p.y1 for p in bars)
        light = min(to_rgb(t.get_color())) > 0.6
        assert light == inside, f"{s}: {'light' if light else 'dark'} text {'on' if inside else 'off'} its bar"
        assert inside or not any(p.x0 < b.x1 - 1 and b.x0 + 1 < p.x1 and p.y0 <= (b.y0 + b.y1) / 2 <= p.y1
                                 for p in bars), f"{s} half on a bar"
PYEOF
queue "method agreement: category labels without underscores; the source data keep the table's codes" <<'PYEOF'
import sys
sys.path.insert(0, ".")
from figs import comparison, drawn, fw, outside, sf, texts
comp, _, ms = comparison()
sf.fig_method_by_category(fw, comp, ms)
fig, src = drawn["arg_method_by_category"]
shown = [s for s, _, _ in texts(fig)]
assert "T4 mutation dependent" in shown and not [s for s in shown if "_" in s], shown
assert "T4 mutation_dependent" in set(src["category"]), src
assert not outside(fig), outside(fig)
# a part without genes has no outline at the end of another part's bar
assert all(p.get_width() > 0 for p in fig.axes[0].patches if p.get_width() == p.get_width()), "an empty bar is drawn"
PYEOF

# ---- a summary of every kind of table below: per-sample assemblies with MAGs (two dereplicated to one cluster), the
# three read-level ARG methods, Nonpareil, and metadata with a column that is neither --group-by nor --order-by
FIX="${REPO_DIR}/tests/data/summary"
NP="${REPO_DIR}/tests/data/nonpareil"
RES=run/results
mkdir -p run && cp -r "${FIX}/stages/assembly" "${RES}"
mkdir -p ${RES}/01_quality_control/summary ${RES}/05_arg_prediction/read_level/args_oap_summary \
    ${RES}/05_arg_prediction/read_level/args_oap/argnorm ${RES}/04_binning/dereplicated/abundance
cp "${FIX}/Reads_report.csv" ${RES}/01_quality_control/summary/
cp "${FIX}"/args_oap/args_oap_{long,cells}.tsv ${RES}/05_arg_prediction/read_level/args_oap_summary/
cp "${FIX}/argnorm/args_oap/sampleA.args_oap.argnorm.tsv" ${RES}/05_arg_prediction/read_level/args_oap/argnorm/
for s in sampleA sampleB; do
    mkdir -p ${RES}/05_arg_prediction/read_level/{kmarvel,rgi}/${s} ${RES}/01_quality_control/nonpareil/${s}
    cp "${REPO_DIR}/tests/data/kmarvel/${s}_kmarvel.tsv" ${RES}/05_arg_prediction/read_level/kmarvel/${s}/
    cp "${FIX}/rgi/${s}_rgi_bwt.allele_mapping_data.txt" ${RES}/05_arg_prediction/read_level/rgi/${s}/
    cp "${NP}/${s}_nonpareil.tsv" "${NP}/${s}_nonpareil_curve.tsv" ${RES}/01_quality_control/nonpareil/${s}/
    printf '%s\n' $'Genome\tRelative Abundance (%)\tMean\tTrimmed Mean\tCovered Fraction' $'unmapped\t60.5\tNA\tNA\tNA' \
        $'sampleA_binette_bin10\t39.5\t12.25\t12\t0.98' \
        > ${RES}/04_binning/dereplicated/abundance/${s}_coverm_genome.tsv
done
printf '%s\n' $'assembly\tbin\tgenome\trepresentative\tani_pct' \
    $'sampleA\tbinette_bin10\tsampleA_binette_bin10\tsampleA_binette_bin10\t95' \
    $'sampleA\tbinette_bin2\tsampleA_binette_bin2\tsampleA_binette_bin10\t95' \
    > ${RES}/04_binning/dereplicated/mag_clusters.tsv
# a second allele of sampleA's tier 2 TEM gene, with fewer reads
awk -F '\t' -v OFS='\t' '$1 == "TEM-117" { $1 = "TEM-1"; $2 = "ARO:3000873"; $9 = 20; print }' \
    "${REPO_DIR}/tests/data/kmarvel/sampleA_kmarvel.tsv" >> ${RES}/05_arg_prediction/read_level/kmarvel/sampleA/sampleA_kmarvel.tsv
printf '%s\n' $'sample\tsubject\tvisit\tward' $'sampleA\tS1\tV1\tnorth' $'sampleB\tS1\tV2\tsouth' > metadata.tsv
# <outdir>_model.json: the report model the documents are rendered from
cat > summarise.py <<'PYEOF'
import json, os, sys
import results_summary
import summary_report
build, kept = summary_report.build, {}


def keep(ctx, assets):
    kept["model"] = build(ctx, assets)
    return kept["model"]


summary_report.build = keep
sys.argv = ["results_summary.py"] + sys.argv[1:]
results_summary.main()
json.dump(kept["model"], open(os.path.basename(sys.argv[sys.argv.index("--outdir") + 1]) + "_model.json", "w"), default=str)
PYEOF
mkdir -p out
start "summary of the fixture" \
    py summarise.py --results ${RES} --batch-labels run --outdir out --metadata metadata.tsv --group-by subject \
    --order-by visit --min-clean-pairs 10000 --no-excel --kmarvel-db "${FIX}/argnorm/card"

# RGI as the primary method, with a second ARO term of sampleA's tier 2 gene that has more reads and less coverage
mkdir -p rgi_out && cp -r ${RES} rgi_results
python3 - rgi_results/05_arg_prediction/read_level/rgi/sampleA/sampleA_rgi_bwt.allele_mapping_data.txt <<'PYEOF'
import sys
lines = open(sys.argv[1]).read().splitlines()
c = {n: i for i, n in enumerate(lines[0].split("\t"))}
k = next(i for i, line in enumerate(lines) if "\tTEM-1\t" in line)
row = lines[k].split("\t")
row[c["Percent Coverage"]] = "100"
lines[k] = "\t".join(row)
row[c["Reference Sequence"]] = row[c["Reference Sequence"]].replace("TEM-1", "TEM-117")
row[c["ARO Term"]], row[c["ARO Accession"]], row[c["Percent Coverage"]] = "TEM-117", "3000979", "96"
row[c["Completely Mapped Reads"]] = row[c["All Mapped Reads"]] = "900"
open(sys.argv[1], "w").write("\n".join(lines + ["\t".join(row)]) + "\n")
PYEOF
start "summary with RGI as the primary ARG method" \
    py summarise.py --results rgi_results --batch-labels run --outdir rgi_out --arg-primary rgi \
    --min-clean-pairs 10000 --no-excel --no-pdf --kmarvel-db "${FIX}/argnorm/card"

# the same with one sample and one MAG: the cards, captions and sentences built in Python in the singular
mkdir -p one one_out && cp -r ${RES} one/results
rm -rf one/results/04_binning/dereplicated
find one/results -depth -name 'sampleB*' -exec rm -rf {} +
find one/results -type f \( -name '*.tsv' -o -name '*.csv' -o -name '*.txt' \) -exec sed -i '2,${/sampleB/d}' {} +
sed -i '/^binette_bin2\t/d' one/results/04_binning/per_sample/sampleA/quality/checkm2/sampleA_binette_quality_report.tsv
start "summary of one sample" \
    py "${CODE_DIR}/bin/results_summary.py" --results one/results --batch-labels run --outdir one_out \
    --min-clean-pairs 100000 --no-excel --no-pdf --kmarvel-db "${FIX}/argnorm/card"
join

queue "report tables: the sample metadata only as the --group-by and --order-by columns" <<'PYEOF'
import csv, json
m = json.load(open("out_model.json"))
seen = set()
for s in m["sections"]:
    for slot, t in s["tables"].items():
        if not t:
            continue
        for header in [t["header"]] + ([t["pdf"]["header"]] if t["pdf"] else []):
            assert "ward" not in header, (s["id"], slot, header)
        name = t["tsv"][7:-4]
        if name and "ward" in next(csv.reader(open(f"out/tables/{name}.tsv"), delimiter="\t")):
            seen.add(name)
            # a table of chosen columns (args) has none of them; the others keep the two grouping columns
            if s["id"] in ("assembly", "mags", "depth", "overview") and slot != "per_sample":
                assert {"subject", "visit"} <= set(t["header"]), (s["id"], slot, t["header"])
assert {"samples_qc", "sequencing_depth", "assembly_read_use", "mag_abundance", "mag_cluster_abundance",
        "arg_sarg_card"} <= seen, seen
PYEOF
queue "report: the tier 2 table has one row per sample and gene, its best-supported allele" <<'PYEOF'
import csv, json
m = json.load(open("out_model.json"))
t = next(s for s in m["sections"] if s["id"] == "args")["tables"]["tier2"]
i, g, a = (t["header"].index(c) for c in ("sample", "gene", "aro_full_name"))
pairs = [(r[i], r[g]) for r in t["rows"]]
assert ("sampleA", "TEM") in pairs and len(pairs) == len(set(pairs)), pairs
assert [r[a] for r in t["rows"] if r[g] == "TEM"] == ["TEM-117"], t["rows"]
# the alleles stay in the table file
rows = list(csv.DictReader(open("out/tables/arg_long.tsv"), delimiter="\t"))
assert {r["aro_full_name"] for r in rows if r["gene"] == "TEM" and r["method"] == "kmarvel"} == {"TEM-117", "TEM-1"}
PYEOF
queue "report: RGI's tier 2 table gives the gene's reads and RPKM, summed over its ARO terms" <<'PYEOF'
import csv, json
m = json.load(open("rgi_out_model.json"))
t = next(s for s in m["sections"] if s["id"] == "args")["tables"]["tier2"]
tem = [dict(zip(t["header"], r)) for r in t["rows"] if r[t["header"].index("gene")] == "TEM"]
aros = [r for r in csv.DictReader(open("rgi_out/tables/arg_long.tsv"), delimiter="\t")
        if (r["sample"], r["gene"], r["method"]) == ("sampleA", "TEM", "rgi")]
assert len(tem) == 1 and len(aros) == 2, (tem, aros)
assert tem[0]["aro_full_name"] == "TEM-1", tem    # the best-covered term, with fewer reads of its own
assert float(tem[0]["rgi_gene_read_pairs"]) == sum(float(r["supporting_reads"]) for r in aros) > 400, (tem, aros)
assert abs(float(tem[0]["gene_rpkm"].replace(",", "")) / sum(float(r["rpkm"]) for r in aros) - 1) < 0.01, (tem, aros)
assert not {"supporting_reads", "rpm", "rpkm"} & set(t["header"]), t["header"]
assert {"rgi_gene_read_pairs", "gene_rpkm"} <= set(t["pdf"]["header"]) and "sum over" in t["caption"], t["caption"]
PYEOF
queue "PDF: the sequencing depth table keeps every method's genes and half-depth ratio" <<'PYEOF'
import json
from summary_report import PDF_MAX_COLS
m = json.load(open("out_model.json"))
t = next(s for s in m["sections"] if s["id"] == "depth")["tables"]["depth"]
pdf = t["pdf"]["header"]
assert len(t["header"]) > PDF_MAX_COLS >= len(pdf), (len(t["header"]), len(pdf))
for c in ["sample", "subject", "visit", "clean_pairs", "nonpareil_coverage", "nonpareil_depth_95pct"] + [
        f"arg_{k}_{x}" for x in ("kmarvel", "rgi", "args_oap") for k in ("richness", "saturation")]:
    assert c in pdf, (c, pdf)
assert "columns" in t["pdf"]["note"], t["pdf"]["note"]
PYEOF

# ---- text of the documents
# The templates, with every count of the model set to 1 and the facts of the stages the fixture lacks added (from the
# names the templates read), so that each sentence with a count is rendered in the singular
cat > ones.py <<'PYEOF'
import copy, json, os, re
from pathlib import Path
import summary_pdf
import summary_site
m = json.load(open("out_model.json"))
OPTIONAL = {
    "overview": {"n_low": 1},
    "args": {"n_tier1_samples": 1, "n_tier1_genes": 1, "n_tier1_other": 1, "tier1_other_methods": "RGI"},
    "sarg": {"card": True, "n_card_genes": 1, "n_loose": 1, "tier1_genes": "KPC"},
    "mags": {"gunc_pass": 1, "gunc_fail": 1, "gunc_unscored": 1, "n_clusters": 1, "n_clustered": 1,
             "derep_ani": "95"},
    "contig_args": {
        "deeparg": True, "n_genes": 1, "n_assemblies": 1, "mobile_genes": 1, "mobile_partial": False, "on_plasmid": 1,
        "on_virus": 1, "in_provirus": 1, "card": True, "n_card_mapped": 1, "n_card_loose": 1, "tier1_genes": "KPC",
        "integrons_complete": 1, "integrons_in0": 1, "integrons_calin": 1, "integron_assemblies": 1,
        "integron_partial": False, "integron_arg_genes": 1, "in_integron": 1, "is_elements": 1, "is_families": 1,
        "is_complete": 1, "is_partial": False, "is_arg_genes": 1, "near_is": 1, "near_is_kb": "5 kb", "amr_genes": 1,
        "amr_assemblies": 1, "amr_partial": False, "amr_alleles": 1, "amr_both": 1, "amr_only": 1, "deeparg_only": 1,
        "amr_with_rgi": False, "rgi_genes": 1, "rgi_assemblies": 1, "rgi_partial": False, "rgi_perfect": 1,
        "rgi_alone": 1, "rgi_alone_identity": "45"},
    "bin_args": {"card": True, "n_card_binned": 1, "n_card_loose": 1, "tier1_genes": "KPC"},
    "samples": {"n_attention": 1},
}
have = {s["id"] for s in m["sections"]}
assert set(OPTIONAL) <= have, set(OPTIONAL) - have
for s in m["sections"]:
    s["facts"].update(OPTIONAL.get(s["id"], {}))
    for k, v in s["facts"].items():
        if type(v) is int:
            s["facts"][k] = 1
# a read functional profile and a taxonomy section: their templates on the facts alone
base = {"figures": {}, "tables": {}, "lists": {}, "boxes": {}, "takeaway": ""}
more = [("functional", {"backend": "woltka", "n_samples": 1, "ontologies": "COG", "unit": "CPGE",
                         "contig_too": False}),
        ("taxonomy", {"db": "gtdb", "n_species": 1, "several": False, "primary": True, "profiler": "",
                      "primary_profiler": "", "keys": {"species": "a", "genus": "b", "bars": "c",
                                                                    "watchlist": "d"}})]
for sid, facts in more:
    if sid not in have:
        m["sections"].append({"id": sid, "title": sid, "page": f"{sid}.html", "template": sid, "facts": facts, **base})
m["run"]["n_samples"] = 1
# what Python writes (cards, attention, captions, sentences) is checked on a real one-sample summary below
for s in m["sections"]:
    for key in ("cards", "attention"):
        if key in s["lists"]:
            s["lists"][key] = []
    for f in s["figures"].values():
        f["interactive"] = None  # the specs are not in the JSON file
out = Path("ones")
out.mkdir(exist_ok=True)
assets = Path(os.environ["CODE_DIR"]) / "assets" / "report"
m["samples"] = []
summary_site.write_site(out, m, assets)
assert summary_pdf.write_pdf(out, m, assets, Path("out/figures"))
PYEOF
cat > plural.py <<'PYEOF'
import html, re
NOUNS = ("samples|genes|MAGs|hits|rows|assemblies|contigs|clusters|types|subtypes|directories|elements|families|"
         "proviruses|chimeras|lie|are|have|pass|fall|carry|rest|were|get|map")
PAT = re.compile(rf"(?<![\w.,%-])1 (?:(?!of\b|and\b|in\b|on\b|by\b|with\b)[A-Za-z0-9/()-]+ ){{0,4}}?(?:{NOUNS})\b"
                 rf"|(?<![\w.,%-])1 of (?:1|\d+ samples?|them) (?:samples|have|are|MAGs)\b"
                 rf"|(?<![\w.,%-])1 on (?:plasmid|virus) contigs")


def page(path):
    """The prose of a report page: no table, script or style; a card's number joined to its label."""
    t = re.sub(r"<(script|style|table)\b.*?</\1>", " ", open(path, encoding="utf-8").read(), flags=re.S)
    t = re.sub(r"</(p|li|div|figcaption|h\d|a)>", " | ", t)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", t.replace("</b><span>", " "))))


def wrong(text):
    # "tier 1 genes", "Table 1 ...", "order 1 and 2" are names, not counts
    return [text[max(0, m.start() - 30):m.end() + 20] for m in PAT.finditer(text)
            if not re.search(r"(tier|tiers|Tier|Table|Figure|order|=|>=|<) $", text[:m.start()]) and "|" not in m[0]]


assert wrong("found 1 IS elements of") and wrong("1 lie inside") and wrong("1 of 5 samples have fewer")
assert not wrong("3 tier 1 genes") and not wrong("1 gene and 3 hits are") and not wrong("1 of 5 samples has fewer")
PYEOF
start "the templates with every count at 1" py ones.py
queue "HTML of one sample: singular words in the cards, captions and sentences" <<'PYEOF'
import glob, sys
sys.path.insert(0, ".")
from plural import page, wrong
pages = {p: page(p) for p in sorted(glob.glob("one_out/report/**/*.html", recursive=True))
         if "dictionary" not in p and "methods" not in p}
bad = [(p, w) for p, t in pages.items() for w in wrong(t)]
assert not bad, "\n" + "\n".join(map(str, bad))
i = pages["one_out/report/index.html"]
for x in ("1 sample |", "1 results directory |", "1 low-depth sample (< 100k", "1 sample with Nonpareil coverage"):
    assert x in i, (x, i[:900])
assert "of the 1 refined MAG of 1 assembly" in pages["one_out/report/mags.html"]
PYEOF
queue "metal / biocide sentences with one gene, one sample and one MAG" <<'PYEOF'
import sys
sys.path.insert(0, ".")
import pandas as pd
from plural import wrong
import summary_report as sr
gene = {"batch": "run", "assembly": "a1", "contig": "k1", "gene": "merA", "class": "metal", "compound": "Mercury",
        "found_by": "panres", "panres_ecoli_homolog": "1", "bin": "bin1", "mobile_class": "plasmid",
        "integron_id": "i1", "integron_type": "complete", "is_distance_bp": "100", "arg_tools": "deeparg"}
t = {"samples_qc": pd.DataFrame({"sample": ["s1"], sr.READ_STATUS_COLUMN: ["ok"]}),
     "metal_biocide_read_long": pd.DataFrame({"sample": ["s1"], "panres_id": ["p1"], "gene": ["merA"],
                                              "class": ["metal"], "compound": ["Mercury"], "copies_per_cell": [0.1]}),
     "metal_biocide_contig": pd.DataFrame([gene]),
     "metal_biocide_cooccurrence": pd.DataFrame([dict(gene, cooccurs_with_arg="1", is_arg="1")]),
     "metal_biocide_contig_identity": pd.DataFrame({"batch": ["run"], "class": ["metal"], "identity_band": [">=90"],
                                                    "genes": [1], "min_identity": [90]}),
     "metal_biocide_mags": pd.DataFrame([gene]),
     "mags": pd.DataFrame({"n_metal_genes": [1]})}
ctx = {"tables": {k: (v, False) for k, v in t.items()}, "key_meta": [], "meta_cols": [], "batches": [{"label": "run"}]}
sec = sr.metal_biocide_section(ctx, sr.Numbering(), [])
text = [x for k in ("reads", "contigs", "mobile", "mags") for x in sec.lists[k]] + [str(v) for v in sec.facts.values()]
bad = [w for x in text for w in wrong(x)]
assert not bad, bad
joined = " ".join(text)
for x in ("ran on 1 of 1 sample.", "1 of the 1 gene is on a contig", "1 gene on a plasmid contig",
          "1 gene in 1 of the 1 MAG of"):
    assert x in joined, (x, joined)
PYEOF

# Typst ends a # expression at a ';' that follows it, and the ';' is not printed: it must be written '\;'
cat > lost_semicolon.py <<'PYEOF'
import re
NAME = r"#[a-zA-Z][\w.-]*"


def lost(text):
    """The places where a ';' of the prose follows a # expression or the closing ']' of one."""
    out = []
    for no, line in enumerate(text.split("\n"), 1):
        if line.lstrip().startswith("//") or ";" not in line:
            continue
        for m in re.finditer(r"(?<!\\);", line):
            before = line[:m.start()]
            # a call's arguments, from the last backwards
            while before.endswith(")"):
                depth, i = 0, len(before)
                while i:
                    i -= 1
                    depth += {")": 1, "(": -1}.get(before[i], 0)
                    if depth == 0:
                        break
                if re.search(NAME + r"$", before[:i]) is None:
                    break  # a parenthesis of the prose
                before = before[:i]
            if before.endswith("]") or re.search(NAME + r"$", before):
                out.append(f"{no}: ...{line[max(0, m.start() - 40):m.end() + 10]}")
    return out


assert lost("#if a [b]; c") and lost("#f.n; c") and lost('#pl(f.n, "x", many: "y"); c')
assert not lost("#if a [b]\\; c") and not lost("(#f.n)); c") and not lost("a (see #f.n genes); c") and not lost("#[;]")
PYEOF
queue "PDF templates: no semicolon is lost after an expression" <<'PYEOF'
import glob, os, sys
sys.path.insert(0, ".")
from lost_semicolon import lost
files = glob.glob(os.environ["CODE_DIR"] + "/assets/report/typst/*.typ")
assert len(files) > 10, files
bad = [f"{os.path.basename(f)}:{x}" for f in sorted(files) if not f.endswith("/lib.typ") for x in lost(open(f).read())]
assert not bad, "\n" + "\n".join(bad)
PYEOF
poppler pdftotext -layout out/results_summary.pdf out/report.txt || true
queue "PDF: the semicolons of the SARG and Methods text are printed" <<'PYEOF'
import re
t = re.sub(r"[\s\u200b]+", " ", open("out/report.txt", encoding="utf-8").read())
assert re.search(r"CARD genes?(, tier 1: [^;]*)?; \d+ pairs? of SARG subtype and CARD term", t), t[:200]
assert re.search(r"Pathogens List 2024 ?[\d,]*; the others rest", t)
PYEOF
queue "PDF: the contents start on the title page, each section on a page of its own" <<'PYEOF'
pages = open("out/report.txt", encoding="utf-8").read().split("\f")
assert "Generated" in pages[0] and "Contents" in pages[0] and "Overview" in pages[0], pages[0]
first = next(i for i, p in enumerate(pages) if "This summary covers" in p)
assert first >= 1 and "Contents" not in pages[first], first
PYEOF
# a name with every wrap point, in a table with many columns: no word is printed over the next column's
queue "PDF: a table of long names" <<'PYEOF'
import json, os
from pathlib import Path
import summary_pdf
m = json.load(open("out_model.json"))
t = next(s for s in m["sections"] if s["id"] == "assembly")["tables"]["stats"]
long = ["aminoglycoside:aminocoumarin:fluoroquinolone", "bacitracin/polymyxin/macrolide/lincosamide",
        "penicillin;cephalosporin;monobactam;carbapenem", "glycopeptide_cluster_accessory_protein"]
t["pdf"] = {"header": [f"column_{i}" for i in range(10)], "rows": [[(long * 3)[i] for i in range(10)]] * 3,
            "note": "", "landscape": True}
Path("names").mkdir(exist_ok=True)
assert summary_pdf.write_pdf("names", m, Path(os.environ["CODE_DIR"]) / "assets" / "report", Path("out/figures"))
PYEOF
join

poppler pdftotext ones/results_summary.pdf ones/report.txt || true
poppler pdftotext -bbox names/results_summary.pdf names/bbox.html || true
poppler pdftotext -bbox out/results_summary.pdf out/bbox.html || true
queue "HTML templates: singular words for a count of 1" <<'PYEOF'
import glob, sys
sys.path.insert(0, ".")
from plural import page, wrong
bad = [(p, w) for p in sorted(glob.glob("ones/report/*.html")) if "dictionary" not in p and "methods" not in p
       for w in wrong(page(p))]
assert not bad, "\n" + "\n".join(map(str, bad))
t = page("ones/report/contig_args.html")
for x in ("1 lies inside an integron", "1 lies within 5 kb", "1 IS element of 1 family", "1 on a plasmid contig",
          "which gives it the CARD gene", "its identity to the CARD reference"):
    assert x in t, (x, t)
PYEOF
queue "PDF templates: singular words for a count of 1" <<'PYEOF'
import re, sys
sys.path.insert(0, ".")
from plural import wrong
t = re.sub(r"\s+", " ", open("ones/report.txt", encoding="utf-8").read().replace("\u200b", ""))
start = t.index("This summary covers")
t = t[start:t.index("Reading this report", start)]
bad = [w for w in wrong(t) if "ARG genes" not in w[:20]]
assert not bad, "\n" + "\n".join(bad)
for x in ("1 lies inside an integron", "1 lies within 5 kb", "1 IS element of 1 family", "1 on a plasmid contig"):
    assert x in t, x
PYEOF
queue "PDF: no word is printed over another" <<'PYEOF'
import re
W = re.compile(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(.*?)</word>')
for f in ("out/bbox.html", "names/bbox.html"):
    n = 0
    for no, block in enumerate(open(f, encoding="utf-8").read().split("<page ")[1:], 1):
        ws = sorted(((*map(float, m[:4]), m[4]) for m in W.findall(block)), key=lambda w: w[1])
        n += len(ws)
        for i, a in enumerate(ws):
            for b in ws[i + 1:]:
                if b[1] > a[3]:
                    break
                dx, dy = min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1])
                assert not (dx > 1 and dy > 0.5 * min(a[3] - a[1], b[3] - b[1])), (f, no, a[4], b[4])
    assert n > 500, (f, n)
PYEOF

# ---- the module's layout of the stage files: a co-assembly group is found in a long coassembly_groups.tsv
# (grep -q closed the pipe at its match, and pipefail made the writer's SIGPIPE "not found"). The lines are taken
# from the module and run as its task runs them (conf/base.config: bash -euo pipefail)
sed -n '/^    groups=in_reports\/coassembly_groups.tsv/,/^    id_dir()/p' \
    "${CODE_DIR}/modules/local/results_summary/main.nf" | sed 's/\\\$/$/g' > layout.sh
cat > layout_check.sh <<'SHEOF'
set -euo pipefail
source ./layout.sh
[ "$(asm_dir coassembly)" = coassembly ]
[ "$(asm_dir s1)" = per_sample/s1 ]      # no groups file
mkdir -p in_reports
awk 'BEGIN { print "sample\tgroup"; for (i = 1; i <= 50000; i++) printf "sample%05d\tlake%05d\n", i, int((i + 1) / 2) }' \
    > in_reports/coassembly_groups.tsv
source ./layout.sh
missed=0
for i in $(seq 200); do
    [ "$(asm_dir lake00001)" = coassembly/lake00001 ] || missed=$((missed + 1))
done
echo "${missed} of 200 lookups missed"
[ "${missed}" -eq 0 ]
[ "$(id_dir lake25000)" = coassembly/lake25000 ]
[ "$(asm_dir sample00001)" = per_sample/sample00001 ]    # a sample is not a group
[ "$(asm_dir lake0000)" = per_sample/lake0000 ]          # nor is a part of a group's name
[ "$(id_dir group)" = group ]                            # nor the header
SHEOF
start "RESULTS_SUMMARY: co-assembly groups are found in a groups file of 50,000 samples" bash layout_check.sh
join

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
