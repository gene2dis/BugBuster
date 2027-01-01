#!/bin/bash
#
# What the results summary's figures and report pages show (roadmap Phase 45a):
# the defects a check of the tables does not see.
#   - figures: text inside the figure, labels that do not overlap, counts that
#     are readable, no table codes (mutation_dependent) as labels
#   - report tables: the sample metadata only as the grouping columns, one row
#     per gene in the tier 2 table, no ARG method cut from the PDF's depth table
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
check "read fate: the depth marks' labels do not overlap, at any spacing" py - <<'PYEOF'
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
check "read fate, interactive: the depth marks of the caption are drawn" py - <<'PYEOF'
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
check "method UpSet: the counts per method are readable and no text is cut" py - <<'PYEOF'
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
check "method agreement: category labels without underscores; the source data keep the table's codes" py - <<'PYEOF'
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
# model.json and ctx: the report model the documents are rendered from
cat > summarise.py <<'PYEOF'
import json, sys
import results_summary
import summary_report
build, kept = summary_report.build, {}


def keep(ctx, assets):
    kept["model"] = build(ctx, assets)
    return kept["model"]


summary_report.build = keep
sys.argv = ["results_summary.py"] + sys.argv[1:]
results_summary.main()
json.dump(kept["model"], open("model.json", "w"), default=str)
PYEOF
mkdir -p out
check "summary of the fixture" \
    py summarise.py --results ${RES} --batch-labels run --outdir out --metadata metadata.tsv --group-by subject \
    --order-by visit --min-clean-pairs 10000 --no-excel --kmarvel-db "${FIX}/argnorm/card"

check "report tables: the sample metadata only as the --group-by and --order-by columns" py - <<'PYEOF'
import csv, json
m = json.load(open("model.json"))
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
check "report: the tier 2 table has one row per sample and gene, its best-supported allele" py - <<'PYEOF'
import csv, json
m = json.load(open("model.json"))
t = next(s for s in m["sections"] if s["id"] == "args")["tables"]["tier2"]
i, g, a = (t["header"].index(c) for c in ("sample", "gene", "aro_full_name"))
pairs = [(r[i], r[g]) for r in t["rows"]]
assert ("sampleA", "TEM") in pairs and len(pairs) == len(set(pairs)), pairs
assert [r[a] for r in t["rows"] if r[g] == "TEM"] == ["TEM-117"], t["rows"]
# the alleles stay in the table file
rows = list(csv.DictReader(open("out/tables/arg_long.tsv"), delimiter="\t"))
assert {r["aro_full_name"] for r in rows if r["gene"] == "TEM" and r["method"] == "kmarvel"} == {"TEM-117", "TEM-1"}
PYEOF
check "PDF: the sequencing depth table keeps every method's genes and half-depth ratio" py - <<'PYEOF'
import json
from summary_report import PDF_MAX_COLS
m = json.load(open("model.json"))
t = next(s for s in m["sections"] if s["id"] == "depth")["tables"]["depth"]
pdf = t["pdf"]["header"]
assert len(t["header"]) > PDF_MAX_COLS >= len(pdf), (len(t["header"]), len(pdf))
for c in ["sample", "subject", "visit", "clean_pairs", "nonpareil_coverage", "nonpareil_depth_95pct"] + [
        f"arg_{k}_{x}" for x in ("kmarvel", "rgi", "args_oap") for k in ("richness", "saturation")]:
    assert c in pdf, (c, pdf)
assert "columns" in t["pdf"]["note"], t["pdf"]["note"]
PYEOF

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
