#!/usr/bin/env bash
# The estimators of bin/summary_depth.py (roadmap Phase 34e): alpha diversity, the two rarefactions, the detection
# limits, and arg_depth()'s tables, on vectors small enough to compute by hand.
# Runs in the RESULTS_SUMMARY image (scipy); RS_TEST_HOST=1 uses the host's python3.

set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"

SUMMARY_IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" \
    "${REPO_DIR}/modules/local/results_summary/main.nf" | tr -d "'" | head -1)
SUMMARY_IMG=${REPORT_TEST_IMG:-${SUMMARY_IMG}}
py() {
    if [ "${RS_TEST_HOST:-0}" = "1" ]; then
        PYTHONDONTWRITEBYTECODE=1 python3 "$@"
    else
        docker run --rm -i -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
            -v "${REPO_DIR}:${REPO_DIR}:ro" "${SUMMARY_IMG}" python3 "$@"
    fi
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

PRE='
import math, sys
import numpy as np
import pandas as pd
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
import summary_depth as sd
def close(a, b, tol=1e-9):
    return abs(a - b) <= tol
'
run() {
    py -c "${PRE}$1" "${REPO_DIR}/bin"
}

check "diversity: no entry gives richness 0 and blanks" run '
d = sd.diversity([])
assert d["richness"] == 0 and all(math.isnan(d[k]) for k in sd.DIVERSITY_COLUMNS[1:]), d
d = sd.diversity([0, float("nan"), None])
assert d["richness"] == 0, d
'

check "diversity: one entry has Shannon 0, Hill numbers 1 and a blank Pielou" run '
d = sd.diversity([7.5])
assert d["richness"] == 1 and close(d["shannon"], 0) and close(d["simpson"], 0), d
assert close(d["hill_q1"], 1) and close(d["hill_q2"], 1) and math.isnan(d["pielou"]), d
'

check "diversity: four equal entries" run '
d = sd.diversity([2, 2, 2, 2])
assert d["richness"] == 4 and close(d["shannon"], math.log(4)) and close(d["simpson"], 0.75), d
assert close(d["hill_q1"], 4) and close(d["hill_q2"], 4) and close(d["pielou"], 1), d
'

check "diversity: a known vector (shares 0.5, 0.25, 0.25), any unit, zeros dropped" run '
for v in ([2, 1, 1], [0.5, 0.25, 0.25, 0], [50.0, 25.0, 0.0, 25.0]):
    d = sd.diversity(v)
    h = 1.5 * math.log(2)
    assert d["richness"] == 3 and close(d["shannon"], h) and close(d["simpson"], 0.625), d
    assert close(d["hill_q1"], math.exp(h)) and close(d["hill_q2"], 1 / 0.375), d
    assert close(d["pielou"], h / math.log(3)), d
'

check "rarefy: every read kept gives the genes at the hit rule" run '
c = [1, 2, 3, 10, 0]
assert sd.rarefy(c, [1.0], 1) == [4.0] and sd.rarefy(c, [1.0], 3) == [2.0], sd.rarefy(c, [1.0], 3)
assert sd.rarefy([], [0.5, 1.0], 3) == [0.0, 0.0]
'

check "rarefy: half the reads, by hand" run '
# one hit: kept with 0.5; two hits: 1 - 0.25; four hits, at least three: (4 + 1) / 16
assert close(sd.rarefy([1], [0.5], 1)[0], 0.5) and close(sd.rarefy([2], [0.5], 1)[0], 0.75)
assert close(sd.rarefy([4], [0.5], 3)[0], 5 / 16)
assert close(sd.rarefy([1, 2, 4], [0.5], 1)[0], 0.5 + 0.75 + 15 / 16)
# all singletons: the expected count is the share kept
assert close(sd.rarefy([1] * 20, [0.25], 1)[0], 5.0)
cur = sd.rarefy([3, 5, 40, 200], sd.FRACTIONS, 3)
assert all(a <= b + 1e-12 for a, b in zip(cur, cur[1:])) and cur[-1] == 4.0, cur
'

check "rarefy_coverage: a gene leaves when its predicted coverage falls below the cutoff" run '
# coverage 0.97 -> depth -ln(0.03) = 3.51; the 80 % cutoff needs 1.61: kept at half the reads (1.75), lost at 0.4
cur = sd.rarefy_coverage([50], [1000], [0.97], [0.4, 0.5, 0.6, 1.0], 0.8, 150)
assert cur == [0.0, 1.0, 1.0, 1.0], cur
# coverage below the cutoff now: never counted
assert sd.rarefy_coverage([5], [1000], [0.5], [1.0], 0.8, 150) == [0.0]
# full coverage: depth from the reads (100 x 150 / 1000 = 15), so it stays at 0.2 of them (3 >= 1.61), not at 0.1
cur = sd.rarefy_coverage([100], [1000], [1.0], [0.1, 0.2, 1.0], 0.8, 150)
assert cur == [0.0, 1.0, 1.0], cur
# shorter reads give less depth from the same read count
assert sd.rarefy_coverage([100], [1000], [1.0], [0.2], 0.8, 75) == [0.0]
# full coverage with few reads or no length: never below the depth of 99.9 % coverage (6.9)
assert sd.rarefy_coverage([1, 1], [1000, float("nan")], [1.0, 1.0], [0.3, 1.0], 0.8, 150) == [2.0, 2.0]
'

check "detection limits: 3.0 and 6.3 reads for a hit rule, 10.7 and 15.4 for a coverage rule at 150 bp" run '
assert close(sd.detection_limit_hits(1), -math.log(0.05), 1e-6), sd.detection_limit_hits(1)
assert round(sd.detection_limit_hits(3), 2) == 6.30, sd.detection_limit_hits(3)
assert round(sd.detection_limit_coverage(0.8, 150), 2) == 10.73
assert round(sd.detection_limit_coverage(0.9, 150), 2) == 15.35
assert close(sd.detection_limit_coverage(0.8, 100), 1.5 * sd.detection_limit_coverage(0.8, 150))
'

check "a coverage cutoff of 100 %: a finite detection limit, and the fully covered genes counted" run '
assert close(sd.detection_limit_coverage(1.0, 150), sd.detection_limit_coverage(0.999, 150))
assert sd.rarefy_coverage([40, 40], [1000, 1000], [1.0, 0.98], [0.5, 1.0], 1.0, 150) == [0.0, 1.0]
'

check "rgi_rows: a gene exactly at the cutoff counts, whatever the cutoff" run '
for cut in (29.0, 57.0, 58.0, 80.0, 100.0):
    rgi = pd.DataFrame({"sample": ["s1", "s1"], "aro_full_name": ["x", "y"], "rgi_mapped_reads": [10, 10],
                        "gene_length_nt": [1000, 1000], "assembly_coverage": [cut, cut - 0.01]})
    r = sd.rgi_rows(rgi, cut).set_index("name")
    assert bool(r.at["x", "counted"]) and not bool(r.at["y", "counted"]), (cut, r)
    # the curve at full depth is the number counted
    _, depth, curves = sd.arg_depth({"rgi": sd.rgi_rows(rgi, cut)}, {"rgi": {"s1"}}, ["s1"], {"s1": 1000.0}, {}, cut, 90.0, 3)
    assert depth.at["s1", "arg_richness_rgi"] == 1 and curves["expected_richness"].iloc[-1] == 1.0, (cut, curves)
'

check "kmarvel_rows: one row per gene (its representative call), reads = supporting read pairs" run '
calls = pd.DataFrame({"sample": ["s1"] * 3, "gene": ["TEM", "TEM", "KPC"], "aro_full_name": ["TEM-1", "TEM-256", "KPC-2"],
                      "gene_representative": [True, False, True], "supporting_reads": [100.0, 99.0, 10.0],
                      "gene_length_nt": [1000.0, 1000.0, 500.0], "assembly_coverage": [100.0, 100.0, 95.0]})
r = sd.kmarvel_rows(calls).set_index("name")
assert list(r.index) == ["TEM", "KPC"] and r.at["TEM", "reads"] == 100 and r.at["KPC", "reads"] == 10, r
assert close(r.at["TEM", "abundance"], 0.1) and close(r.at["KPC", "abundance"], 0.02) and r["counted"].all()
assert sd.kmarvel_rows(None).empty
'

check "args_oap_rows: hits counted per subtype, copies summed, the hit rule applied" run '
hits = pd.DataFrame({"sample": ["s1"] * 5 + ["s2"], "sarg_subtype": ["a", "a", "a", "b", "b", "a"],
                     "copy": ["0.5", "0.25", "0.25", "0.1", "0.1", "1"]})
r = sd.args_oap_rows(hits, 3).set_index(["sample", "name"])
assert r.at[("s1", "a"), "reads"] == 3 and close(r.at[("s1", "a"), "abundance"], 1.0), r
assert bool(r.at[("s1", "a"), "counted"]) and not bool(r.at[("s1", "b"), "counted"]), r
assert not bool(r.at[("s2", "a"), "counted"]), r
assert sd.args_oap_rows(None, 3).empty
'

check "arg_depth: richness, ratio, detection limit and curves per method; blanks for a sample a method lacks" run '
hits = pd.DataFrame({"sample": ["s1"] * 8, "sarg_subtype": ["a"] * 4 + ["b"] * 4, "copy": [0.25] * 8})
rows = {"args_oap": sd.args_oap_rows(hits, 3),
        "rgi": pd.DataFrame({"sample": ["s1", "s1"], "name": ["x", "y"], "reads": [50.0, 4.0],
                             "length_nt": [1000.0, 1000.0], "coverage": [0.97, 0.3], "abundance": [0.05, 0.004],
                             "counted": [True, False]}, columns=sd.ROW_COLUMNS)}
ran = {"args_oap": {"s1", "s2"}, "rgi": {"s1"}}
div, depth, curves = sd.arg_depth(rows, ran, ["s1", "s2", "s3"], {"s1": 1000.0, "s2": 500.0},
                                  {"s1": 100.0}, 80.0, 90.0, 3)
assert list(depth.columns) == [f"arg_{k}_{m}" for m in ("rgi", "args_oap")
                               for k in ("richness", "saturation", "detection_reads")], list(depth.columns)
assert depth.at["s1", "arg_richness_args_oap"] == 2 and close(depth.at["s1", "arg_saturation_args_oap"], 5 / 16)
assert depth.at["s2", "arg_richness_args_oap"] == 0 and math.isnan(depth.at["s2", "arg_saturation_args_oap"])
assert pd.isna(depth.at["s3", "arg_richness_args_oap"]) and pd.isna(depth.at["s2", "arg_richness_rgi"])
assert depth.at["s1", "arg_richness_rgi"] == 1 and close(depth.at["s1", "arg_saturation_rgi"], 1.0)
# the read length of the sample (100), not 150
assert close(depth.at["s1", "arg_detection_reads_rgi"], -math.log(0.2) * 10)
assert round(depth.at["s2", "arg_detection_reads_args_oap"], 2) == 6.30
d = div.set_index(["sample", "source"])
assert set(d.index) == {("s1", "rgi"), ("s1", "args_oap"), ("s2", "args_oap")}, d.index
assert d.at[("s1", "args_oap"), "richness"] == 2 and close(d.at[("s1", "args_oap"), "shannon"], math.log(2))
assert d.at[("s2", "args_oap"), "richness"] == 0 and math.isnan(d.at[("s2", "args_oap"), "shannon"])
assert d.at[("s1", "rgi"), "filter"] == "ARO terms with coverage >= 80 %", d.at[("s1", "rgi"), "filter"]
c = curves[(curves["sample"] == "s1") & (curves["method"] == "args_oap")]
assert list(c["fraction"]) == list(sd.FRACTIONS) and close(c["read_pairs"].iloc[-1], 1000.0)
assert close(c["expected_richness"].iloc[-1], 2.0) and close(c["read_pairs"].iloc[sd.HALF], 500.0)
low = sd.low_saturation(depth, 0.8)
assert low == {"args_oap": ["s1"]}, low
assert sd.low_saturation(depth, 0) == {}
# a K-MARVEL or RGI ratio below the cutoff is never listed: only FLAG_METHODS (ARGs-OAP) raise the item
low_cov = depth.assign(arg_saturation_rgi=0.1, arg_saturation_kmarvel=0.1)
assert sd.FLAG_METHODS == ("args_oap",) and sd.low_saturation(low_cov, 0.8) == {"args_oap": ["s1"]}
'

check "taxonomy_diversity: richness and Shannon are the values given, the rest from the shares" run '
shares = pd.DataFrame({"s1": [0.5, 0.25, 0.25], "s2": [0.0, 0.0, 0.0]}, index=["a", "b", "c"])
rows = sd.taxonomy_diversity("sylph", shares, {"s1": 3, "s2": 0}, {"s1": 1.0397, "s2": float("nan")})
d = rows.set_index("sample")
assert list(d.index) == ["s1", "s2"] and d.at["s2", "richness"] == 0 and math.isnan(d.at["s2", "shannon"]), d
assert d.at["s1", "richness"] == 3 and d.at["s1", "shannon"] == 1.0397 and close(d.at["s1", "simpson"], 0.625), d
assert d.at["s1", "source"] == "sylph" and d.at["s1", "kind"] == "taxonomy" and d.at["s1", "unit"] == "species"
'

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
