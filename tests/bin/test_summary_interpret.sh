#!/usr/bin/env bash
# The help text of the run report (bin/summary_interpret.py, roadmap Phase 45c): the rules of the takeaway sentences
# at, above and below each limit, with missing values, one sample and equal values, and the "How to interpret" boxes
# under each condition. What the HTML and the PDF show of them is checked in test_summary_report_language.sh.
# Runs in the RESULTS_SUMMARY image (pandas); RS_TEST_HOST=1 uses the host's python3.

set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"

SUMMARY_IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" \
    "${REPO_DIR}/modules/local/results_summary/main.nf" | tr -d "'" | head -1)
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
import re, sys
import pandas as pd
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
import summary_docs as docs
import summary_interpret as si
nan = float("nan")
num = lambda v: f"{v:g}"
def eq(got, want):
    assert got == want, f"\n  got  {got!r}\n  want {want!r}"
def text(key, here=()):
    return " ".join(p["text"] for line in si.box(key, here) for p in line["parts"])
'
run() {
    py -c "${PRE}$1" "${REPO_DIR}/bin"
}

check "depth: a sample at a limit reaches it, one below either does not, a missing value is not evaluated" run '
cov = {"at": 0.6, "above": 0.9, "low": 0.5999, "lowsat": 0.9, "blank": nan, "blank_low": nan}
sat = {"at": 0.8, "above": 0.95, "low": 0.9, "lowsat": 0.7999, "blank": 0.9, "blank_low": 0.1}
eq(si.depth_takeaway([("Nonpareil coverage", 0.6, cov), ("ARGs-OAP half-depth ratio", 0.8, sat)]),
   "2 of 5 samples reach both depth limits of this report (Nonpareil coverage 0.6, ARGs-OAP half-depth ratio 0.8); "
   "below: low, lowsat, blank_low; not evaluated: blank.")
'
check "depth: one limit, one sample, no value and no limit" run '
eq(si.depth_takeaway([("Nonpareil coverage", 0.6, {"a": 0.7})]),
   "1 of 1 sample reaches the depth limit of this report (Nonpareil coverage 0.6).")
eq(si.depth_takeaway([("Nonpareil coverage", 0.6, {"a": 0.1})]),
   "0 of 1 sample reaches the depth limit of this report (Nonpareil coverage 0.6); below: a.")
eq(si.depth_takeaway([("Nonpareil coverage", 0.6, {"a": nan, "b": None})]), "")
eq(si.depth_takeaway([]), "")
many = {f"s{i:02d}": 0.1 for i in range(15)}
assert si.depth_takeaway([("Nonpareil coverage", 0.6, many)]).endswith("s10, s11 and 3 more."), many
'
check "a range names its lowest and highest sample; low-depth samples and blanks are left out and counted" run '
eq(si.args_takeaway({"a": 5, "b": 0, "c": 12, "low": 900, "blank": nan, "blank2": None}, ["low"], num),
   "Acquired resistance genes (tiers 1 and 2) sum to 0 RPKM (b) to 12 RPKM (c) (left out: 1 low-depth sample, "
   "2 samples without a value).")
eq(si.args_takeaway({"a": 5}, [], num), "Acquired resistance genes (tiers 1 and 2) sum to 5 RPKM (a).")
eq(si.args_takeaway({"a": 5, "b": 5.0}, [], num), "Acquired resistance genes (tiers 1 and 2) sum to 5 RPKM in every sample.")
eq(si.args_takeaway({"a": 5, "b": 5, "low": 1}, ["low"], num),
   "Acquired resistance genes (tiers 1 and 2) sum to 5 RPKM in every sample counted (left out: 1 low-depth sample).")
eq(si.args_takeaway({"low": 5, "blank": nan}, ["low"], num), "")
eq(si.args_takeaway({}, [], num), "")
eq(si.sarg_takeaway({"a": 1.5, "b": 3}, [], num), "All SARG genes together reach 1.5 (a) to 3 (b) copies per cell.")
eq(si.metal_biocide_takeaway({"a": 1, "b": 2}, {"a": 0.4, "b": 0.1}, [], num),
   "Metal resistance genes sum to 1 (a) to 2 (b) copies per cell, biocide resistance genes to 0.1 (b) to 0.4 (a).")
eq(si.metal_biocide_takeaway({"a": nan}, {"a": nan}, [], num), "")
'
check "percentages: whole from 10, two digits below, and shares of the right reads" run '
eq([si.pct(v) for v in (0, 0.123, 9.94, 9.96, 10, 54.6, 100)], ["0", "0.12", "9.9", "10", "10", "55", "100"])
eq(si.assembly_takeaway({"a": 16.2, "b": 95}),
   "16 % (a) to 95 % (b) of a sample'"'"'s reads are on the assembled contigs; the contig-based results describe only "
   "that share.")
eq(si.contig_functional_takeaway({"a": 50, "low": 3}, ["low"]),
   "50 % (a) of a sample'"'"'s reads are on predicted genes (left out: 1 low-depth sample), and only these are in this "
   "profile.")
for backend, of in (("woltka", "the reads on reference genes"), ("superfocus", "the reads given to SUPER-FOCUS"),
                    ("humann", "the reads given to HUMAnN")):
    what = "were assigned to a gene family" if backend == "humann" else "carry a functional term"
    eq(si.functional_takeaway({"a": 0.14, "b": 0.15, "c": nan}, backend, []),
       f"14 % (a) to 15 % (b) of {of} {what} (left out: 1 sample without a value).")
'
check "taxonomy: the most abundant named species of each sample; unassigned and unnamed rows never count" run '
d = pd.DataFrame([("a", "X y", 20), ("a", "X y", 15), ("a", "Z w", 30), ("b", "Z w", 8), ("b", "", 70),
                  ("c", "unassigned species", 90), ("low", "Z w", 99)], columns=["sample", "Species", "relative_abundance"])
eq(si.taxonomy_takeaway(d, "Species", ["a", "b", "c", "low"], ["low"]),
   "The most abundant species holds 8 % (b, Z w) to 35 % (a, X y) of the classified community (left out: 1 low-depth "
   "sample, 1 sample without a value).")
eq(si.taxonomy_takeaway(d[d["sample"] == "c"], "Species", ["c"], []), "")
'
check "method comparison: tier 1 rows only, two or more methods, ARGs-OAP alone" run '
c = pd.DataFrame([("g1", 1, "K-MARVEL + RGI"), ("g1", 1, "K-MARVEL only"), ("vanA", 1, "ARGs-OAP only"),
                  ("mecA", 1, "ARGs-OAP only"), ("mecA", 1, "ARGs-OAP only"), ("g2", 2, "ARGs-OAP only")],
                 columns=["gene", "tier", "detected_by"])
eq(si.compare_takeaway(c, True), "Two or more methods agree on 1 of 5 tier 1 detections (a gene in a sample); 3 rest on "
                                 "ARGs-OAP alone (mecA, vanA).")
eq(si.compare_takeaway(c.iloc[:1], True), "Two or more methods agree on 1 of 1 tier 1 detection (a gene in a sample).")
eq(si.compare_takeaway(c.iloc[:2], False), "Two or more methods agree on 1 of 2 tier 1 detections (a gene in a sample).")
eq(si.compare_takeaway(c[c["tier"] == 2], True), "No method found a tier 1 gene.")
# samples outside the comparison can have tier 1 genes of their own
eq(si.compare_takeaway(c[c["tier"] == 2], True, True), "In the samples compared, no method found a tier 1 gene.")
eq(si.compare_takeaway(c.iloc[:2], False, True),
   "In the samples compared, two or more methods agree on 1 of 2 tier 1 detections (a gene in a sample).")
'
check "MAGs: 90 % and 5 % are not near-complete; not checked is never called missing" run '
def mags(rows, gunc=None):
    d = pd.DataFrame(rows, columns=["completeness_pct", "contamination_pct", "quality_tier", "tier_basis"])
    if gunc is not None:
        d["gunc_pass"] = pd.array(gunc, dtype="boolean")
    return d
B, N = "checkm2_rrna_trna", "checkm2_only"
WHAT = "(above 90 % complete, below 5 % contaminated)"
rows = [(90.01, 4.99, "high", B), (99, 0, "medium", B), (90, 0, "medium", B), (99, 5, "medium", B), (40, 1, "low", B)]
eq(si.mags_takeaway(mags(rows)), f"2 of 5 MAGs are near-complete {WHAT}: 1 of high MIMAG quality and 1 of medium quality "
                                 "only because rRNA or tRNA genes are missing.")
eq(si.mags_takeaway(mags(rows, [False, True, False, False, None])).split("; ")[1], "GUNC flags 1 of them.")
eq(si.mags_takeaway(mags(rows, [True, None, False, False, None])).split("; ")[1],
   "GUNC flags none of them (1 without a GUNC result).")
one = si.mags_takeaway(mags([(95, 1, "medium", N)]))
eq(one, f"1 of 1 MAG is near-complete {WHAT}: 0 of high MIMAG quality and 1 of medium quality because rRNA and tRNA genes "
        "were not checked.")
assert "missing" not in one
three = si.mags_takeaway(mags(rows[:2] + [(95, 1, "medium", N)]))
assert "1 of high MIMAG quality, 1 of medium quality only because" in three and " and 1 of medium quality because" in three, three
eq(si.mags_takeaway(mags(rows[2:])), f"None of the 3 MAGs is near-complete {WHAT}.")
eq(si.mags_takeaway(mags([])), "")
'
check "contig ARG tools: genes of two or more tools, with either spelling of found_by" run '
o = pd.DataFrame([("both", 2), ("deeparg_only", 5), ("amrfinderplus_only", 1), ("deeparg+rgi", 1), ("rgi", 1)],
                 columns=["found_by", "arg_genes"])
eq(si.contig_args_takeaway(o), "Two or more tools agree on 3 of the 10 ARG genes on the contigs (30 %).")
assert si.contig_args_takeaway(o, True).endswith("(30 %), in the results directories where several tools ran."), o
eq(si.contig_args_takeaway(o[:0]), "")
'
check "boxes: each condition gives its sentences, and no placeholder is left" run '
docs.set_run({"qc", "kmarvel", "rgi", "args_oap", "args_oap_compared", "comparison", "reads_arg", "gunc", "mag_functional",
              "genomad", "arg_contig_long", "arg_contig_rgi", "arg_contig_amrfinderplus", "read_functional"}, {})
for key in si.BOXES:
    for here in ((), ("here_motus", "here_cpge", "here_reads", "here_several"), ("here_sylph", "here_tpm", "here_watchlist",
                 "here_contigs", "here_woltka", "here_read_use")):
        lines = si.box(key, here)
        assert lines, (key, here)
        for p in (p["text"] for line in lines for p in line["parts"]):
            assert not re.search(r"\[\[|\]\]|[|<>{}@]|  | [.,;]", p), (key, here, p)
assert "CARD genes for K-MARVEL, CARD terms for RGI, SARG subtypes for ARGs-OAP" in text("arg_depth")
assert "RGI gene coverage" in text("compare") and "marker-gene inserts" in text("taxonomy", ["here_motus"])
assert "reads too high" not in text("taxonomy") and "reads too high" in text("taxonomy", ["here_sylph"])
# the value of a single-copy gene: in the contig box too, unless the read-level box gave it
assert "1000 divided by" in text("functional", ["here_cpge"]) and "1000 divided by" not in text("functional")
assert "1000 divided by" in text("contig_functional", ["here_cpge"])
assert "1000 divided by" not in text("contig_functional", ["here_cpge", "here_read_cpge"])
docs.set_run({"kmarvel", "rgi", "reads_arg"}, {})
assert "CARD genes for K-MARVEL, CARD terms for RGI)" in text("arg_depth")
assert "ARGs-OAP" not in text("compare") and [x["label"] for x in si.box("compare")] == ["What it means", "Do not conclude"]
docs.set_run({"args_oap", "reads_arg"}, {})
assert "Each method counts" not in text("arg_depth") and "four tiers" not in text("arg_depth") and "RPKM" not in text("sarg")
docs.set_run({"binning"}, {})
eq(si.box("reads"), [])
assert "MIMAG" not in text("mags") and "GUNC" not in text("mags")
'
check "references: in the order they are cited, each once, all in references.yml" run '
docs.set_run(None, {})
import yaml
from pathlib import Path
refs = yaml.safe_load((Path(sys.argv[1]).parent / "assets/report/references.yml").read_text())
boxes = [si.box(k) for k in ("coverage", "diversity", "args", "coverage", "mags")]
eq(si.citations(boxes), ["rodriguezr2018", "jost2006", "nayfach2015", "yin2023unit", "bowers2017", "singleton2021"])
assert set(si.citations([si.box(k) for k in si.BOXES])) <= set(refs)
'
check "no takeaway or box makes a health claim" run '
import inspect
words = re.compile(r"health|dysbio|clinic|patient|disease|risk|treatment|caused? by|should be treated", re.I)
src = inspect.getsource(si)
src = src[src.index("# ---- takeaways"):]
assert not words.search(src), words.findall(src)
docs.set_run(None, {})
for key in si.BOXES:
    assert not words.search(text(key)), (key, words.findall(text(key)))
'

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
