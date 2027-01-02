#!/usr/bin/env python3
"""report_interpret.py <summary directory> <run> <text of its PDF>: the help text of a summary's report (roadmap Phase
45c), for test_summary_report_language.sh.

  - the sections that have a "How to interpret" box, a takeaway sentence and the ARG tier legend are the expected ones;
  - the PDF prints the same boxes, takeaways and legend as the HTML;
  - the references a box cites are numbered from 1 in the order of the sections, and the HTML's list and the PDF's
    have the same entry under each number;
  - a takeaway's range leaves out the low-depth samples;
  - a sentence of a box is nowhere else in the report's text, and the sentences the boxes replaced are gone.
"""

import csv
import html
import re
import sys
from pathlib import Path

READS = "index depth taxonomy"
# {run: (boxes per page, pages with a takeaway, pages with the tier legend)}; a page without a number has one box
EXPECTED = {
    "full": (f"{READS} taxonomy_motus args compare sarg functional assembly mags contig_args bin_args metal_biocide "
             "contig_functional",
             "depth taxonomy taxonomy_motus args compare sarg functional assembly mags contig_args metal_biocide "
             "contig_functional", "index args"),
    "minimal": ("index taxonomy", "taxonomy", ""),
    "only_kmarvel": (f"{READS} args", "taxonomy args", "index args"),
    "only_rgi": (f"{READS} args", "taxonomy args", "index args"),
    # an assembly run without the contig functional branch: no share of reads on contigs
    "no_functional": ("index assembly mags contig_args bin_args", "mags", ""),
    "only_args_oap": (f"{READS} sarg", "depth taxonomy sarg", "index"),
}
EXPECTED["merge"] = EXPECTED["full"]
DEPTH_BOXES = {"full": 3, "merge": 3}  # coverage, resistance genes, alpha diversity; without Nonpareil two
REPLACED = ["is not copies per cell", "Detection is not culture", "richness grows with depth",
            "It reports any read with a hit", "copies per cell are not the RPKM", "the same sequence in different genomes",
            "Do not compare this profile row by row", "TPM is relative to the reads", "near 1, halving the reads",
            "says such genes are abundant", "single-copy gene found in every genome"]


def plain(s):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", s))).strip()


def letters(s):
    """Letters only: the PDF's text has line breaks, hyphenation and superscript numbers."""
    return re.sub(r"[^a-z]", "", s.lower())


out, run, pdf = Path(sys.argv[1]), sys.argv[2], letters(Path(sys.argv[3]).read_text(encoding="utf-8"))
pages = {p.stem: p.read_text(encoding="utf-8") for p in (out / "report").glob("*.html")}
nav = re.findall(r'<a href="([\w]+)\.html"', pages["index"].split("</nav>")[0])
order = list(dict.fromkeys(["index"] + nav))
assert set(order) == set(pages), (order, sorted(pages))
BOX = re.compile(r'<aside class="guide">.*?</aside>', re.S)
boxes, legends, takeaways = {}, set(), {}
for name in order:
    for b in BOX.findall(pages[name]):
        if "How to interpret" in b:
            boxes.setdefault(name, []).append(b)
        else:
            assert "ARG tiers" in b, b
            legends.add(name)
    found = re.findall(r'<p class="takeaway">(.*?)</p>', pages[name])
    assert len(found) < 2, (name, found)
    if found:
        takeaways[name] = plain(found[0])
want_box, want_take, want_legend = (set(x.split()) for x in EXPECTED[run])
assert set(boxes) == want_box, f"boxes on {sorted(boxes)}, expected {sorted(want_box)}"
assert set(takeaways) == want_take, f"takeaways on {sorted(takeaways)}, expected {sorted(want_take)}"
assert legends == want_legend, f"tier legend on {sorted(legends)}, expected {sorted(want_legend)}"
for name, bs in boxes.items():
    assert len(bs) == (DEPTH_BOXES.get(run, 2) if name == "depth" else 1), (name, len(bs))

# a range leaves out the samples the summary marks low_depth, and only those ("without a value" is counted apart)
with open(out / "tables" / "samples_qc.tsv", encoding="utf-8") as fh:
    low = {r["sample"] for r in csv.DictReader(fh, delimiter="\t") if r["low_depth"] == "True"}
assert low, "the fixture needs a low-depth sample"
for name in set(takeaways) - {"depth", "assembly", "compare", "mags", "contig_args"}:
    t = takeaways[name]
    named = {x for x in low if re.search(rf"\({re.escape(x)}[,)]", t)}
    n = re.search(r"(\d+) low-depth sample", t)
    assert not named, f"{name}: a low-depth sample in a range: {t}"
    assert int(n[1]) if n else "without a value" in t, f"{name}: {len(low)} low-depth sample(s) not counted: {t}"

# the PDF has the same text. The legend is on its first page only
for name, t in takeaways.items():
    assert letters(t) in pdf, f"{name}: takeaway not in the PDF: {t}"
sentences = {}  # {letters: (page, sentence)}
for name, bs in boxes.items():
    for b in bs:
        for dd in re.findall(r"<dd>(.*?)</dd>", b, re.S):
            text = re.sub(r" \[[\d, ]+\]", "", plain(dd))
            assert letters(text) in pdf, f"{name}: box text not in the PDF: {text}"
            for s in re.split(r"(?<=[.:])\s+(?=[A-Z])", text):
                if len(s) > 45:
                    sentences.setdefault(letters(s), (name, s))
assert pdf.count(letters("ARG tiers (this pipeline's own groups")) == bool(want_legend)

# references: numbered by first citation, the same entry in both documents
cited = [int(n) for name in order for b in boxes.get(name, []) for n in re.findall(r'methods\.html#ref-(\d+)"', b)]
first = list(dict.fromkeys(cited))
assert first == list(range(1, len(first) + 1)), f"references not numbered by first citation: {cited}"
refs = {int(n): plain(t) for n, t in re.findall(r'<li id="ref-(\d+)">(.*?)</li>', pages["methods"], re.S)}
assert set(first) <= set(refs), (first, sorted(refs))
at = pdf.rfind("references")
for n in sorted(refs):  # the list itself, in order: each title after the one before it
    parts = re.split(r"\. ", refs[n].split(" doi:")[0])[1:]  # without the authors, whom the PDF abbreviates
    title = letters(max(parts or [refs[n]], key=lambda x: len(letters(x))))[:40]
    here = pdf.find(title, at)
    assert here >= at > 0, f"reference {n} is not in this place of the PDF's list: {refs[n]}"
    at = here

# nothing is said twice
for name in order:
    if name == "dictionary":
        continue  # the tables' descriptions stand on their own
    rest = letters(plain(re.sub(r"<(script|style|table)\b.*?</\1>", " ", BOX.sub(" ", pages[name]), flags=re.S)))
    for key, (where, s) in sentences.items():
        assert key not in rest, f"{name}: repeats a sentence of the box of {where}: {s}"
    for s in REPLACED:
        assert letters(s) not in rest, f"{name}: still has '{s}'"
if "assembly" in boxes:
    assert ("share of reads on contigs" in plain(boxes["assembly"][0])) == ("assembly" in takeaways), boxes["assembly"]
if "compare" in takeaways:  # the merge has samples without a read-level ARG method
    assert takeaways["compare"].startswith("In the samples compared") == (run == "merge"), takeaways["compare"]
# README.md and LLM_GUIDE.md have no boxes: they keep the caveats the report's boxes took over
if run in ("full", "merge"):
    for doc in ("README.md", "LLM_GUIDE.md"):
        words = re.sub(r"\s+", " ", (out / doc).read_text(encoding="utf-8"))
        for s in ("is not culture", "SARG types are not CARD drug classes", "richness grows with depth",
                  "classified fractions of different profilers are not comparable"):
            assert s in words, f"{doc}: lost the caveat '{s}'"
print(f"{sum(map(len, boxes.values()))} boxes, {len(takeaways)} takeaway(s), {len(first)} reference(s)")
