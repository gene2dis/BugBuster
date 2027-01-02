#!/usr/bin/env python3
"""The words the summary documents may not use (roadmap Phase 45b), for tests/bin/test_summary_report_language.sh.

    report_language.py <summary folder> --ran <tool,tool,...> [--pdf-text report.txt] [--pdf-prose prose.txt]
    report_language.py --templates <assets/report>

Reads README.md, LLM_GUIDE.md, every page of report/ and the text of the PDF, prints each breach and exits 1 if there
is one. With --templates, the flag and history rules on the text of every template, which also covers the sentences no
fixture prints. The reader of these documents did not build the pipeline and does not know its history. Rules:

  flag      a command-line option (--word) anywhere.
  snake     a name_with_underscores in running text (column, table and figure names).
  history   a remark on an older version of the pipeline, or on how it was developed (HISTORY below).
  unfilled  a placeholder or a condition the code did not fill in ({name}, <<name>>, [[condition|text]]).
  not-run   the name of a tool (TOOLS below) that did not run in any results directory of the summary.

Allowed, because the reader needs them there:

  flag      the list of settings in Methods (<pre> in the HTML, "Settings" in the PDF and in README.md), and
            LLM_GUIDE.md's stage catalogue, which tells a script which option turns each stage on.
  snake     table headers and cells (the PDF is read for this rule without its tables: --pdf-prose); text in <code> or
            backticks; the "(tables/<name>.tsv)" source of a table; the data dictionary page; the lists of tables and
            columns in README.md and all of LLM_GUIDE.md, which exist to give the exact names; the codes a table cell
            can hold (NA_...); the run's own names (samples, batches, reference databases: run_names()).
  not-run   the one sentence that lists the stages that did not run ("Did not run: ..."), LLM_GUIDE.md's stage
            catalogue, and the run's own data (table cells: a PanRes or CARD name can hold a tool's name).
"""

import argparse
import csv
import glob
import html
import re
import sys
from pathlib import Path

FLAG = re.compile(r"(?<![\w)-])--[a-z][\w-]*")  # not the chemical NAD(+)--rifampin
UNFILLED = re.compile(r"\{[a-z_]+(?: or [^{}]*|\[[^{}]*\])?\}|<<\w+>>|\[\[[!\w,&()]+\|")
SNAKE = re.compile(r"(?<![\w./<-])[A-Za-z][A-Za-z0-9]*(?:_[A-Za-z0-9<>]+)+_?")
VALUES = re.compile(r"results_summary|NA_\w+")
HISTORY = [
    r"\bdeprecated\b", r"\balias(?:es)? (?:of|for)\b|\bdeprecated alias\b", r"\blegacy\b", r"\bolder\b", r"\bold (?:name|version|scheme)",
    r"\bno longer\b", r"\bformer(?:ly)?\b", r"\bpreviously\b", r"\bearlier (?:version|release|run)s?\b", r"\brenamed\b",
    r"\bmade before\b", r"\bbefore it was\b", r"\bkept for the (?:column )?names?\b", r"\bsuperseded\b",
    r"\b(?:is|are) not used\b", r"\bnot summarised yet\b", r"\bnot recorded\b", r"\bPhase \d", r"\bowner decision\b",
    r"\bchecked on a single\b", r"\bin the evaluation\b", r"\breference assemblies\b", r"\bsearch of its own\b",
    r"\bhow far to trust\b", r"\bnot a filter\b", r"\bZhang et al\b",
]
# the names a reader could take for a result of the run: {name for --ran: how it is written}
TOOLS = {
    "fastp": r"\bfastp\b", "nonpareil": r"\bnonpareil\b",
    "kraken2": r"\bkraken ?2\b|\bbracken\b", "sourmash": r"\bsourmash\b", "sylph": r"\bsylph\b", "motus": r"\bmOTUs?\b",
    "kmarvel": r"\bK-?MARVEL\b", "rgi": r"\bRGI\b", "args_oap": r"\bARGs-OAP\b", "sarg": r"\bSARG\b",
    "argnorm": r"\bargNorm\b", "card": r"\bCARD\b", "deeparg": r"\bDeepARG\b", "amrfinderplus": r"\bAMRFinderPlus\b",
    "genomad": r"\bgeNomad\b", "checkv": r"\bCheckV\b", "integronfinder": r"\bIntegronFinder\b",
    "isescan": r"\bISEScan\b", "metabuli": r"\bMetabuli\b", "panres": r"\bPanRes\b",
    "megahit": r"\bMEGAHIT\b", "bbnorm": r"\bBBNorm\b", "featurecounts": r"\bfeatureCounts\b",
    "checkm2": r"\bCheckM2\b", "mimag": r"\bMIMAG\b", "gtdbtk": r"\bGTDB-Tk\b", "gunc": r"\bGUNC\b",
    "bakta": r"\bBakta\b", "galah": r"\bgalah\b", "coverm": r"\bCoverM\b", "metabat2": r"\bMetaBAT ?2\b",
    "microbecensus": r"\bMicrobeCensus\b", "cpge": r"\bCPGE\b", "tpm": r"\bTPM\b", "rpkm": r"\bRPKM\b|\bRPKG\b",
    "eggnog": r"\beggNOG\b", "dbcan": r"\bdbCAN\b", "woltka": r"\bWoltka\b", "superfocus": r"\bSUPER-FOCUS\b",
    "humann": r"\bHUMAnN\b",
}
NOT_RUN = re.compile(r"Did not run: [^.]*\.")
HISTORY_RE = re.compile("|".join(HISTORY), re.I)


def squeeze(text):
    return re.sub(r"\s+", " ", text.replace("\u200b", "")).strip()


def html_text(source, cells=True, names=True):
    """A page's text: without the settings list, and without the tables (cells=False) or <code> and the tables'
    sources (names=False) when asked."""
    t = re.sub(r"<(script|style|pre|svg)\b.*?</\1>", " ", source, flags=re.S)
    if not cells:
        t = re.sub(r"<table\b.*?</table>", " ", t, flags=re.S)
    if not names:
        t = re.sub(r"<code>.*?</code>", " ", t, flags=re.S)
        t = re.sub(r'<span class="src">.*?</span>', " ", t, flags=re.S)
    t = re.sub(r"</(p|li|div|figcaption|h\d|td|th|a|title)>", " | ", t)
    return squeeze(html.unescape(re.sub(r"<[^>]+>", "", t)))


def md_text(source, skip=(), names=True):
    """A Markdown document without the sections in skip (heading text, as a regular expression); names=False also
    drops the tables, the code and the definition lists ("- `column`: ...")."""
    out, off = [], 0
    for line in source.split("\n"):
        h = re.match(r"(#+) (.*)", line)
        if h:
            if off and len(h[1]) <= off:
                off = 0
            if not off and any(re.match(s, h[2]) for s in skip):
                off = len(h[1])
        if off:
            continue
        if not names:
            if line.startswith("|"):
                continue
            line = re.sub(r"`[^`]*`", " ", line)
        out.append(line)
    return squeeze("\n".join(out))


def run_names(folder):
    """The names the run itself brought: its samples, batches, database labels and bins, longest first."""
    with open(folder / "tables" / "samples_qc.tsv", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    names = {r[c] for r in rows for c in r if c in ("sample", "batch") or c.startswith("taxonomy_db")}
    names |= {n.partition("_")[2] for n in names}  # a profile's label is <profiler>_<database>
    mags = folder / "tables" / "mags.tsv"
    if mags.exists():
        with open(mags, encoding="utf-8") as f:
            names |= {r["bin"] for r in csv.DictReader(f, delimiter="\t")}
    return sorted((n for n in names if "_" in n), key=len, reverse=True)


def around(text, m):
    return f"...{text[max(0, m.start() - 70):m.end() + 40]}..."


def breaches(where, text, rule, pattern, allowed=None):
    return [(where, rule, m[0], around(text, m)) for m in pattern.finditer(text)
            if allowed is None or not allowed.fullmatch(m[0])]


def scan(folder, ran, pdf_text=None, pdf_prose=None):
    folder = Path(folder)
    unknown = set(ran) - set(TOOLS)
    assert not unknown, f"not a tool of TOOLS: {sorted(unknown)}"
    absent = [(n, re.compile(p, 0 if n in ("rgi", "card", "tpm") else re.I)) for n, p in TOOLS.items() if n not in ran]
    out = []
    own = run_names(folder)

    def snake(where, text):
        for n in own:
            text = text.replace(n, " ")
        out.extend(breaches(where, text, "snake", SNAKE, VALUES))

    def tools(where, text):
        text = NOT_RUN.sub(" ", text)
        for _, pattern in absent:
            out.extend(breaches(where, text, "not-run", pattern))

    pages = sorted(glob.glob(str(folder / "report" / "**" / "*.html"), recursive=True))
    assert pages, f"no page in {folder}/report"
    for p in pages:
        src, where = Path(p).read_text(encoding="utf-8"), str(Path(p).relative_to(folder))
        everything = html_text(src)
        out += breaches(where, everything, "flag", FLAG)
        out += breaches(where, everything, "history", HISTORY_RE) + breaches(where, everything, "unfilled", UNFILLED)
        dictionary = where.endswith("dictionary.html")
        if not dictionary:
            snake(where, html_text(src, cells=False, names=False))
        tools(where, everything if dictionary else html_text(src, cells=False))
    readme = (folder / "README.md").read_text(encoding="utf-8")
    body = md_text(readme, skip=["Settings"])
    out += breaches("README.md", squeeze(readme), "unfilled", UNFILLED)
    out += breaches("README.md", body, "flag", FLAG) + breaches("README.md", body, "history", HISTORY_RE)
    snake("README.md", md_text(readme, skip=["Settings", "Tables"], names=False))
    tools("README.md", body)
    guide = (folder / "LLM_GUIDE.md").read_text(encoding="utf-8")
    body = md_text(guide, skip=["Stages", "Settings"])
    out += breaches("LLM_GUIDE.md", body, "flag", FLAG)
    out += breaches("LLM_GUIDE.md", squeeze(guide), "history", HISTORY_RE)
    out += breaches("LLM_GUIDE.md", squeeze(guide), "unfilled", UNFILLED)
    tools("LLM_GUIDE.md", body)
    if pdf_text:
        text = squeeze(re.sub(r"(?<=\w)-\n\s*(?=[a-z])", "", Path(pdf_text).read_text(encoding="utf-8")))
        assert len(text) > 2000, f"{pdf_text}: {len(text)} characters, the PDF was not read"
        settings = re.sub(r"\bSettings\b.*?\bSoftware and databases\b", " ", text[text.index("This summary covers"):])
        out += breaches("PDF", settings, "flag", FLAG) + breaches("PDF", text, "history", HISTORY_RE)
    if pdf_prose:
        text = squeeze(Path(pdf_prose).read_text(encoding="utf-8"))
        assert len(text) > 2000, f"{pdf_prose}: {len(text)} characters, the PDF was not read"
        text = re.sub(r"\bSettings\b.*?\bSoftware and databases\b", " ", text[text.index("This summary covers"):])
        snake("PDF", text)
        tools("PDF", text)
    return out


def scan_templates(folder):
    """The flag and history rules on the HTML (Jinja) and PDF (Typst) templates, without their comments."""
    out = []
    files = sorted(Path(folder).glob("html/*.html")) + sorted(Path(folder).glob("typst/*.typ"))
    assert len(files) > 30, files
    for p in files:
        t = re.sub(r"{#.*?#}|<(script|style)\b.*?</\1>", " ", p.read_text(encoding="utf-8"), flags=re.S)
        t = "\n".join(x for x in t.split("\n") if not x.lstrip().startswith("//"))
        out += breaches(p.name, t, "flag", FLAG) + breaches(p.name, t, "history", HISTORY_RE)
    return out


# each rule finds what it is for, and leaves the allowed text alone
assert FLAG.search("the --min_reads option") and FLAG.search("(--a)") and not FLAG.search("a -- b") and not FLAG.search("x--y")
assert SNAKE.search("its n_genes column") and SNAKE.search("arg_saturation_<method>") and not SNAKE.search("K-MARVEL 4.0")
assert all(UNFILLED.search(x) for x in ("the {group_by or 'group'} of", "{n}", "<<rgi_cov>>", "[[!merge|a]]"))
assert not UNFILLED.search("[x](y) {\"a\": 1} <sample> a|b")
assert HISTORY_RE.search("another, older scheme") and not HISTORY_RE.search("a cholder holder")
assert not SNAKE.search(html_text('<p>a <code>n_genes</code></p><table><tr><td>n_x</td></tr></table>', False, False))
assert SNAKE.search(html_text("<p>its n_genes</p>", False, False))
assert md_text("# A\nx\n## Tables\ny_z\n### T\nq\n## B\nw", ["Tables"]) == "# A x ## B w"
assert NOT_RUN.sub("", "a Did not run: RGI, DeepARG. b") == "a  b"

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", nargs="?")
    ap.add_argument("--ran", default="")
    ap.add_argument("--templates")
    ap.add_argument("--pdf-text")
    ap.add_argument("--pdf-prose")
    a = ap.parse_args()
    if bool(a.folder) == bool(a.templates) or bool(a.folder) != bool(a.ran):
        ap.error("give a summary folder with --ran, or --templates")
    found = scan_templates(a.templates) if a.templates else \
        scan(a.folder, [x for x in a.ran.split(",") if x], a.pdf_text, a.pdf_prose)
    seen = {}
    for where, rule, word, context in found:
        seen.setdefault((rule, where, word, context), None)
    for rule, where, word, context in sorted(seen):
        print(f"{rule:8} {where}: {word}  {context}")
    print(f"{len(seen)} breaches")
    sys.exit(1 if seen else 0)
