"""The report model of bin/results_summary.py: what the PDF (bin/summary_pdf.py, Typst) and the HTML site
(bin/summary_site.py, Jinja) show, built once so the two differ only in their prose.

One fixed section order; a section is left out when its stage did not run (or found nothing). Each section holds its
facts (numbers the prose cites), its figures and tables, each with a number given here in document order, and its
captions. Tables are formatted to text here: the HTML shows up to `html_rows` rows (sortable, filterable), the PDF
at most PDF_MAX_ROWS rows and PDF_MAX_COLS columns, with a pointer to the full TSV. Methods list every tool and
database of software_versions.yml with the references of assets/report/references.yml.
"""

import csv
from pathlib import Path

import numpy as np
import pandas as pd

from summary_argnorm import found_by_tools
from summary_args import METHOD_LABELS
from summary_common import (CPGE_LABEL, IS_NEAR_BP, IS_NEAR_KB, NA_LOW_DEPTH, die, first_value, generated_date,
                            warn)
from summary_contigs import CHECKV_COUNTS, CHECKV_TIER_ORDER
from summary_docs import TIER_MEANING, not_read_pairs, stage_pitfalls, table_doc, tier_basis, tier_categories
from summary_figures import short_count
from summary_metal_biocide import (ACID_COMPOUND, NOT_NORMALISED, READ_STATUS_COLUMN, READ_TOTAL_COLUMNS,
                                   in_class)
from summary_samples import sample_pages

PDF_MAX_ROWS = 60
PDF_MAX_COLS = 14
PORTRAIT_MM = 183  # text width of a portrait page; a wider PDF table goes on a landscape page

# (id, title, HTML page)
SECTIONS = [
    ("overview", "Overview", "index.html"),
    ("depth", "Sequencing depth", "depth.html"),
    ("samples", "Samples", "samples.html"),
    ("taxonomy", "Taxonomy", "taxonomy.html"),
    ("args", "Antimicrobial resistance genes", "args.html"),
    ("compare", "Comparison of ARG methods", "compare.html"),
    ("sarg", "ARGs-OAP (SARG)", "sarg.html"),
    ("functional", "Functional profile (read level)", "functional.html"),
    ("assembly", "Assembly", "assembly.html"),
    ("mags", "MAGs", "mags.html"),
    ("contig_args", "ARGs on contigs", "contig_args.html"),
    ("bin_args", "ARGs of MAGs", "bin_args.html"),
    ("metal_biocide", "Metal and biocide resistance", "metal_biocide.html"),
    ("contig_functional", "Functional profile (contig level)", "contig_functional.html"),
    ("methods", "Methods", "methods.html"),
    ("dictionary", "Data dictionary", "dictionary.html"),
]
PAGE = {sid: page for sid, _, page in SECTIONS}


def fmt(v):
    """A cell as text: floats to 3 significant digits (thousands separated from 1,000), large ints separated,
    missing as blank."""
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (float, np.floating)):
        if np.isnan(v):
            return ""
        if v == 0:
            return "0"
        # round to 3 significant digits first: 999.6 rounds to 1000 and is written as 1,000, not as 1e+03 (R5-08)
        r = float(f"{v:.3g}")
        return f"{r:.3g}" if abs(r) < 1000 else f"{v:,.0f}"
    if isinstance(v, (int, np.integer)):
        return f"{v:,}" if abs(v) >= 10000 else str(v)
    if v is pd.NA or v is pd.NaT:
        return ""
    return str(v)


def table_width_mm(header, rows, pt=6.5, wrap=36):
    """Estimated natural width of a PDF table: per column its longest cell (long text wraps at about wrap
    characters), at pt type, plus the cell padding."""
    width = 0.0
    for i, h in enumerate(header):
        longest = max([len(h)] + [len(r[i]) for r in rows])
        width += min(longest, wrap) * pt * 0.3528 * 0.56 + 2.5
    return width


class Numbering:
    def __init__(self):
        self.fig = 0
        self.tab = 0


def table_entry(nums, df, name, caption, index=False, html_rows=500, pdf=True, pdf_columns=None, tsv=None,
                pdf_rows=PDF_MAX_ROWS):
    """A numbered table: header and text rows for the HTML (up to html_rows) and the PDF (capped)."""
    if df is None:
        return None
    d = df.reset_index() if index else df
    nums.tab += 1
    tsv = tsv if tsv is not None else name
    total = len(d)
    hd = d.head(html_rows)
    out = {"no": nums.tab, "name": name, "caption": caption, "tsv": f"tables/{tsv}.tsv" if tsv else "",
           "header": [str(c) for c in hd.columns], "rows": [[fmt(v) for v in r] for r in hd.itertuples(index=False)],
           "n_rows": total, "html_note": "", "pdf": None}
    if total > html_rows:
        out["html_note"] = (f"First {html_rows:,} of {total:,} rows; the full table is tables/{tsv}.tsv"
                            if tsv else f"First {html_rows:,} of {total:,} rows.")
    if pdf:
        p = d[pdf_columns] if pdf_columns else d
        notes = []
        if p.shape[1] > PDF_MAX_COLS:
            notes.append(f"first {PDF_MAX_COLS} of {p.shape[1]} columns")
            p = p.iloc[:, :PDF_MAX_COLS]
        elif pdf_columns and len(pdf_columns) < d.shape[1]:
            notes.append(f"{len(pdf_columns)} of {d.shape[1]} columns")
        if total > pdf_rows:
            notes.append(f"first {pdf_rows} of {total:,} rows")
            p = p.head(pdf_rows)
        note = ""
        if notes:
            note = ("Shown: " + " and ".join(notes) + (f"; the full table is tables/{tsv}.tsv and the HTML report."
                                                         if tsv else "; the full table is in the HTML report."))
        rows = [[fmt(v) for v in r] for r in p.itertuples(index=False)]
        header = [str(c) for c in p.columns]
        out["pdf"] = {"header": header, "rows": rows, "note": note,
                      "landscape": table_width_mm(header, rows) > PORTRAIT_MM}
    return out


def figure_entry(nums, fw_records, key):
    r = next((x for x in fw_records if x["key"] == key), None)
    if r is None:
        return None
    nums.fig += 1
    return {"no": nums.fig, "key": key, "title": r["title"], "caption": r["caption"], "width_mm": r["width_mm"],
            "height_mm": r["height_mm"], "interactive": r.get("interactive")}


class Section:
    def __init__(self, sid, nums, records, title=None, page=None, template=None):
        """title, page, template: for a section that is not in SECTIONS, a further profiler's taxonomy section
        (id taxonomy_<profiler>), which is rendered with the taxonomy templates."""
        self.id = sid
        self.title = title or dict((s, t) for s, t, _ in SECTIONS)[sid]
        self.page = page or PAGE[sid]
        self.template = template or sid
        self.nums, self.records = nums, records
        self.facts, self.figures, self.tables, self.lists = {}, {}, {}, {}

    def fig(self, key):
        e = figure_entry(self.nums, self.records, key)
        if e:
            self.figures[key] = e
        return e

    def table(self, slot, df, name, caption, **kw):
        if df is None:
            return None
        e = table_entry(self.nums, df, name, caption, **kw)
        self.tables[slot] = e
        return e

    def as_dict(self):
        return {"id": self.id, "title": self.title, "page": self.page, "template": self.template,
                "facts": self.facts, "figures": self.figures, "tables": self.tables, "lists": self.lists}


# ---- text shared by both documents (lists, captions, notes): one copy here

def reading_guide(ctx):
    """Units, ARG method notes and tier rows for the methods section."""
    s = ctx["summary"]
    units = [f"Counts are read pairs, except where a column says otherwise: {not_read_pairs()}. Reads_report.csv "
             "counts single reads.",
             "K-MARVEL / RGI ARG abundance is RPKM: read pairs per kb of reference gene per million clean read pairs, "
             "comparable between samples of different depth."]
    if ctx.get("sarg"):
        units.append("ARGs-OAP abundance is copies per cell (SARG copies / ARGs-OAP cells), a different unit: do not "
                     "add it to RPKM.")
    if (ctx.get("functional") or {}).get("unit") == "cpge":
        units.append("The read functional profile is in CPGE: reads per kb of gene per genome equivalent, "
                     "the genome equivalents estimated with MicrobeCensus. It is proportional to copies per genome, not an estimate of them: a single-copy "
                     "gene found in every genome is about 1000 / read length, less where the reference misses part "
                     "of the community.")
    units.append(f"Samples with fewer than {ctx['min_pairs']:,} clean read pairs are low depth: a gene or taxon not "
                 f"found there is reported as {NA_LOW_DEPTH} (unknown), not as absent.")
    methods = []
    am = s.get("arg_methods", [])
    if "K-MARVEL" in am:
        methods.append(("K-MARVEL", "assembles resistance genes from the reads and reports a call per gene (CARD), "
                                    "with its supporting read pairs."))
    if "RGI" in am:
        methods.append(("RGI bwt", "maps the reads to CARD and WildCARD and lists every gene with at least one "
                                   "mapped read, fragments of related genes included; this summary counts a gene "
                                   f"when reads cover at least {ctx.get('rgi_min_coverage', 80):g} % of its "
                                   "best-covered reference sequence."))
        methods.append(("RGI k-mer (pathogen of origin)", "assigns a gene's reads to the species they come from "
                        "(rgi_kmer_hosts); rgi_host_check says whether the top species is a watchlist pathogen. "
                        "WildCARD holds resistance genes of gut commensals too, so a tier 1 gene whose reads point "
                        "to a commensal may be a related gene, not the clinical one."))
    if ctx.get("sarg"):
        base = ("searches ARG-like reads against SARG and divides their copies (reads weighted by the share of the "
                "reference they cover) by its own cell estimate. ")
        if ctx.get("args_oap_compared"):
            methods.append(("ARGs-OAP", base + "argNorm maps each hit's SARG sequence to a CARD ARO, which gives "
                                        "the hits a CARD gene and tier (arg_sarg_card) and puts ARGs-OAP in the "
                                        "method comparison by detection (at least "
                                        f"{ctx.get('args_oap_min_hits', 3)} hits with a Perfect, Strict or Manual "
                                        "mapping; Loose mappings never count)."))
        elif "arg_sarg_card" in ctx["tables"] and ctx.get("argnorm_card"):
            methods.append(("ARGs-OAP", base + "argNorm maps each hit's SARG sequence to a CARD ARO, which gives "
                                        "the hits a CARD gene and tier (arg_sarg_card); with no K-MARVEL or RGI run "
                                        "there is no method comparison."))
        elif "arg_sarg_card" in ctx["tables"]:
            methods.append(("ARGs-OAP", base + "argNorm maps each hit's SARG sequence to a CARD ARO "
                                        "(arg_sarg_card); without the K-MARVEL database's CARD metadata the hits "
                                        "get no gene family or tier."))
        else:
            methods.append(("ARGs-OAP", "searches ARG-like reads against SARG and divides their copies (reads "
                                        "weighted by the share of the reference they cover) by its own cell "
                                        "estimate. SARG names differ from CARD's, so ARGs-OAP has its own section, "
                                        "without tiers."))
    tiers = []
    # the CARD methods' tiers, and those argNorm's CARD mapping gives ARGs-OAP and DeepARG hits (Phase 27b)
    if s.get("n_tier1") is not None or {"arg_sarg_card", "arg_deeparg_card"} & set(ctx.get("tables", {})):
        bases = tier_basis(ctx.get("arg_priority", ""))
        for tier, cats in tier_categories(ctx.get("arg_priority", "")).items():
            label, meaning = TIER_MEANING[tier]
            tiers.append([f"Tier {tier}", label, meaning, "; ".join(cats), "; ".join(bases.get(tier, []))])
    return units, methods, tiers


def caveats(ctx):
    """The fixed caveats, each only when the method it is about ran (R5-06), then the stage pitfalls (the stage
    methods are a list of their own, R5-23)."""
    s = ctx["summary"]
    am = s.get("arg_methods", [])
    qc = (ctx["tables"].get("samples_qc") or (None,))[0]
    profiler = first_value(qc, "taxonomy_db") if qc is not None else ""
    # with several profilers the sylph caveat applies when any of them is sylph
    if any(e["profiler"] == "sylph" for e in s.get("taxonomy_profilers") or []):
        profiler = "sylph"
    arg_long = (ctx["tables"].get("arg_long") or (None,))[0]
    out = [
        "Counts are read pairs (Reads_report.csv counts single reads, so its numbers are twice those here), except "
        f"where a column says otherwise: {not_read_pairs()}. Do not divide a single-read count by clean_pairs "
        "without halving it.",
        f"Samples with fewer than {ctx['min_pairs']:,} clean read pairs are flagged as low depth. A gene or taxon not "
        f"found there is reported as unknown ({NA_LOW_DEPTH}), not as absent.",
    ]
    if am:
        out += [
            "ARG RPKM = supporting read pairs / (reference gene length in kb) / (clean read pairs in millions). It is "
            "comparable between samples, but it is not copies per cell.",
            "Read-level allele calls are unstable among close variants (TEM-1 vs TEM-117), so genes are summarised "
            "with the allele number removed. ESBL status of TEM/SHV depends on the allele and is not called.",
            "Tier 4 (variant-model) hits are detections of a gene that becomes resistant by mutation. Only rows with "
            "resistance_snp_status 'card_snp_present' carry a mutation CARD lists for resistance, and CARD also "
            "lists some common polymorphisms.",
            "Alleles of one gene in one sample usually share their reads, so a gene is represented by its "
            "best-supported allele; allele rows are never summed.",
        ]
    if arg_long is not None and "candidate_hosts" in arg_long.columns:
        out.append("Candidate hosts are species that co-occur in the sample and are known CARD carriers of the ARO. "
                   "They are not linkage: confirming the host needs assembly or long reads.")
    if "RGI" in am:
        out += [
            f"RGI bwt maps reads to CARD and WildCARD and reports every gene with at least one mapped read; the "
            f"summary counts an RGI gene when reads cover at least {ctx.get('rgi_min_coverage', 80):g} % of its "
            "best-covered reference sequence (--rgi_summary_min_coverage). RGI counts mates separately, so its read "
            "pairs are mapped reads / 2; a gene's RGI abundance sums its AROs, because KMA assigns each read to one "
            "reference.",
            "WildCARD includes resistance-gene sequences found in the genomes of many species, gut commensals among "
            "them, so RGI can report a gene (poxtA, vanD-type, ...) from a related sequence of a commensal. RGI's "
            "k-mer pathogen-of-origin call (rgi_kmer_hosts, from the reads themselves) helps: rgi_host_check says "
            "whether the top host is a watchlist pathogen.",
        ]
    if profiler.startswith("sylph"):
        out.append("The sylph classified fraction is skewed upward when many reads come from genomes absent from the "
                   "database (BugBuster --sylph_read_seq_id corrects it). Taxonomic abundance is relative to the "
                   "profiled community.")
    elif profiler:
        out.append("Taxonomic abundance is relative to the profiled community.")
    mo = s.get("motus")
    if mo:
        few = (f" Here the profiles rest on {mo['inserts_min']:,} to {mo['inserts_max']:,} marker-gene inserts per "
               "sample (samples_qc motus_marker_inserts)." if mo.get("inserts_min") is not None else "")
        out.append("mOTUs profiles the reads on its marker genes only, a small share of a sample, and its classified "
                   "fraction is the share of those marker-gene inserts assigned to a mOTU, not a share of reads. A "
                   "profile resting on few marker inserts (a small or low-biomass sample) is low-confidence: mOTUs "
                   "then calls few species and leaves a large unassigned share." + few + " Its taxonomy is the GTDB "
                   + (f"release {mo['gtdb']}" if mo.get("gtdb") else "release") + " of the mOTUs database, which can "
                   "differ from the release another profiler's database uses.")
    # the watchlist is read only by the taxonomy section and RGI's host check, so its caveats need one of them
    watch = ctx.get("watchlist") is not None and (bool(profiler) or "RGI" in am)
    editable = (["tier rules (assets/arg_priority_tiers.tsv)"] if am else []) + \
        (["watchlist (assets/summary_watchlist.tsv)"] if watch else [])
    if editable:
        verb = "are editable tables" if len(editable) > 1 else ("are an editable table" if am else "is an editable table")
        out.append(f"The {' and the '.join(editable)} {verb}.")
    if watch:
        out.append(f"Watchlist: the taxa in the watchlist table, from {ctx.get('watchlist_path', '')}. The default "
                   "list holds the ESKAPE pathogens, the bacteria of the WHO Bacterial Priority Pathogens List 2024 "
                   "and of the CDC Antibiotic Resistance Threats Report 2019, and a few other species of clinical "
                   "interest; each row names its source. A species row matches the species, a genus row every "
                   "species of the genus, GTDB suffixes removed.")
    # the stage methods have their own list in the report (stage_method_notes), not under Caveats (R5-23)
    return out + stage_pitfalls(ctx)


FLAG_TITLES = {"tier1": "Tier 1 genes", "single": "Tier 1 genes found by one method only",
               "homolog": "Tier 1 calls that may be commensal relatives", "low_depth": "Depth",
               "dropped_samples": "Samples dropped by --min_read_sample",
               "low_coverage": "Sequencing coverage (Nonpareil)", "empty_assembly": "Assemblies without contigs",
               "low_arg_saturation": "ARG sequencing depth",
               "profiler_left_out": "Taxonomic profilers left out"}
FLAG_SECTION = {"args": "args", "compare": "compare", "qc": "overview", "depth": "depth", "assembly": "assembly",
                "taxonomy": "taxonomy"}


# ---- references

def load_references(assets):
    """references.yml ({key: {author, title, journal, year, volume, pages, doi, type}}) and the tool -> keys map."""
    try:
        import yaml
    except ImportError:
        die("the report's references need pyyaml (conda-forge pyyaml; the pipeline's report image has it)")
    refs_path, map_path = Path(assets) / "references.yml", Path(assets) / "tool_references.tsv"
    refs = yaml.safe_load(refs_path.read_text()) if refs_path.exists() else {}
    tool_refs = {}
    if map_path.exists():
        with open(map_path) as fh:
            for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                tool_refs[row["tool"]] = {"kind": row.get("kind", "tool"),
                                          "keys": [k for k in row.get("references", "").split(";") if k],
                                          "name": row.get("name") or row["tool"]}
    for t, r in tool_refs.items():
        for k in r["keys"]:
            if k not in refs:
                warn(f"tool_references.tsv: {t} cites {k}, which references.yml does not have")
    return refs or {}, tool_refs


def tools_rows(batches, tool_refs):
    """One row per tool / database and version: name, version, kind, processes (and batches when several), keys.
    Helper entries (python, pandas, bash, ...) are left out: tool_references.tsv marks them kind 'helper'."""
    seen = {}
    for b in batches:
        for proc, tools in b["processes"].items():
            for tool, ver in tools.items():
                info = tool_refs.get(tool, {"kind": "tool", "keys": [], "name": tool})
                if info["kind"] == "helper":
                    continue
                key = (tool, ver)
                rec = seen.setdefault(key, {"tool": info["name"], "id": tool, "version": ver, "kind": info["kind"],
                                            "processes": set(), "batches": set(), "keys": info["keys"]})
                rec["processes"].add(proc)
                rec["batches"].add(b["label"])
    rows = sorted(seen.values(), key=lambda r: (r["kind"] != "tool", r["tool"].lower(), str(r["version"])))
    for r in rows:
        r["processes"] = ", ".join(sorted(r["processes"]))
        r["batches"] = ", ".join(sorted(r["batches"]))
    return rows


# cited by the methods' tiers paragraph: the WHO Bacterial Priority Pathogens List 2024 (the basis of some tier 1
# rules) and Zhang et al. 2021 (a different, omics-based risk rank the tiers do not use; roadmap Phase 27a/27b)
TIER_REFERENCES = ["who2024bppl", "zhang2021"]


def format_reference(r):
    """'Authors. Title. Journal volume, pages (year). doi:...' as plain text (the HTML list)."""
    authors = r.get("author", "").replace("{", "").replace("}", "")  # {Organisation}: one corporate author
    parts = [a.strip() for a in authors.split(" and ")] if authors else []
    if len(parts) > 5 or (parts and parts[-1] == "others"):
        names = ", ".join(p for p in parts[:3] if p != "others") + " et al."
    else:
        names = ", ".join(parts[:-1]) + (" & " if len(parts) > 1 else "") + (parts[-1] if parts else "")
    venue = r.get("journal") or r.get("publisher") or ""
    vol = f" {r['volume']}" if r.get("volume") else ""
    pages = f", {str(r['pages']).replace('--', '-')}" if r.get("pages") else ""
    doi = f" doi:{r['doi']}" if r.get("doi") else f" {r['url']}" if r.get("url") else ""  # a report: its URL
    return f"{names}. {r.get('title', '')}. {venue}{vol}{pages} ({r.get('year', '')}).{doi}"


def bibtex(refs, keys):
    """BibTeX for Typst's bibliography() of the keys cited, in that order."""
    out = []
    for k in keys:
        r = refs[k]
        kind = r.get("type", "article")
        fields = []
        for f in ("author", "title", "journal", "publisher", "year", "volume", "number", "pages", "doi", "url"):
            if r.get(f) not in (None, ""):
                v = str(r[f])
                fields.append(f"  {f} = {{{{{v}}}}}" if f == "title" else f"  {f} = {{{v}}}")
        out.append(f"@{kind}{{{k},\n" + ",\n".join(fields) + "\n}\n")
    return "\n".join(out)


def _n(n, one, many=None):
    """'1 gene' / '3 genes'."""
    return f"{n:,} {one if n == 1 else (many or one + 's')}"


def identity_cutoffs(bands, order=()):
    """The run's --metal_biocide_min_identity from metal_biocide_contig_identity's min_identity column (roadmap
    Phase 38a, RW3): one value, or one per results directory (in the order of order, the batch labels) when they
    differ; 'not recorded' for a directory made before the column."""
    if "min_identity" not in bands.columns:
        return "not recorded in these results"
    per = bands.groupby("batch", sort=False)["min_identity"].first().fillna("")
    if per.empty:  # a bands table with the column and no row
        return "not recorded in these results"
    rank = {b: i for i, b in enumerate(order)}
    per = per.loc[sorted(per.index, key=lambda b: rank.get(b, len(rank)))]
    text = {b: (f"{v} %" if str(v).strip() else "not recorded") for b, v in per.items()}
    if len(set(text.values())) == 1:
        return next(iter(text.values()))
    return "; ".join(f"{b}: {v}" for b, v in text.items())


def metal_biocide_section(ctx, nums, records):
    """The section 'Metal and biocide resistance' (roadmap Phase 36d, MR5), or None when no level ran. Every
    paragraph is keyed on the tables present; all numbers are counts of their rows."""
    t = ctx["tables"]
    long = t["metal_biocide_read_long"][0] if "metal_biocide_read_long" in t else None
    contig = t["metal_biocide_contig"][0] if "metal_biocide_contig" in t else None
    mags = t["metal_biocide_mags"][0] if "metal_biocide_mags" in t else None
    if long is None and contig is None and mags is None:
        return None
    partial = ctx.get("partial", {})
    sec = Section("metal_biocide", nums, records)
    sec.facts = {"reads": long is not None, "contigs": contig is not None, "mags": mags is not None}
    levels = [x for x, on in (("in the reads", long is not None), ("on the contigs", contig is not None),
                              ("per MAG", mags is not None)) if on]
    acid = any(ACID_COMPOUND in str(c).split(";") for d in (long, contig) if d is not None for c in d["compound"])
    level_text = " and ".join(levels) if len(levels) < 3 else f"{levels[0]}, {levels[1]} and {levels[2]}"
    intro = ["Genes that give resistance to metals and to biocides (disinfectants, antiseptics, quaternary "
             f"ammonium compounds), reported {level_text}. "
             "They are kept apart from the antimicrobial resistance genes: none is in an ARG table, tier, "
             "method comparison or count of this report, and the read-level and contig-level results are "
             "never merged with each other.",
             "Reference: the proteins that PanRes types as metal or biocide resistance (748 in release 3.0.0)"
             + (", and on the contigs also AMRFinderPlus's stress genes of subtype METAL or BIOCIDE"
                if contig is not None else "")
             + ". The versions of the tools are in the Methods section. A compound is an element name for a metal "
             "and any other PanRes compound name for a biocide; the figures leave out the antimicrobial drug "
             "classes that multidrug efflux pumps typed as biocide also carry (the tables keep them)."]
    if acid:
        intro.append("PanRes classes acid-resistance genes (gadA, gadB, gadC, gadE, hdeA, hdeB, ydeP, eefA) as "
                     "biocide. They are shown under the compound Acid; they are stress-response genes of "
                     "enteric bacteria, not disinfectant resistance.")
    sec.lists["intro"] = intro

    # ---- reads
    if long is not None:
        qc = t["samples_qc"][0]
        status = qc[READ_STATUS_COLUMN].fillna("").astype(str)
        n_ran, n_ok = int((status != "").sum()), int((status == "ok").sum())
        n_none, n_nn = int((status == "no_hit").sum()), int((status == NOT_NORMALISED).sum())
        first = (f"The stage ran on {n_ran:,} of {_n(len(qc), 'sample')}. {_n(n_ok, 'sample')} "
                 f"{'has' if n_ok == 1 else 'have'} reads on these proteins and a cell estimate"
                 + (f"; {_n(n_none, 'sample')} {'has' if n_none == 1 else 'have'} no read on them" if n_none else "")
                 + (f"; {_n(n_nn, 'sample')} could not be normalised by ARGs-OAP (no 16S or no cell estimate), so "
                    "the abundances are blank" if n_nn else "")
                 + f". {_n(long['panres_id'].nunique(), 'PanRes protein')} "
                 f"{'has' if long['panres_id'].nunique() == 1 else 'have'} reads in some sample")
        sec.lists["reads"] = [
            first,
            "Abundance is copies per cell (the tables also give copies per 16S rRNA gene copy), computed by "
            "ARGs-OAP as for SARG and from the same cell estimate. The class totals are sums over the genes; a "
            "gene of class metal+biocide counts in both, so the two totals cannot be added.",
            "The reads are assigned among the metal / biocide proteins only, so a read of a related gene that is "
            "not in that set (another efflux pump, for example) can be counted for one. Such reads add a small "
            "share to the totals, more to the biocide class, whose proteins have more relatives outside the set: "
            "read a small difference between samples with that in mind.",
            "Many biocide genes are multidrug efflux pumps that ARG databases also hold (also_drug = 1), and "
            "many are chromosomal transporters of Enterobacteriaceae: a high biocide total says such pumps are "
            "abundant, not that the community was exposed to a biocide. A read counts at 80 % identity or more, "
            "so genes of organisms far from the reference ones are missed; a low value is no evidence of absence. "
            "Do not add these copies to the SARG or CARD figures, and do not compare them with the contig-level "
            "gene counts."]
        sec.fig("metal_biocide_read_heatmap")
        cols = [c for c in ["sample", "batch"] + ctx["key_meta"] + READ_TOTAL_COLUMNS + [READ_STATUS_COLUMN]
                if c in qc.columns]
        cols = list(dict.fromkeys(cols))
        sec.table("read_samples", qc[cols], "samples_qc", "Metal and biocide resistance gene copies per sample: "
                  "class totals per cell and per 16S copy, and the stage's outcome (blank: not run on the sample).")
        top = long.assign(_v=pd.to_numeric(long["copies_per_cell"], errors="coerce")).sort_values(
            "_v", ascending=False, kind="stable").drop(columns="_v").head(50)
        sec.table("read_genes", top, "metal_biocide_read_long", "The sample and gene pairs with the highest copies "
                  "per cell (" + (f"the first 50 of {len(long):,} rows" if len(long) > 50 else f"all {_n(len(long), 'row')}")
                  + " of metal_biocide_read_long).")

    # ---- contigs
    if contig is not None:
        n = len(contig)
        n_asm = len(contig[["batch", "assembly"]].drop_duplicates())
        by = contig["found_by"].value_counts()
        homolog = int((contig["panres_ecoli_homolog"].astype(str) == "1").sum())
        n_metal = int(in_class(contig["class"], "metal").sum())
        n_bio = int(in_class(contig["class"], "biocide").sum())
        where = " in the results directories where the stage ran" if partial.get("metal_biocide_contigs") else ""
        first = (f"{_n(n, 'gene')} in {_n(n_asm, 'assembly', 'assemblies')}{where}: {n_metal:,} metal and "
                 f"{n_bio:,} biocide (a metal+biocide gene counts in both)") if n else \
            f"The stage ran{where} and found no metal or biocide resistance gene at its cutoffs"
        text = [first]
        if n:
            text.append(f"Found by both sources: {int(by.get('both', 0)):,}; by AMRFinderPlus only: "
                        f"{int(by.get('amrfinderplus', 0)):,}; by the PanRes search only: "
                        f"{int(by.get('panres', 0)):,} (found_by). Genes found by both or by AMRFinderPlus, "
                        "whose cutoffs are curated per gene, are the better supported ones. "
                        f"{_n(homolog, 'PanRes hit')} {'is' if homolog == 1 else 'are'} to a protein PanRes flags "
                        "as a homolog of an Escherichia coli K-12 gene (panres_ecoli_homolog = 1): usually a "
                        "chromosomal housekeeping gene (transport, regulation, stress response), not an acquired "
                        "resistance gene. It is a hint, not a filter.")
        text.append("The search is by similarity to known genes at high identity, so a community far from the "
                    "reference organisms has few or none: that is no evidence of absence.")
        sec.lists["contigs"] = text
        sec.fig("metal_biocide_contig_heatmap")
        pdf_cols = [c for c in ("assembly", "contig", "gene", "class", "compound", "found_by", "identity",
                                "panres_ecoli_homolog", "bin", "mobile_class", "integron_type", "is_distance_bp",
                                "is_arg") if c in contig.columns]
        sec.table("contig", contig, "metal_biocide_contig", "Metal and biocide resistance genes of the contigs, one "
                  "row per gene.", html_rows=1000, pdf_columns=pdf_cols)

        def has(col):
            return contig[col].astype(str).str.strip() != ""

        # merged results directories: a context column is blank for a directory whose tool did not run, which
        # is not "none found". Those directories' genes are left out of the count and named.
        missing = ctx.get("metal_biocide_missing", {})

        def not_run(col):
            return contig["batch"].isin(missing.get(col, []))

        def not_run_note(col, what):
            k = int(not_run(col).sum())
            if not missing.get(col):
                return ""
            return (f" {what} did not run in {', '.join(missing[col])}: "
                    f"{_n(k, 'gene')} of {'that directory' if len(missing[col]) == 1 else 'those directories'} "
                    f"{'is' if k == 1 else 'are'} not counted here.")
        mobile = []
        if "bin" in contig.columns:
            mobile.append(f"Bins: {int(has('bin').sum()):,} of the {_n(int((~not_run('bin')).sum()), 'gene')} "
                          f"{'is' if int(has('bin').sum()) == 1 else 'are'} on a "
                          "contig of a refined bin." + not_run_note("bin", "Bin labelling"))
        else:
            mobile.append("Bins: no bin labels in this run, so the table has no bin column.")
        if "mobile_class" in contig.columns:
            mc = contig["mobile_class"].astype(str)
            prov = int(has("provirus").sum()) if "provirus" in contig.columns else 0
            mobile.append(f"Plasmids and viruses (geNomad): {_n(int((mc == 'plasmid').sum()), 'gene')} on a plasmid "
                          f"contig, {int((mc == 'virus').sum()):,} on a virus contig"
                          + (f", {prov:,} in a provirus" if prov else "")
                          + f", {int((mc == 'chromosome').sum()):,} on a chromosome contig"
                          + ("; the columns are blank where geNomad did not run." if (mc == "").any() else "."))
        else:
            mobile.append("Plasmids and viruses: geNomad did not run, so it is not known which genes are on a "
                          "plasmid or a virus contig.")
        if "integron_id" in contig.columns:
            k = int(has("integron_id").sum())
            if k:
                kinds = contig.loc[has("integron_id"), "integron_type"].value_counts()
                in_int = sorted(set(contig.loc[has("integron_id"), "gene"]), key=str.lower)
                mobile.append(f"Integrons (IntegronFinder): {_n(k, 'gene')} in an integron ("
                              + ", ".join(f"{v:,} {name}" for name, v in kinds.items()) + "): "
                              + ", ".join(in_int[:12])
                              + (f" and {len(in_int) - 12:,} more" if len(in_int) > 12 else "") + ".")
            else:
                mobile.append("Integrons (IntegronFinder): it ran, and none of these genes is in an integron it "
                              "reported.")
            mobile[-1] += not_run_note("integron_id", "IntegronFinder")
        else:
            mobile.append("Integrons: IntegronFinder did not run, so it is not known whether any of these genes "
                          "is in an integron.")
        if "is_distance_bp" in contig.columns:
            dist = pd.to_numeric(contig["is_distance_bp"], errors="coerce")
            mobile.append(f"Insertion sequences (ISEScan, on the contigs of these genes and of the ARG genes): "
                          f"{_n(int(dist.notna().sum()), 'gene')} on a contig with an IS element, "
                          f"{int((dist <= IS_NEAR_BP).sum()):,} within {IS_NEAR_KB} of one."
                          + not_run_note("is_distance_bp", "ISEScan"))
        else:
            mobile.append("Insertion sequences: ISEScan did not run.")
        sec.lists["mobile"] = mobile

        co = t["metal_biocide_cooccurrence"][0]
        tools_ran = bool((contig["arg_tools"].astype(str) != "").any()) if n else False
        if n and not tools_ran:
            sec.facts["cooccurrence"] = ("No ARG tool ran on the contigs, so it is not known which of these genes "
                                         "share a contig with an ARG gene")
        else:
            n_co = int((co["cooccurs_with_arg"].astype(str) == "1").sum())
            n_arg = int((co["is_arg"].astype(str) == "1").sum())
            sec.facts["cooccurrence"] = (
                f"{_n(n_co, 'gene')} {'is' if n_co == 1 else 'are'} on a contig that also carries an ARG gene and "
                f"{'is' if n_co == 1 else 'are'} not called an ARG by any tool (cooccurs_with_arg = 1). "
                f"{_n(n_arg, 'gene')} {'is' if n_arg == 1 else 'are'} called an ARG by an ARG tool on the same gene "
                "(is_arg = 1; mostly multidrug efflux pumps): marked, and not counted as co-occurring. Sharing a "
                "contig is the evidence for co-selection that an assembly can give; short contigs hide most of it")
        sec.table("cooccurrence", co, "metal_biocide_cooccurrence", "Metal and biocide resistance genes on a contig "
                  "with an ARG gene, and those an ARG tool itself calls an ARG.",
                  pdf_columns=[c for c in ("assembly", "contig", "gene", "class", "compound", "is_arg",
                                           "arg_called_by", "cooccurs_with_arg", "contig_other_args")
                               if c in co.columns])
        bands = t["metal_biocide_contig_identity"][0]
        g = pd.to_numeric(bands["genes"], errors="coerce").fillna(0)
        per = g.groupby([bands["class"], bands["identity_band"]]).sum()

        def band_text(cls):
            hi, mid, lo = (int(per.get((cls, b), 0)) for b in (">=90", "70-90", "50-70"))
            return f"{cls}: {hi:,} at 90 % or more, {mid:,} at 70-90 % and {lo:,} at 50-70 %"
        cutoffs = identity_cutoffs(bands, [b["label"] for b in ctx["batches"]])
        sec.facts["identity"] = (
            "Counted over every Pyrodigal protein, by the identity of its best PanRes hit at the coverage cutoff, "
            f"per class (a metal+biocide protein counts in both): {band_text('metal')}; {band_text('biocide')} "
            "(PanRes search only). The bands are fixed and count every hit whatever the identity cutoff; the "
            f"reported genes are those at the run's identity cutoff ({cutoffs}), which finds genes "
            "close to the reference organisms. Hits below the cutoff are distant homologs, whose function is not "
            "established and which are not reported as genes")
        sec.table("identity", bands, "metal_biocide_contig_identity", "Proteins per assembly, class and identity "
                  "band of their best PanRes hit.")

    # ---- MAGs
    if mags is not None:
        n = len(mags)
        key = ["batch", "assembly", "bin"]
        n_mags = len(mags[key].drop_duplicates())
        all_mags = t["mags"][0] if "mags" in t else None
        total = int(pd.to_numeric(all_mags["n_metal_genes"], errors="coerce").notna().sum()) \
            if all_mags is not None and "n_metal_genes" in all_mags.columns else None
        first = (f"{_n(n, 'gene')} in {n_mags:,}" + (f" of the {_n(total, 'MAG')} of the assemblies where the stage ran"
                                                      if total else (" MAG" if n_mags == 1 else " MAGs"))) if n else \
            "The stage ran and no metal or biocide resistance gene is on a binned contig"
        text = [first,
                "No search of its own: these are the contig-level genes whose contig a binner placed in a refined "
                "bin, with the MAG's quality tier and GTDB-Tk classification"
                + (", and its galah cluster (the same genome recovered from several assemblies repeats its genes)"
                   if "cluster" in mags.columns else "")
                + ". Plasmids, integrons and other mobile elements are often left unbinned, so a MAG without a "
                "gene may still carry one on an unbinned contig. The mags table counts the genes per MAG "
                "(n_metal_genes, n_biocide_genes)."]
        if contig is not None and "bin" in contig.columns and len(contig):
            unbinned = int(((contig["bin"].astype(str).str.strip() == "")
                            & ~contig["batch"].isin(ctx.get("metal_biocide_missing", {}).get("bin", []))).sum())
            text.append(f"{_n(unbinned, 'gene')} of the contig table {'is' if unbinned == 1 else 'are'} on an "
                        f"unbinned contig and {'appears' if unbinned == 1 else 'appear'} in the contig table only.")
        sec.lists["mags"] = text
        pdf_cols = [c for c in ("assembly", "bin", "mag_tier", "mag_species", "cluster", "contig", "gene", "class",
                                "compound", "found_by", "identity", "mobile_class", "integron_type")
                    if c in mags.columns]
        sec.table("mags", mags, "metal_biocide_mags", "Metal and biocide resistance genes of the MAGs, one row per "
                  "MAG and gene.", html_rows=1000, pdf_columns=pdf_cols)
    return sec


# ---- the model

def report_columns(df, ctx):
    """The columns the report shows of a table that carries the whole sample metadata (the tables joined by
    results_summary.with_meta): the metadata only as the --group-by and --order-by columns. The file keeps all."""
    return [c for c in df.columns if c not in ctx["meta_cols"] or c in ctx["key_meta"]]


def depth_pdf_columns(columns):
    """The columns of the sequencing depth table that fit the PDF. With several ARG methods they are too many, and
    cutting the last ones would lose a method's half-depth ratio: the reads a gene needs (one value per method is in
    the text) and then the batch (the run's, unless directories are merged) are left to the HTML."""
    out = list(columns)
    for drop in (lambda c: c.startswith("arg_detection_reads_"), lambda c: c == "batch",
                 lambda c: c == "nonpareil_diversity"):
        if len(out) > PDF_MAX_COLS:
            out = [c for c in out if not drop(c)]
    return out


def build(ctx, assets):
    """The report model (a JSON-ready dict) from results_summary.py's context."""
    t, s = ctx["tables"], ctx["summary"]
    records = ctx["figures"].records
    nums = Numbering()
    secs = []
    present = {r["section"] for r in records}

    # overview
    ov = Section("overview", nums, records)
    qc = t["samples_qc"][0]
    ov.facts = {"n_samples": s["n_samples"], "n_batches": s["n_batches"], "n_low": s["n_low_depth"],
                "min_pairs": f"{ctx['min_pairs']:,}", "min_pairs_short": short_count(ctx["min_pairs"]),
                "low_samples": ", ".join(s.get("low_depth_samples", [])),
                "batches": ", ".join(b["label"] for b in ctx["batches"])}
    if "clean_pairs" in qc and qc["clean_pairs"].notna().any():
        ov.facts["median_clean"] = f"{int(qc['clean_pairs'].median()):,}"
    def word(n, one, many=None):
        return one if n == 1 else (many or one + "s")
    cards = [(s["n_samples"], word(s["n_samples"], "sample"), False),
             (s["n_batches"], word(s["n_batches"], "results directory", "results directories"), False),
             (s["n_low_depth"], f"low-depth {word(s['n_low_depth'], 'sample')} (< {short_count(ctx['min_pairs'])} clean pairs)",
              s["n_low_depth"] > 0)]
    if s.get("nonpareil"):
        cards.append((s["n_low_coverage"], f"{word(s['n_low_coverage'], 'sample')} with Nonpareil coverage < {s['min_nonpareil_coverage']:g}",
                      s["n_low_coverage"] > 0))
    for mark, n in s.get("depth_marks", []):
        cards.append((n, f"{word(n, 'sample')} with >= {short_count(mark)} clean pairs", False))
    if s.get("n_tier1") is not None:
        cards += [(s["n_tier1"], f"{word(s['n_tier1'], 'sample')} with a tier 1 ARG ({s.get('arg_primary', '')})", s["n_tier1"] > 0),
                  (s["n_tier1_genes"], f"distinct tier 1 {word(s['n_tier1_genes'], 'gene')} ({s.get('arg_primary', '')})", False)]
    if s.get("n_tier1_other"):
        cards.append((s["n_tier1_other"], f"{word(s['n_tier1_other'], 'sample')} with a tier 1 ARG "
                                          f"({s['tier1_other_methods']}, where {s.get('arg_primary', '')} did not "
                                          "run)", True))
    if s.get("n_tier1_genes_all_methods") is not None:
        n = s["n_tier1_genes_all_methods"]
        cards.append((n, f"tier 1 {word(n, 'gene')} found by every ARG method", False))
    if s.get("taxonomy_profilers"):
        # several profilers: one card each, never a combined count
        cards += [(e["n_species"], f"species detected (any sample; {e['profiler']})", False)
                  for e in s["taxonomy_profilers"] if e["n_species"] is not None]
    elif s.get("n_species") is not None:
        cards.append((s["n_species"], "species detected (any sample)", False))
    ov.lists["cards"] = [{"value": fmt(v), "label": lab, "warn": bool(w)} for v, lab, w in cards]
    att = []
    for kind in ("tier1", "single", "homolog", "dropped_samples", "low_depth", "low_coverage", "low_arg_saturation",
                 "empty_assembly", "profiler_left_out"):
        sub = [f for f in s.get("attention", []) if f[0] == kind]
        if sub:
            att.append({"kind": kind, "title": FLAG_TITLES[kind],
                        "items": [{"text": text, "page": PAGE[FLAG_SECTION.get(a, "overview")]} for _, text, a in sub]})
    ov.lists["attention"] = att
    labels = list(ctx["stage_status"])
    stage_rows = []
    for i, (st, _) in enumerate(ctx["stage_status"][labels[0]]):
        stage_rows.append([st["title"]] + [ctx["stage_status"][b][i][1] for b in labels] + [st["summary"]])
    ov.facts["stages_ran"] = sum(1 for r in stage_rows if any(x.startswith("ran") for x in r[1:-1]))
    ov.facts["stages_total"] = len(stage_rows)
    ov.table("stages", pd.DataFrame(stage_rows, columns=["Stage"] + labels + ["In this summary"]), "stages",
             "Pipeline stages: whether each ran in each results directory (from software_versions.yml) and what "
             "this summary takes from it.", tsv="")
    ov.fig("qc_read_fate")
    qc_cols = report_columns(qc, ctx)
    pdf_qc = [c for c in ["sample", "batch"] + ctx["key_meta"] + ["raw_pairs", "clean_pairs", "pct_clean",
                                                                  "low_depth", "depth_class", "classified_fraction",
                                                                  "n_species", "shannon", "acquired_genes"]
              if c in qc_cols]
    # mOTUs as the primary profiler: its classified fraction is a share of marker-gene inserts, shown in the
    # taxonomy section with the insert count, not in the overview's read columns
    if (s.get("motus") or {}).get("primary"):
        pdf_qc.remove("classified_fraction") if "classified_fraction" in pdf_qc else None
    ov.table("samples", qc[qc_cols], "samples_qc", "Per-sample summary: read pairs per step, depth class, profile "
             "and ARG counts (samples_qc; every column is described in the data dictionary).", pdf_columns=pdf_qc)
    secs.append(ov)

    # sequencing depth (roadmap Phase 34e): Nonpareil's coverage of the community and, per read-level ARG method,
    # the richness rarefaction; present when either ran
    ad = s.get("arg_depth")
    if s.get("nonpareil") or ad:
        dp = Section("depth", nums, records)
        dp.facts = {"n_samples": s["n_samples"], "nonpareil": bool(s.get("nonpareil")), "arg": bool(ad),
                    "diversity": "diversity" in t}
        if s.get("nonpareil"):
            dp.facts.update({"n_low_cov": s["n_low_coverage"], "min_cov": f"{s['min_nonpareil_coverage']:g}",
                             "low_cov_samples": ", ".join(s["low_coverage_samples"])})
            dp.fig("nonpareil_curves")
        sd = t["sequencing_depth"][0]
        if ad:
            per = []
            for m in ad["methods"]:
                ratio = pd.to_numeric(sd[f"arg_saturation_{m}"], errors="coerce").dropna()
                det = pd.to_numeric(sd[f"arg_detection_reads_{m}"], errors="coerce").dropna()
                low = ad["low"].get(m, [])
                flags = m in ad.get("flag_methods", ())
                text = f"{METHOD_LABELS[m]}: "
                if len(ratio):
                    text += (f"half-depth ratio {ratio.min():.2f} to {ratio.max():.2f} (median {ratio.median():.2f}) "
                             f"in the {len(ratio)} sample{'s' if len(ratio) != 1 else ''} with a gene")
                    if ad["threshold"] > 0 and flags:
                        text += (f"; {len(low)} below {ad['threshold']:g}" + (f" ({', '.join(low)})" if low else ""))
                else:
                    text += "no gene in any sample, so no ratio"
                if len(det):
                    text += (f"; a subtype needs about {det.median():.1f} expected read hits to pass the hit "
                             "rule with 95 % probability, whatever its length"
                             if m == "args_oap" else
                             f"; a 1 kb gene needs about {det.median():.1f} "
                             + ("supporting read pairs" if m == "kmarvel" else "mapped reads")
                             + " to reach the coverage cutoff")  # each method's own count (RW6; review W5-10)
                per.append(text + ".")
            dp.lists["methods"] = per
            # how far to trust the curves: only the methods of this summary are named
            cov = [METHOD_LABELS[m] for m in ad["methods"] if m != "args_oap"]
            trust = []
            if "args_oap" in ad["methods"]:
                trust.append("For ARGs-OAP the curve is a thinning of its read hits, which follows what real "
                             "subsamples give closely.")
            if cov:
                # no measured error on unnamed samples in the report (roadmap Phase 38a, RW6; review W5-07)
                trust.append(f"For {' and '.join(cov)} it is a coverage model, a rougher approximation checked on "
                             "a single sample" + (", which reads low for RGI." if "rgi" in ad["methods"] else ".")
                             + f" The {' and '.join(cov)} ratio{'s' if len(cov) > 1 else ''} therefore raise"
                             + f"{'' if len(cov) > 1 else 's'} no Attention item.")
            flagged = [METHOD_LABELS[m] for m in ad["methods"] if m in ad.get("flag_methods", ())]
            # where the ARG load is, from the columns and tables of this summary only (roadmap Phase 38a, RW6;
            # review W5-06)
            load_cols = [c for c in ("acquired_rpkm", "sarg_copies_per_cell") if c in t["samples_qc"][0].columns]
            load = ([f"samples_qc ({', '.join(load_cols)})"] if load_cols else []) + \
                (["the arg_*_rpkg tables"] if any(n.startswith("arg_") and n.endswith("_rpkg") for n in t) else [])
            dp.facts["load"] = f"ARG load is in {' and '.join(load)}." if load else ""
            dp.facts.update({"threshold": f"{ad['threshold']:g}" if flagged else "0",
                             "flag_names": " and ".join(flagged), "trust": " ".join(trust),
                             "curves": any(r["key"] == "arg_rarefaction_curves" for r in records),
                             "method_names": ", ".join(METHOD_LABELS[m] for m in ad["methods"])})
            dp.fig("arg_rarefaction_curves")
        dcols = report_columns(sd, ctx)
        dp.table("depth", sd[dcols], "sequencing_depth", "Sequencing depth per sample: clean read pairs"
                 + (", Nonpareil's coverage, diversity index and read pairs for 95 % coverage" if s.get("nonpareil")
                    else "")
                 + (", and per read-level ARG method the genes counted, the half-depth ratio and the reads a "
                    "gene needs (sequencing_depth; every column is described in the data dictionary)." if ad
                    else " (sequencing_depth)."), pdf_columns=depth_pdf_columns(dcols))
        if "diversity" in t:
            dv = t["diversity"][0]
            vcols = report_columns(dv, ctx)
            dp.table("diversity", dv[vcols], "diversity", "Alpha diversity per sample: each profiler's species and "
                     "each read-level ARG method's genes (richness, Shannon, Gini-Simpson, Hill numbers of order 1 "
                     "and 2, Pielou's evenness). Methods are never combined.",
                     pdf_columns=[c for c in ["sample", "method", "counted_unit"] + ["richness", "shannon", "simpson",
                                                                             "hill_q1", "hill_q2", "pielou"]
                                  if c in vcols])
        secs.append(dp)

    # one taxonomy section per profiler of --taxonomic_profiler, the primary (first listed) first. With one
    # profiler: the section "Taxonomy" on taxonomy.html, as before the option took a list
    several = s.get("taxonomy_profilers") or []
    primary_name = next((e["profiler"] for e in several if e["primary"]), "")
    for entry in (several or ([{"primary": True}] if "taxonomy_long" in t else [])):
        other = None if entry["primary"] else entry["profiler"]
        stem = f"taxonomy_{other}_" if other else "taxonomy_"
        watch_name = f"watchlist_{other}" if other else "watchlist"
        if f"{stem}long" not in t:
            continue
        tx = Section(f"taxonomy_{other}" if other else "taxonomy", nums, records,
                     title=f"Taxonomy ({entry['profiler']})" if several else None,
                     page=f"taxonomy_{other}.html" if other else None, template="taxonomy")
        # keys: the section's figure names, which carry a further profiler's name
        tx.facts = {"db": entry["label"] if several else first_value(qc, "taxonomy_db"),
                    "n_species": entry["n_species"] if several else s.get("n_species"),
                    "keys": {"species": f"{stem}species_heatmap", "genus": f"{stem}genus_heatmap",
                             "bars": f"{stem}genus_bars", "watchlist": watch_name},
                    "profiler": entry.get("profiler", ""), "several": bool(several),
                    "primary": bool(entry["primary"]), "primary_profiler": primary_name,
                    "table_stem": stem}
        stop = (s.get("taxonomy_stop_rank") or {}).get(other or "")
        if stop:
            tx.facts["stops_at"] = stop.lower()
        # the mOTUs section: marker-gene inserts and the assigned share (only when this section is mOTUs', so
        # the other sections' facts are as before)
        mo = s.get("motus")
        if mo and mo["primary"] == bool(entry["primary"]) and (entry.get("profiler", "motus") == "motus"):
            # the numbers as text, so the HTML and the PDF format them the same way
            rest = ""
            if mo.get("inserts_min") is not None:
                rest = (f"Here the profiles rest on {mo['inserts_min']:,} to {mo['inserts_max']:,} marker-gene inserts "
                        f"per sample (median {mo['inserts_median']:,}, column motus_marker_inserts of the sample table)")
                if mo.get("assigned_min") is not None:
                    rest += f", of which {mo['assigned_min']:.1f} to {mo['assigned_max']:.1f} % were assigned to a mOTU"
                rest += ". That share is of marker-gene inserts, not of reads."
            tx.facts["motus"] = dict(mo, inserts_text=rest)
        for k in tx.facts["keys"].values():
            tx.fig(k)
        of = f" ({entry['profiler']})" if several else ""
        if watch_name in t:
            wl = t[watch_name][0]
            tx.table("watchlist", wl[wl["n_samples_detected"] > 0], watch_name,
                     f"Watchlist taxa detected in at least one sample{of} (relative abundance, %); the full list "
                     "and each taxon's source are in Methods.")
        if f"{stem}species_prevalence" in t:
            tx.table("prevalence", t[f"{stem}species_prevalence"][0].head(100), f"{stem}species_prevalence",
                     f"Species prevalence{of}, the 100 most prevalent species.", index=True)
        secs.append(tx)

    if "arg_long" in t:
        ar = Section("args", nums, records)
        primary = s.get("arg_primary", "")
        others = [m for m in s.get("arg_methods", []) if m != primary]
        ar.title = f"Antimicrobial resistance genes ({primary})"
        # the RGI cutoff sentence only when RGI ran (R5-06)
        rgi_cov = f"{ctx['rgi_min_coverage']:g}" if "RGI" in s.get("arg_methods", []) else None
        ar.facts = {"primary": primary, "others": ", ".join(others), "rgi_cov": rgi_cov,
                    "n_tier1_samples": s.get("n_tier1"), "n_tier1_genes": s.get("n_tier1_genes"),
                    "comparison": ctx.get("comparison") is not None,
                    # tier 1 calls of other methods where the primary one did not run (merged results directories)
                    "n_tier1_other": s.get("n_tier1_other"), "tier1_other_methods": s.get("tier1_other_methods", "")}
        for k in ("arg_priority_heatmap", "arg_drug_class_heatmap", "arg_vs_depth"):
            ar.fig(k)
        al = t["arg_long"][0]
        al = al[al["method"].map(lambda m: METHOD_LABELS.get(m, m)) == primary]
        t1 = ctx.get("tier1_view")
        if t1 is not None and not t1.empty:
            ar.table("tier1", t1, "arg_long", "Tier 1 (high-concern acquired) calls with the other method's evidence. "
                     "rgi_host_check: watchlist_host = RGI's k-mer pathogen-of-origin call is a watchlist pathogen; "
                     "non_watchlist_host = another species (often a related gene of a commensal); genus_level_host = "
                     "the reads only resolve a genus.", tsv="arg_long")
        if "group_arg_detection" in t and not t["group_arg_detection"][0].empty:
            g = t["group_arg_detection"][0]
            ar.table("group", g[g["tier"] == 1], "group_arg_detection",
                     f"Tier 1 detection per {ctx['group_by']}.")
        t4 = al[al["tier"] == 4][["sample", "aro_full_name", "resistance_snp_status", "resistance_snps_found",
                                  "supporting_reads", "rpkm"]]
        ar.table("tier4", t4, "arg_long", "Mutation-dependent hits (tier 4). Only card_snp_present rows carry a "
                 "mutation CARD lists for resistance; the others are detections of the gene, not of resistance.")
        keep = ["sample", "tier", "category", "gene", "aro_full_name", "gene_family", "drug_class", "identity",
                "assembly_coverage", "supporting_reads", "rpm", "rpkm", "kmer_blast_discordant"]
        keep += [c for c in ("candidate_hosts", "card_plasmid_associated", "rgi_kmer_hosts", "rgi_host_check")
                 if c in al.columns and al[c].astype(str).str.len().gt(0).any()]
        # one row per sample and gene; arg_long has every allele / ARO. K-MARVEL's alleles share their reads, so the
        # best-supported one stands for the gene; RGI gives a read to one ARO, so the gene's reads are their sum
        t2 = al[(al["tier"] == 2) & al["gene_representative"].astype(bool)]
        reads, rpkm = "supporting_reads", "rpkm"
        which = "its best-supported allele; the other alleles are in arg_long."
        if primary == METHOD_LABELS["rgi"]:
            reads, rpkm = "rgi_gene_read_pairs", "gene_rpkm"
            which = ("its best-covered ARO term; rgi_gene_read_pairs and gene_rpkm are the sum over the gene's ARO "
                     "terms, which are in arg_long.")
            keep = [{"supporting_reads": reads, "rpkm": rpkm}.get(c, c) for c in keep if c != "rpm"]
        ar.table("tier2", t2[keep], "arg_long", f"Tier 2 (other acquired) genes of {primary}, one row per sample and "
                 f"gene, {which}",
                 html_rows=1500, pdf_columns=["sample", "gene", "category", reads, rpkm])
        secs.append(ar)

    comp = ctx.get("comparison")
    if comp is not None:
        co = Section("compare", nums, records)
        co.facts = {"rgi_cov": f"{ctx['rgi_min_coverage']:g}",
                    "methods": " + ".join(METHOD_LABELS.get(m, m) for m in comp["methods"]),
                    # ARGs-OAP through argNorm's CARD mapping (roadmap Phase 27b)
                    "args_oap": "args_oap" in comp["methods"], "min_hits": ctx.get("args_oap_min_hits", 3)}
        co.fig("arg_method_upset")
        co.fig("arg_method_by_category")
        co.table("overlap", comp["overlap"], "arg_method_overlap", "Distinct genes by the methods that found them.")
        co.table("comparison", comp.get("table", comp["comp"]), "arg_method_comparison", "Every gene per sample and method.",
                 html_rows=2000, pdf_columns=[c for c in ("sample", "gene", "tier", "category", "detected_by",
                                                          "kmarvel_read_pairs", "rgi_read_pairs", "rgi_gene_coverage",
                                                          "args_oap_read_hits")
                                              if c in comp["comp"].columns])
        secs.append(co)

    if ctx.get("sarg"):
        sg = Section("sarg", nums, records)
        g = ctx["sarg"]
        sg.facts = {"n_samples": g["n_samples"], "n_types": g["n_types"], "n_subtypes": g["n_subtypes"],
                    "not_normalised": ", ".join(g["not_normalised"])}
        sg.fig("arg_sarg_type_heatmap")
        if "arg_sarg_type_cpc" in t:
            sg.table("types", t["arg_sarg_type_cpc"][0], "arg_sarg_type_cpc", "Copies per cell by SARG type.",
                     index=True)
        if "arg_sarg_card" in t:
            # argNorm's CARD mapping of the hits (roadmap Phase 27b): the CARD genes ARGs-OAP detects
            sc = t["arg_sarg_card"][0]
            det = sc[sc["in_comparison"].astype(str) == "True"]
            t1 = det[det["tier"].astype(str) == "1"]
            sg.facts.update({"card": True, "n_card_genes": int(det["gene"].nunique()),
                             "tier1_genes": ", ".join(sorted(set(t1["gene"]), key=str.lower)),
                             "min_hits": ctx.get("args_oap_min_hits", 3),
                             "n_loose": int((sc["cut_off"] == "Loose").sum())})
            sg.table("card", det[report_columns(det, ctx)], "arg_sarg_card", "SARG subtypes and the CARD genes their hits map to (argNorm), "
                     "for the sample x gene pairs ARGs-OAP detects.", html_rows=1000,
                     pdf_columns=["sample", "sarg_subtype", "gene", "tier", "category", "cut_off", "read_hits"])
        secs.append(sg)

    if ctx.get("functional"):
        fn = Section("functional", nums, records)
        f = ctx["functional"]
        fn.facts = {"backend": f["backend"], "n_samples": f["n_samples"], "ontologies": ", ".join(f["ontologies"]),
                    "unit": CPGE_LABEL if f["unit"] == "cpge" else f["unit"]}
        fn.fig("function_cog_heatmap")
        cols = [c for c in ("sample", "func_reads_assigned", "func_fraction_annotated", "mc_avg_genome_size_bp",
                            "mc_genome_equivalents", "args_oap_ncell") if c in qc.columns]
        fn.table("per_sample", qc[cols], "samples_qc", "Read functional profile per sample, with MicrobeCensus.")
        if "function_read_ko" in t:
            fn.table("ko", t["function_read_ko"][0].head(50), "function_read_ko",
                     "The 50 most abundant KEGG orthologs (read level).", index=True)
        secs.append(fn)

    if "assembly_stats" in t:
        asm = Section("assembly", nums, records)
        asm.facts = {"n_assemblies": len(t["assembly_stats"][0])}
        partial = ctx.get("partial", {})
        if ctx.get("n_coassembly_groups"):
            asm.facts.update({"n_groups": ctx["n_coassembly_groups"], "groups_partial": partial.get("groups", False)})
        if ctx.get("bbnorm"):
            asm.facts.update({"bbnorm": True, "bbnorm_partial": partial.get("bbnorm", False)})
        empty = ctx["summary"].get("empty_assemblies") or []
        if empty:
            asm.facts["empty"] = ", ".join(name for name, _, _ in empty)
            asm.facts["n_empty"] = len(empty)
        asm.table("stats", t["assembly_stats"][0], "assembly_stats", "MEGAHIT assemblies: statistics of all "
                  "contigs, and of those kept by the length filter that binning, contig taxonomy, ARGs and functions "
                  "use.")
        if "assembly_read_use" in t:
            use = t["assembly_read_use"][0]
            asm.table("read_use", use[report_columns(use, ctx)], "assembly_read_use", "Reads on the assembly: the share "
                      "of each sample's reads on the contigs and on predicted genes; reads not on contigs are "
                      "outside every contig-based table.")
        secs.append(asm)

    if "mags" in t:
        mg = Section("mags", nums, records)
        m = t["mags"][0]
        tiers = m["quality_tier"].value_counts()
        mg.facts = {"n_mags": len(m), "high": int(tiers.get("high", 0)), "medium": int(tiers.get("medium", 0)),
                    "low": int(tiers.get("low", 0))}
        if "gunc_pass" in m.columns:
            # boolean with NA: not scored, or a MAG of a batch without GUNC
            g = m["gunc_pass"]
            mg.facts.update({"gunc_pass": int(g.eq(True).fillna(False).sum()),
                             "gunc_fail": int(g.eq(False).fillna(False).sum()), "gunc_unscored": int(g.isna().sum())})
        if "multisample" in ctx.get("stages_found", ()):
            mg.facts.update({"multisample": True,
                             "multisample_partial": ctx.get("partial", {}).get("multisample", False)})
        mg.fig("mag_quality")
        mg.fig("mag_abundance_heatmap")
        mg.table("mags", m, "mags", "Refined MAGs: CheckM2 quality, MIMAG tier (tier_basis: whether Bakta's rRNA and "
                 "tRNA genes were checked), GTDB-Tk lineage and Bakta counts.",
                 pdf_columns=[c for c in ("assembly", "bin", "completeness_pct", "contamination_pct", "quality_tier",
                                          "gunc_pass", "genome_size_mb", "contigs", "phylum", "genus", "species")
                              if c in m.columns])
        if "mag_abundance" in t:
            ab = t["mag_abundance"][0]
            mg.table("abundance", ab[report_columns(ab, ctx)], "mag_abundance", "MAG depth per sample; pct_sample_bases "
                     "compares samples of one assembly mode, raw depth does not.", html_rows=1000)
        if "mag_clusters" in t and len(t["mag_clusters"][0]) == 0:
            # galah's quality filter kept no MAG: no clusters, no CoverM table
            mg.facts["derep_empty"] = True
        elif "mag_clusters" in t:
            mc_ = t["mag_clusters"][0]
            mg.facts.update({"n_clusters": int(mc_["is_representative"].sum()), "n_clustered": len(mc_),
                             "derep_ani": ", ".join(f"{v:g}" for v in sorted(mc_["ani_pct"].dropna().unique()))})
            mg.table("clusters", mc_, "mag_clusters", "Run-level MAG clusters (galah): each MAG's cluster and "
                     "representative; this run's samples only.", html_rows=1000)
        if "mag_cluster_abundance" in t:
            cab = t["mag_cluster_abundance"][0]
            mg.table("cluster_abundance", cab[report_columns(cab, ctx)], "mag_cluster_abundance", "Each cluster "
                     "representative's share of every sample's reads (CoverM); this run's samples only, not "
                     "comparable with mag_abundance's depths.", html_rows=1000)
        secs.append(mg)

    if any(k in t for k in ("arg_contig_long", "arg_contig_mobile", "arg_contig_amrfinderplus", "arg_contig_rgi",
                            "contig_integrons", "arg_contig_is_elements")):
        ca = Section("contig_args", nums, records)
        cl = t["arg_contig_long"][0] if "arg_contig_long" in t else None
        def n_asm(df):
            # per results directory: every ungrouped co-assembly is named 'coassembly'
            return len(df[[c for c in ("batch", "assembly") if c in df.columns]].drop_duplicates())

        ca.facts = {"n_genes": len(cl) if cl is not None else 0,
                    "n_assemblies": n_asm(cl) if cl is not None else 0,
                    # IntegronFinder runs without the contig table too (contig_integrons only)
                    "deeparg": cl is not None}
        ca.fig("arg_contig_hosts")
        if "arg_contig_hosts" in t:
            ca.table("hosts", t["arg_contig_hosts"][0], "arg_contig_hosts", "ARG genes per host taxon, ARG class and "
                     "assembly.")
        if "arg_contig_mobile" in t:
            mob = t["arg_contig_mobile"][0]
            # arg_contig_mobile holds the batches with geNomad or IntegronFinder; a tool's columns are blank in the
            # rows of a batch without it
            num = lambda c: int(pd.to_numeric(mob[c], errors="coerce").sum())  # noqa: E731
            if "arg_genes_on_plasmid" in mob.columns:
                gm = pd.to_numeric(mob["arg_genes_on_plasmid"], errors="coerce").notna()
                ca.facts.update({"mobile_genes": int(mob.loc[gm, "arg_genes"].sum()),
                                 "mobile_partial": ctx.get("partial", {}).get("genomad", False),
                                 "on_plasmid": num("arg_genes_on_plasmid"), "on_virus": num("arg_genes_on_virus"),
                                 "in_provirus": num("arg_genes_in_provirus")})
            if "arg_genes_near_is" in mob.columns:
                nm = pd.to_numeric(mob["arg_genes_near_is"], errors="coerce").notna()
                ca.facts.update({"is_arg_genes": int(mob.loc[nm, "arg_genes"].sum()),
                                 "near_is": num("arg_genes_near_is"), "near_is_kb": IS_NEAR_KB,
                                 "is_partial": ctx.get("partial", {}).get("isescan", False)})
            if "arg_genes_in_integron" in mob.columns:
                im = pd.to_numeric(mob["arg_genes_in_integron"], errors="coerce").notna()
                ca.facts.update({"integron_arg_genes": int(mob.loc[im, "arg_genes"].sum()),
                                 "in_integron": num("arg_genes_in_integron")})
            if CHECKV_COUNTS[0] in mob.columns:
                # blank in the rows of a batch without CheckV
                cv = {tier: int(pd.to_numeric(mob[c], errors="coerce").sum())
                      for tier, c in zip(CHECKV_TIER_ORDER, CHECKV_COUNTS)}
                ca.facts.update({f"checkv_{k}": v for k, v in cv.items()})
                ca.facts["checkv_viral"] = sum(cv.values())
                ca.facts["checkv_partial"] = bool(pd.to_numeric(mob[CHECKV_COUNTS[0]], errors="coerce").isna().any())
            ca.table("mobile", t["arg_contig_mobile"][0], "arg_contig_mobile", "ARG genes on plasmids, viruses and "
                     "proviruses (geNomad) per assembly and ARG class.")
        if "arg_deeparg_card" in t:
            # argNorm's CARD mapping of the DeepARG hits (roadmap Phase 27b)
            dc = t["arg_deeparg_card"][0]
            t1 = dc[dc["tier"].astype(str) == "1"]
            tiered = pd.to_numeric(dc["tier"], errors="coerce").notna()  # NA_* codes: no tier
            ca.facts.update({"card": True, "n_card_mapped": int(tiered.sum()),
                             "n_card_loose": int((dc["cut_off"] == "Loose").sum()),
                             "tier1_genes": ", ".join(sorted(set(t1["gene"]), key=str.lower))})
            ca.table("card", dc, "arg_deeparg_card", "DeepARG hits with the CARD gene and tier of argNorm's mapping.",
                     html_rows=1000, pdf_columns=["assembly", "contig", "arg_gene", "gene", "tier", "category",
                                                  "cut_off", "bin"])
        if "contig_integrons" in t:
            # IntegronFinder on the contigs (roadmap Phase 32b, CT2)
            ig = t["contig_integrons"][0]
            ca.facts.update({"integrons_complete": int(ig["integrons_complete"].sum()),
                             "integrons_in0": int(ig["integrons_in0"].sum()),
                             "integrons_calin": int(ig["integrons_calin"].sum()),
                             "integron_assemblies": int(len(ig)),
                             "integron_partial": ctx.get("partial", {}).get("integronfinder", False)})
            ca.table("integrons", ig, "contig_integrons", "Integrons per assembly (IntegronFinder).")
        if "arg_contig_is_elements" in t:
            # ISEScan on the ARG-bearing contigs (roadmap Phase 32b, CT3)
            ise = t["arg_contig_is_elements"][0]
            ca.facts.update({"is_elements": int(ise["is_elements"].sum()), "is_families": int(ise["family"].nunique()),
                             "is_complete": int(ise["complete"].sum()),
                             "is_partial": ctx.get("partial", {}).get("isescan", False)})
            ca.table("is_elements", ise, "arg_contig_is_elements", "IS elements on the ARG-bearing contigs per "
                     "family (ISEScan).")
        if "arg_contig_amrfinderplus" in t:
            # AMRFinderPlus on the contigs (roadmap Phase 32b, CT1)
            am = t["arg_contig_amrfinderplus"][0]
            ov = t["arg_contig_method_overlap"][0] if "arg_contig_method_overlap" in t else None
            by = {"both": 0, "amrfinderplus_only": 0, "deeparg_only": 0}
            if ov is not None:
                # DeepARG against AMRFinderPlus, whatever RGI says (found_by lists the tools where RGI ran), in
                # the results directories where AMRFinderPlus ran (the table also holds those with RGI alone)
                ran = {b["label"] for b in ctx["batches"] if "amrfinderplus" in b["found"]}
                for batch, found, n in zip(ov["batch"], ov["found_by"], ov["arg_genes"]):
                    if batch not in ran:
                        continue
                    tools = found_by_tools(found) & {"deeparg", "amrfinderplus"}
                    if tools:
                        by["both" if len(tools) == 2 else f"{min(tools)}_only"] += int(n)
            ca.facts.update({"amr_genes": len(am), "amr_assemblies": n_asm(am),
                             "amr_partial": ctx.get("partial", {}).get("amrfinderplus", False),
                             "amr_alleles": int(am["method"].str.startswith("ALLELE").sum()),
                             "amr_both": int(by.get("both", 0)), "amr_only": int(by.get("amrfinderplus_only", 0)),
                             "deeparg_only": int(by.get("deeparg_only", 0)),
                             # found_by also lists RGI there: "only" would be wrong for a gene RGI calls too
                             "amr_with_rgi": any("rgi_contig" in b["found"] for b in ctx["batches"]
                                                 if "amrfinderplus" in b["found"])})
            ca.table("amrfinderplus", am, "arg_contig_amrfinderplus", "AMRFinderPlus ARG genes on the contigs, with "
                     "the CARD gene and tier of argNorm's mapping.", html_rows=1000,
                     pdf_columns=[c for c in ("assembly", "contig", "element_symbol", "amr_class", "method", "gene",
                                              "tier", "found_by_deeparg") if c in am.columns])
        if "arg_contig_rgi" in t:
            # RGI on the contig genes (roadmap Phase 34b, CT4)
            rg = t["arg_contig_rgi"][0]
            by_amr = (rg["found_by_amrfinderplus"].fillna(False).astype(bool) if "found_by_amrfinderplus" in rg
                      else pd.Series(False, index=rg.index))
            alone = rg[~rg["found_by_deeparg"].astype(bool) & ~by_amr]
            ident = pd.to_numeric(alone["identity_pct"], errors="coerce").dropna()
            ca.facts.update({"rgi_genes": len(rg), "rgi_assemblies": n_asm(rg),
                             "rgi_partial": ctx.get("partial", {}).get("rgi_contig", False),
                             "rgi_perfect": int((rg["cut_off"] == "Perfect").sum()),
                             "rgi_alone": len(alone),
                             "rgi_alone_identity": f"{ident.median():.0f}" if len(ident) else ""})
            ca.table("rgi", rg, "arg_contig_rgi", "RGI hits (Perfect and Strict) on the genes of the contigs, with "
                     "the CARD gene and tier.", html_rows=1000,
                     pdf_columns=[c for c in ("assembly", "contig", "aro_name", "cut_off", "identity_pct", "gene",
                                              "tier", "found_by_deeparg", "found_by_amrfinderplus")
                                  if c in rg.columns])
        elif any("rgi_contig" in b["found"] for b in ctx["batches"]):
            # it ran and reported nothing: no table, but the page says so
            ca.facts.update({"rgi_genes": 0, "rgi_partial": ctx.get("partial", {}).get("rgi_contig", False)})
        if "arg_contig_method_overlap" in t:
            ov = t["arg_contig_method_overlap"][0]
            ca.table("overlap", ov, "arg_contig_method_overlap", "Contig ARG genes found by DeepARG, "
                     "AMRFinderPlus or both, with each tool's class." if "rgi_drug_class" not in ov.columns
                     else "Contig ARG genes by the tools that find them, with each tool's class.")
        if cl is not None:
            ca.table("long", cl, "arg_contig_long", "Every ARG gene on a contig, with the contig's taxon, bin and "
                     "geNomad class.", html_rows=1000,
                     pdf_columns=[c for c in ("assembly", "contig", "arg_gene", "arg_class", "identity_pct",
                                              "host_rank", "host_taxon", "bin", "mobile_class") if c in cl.columns])
        secs.append(ca)

    if "arg_mag_long" in t:
        ba = Section("bin_args", nums, records)
        ba.facts = {"n_genes": len(t["arg_mag_long"][0]), "n_shared": len(t["arg_cluster_sharing"][0])}
        if "arg_deeparg_card" in t:
            # argNorm's CARD mapping of the binned DeepARG hits (roadmap Phase 27b)
            dc = t["arg_deeparg_card"][0]
            binned = dc[dc["bin"] != ""]
            t1 = binned[binned["tier"].astype(str) == "1"]
            ba.facts.update({"card": True, "n_card_binned": len(binned),
                             "n_card_loose": int((binned["cut_off"] == "Loose").sum()),
                             "tier1_genes": ", ".join(sorted(set(t1["gene"]), key=str.lower))})
        ba.table("sharing", t["arg_cluster_sharing"][0], "arg_cluster_sharing", "ARG clusters (90 % identity) found "
                 "in more than one MAG.")
        ba.table("long", t["arg_mag_long"][0], "arg_mag_long", "ARG genes of the MAGs and their clusters at 90-100 % "
                 "identity.", html_rows=1000)
        secs.append(ba)

    mb = metal_biocide_section(ctx, nums, records)
    if mb is not None:
        secs.append(mb)

    if ctx.get("contig_functional"):
        cf = Section("contig_functional", nums, records)
        c = ctx["contig_functional"]
        cf.facts = {"n_samples": c["n_samples"], "ontologies": ", ".join(c["ontologies"]),
                    "unit": CPGE_LABEL if c["unit"] == "cpge" else "TPM"}
        cf.fig("function_contig_cog_heatmap")
        cols = [x for x in ("sample", "pct_reads_on_genes", "func_contig_genes_annotated_pct",
                            "func_contig_annotated_by_abundance_pct") if x in qc.columns]
        cf.table("per_sample", qc[cols], "samples_qc", "Contig functional profile per sample.")
        for ont, title in (("cog", "COG categories (contig level)."),
                           ("ko", "The 50 most abundant KEGG orthologs (contig level).")):
            if f"function_contig_{ont}" in t:
                cf.table(ont, t[f"function_contig_{ont}"][0].head(50), f"function_contig_{ont}", title, index=True)
        secs.append(cf)

    # methods
    me = Section("methods", nums, records)
    units, mnotes, tier_rows = reading_guide(ctx)
    me.lists["units"] = units
    me.lists["arg_methods"] = [{"term": a, "text": b} for a, b in mnotes]
    me.lists["stage_methods"] = ctx.get("stage_method_notes", [])
    me.lists["caveats"] = caveats(ctx)
    me.lists["inputs"] = ctx["inputs"]
    me.facts = {"arg_priority": ctx.get("arg_priority_name", ""), "primary": s.get("arg_primary", ""),
                "n_methods": len(s.get("arg_methods", []))}
    refs, tool_refs = load_references(assets)
    # the tiers paragraph cites the WHO list and Zhang et al. before the tools table, so they are numbered first
    # (the PDF numbers references in order of first citation)
    cited = [k for k in TIER_REFERENCES if k in refs] if tier_rows else []
    if tier_rows:
        me.facts["tier_refs"] = {k: cited.index(k) + 1 for k in cited}
        me.table("tiers", pd.DataFrame(tier_rows, columns=["Tier", "Name", "Meaning", "Categories (rule notes)",
                                                           "Basis"]),
                 "tiers", f"Pipeline-defined ARG reporting tiers, from {ctx.get('arg_priority_name', '')}: rules match "
                 "CARD gene names or families, top to bottom, first match wins; the basis says why each tier 1 rule "
                 "is there.", tsv="")
    rows = tools_rows(ctx["batches"], tool_refs)
    for r in rows:
        for k in r["keys"]:
            if k in refs and k not in cited:
                cited.append(k)
    multi = len(ctx["batches"]) > 1
    tool_df = pd.DataFrame([{"Tool": r["tool"], "Version": r["version"], "Kind": r["kind"],
                             "Processes": r["processes"], **({"Batches": r["batches"]} if multi else {}),
                             "Ref.": ",".join(str(cited.index(k) + 1) for k in r["keys"] if k in cited)}
                            for r in rows])
    if not tool_df.empty:
        e = me.table("tools", tool_df, "tools", "Software and databases with their versions and the processes that "
                     "used them, from software_versions.yml.", tsv="", html_rows=100000,
                     pdf_rows=100000)
        e["keys"] = [[k for k in r["keys"] if k in cited] for r in rows]
        if e.get("pdf"):
            e["pdf"]["landscape"] = False
    me.lists["references"] = [{"no": i + 1, "key": k, "text": format_reference(refs[k])} for i, k in enumerate(cited)]
    me.facts["bibtex"] = bibtex(refs, cited)
    if ctx.get("watchlist") is not None:
        me.table("watchlist", ctx["watchlist"], "watchlist_definition", f"Watchlist taxa ({ctx.get('watchlist_path')})"
                 ".", tsv="")
    secs.append(me)

    # data dictionary: every table written, with its columns
    dd = Section("dictionary", nums, records)
    entries = []
    for name in t:
        doc = table_doc(name, ctx.get("group_by"))
        if doc is None:
            continue
        unit = ctx.get("table_units", {}).get(name)
        entries.append({"name": name, "title": doc["title"] + (f" ({unit})" if unit else ""),
                        "description": doc["description"],
                        "columns": [{"name": c, "text": d} for c, d in doc["columns"]]})
    dd.lists["tables"] = entries
    secs.append(dd)

    unused = present - {sec.id for sec in secs if sec.figures}
    if unused:
        warn(f"figures of sections not in the report: {sorted(unused)}")
    meta = {"title": ctx["title"], "generated": generated_date(), "n_samples": s["n_samples"],
            "batches": [b["label"] for b in ctx["batches"]],
            "pipeline_version": pipeline_version(ctx["batches"])}
    # one page per sample (roadmap Phase 34f), HTML only: the index is a section (it is in the navigation; the PDF
    # leaves it out, as it does the data dictionary), the pages are outside the sections, so they take no figure
    # or table number and the PDF never reads them
    sm = Section("samples", nums, records)
    index, entries = sample_pages(ctx, {sec.id: sec.page for sec in secs} | {"samples": sm.page}, fmt, FLAG_TITLES,
                                  FLAG_SECTION)
    sm.facts = {"n_samples": len(entries), "n_attention": sum(1 for e in entries if e["attention"])}
    sm.lists["index"] = index
    at = next(i for i, sec in enumerate(secs) if sec.id not in ("overview", "depth"))
    secs.insert(at, sm)
    return {"run": meta, "sections": [sec.as_dict() for sec in secs], "samples": entries}


def pipeline_version(batches):
    vers = sorted({str(v) for b in batches for p, tools in b["processes"].items() for k, v in tools.items()
                   if k in ("pipeline", "bugbuster", "BugBuster")})
    return ", ".join(vers)
