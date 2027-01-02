"""One report page per sample (roadmap Phase 34f, SP1): what the summary already says about a sample, gathered from
the tables it writes. Nothing is computed here: every value is a cell of samples_qc, sequencing_depth,
arg_rarefaction, diversity, a profiler's taxonomy_long and watchlist, arg_long or arg_sarg_long, and the Attention
items are the run-level ones that name the sample. The pages are in the HTML report only (report/samples/, index
report/samples.html); the PDF has none (owner decision, Phase 34a).

The two graphics of a page (read fate, ARG rarefaction) are inline SVG written here as text: a figure file per
sample would add about 190 KB each to figures/ (owner decision, Phase 34f), so they are not figure_style figures
and have no downloads; the page links to the run-level figures."""

import html
import math
import re

import pandas as pd

import figure_style as fs
from summary_args import METHOD_LABELS
from summary_docs import tool_label
from summary_figures import READ_FATE_PARTS
from summary_metal_biocide import NOT_NORMALISED, READ_STATUS_COLUMN as MB_STATUS, READ_TOTAL_COLUMNS as MB_TOTALS

TOP_SPECIES = 10
MAX_ARG_ROWS = 40
TOP_SARG = 15
METHODS = ("kmarvel", "rgi", "args_oap")
# the marker at the end of each method's curve: circle, square, triangle (figure_style.MARKERS as SVG paths)
SHAPES = ("M-3.2 0a3.2 3.2 0 1 0 6.4 0a3.2 3.2 0 1 0 -6.4 0z", "M-3 -3h6v6h-6z", "M0 -3.8l3.7 6.6h-7.4z")
NOT_RUN = "Not run in this sample's results directory."
# samples_qc cannot tell a profiler that did not run on the sample from one whose tables hold no profile for it
NO_PROFILE = "No profile of this sample: the profiler did not run on it, or found no taxon in it."
SAFE_ID = re.compile(r"[A-Za-z0-9_.-]")
FATE = READ_FATE_PARTS


def sample_files(samples):
    """{sample id: file name} for report/samples/. The id is kept as text (pipeline ids are letters, digits,
    underscore, dot and hyphen); any other character is written as %XX, and an id that differs from an earlier
    one only by case gets a numeric suffix, so the folder also works on a case-insensitive file system."""
    out, seen = {}, set()
    for s in samples:
        s = str(s)
        stem = "".join(c if SAFE_ID.fullmatch(c) else "".join(f"%{b:02X}" for b in c.encode()) for c in s)
        if stem.strip(".") == "":  # "." or "..": not a file name
            stem = stem.replace(".", "%2E")
        name, n = stem, 1
        while name.lower() in seen:
            n += 1
            name = f"{stem}~{n}"
        seen.add(name.lower())
        out[s] = f"{name}.html"
    return out


def href(file_name):
    """A file name of sample_files() as a relative URL: its % signs escaped, so the link names the file."""
    return file_name.replace("%", "%25")


def num(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def read_fate_svg(raw, qc_pass, clean):
    """A bar of the sample's raw read pairs split into clean, removed as host / phiX and removed by quality
    control; None when a count is missing or they do not nest."""
    raw, qc_pass, clean = num(raw), num(qc_pass), num(clean)
    if None in (raw, qc_pass, clean) or raw <= 0 or not (0 <= clean <= qc_pass <= raw):
        return None
    parts = [clean, qc_pass - clean, raw - qc_pass]
    w, x, out = 560.0, 0.0, []
    for (label, colour), n in zip(FATE, parts):
        width = w * n / raw
        if width > 0:
            out.append(f'<rect x="{x:.1f}" y="0" width="{width:.1f}" height="18" fill="{colour}">'
                       f"<title>{html.escape(label)}: {n:,.0f} read pairs ({100 * n / raw:.1f} %)</title></rect>")
        x += width
    legend = "".join(f'<span><i style="background:{colour}"></i>{html.escape(label)} {100 * n / raw:.1f} %</span>'
                     for (label, colour), n in zip(FATE, parts))
    return (f'<svg class="fate" viewBox="0 0 {w:.0f} 18" preserveAspectRatio="none" role="img" '
            f'aria-label="Read fate of the sample">{"".join(out)}</svg><p class="legend">{legend}</p>')


def rarefaction_svg(curves):
    """The sample's ARG rarefaction curves, one line per method: curves = {method: [(read pairs, genes), ...]}.
    None without a point."""
    curves = {m: sorted(p) for m, p in curves.items() if p}
    if not curves:
        return None
    xmax = max(x for p in curves.values() for x, _ in p)
    ymax = max(y for p in curves.values() for _, y in p)
    if xmax <= 0:
        return None
    ymax = ymax if ymax > 0 else 1.0
    w, h, left, bottom, top, right = 380, 190, 44, 30, 8, 10
    pw, ph = w - left - right, h - top - bottom

    def px(x, y):
        return f"{left + pw * x / xmax:.1f},{top + ph * (1 - y / ymax):.1f}"

    out = [f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + ph}" class="axis"/>',
           f'<line x1="{left}" y1="{top + ph}" x2="{left + pw}" y2="{top + ph}" class="axis"/>',
           f'<text x="{left - 5}" y="{top + 9}" text-anchor="end">{ymax:,.0f}</text>',
           f'<text x="{left - 5}" y="{top + ph}" text-anchor="end">0</text>',
           f'<text x="{left + pw}" y="{h - 16}" text-anchor="end">{xmax:,.0f}</text>',
           f'<text x="{left}" y="{h - 16}">0</text>',
           f'<text x="{left + pw / 2:.0f}" y="{h - 3}" text-anchor="middle">Read pairs kept</text>',
           f'<text x="11" y="{top + ph / 2:.0f}" text-anchor="middle" '
           f'transform="rotate(-90 11 {top + ph / 2:.0f})">Genes</text>']
    legend = []
    for m in METHODS:
        if m not in curves:
            continue
        colour, shape = fs.CATEGORY[METHODS.index(m)], SHAPES[METHODS.index(m)]
        pts = " ".join(px(x, y) for x, y in curves[m])
        out.append(f'<polyline points="{pts}" fill="none" stroke="{colour}" stroke-width="1.6"/>')
        lx, ly = px(*curves[m][-1]).split(",")
        out.append(f'<path transform="translate({lx} {ly})" d="{shape}" fill="{colour}"/>')
        legend.append(f'<span><svg class="key" viewBox="-5 -5 10 10" width="10" height="10"><path d="{shape}" '
                      f'fill="{colour}"/></svg>{html.escape(METHOD_LABELS[m])}</span>')
    return (f'<svg class="curve" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" '
            f'aria-label="Expected number of resistance genes against read pairs kept">{"".join(out)}</svg>'
            f'<p class="legend">{"".join(legend)}</p>')


def key_words(column):
    """The abundance column a sample's rows are sorted by, in words."""
    return {"copies_per_cell": "copies per cell", "read_count": "read count", "hits": "number of reads"}[column]


def uncounted(method, qc_row):
    """What a blank arg_richness_<method> means on a sample page. K-MARVEL and RGI: the method did not run on the
    sample. ARGs-OAP (roadmap Phase 38a, RW2): its genes are counted from argNorm's per-hit table, so the richness
    is blank in three cases told apart by samples_qc (args_oap_n16S is blank only where ARGs-OAP did not run,
    sarg_copies_per_cell also where it could not normalise): not run; ran, not normalised; ran with no argNorm
    table (no SARG hit, or a results directory without argNorm's tables)."""
    if method != "args_oap" or "args_oap_n16S" not in qc_row.index or num(qc_row["args_oap_n16S"]) is None:
        return "not run"
    if "sarg_copies_per_cell" in qc_row.index and num(qc_row["sarg_copies_per_cell"]) is None:
        return "ran; not normalised (no 16S or cell estimate), so no gene count"
    return "ran; the results hold no CARD mapping of its hits, so no gene counted"


def by_sample(df):
    """{sample: its rows}, with the table's own empty frame for a sample without a row; grouped once, so building
    the pages stays linear in the number of samples."""
    groups = {str(k): v for k, v in df.groupby(df["sample"].astype(str), sort=False)}
    empty = df.iloc[0:0]
    return lambda sample: groups.get(sample, empty)


def sample_pages(ctx, pages, fmt, flag_titles, flag_section):
    """(index, entries): the Samples index table (header, rows, files) and one entry per sample, in the summary's
    sample order. pages: {section id: page} of the sections of this report, so a block links only to a page that
    exists; fmt: the report's cell formatter; flag_titles, flag_section: the Attention groups' titles and the
    section each finding's area belongs to."""
    t, s = ctx["tables"], ctx["summary"]
    order = [str(x) for x in ctx["order"]]
    files = sample_files(order)
    qc = t["samples_qc"][0]
    qc = qc.set_index(qc["sample"].astype(str), drop=False)
    key_meta = [c for c in dict.fromkeys(ctx["key_meta"]) if c in qc.columns]  # group and order column can be one
    sd, rare, div, arg, sarg = (by_sample(t[name][0]) if name in t else None
                                for name in ("sequencing_depth", "arg_rarefaction", "diversity", "arg_long",
                                             "arg_sarg_long"))
    mb = by_sample(t["metal_biocide_read_long"][0]) if "metal_biocide_read_long" in t else None
    sd_cols = list(t["sequencing_depth"][0].columns) if sd is not None else []
    low_cov = set(s.get("low_coverage_samples") or [])
    attention, named_by = s.get("attention", []), s.get("attention_samples", [])
    if len(attention) != len(named_by):  # a finding added without its sample list would shift every later one
        raise ValueError(f"{len(attention)} Attention items but {len(named_by)} sample lists")
    flags = [(flag, {str(x) for x in named}) for flag, named in zip(attention, named_by)]

    def links(*ids):
        return [{"page": pages[i], "title": title} for i, title in ids if i in pages]

    # one taxonomy block per profiler, the primary first; as the report's taxonomy sections
    several = s.get("taxonomy_profilers") or []
    profilers = []
    for entry in (several or ([{"primary": True}] if "taxonomy_long" in t else [])):
        other = None if entry["primary"] else entry["profiler"]
        stem = f"taxonomy_{other}_" if other else "taxonomy_"
        if f"{stem}long" not in t:
            continue
        profilers.append({"name": entry.get("profiler", ""), "long": by_sample(t[f"{stem}long"][0]),
                          "table": f"{stem}long",
                          "watch": t.get(f"watchlist_{other}" if other else "watchlist"),
                          "n_species": f"n_species_{other}" if other else "n_species",
                          "section": f"taxonomy_{other}" if other else "taxonomy",
                          "title": f"Taxonomy ({tool_label(entry['profiler'])})" if several else "Taxonomy"})

    entries, index_rows = [], []
    for sample in order:
        r = qc.loc[sample]
        low = str(r.get("low_depth")) == "True"
        att = [{"kind": kind, "title": flag_titles[kind], "text": text,
                "page": pages.get(flag_section.get(area, "overview"), pages["overview"])}
               for (kind, text, area), named in flags if sample in named]
        cards = [{"value": fmt(r["clean_pairs"]) if "clean_pairs" in r else "", "label": "clean read pairs",
                  "warn": low}]
        if "nonpareil_coverage" in r and num(r["nonpareil_coverage"]) is not None:
            cards.append({"value": fmt(r["nonpareil_coverage"]), "label": "Nonpareil coverage",
                          "warn": sample in low_cov})
        if "n_species" in r and num(r["n_species"]) is not None:
            cards.append({"value": fmt(int(r["n_species"])), "label": "species"
                          + (f" ({tool_label(profilers[0]['name'])})" if several and profilers else ""), "warn": False})
        if "n_arg_calls_tier1" in r and num(r["n_arg_calls_tier1"]) is not None:
            n1 = int(r["n_arg_calls_tier1"])
            cards.append({"value": fmt(n1), "label": f"tier 1 ARG calls ({s.get('arg_primary', '')})",
                          "warn": n1 > 0})
        blocks = []

        # read fate
        cols = [c for c in ("raw_pairs", "qc_pass_pairs", "clean_pairs", "pct_removed_qc", "pct_removed_decontam",
                            "pct_clean", "depth_class", "low_depth") if c in r.index]
        blocks.append({"id": "reads", "title": "Reads", "svg": read_fate_svg(r.get("raw_pairs"),
                                                                           r.get("qc_pass_pairs"),
                                                                           r.get("clean_pairs")),
                       "header": ["measure", "value"], "rows": [[c, fmt(r[c])] for c in cols],
                       "note": "", "source": "tables/samples_qc.tsv",
                       "links": links(("overview", "Overview: read fate of every sample"))})

        # sequencing depth
        if sd is not None:
            row = sd(sample)
            rows, curves = [], {}
            if len(row):
                row = row.iloc[0]
                for c in sd_cols:
                    if c in ("sample", "batch") or c in ctx["meta_cols"]:
                        continue
                    m = next((m for m in METHODS if c.endswith(f"_{m}") and c.startswith("arg_")), None)
                    if m and num(row[f"arg_richness_{m}"]) is None:
                        # no count for this sample: one line, not three blanks
                        if c == f"arg_richness_{m}":
                            rows.append([c, uncounted(m, r)])
                        continue
                    rows.append([c, fmt(row[c])])
            if rare is not None:
                for m, sub in rare(sample).groupby("method", sort=False):
                    curves[m] = [(float(x), float(y)) for x, y in zip(sub["read_pairs_kept"], sub["expected_richness"])
                                 if num(x) is not None and num(y) is not None]
            blocks.append({"id": "depth", "title": "Sequencing depth", "svg": rarefaction_svg(curves),
                           "header": ["sequencing_depth column", "value"], "rows": rows, "note": "",
                           "source": "tables/sequencing_depth.tsv" + (", tables/arg_rarefaction.tsv" if curves else ""),
                           "links": links(("depth", "Sequencing depth: every sample's curves and what the values "
                                                    "mean"))})

        # diversity
        if div is not None:
            d = div(sample)
            dcols = [c for c in ("method", "counted_unit", "richness", "shannon", "simpson", "hill_q1", "hill_q2",
                                 "pielou") if c in d.columns]
            blocks.append({"id": "diversity", "title": "Alpha diversity", "svg": None, "header": dcols,
                           "rows": [[fmt(v) for v in x] for x in d[dcols].itertuples(index=False)], "note": "",
                           "source": "tables/diversity.tsv", "links": links(("depth", "Sequencing depth: alpha "
                                                                                      "diversity"))})

        # taxonomy, per profiler
        for p in profilers:
            tl = p["long"](sample)
            ran = p["n_species"] not in r.index or num(r[p["n_species"]]) is not None or len(tl) > 0
            # a row of taxonomy_long is a taxon (a genome, a mOTU): two can share a species name, so its id is shown
            tcols = [c for c in ("taxon_id", "Species", "species", "Genus", "genus", "relative_abundance",
                                 "est_read_pairs", "motus_count") if c in tl.columns]
            top = tl.sort_values("relative_abundance", ascending=False, kind="stable").head(TOP_SPECIES)
            note = (f"The {TOP_SPECIES} most abundant of {len(tl):,} taxa of this sample." if len(tl) > TOP_SPECIES
                    else "")
            blocks.append({"id": p["section"], "title": f"{p['title']}: most abundant taxa", "svg": None,
                           "header": tcols, "rows": [[fmt(v) for v in x] for x in top[tcols].itertuples(index=False)],
                           "note": note if ran else NO_PROFILE, "not_run": not ran,
                           "source": f"tables/{p['table']}.tsv",
                           "links": links((p["section"], f"{p['title']}: every sample"))})
            if p["watch"] is not None and ran and sample in p["watch"][0].columns:
                w = p["watch"][0]
                hit = w[pd.to_numeric(w[sample], errors="coerce").fillna(0) > 0]
                wcols = [c for c in ("taxon", "rank", "note") if c in w.columns]
                blocks.append({"id": f"{p['section']}_watchlist",
                               "title": f"{p['title']}: watchlist taxa detected", "svg": None,
                               "header": wcols + ["relative_abundance"],
                               "rows": [[fmt(x[c]) for c in wcols] + [fmt(x[sample])] for _, x in hit.iterrows()],
                               "note": "", "source": f"tables/{'watchlist' if p['section'] == 'taxonomy' else 'watchlist_' + p['name']}.tsv",
                               "links": links((p["section"], f"{p['title']}: the watchlist in every sample"))})

        # resistance genes: K-MARVEL and RGI calls, tier 1 first
        if arg is not None:
            a = arg(sample)
            # K-MARVEL or RGI ran on the sample: their sequencing_depth richness is blank only where the method did
            # not run (ARGs-OAP's can be blank where it ran, uncounted(); arg_status speaks for the primary method)
            depth_row = sd(sample) if sd is not None else []
            ran = len(a) > 0 or (any(num(depth_row.iloc[0].get(f"arg_richness_{m}")) is not None
                                     for m in ("kmarvel", "rgi")) if len(depth_row)
                                 else str(r.get("arg_status", "")) != "NA_not_run")
            a = a.sort_values(["tier", "rpkm"], ascending=[True, False], kind="stable")
            shown = a.head(max(MAX_ARG_ROWS, int((a["tier"] == 1).sum())))
            acols = [c for c in ("method", "tier", "category", "gene", "aro_full_name", "gene_family", "drug_class",
                                 "identity", "assembly_coverage", "supporting_reads", "rpkm") if c in a.columns]
            rows = [[METHOD_LABELS.get(v, v) if c == "method" else fmt(v) for c, v in zip(acols, x)]
                    for x in shown[acols].itertuples(index=False)]
            note = (f"The first {len(shown)} of this sample's {len(a):,} calls, tier 1 first, then by RPKM." if len(shown) < len(a) else "")
            blocks.append({"id": "args", "title": "Resistance genes (read level)", "svg": None, "header": acols,
                           "rows": rows, "note": note if ran else NOT_RUN, "not_run": not ran,
                           "source": "tables/arg_long.tsv",
                           "links": links(("args", "Antimicrobial resistance genes"),
                                          ("compare", "Comparison of ARG methods"))})

        # ARGs-OAP: SARG subtypes
        if sarg is not None:
            g = sarg(sample)
            # sarg_n_subtypes is also blank for a sample ARGs-OAP could not normalise; its 16S and cell counts
            # are blank only where it did not run
            marks = [c for c in ("args_oap_n16S", "args_oap_ncell", "sarg_n_subtypes") if c in r.index]
            ran = len(g) > 0 or not marks or any(num(r[c]) is not None for c in marks)
            key = "copies_per_cell" if g["copies_per_cell"].notna().any() else "read_count"
            top = g.sort_values(key, ascending=False, kind="stable").head(TOP_SARG)
            gcols = [c for c in ("sarg_type", "sarg_subtype", "read_count", "copies_per_cell") if c in g.columns]
            note = (f"The {TOP_SARG} subtypes with the highest {key_words(key)} of this sample's {len(g):,}."
                    if len(g) > TOP_SARG else "")
            blocks.append({"id": "sarg", "title": "ARGs-OAP (SARG) subtypes", "svg": None, "header": gcols,
                           "rows": [[fmt(v) for v in x] for x in top[gcols].itertuples(index=False)],
                           "note": note if ran else NOT_RUN, "not_run": not ran,
                           "source": "tables/arg_sarg_long.tsv", "links": links(("sarg", "ARGs-OAP (SARG)"))})

        # metal / biocide resistance genes in the reads: the class totals and the stage's outcome (samples_qc), then
        # the sample's genes. Not run = a blank status, the only cell that is blank where the stage did not run
        if mb is not None and MB_STATUS in r.index:
            state = "" if pd.isna(r[MB_STATUS]) else str(r[MB_STATUS])
            ran = state != ""
            cols = [c for c in MB_TOTALS + [MB_STATUS] if c in r.index]
            mb_links = links(("metal_biocide", "Metal and biocide resistance"))
            blocks.append({"id": "metal_biocide", "title": "Metal and biocide resistance (read level)", "svg": None,
                           "header": ["measure", "value"],
                           "rows": [[c, fmt(r[c])] for c in cols] if ran else [],
                           "note": ("" if state != NOT_NORMALISED else "ARGs-OAP had no 16S or no cell estimate "
                                    "for this sample, so the abundances are blank.") if ran else NOT_RUN,
                           "not_run": not ran, "source": "tables/samples_qc.tsv", "links": mb_links})
            g = mb(sample)
            if ran and len(g):
                key = "copies_per_cell" if g["copies_per_cell"].notna().any() else "hits"
                top = g.sort_values(key, ascending=False, kind="stable").head(TOP_SARG)
                gcols = [c for c in ("gene", "panres_id", "class", "compound", "hits", "copies_per_cell", "copies_per_16S")
                         if c in g.columns]
                blocks.append({"id": "metal_biocide_genes", "title": "Metal and biocide resistance genes", "svg": None,
                               "header": gcols,
                               "rows": [[fmt(v) for v in x] for x in top[gcols].itertuples(index=False)],
                               "note": (f"The {TOP_SARG} genes with the highest {key_words(key)} of this sample's "
                                        f"{len(g):,}."
                                        if len(g) > TOP_SARG else ""),
                               "source": "tables/metal_biocide_read_long.tsv", "links": mb_links})

        for b in blocks:
            b.setdefault("not_run", False)
        lede = f"Sample of the results directory {r['batch']}" if "batch" in r.index else "Sample"
        meta = [f"{c}: {fmt(r[c])}" for c in key_meta if fmt(r[c]) != ""]
        entries.append({"sample": sample, "file": files[sample], "href": href(files[sample]),
                        "lede": lede + ("; " + "; ".join(meta) if meta else "") + ".", "cards": cards,
                        "attention": att, "blocks": blocks})
        index_rows.append({"sample": sample, "n_attention": len(att)})

    icols = [c for c in ["batch"] + key_meta + ["clean_pairs", "depth_class", "nonpareil_coverage", "n_species",
                                               "n_arg_calls_tier1"] if c in qc.columns]
    index = {"header": ["sample"] + icols + ["attention_items"],
             "rows": [[x["sample"]] + [fmt(qc.loc[x["sample"], c]) for c in icols] + [str(x["n_attention"])]
                      for x in index_rows],
             "files": {k: href(v) for k, v in files.items()}}
    return index, entries
