"""Read-level functional profile (Woltka, SUPER-FOCUS or HUMAnN) and MicrobeCensus tables of
bin/results_summary.py.

Reads AGGREGATE_READ_FUNCTIONS' tables in 07_functional_annotation/summary/ (read_function_abundance.tsv,
read_annotated_fraction.tsv, read_sample_summary.tsv) and MicrobeCensus' <sample>.ags.tsv. The read branch is
reported on its own, never merged with the contig branch (function_*.tsv), as the pipeline does.

Units: abundance_native is the backend's unit (Woltka and SUPER-FOCUS: reads, mates counted separately and
fractional when a read hits several ORFs; HUMAnN: RPK). abundance_cpge (named copies per genome equivalent)
is reads per kb per genome equivalent (RPK / MicrobeCensus GE; Woltka and HUMAnN only, blank for a sample without
MicrobeCensus): proportional to copies per genome, about 1000 / read length for a single-copy gene (roadmap Phase 24).
A read's ORF can carry several terms of one ontology, so the terms of an ontology do not add up to the
annotated reads: the tables are not compositional.
"""

import csv
from pathlib import Path

import numpy as np
import pandas as pd

from id_columns import read_table
from summary_common import NA_NO_AGS, die, fill_columns, warn


ABUNDANCE_COLUMNS = ["sample_id", "source", "backend", "ontology", "accession", "description", "abundance_tpm",
                     "abundance_cpge", "abundance_native", "native_unit"]

# COG functional categories (NCBI COG 2024); Woltka writes the letters without a description
COG_CATEGORIES = {
    "A": "RNA processing and modification", "B": "Chromatin structure and dynamics",
    "C": "Energy production and conversion", "D": "Cell cycle control, cell division, chromosome partitioning",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "G": "Carbohydrate transport and metabolism", "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism", "J": "Translation, ribosomal structure and biogenesis",
    "K": "Transcription", "L": "Replication, recombination and repair",
    "M": "Cell wall/membrane/envelope biogenesis", "N": "Cell motility",
    "O": "Posttranslational modification, protein turnover, chaperones",
    "P": "Inorganic ion transport and metabolism", "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only", "S": "Function unknown",
    "T": "Signal transduction mechanisms", "U": "Intracellular trafficking, secretion, and vesicular transport",
    "V": "Defense mechanisms", "W": "Extracellular structures", "X": "Mobilome: prophages, transposons",
    "Y": "Nuclear structure", "Z": "Cytoskeleton",
}


def load_read_functional(root):
    """-> {"abundance", "fraction", "summary", "ran"} from 07_functional_annotation/summary/, or None."""
    sdir = root / "07_functional_annotation" / "summary"
    path = sdir / "read_function_abundance.tsv"
    if not path.exists():
        return None
    ab = pd.read_csv(path, sep="\t", dtype={"sample_id": str, "accession": str, "description": str},
                     keep_default_na=False, na_values=[""])
    missing = [c for c in ABUNDANCE_COLUMNS if c not in ab.columns]
    if missing:
        die(f"{path} lacks columns: {', '.join(missing)}")
    for col in ("abundance_cpge", "abundance_native"):
        ab[col] = pd.to_numeric(ab[col], errors="coerce")
    ab["description"] = ab["description"].fillna("")
    fraction = summary = None
    fpath, spath = sdir / "read_annotated_fraction.tsv", sdir / "read_sample_summary.tsv"
    if fpath.exists():
        fraction = read_table(fpath, ["sample_id"], sep="\t")
    if spath.exists():
        summary = read_table(spath, ["sample_id", "db_version", "tool_version"], sep="\t")
    ran = set(ab["sample_id"])
    if summary is not None:
        ran |= set(summary["sample_id"])
    return {"abundance": ab, "fraction": fraction, "summary": summary, "ran": ran}


def load_microbecensus(root):
    """MicrobeCensus <sample>.ags.tsv -> DataFrame(sample, mc_avg_genome_size_bp, mc_genome_equivalents)."""
    mdir = root / "07_functional_annotation" / "microbecensus"
    rows = []
    for path in sorted(mdir.glob("*/*.ags.tsv")) if mdir.is_dir() else []:
        df = read_table(path, ["sample_id"], sep="\t")
        if not {"sample_id", "average_genome_size_bp", "genome_equivalents"} <= set(df.columns):
            warn(f"{path}: not a MicrobeCensus AGS table, skipped")
            continue
        for r in df.to_dict("records"):
            rows.append({"sample": r["sample_id"], "mc_avg_genome_size_bp": float(r["average_genome_size_bp"]),
                         "mc_genome_equivalents": float(r["genome_equivalents"]),
                         "mc_total_bases": float(r["total_bases"]) if "total_bases" in r else np.nan})
    # mc_total_bases (bases MicrobeCensus counted: every read) is for the MAG abundance, not a samples_qc column
    return pd.DataFrame(rows, columns=["sample", "mc_avg_genome_size_bp", "mc_genome_equivalents", "mc_total_bases"])


def merge_read_functional(parts):
    """Batches' read functional tables -> one set; batches must use one backend."""
    parts = [p for p in parts if p is not None]
    if not parts:
        return None
    ab = pd.concat([p["abundance"] for p in parts], ignore_index=True)
    backends = sorted(set(ab["backend"]))
    if len(backends) > 1:
        die(f"results directories use different read functional backends: {backends}")
    cat = lambda key: (pd.concat([p[key] for p in parts if p[key] is not None], ignore_index=True)  # noqa: E731
                       if any(p[key] is not None for p in parts) else None)
    return {"abundance": ab, "fraction": cat("fraction"), "summary": cat("summary"),
            "ran": set().union(*[p["ran"] for p in parts]), "backend": backends[0] if backends else ""}


def function_tables(func, order, status):
    """{ontology: (wide table, unit)}: accession, description and one column per sample, in CPGE when the
    backend computes it (a sample without MicrobeCensus is NA_no_ags), else in the native unit.
    A term not found is 0, NA_low_depth or NA_not_run."""
    ab = func["abundance"]
    has_cpge = ab["abundance_cpge"].notna().any()
    value = "abundance_cpge" if has_cpge else "abundance_native"
    unit = "cpge" if has_cpge else (ab["native_unit"].iloc[0] if not ab.empty else "native")
    no_ags = set()
    if has_cpge:
        per_sample = ab.groupby("sample_id")["abundance_cpge"].apply(lambda x: x.notna().any())
        no_ags = set(per_sample.index[~per_sample])
    out = {}
    for ont, sub in ab.groupby("ontology", sort=True):
        desc = sub.groupby("accession")["description"].agg(lambda x: next((d for d in x if d), ""))
        if ont == "cog":
            desc = desc.where(desc != "", desc.index.map(lambda a: COG_CATEGORIES.get(a, "")))
        # sum(min_count=1): a missing CPGE stays missing (pivot_table's sum would make it 0)
        mat = sub.groupby(["accession", "sample_id"])[value].sum(min_count=1).unstack("sample_id")
        mat = mat.reindex(columns=order)
        # a sample without a MicrobeCensus estimate has no CPGE: a term found there is NA_no_ags, whatever the
        # sample's depth; a term not found is NA_no_ags in a sample of normal depth and keeps NA_low_depth in a
        # low-depth one (as rpkg_tables does; R5-03)
        no_cpge = [s for s in order if s in no_ags]
        found = sub.groupby(["accession", "sample_id"])["abundance_native"].sum(min_count=1).unstack("sample_id")
        found = found.reindex(index=mat.index, columns=order).fillna(0) > 0
        fills = {s: (NA_NO_AGS if status[s] == "ok" else status[s]) if s in no_cpge
                 else (0 if status[s] == "ok" else status[s]) for s in order}
        mat = fill_columns(mat, fills, keep=mat.notna() & ~mat.columns.isin(no_cpge))
        for s in no_cpge:
            mat.loc[found[s], s] = NA_NO_AGS
        mat.insert(0, "description", desc.reindex(mat.index).fillna(""))
        num = mat[order].apply(pd.to_numeric, errors="coerce")
        mat = mat.loc[num.mean(axis=1).fillna(0).sort_values(ascending=False, kind="stable").index]
        out[ont] = (mat, unit)
    return out


def function_sample_columns(func, mc, order):
    """samples_qc columns: reads assigned to ORFs (as a share of the backend's reads), annotated fraction,
    MicrobeCensus average genome size and genome equivalents."""
    out = pd.DataFrame(index=order)
    if mc is not None and not mc.empty:
        m = mc.drop_duplicates("sample").set_index("sample")
        out["mc_avg_genome_size_bp"] = m["mc_avg_genome_size_bp"].reindex(order)
        out["mc_genome_equivalents"] = m["mc_genome_equivalents"].reindex(order)
    if func is None:
        return out
    if func["summary"] is not None:
        sm = func["summary"].drop_duplicates("sample_id").set_index("sample_id")
        out["func_reads_assigned"] = pd.to_numeric(sm["reads_assigned"], errors="coerce").reindex(order)
        if "mc_genome_equivalents" not in out:
            for src, dst in (("average_genome_size_bp", "mc_avg_genome_size_bp"),
                             ("genome_equivalents", "mc_genome_equivalents")):
                out[dst] = pd.to_numeric(sm[src], errors="coerce").reindex(order)
    if func["fraction"] is not None:
        fr = func["fraction"]
        fr = fr[fr["ontology"] == "any"].drop_duplicates("sample_id").set_index("sample_id")
        out["func_fraction_annotated"] = pd.to_numeric(fr["fraction_annotated"], errors="coerce").reindex(order)
    return out


def function_long(func):
    """read_function_abundance.tsv of every batch, sample renamed, without the contig-only TPM column."""
    ab = func["abundance"].rename(columns={"sample_id": "sample"})
    cog = (ab["ontology"] == "cog") & (ab["description"] == "")
    ab.loc[cog, "description"] = ab.loc[cog, "accession"].map(COG_CATEGORIES).fillna("")
    # term_description: a plain 'description' could clash with a metadata column of that name
    ab = ab.rename(columns={"description": "term_description"})
    return ab.drop(columns=[c for c in ("abundance_tpm", "source") if c in ab.columns])


def cog_matrix(tables, order):
    """COG category x sample numeric matrix (CPGE or native) for the figure, letters with their names."""
    if "cog" not in tables:
        return None, ""
    mat, unit = tables["cog"]
    num = mat[order].apply(pd.to_numeric, errors="coerce")
    num = num[num.fillna(0).gt(0).any(axis=1)]
    if num.empty:
        return None, unit
    labels = [f"{a}  {mat.at[a, 'description']}" for a in num.index]
    num.index = labels
    num = num.sort_index()
    return num.replace(0, np.nan), unit


# ---- contig-level functional profile (AGGREGATE_FUNCTIONS, --contig_level_functional), never merged with the
# read-level one (design doc 9.1)

def load_contig_functional(root):
    """-> {"abundance", "fraction", "ran"} from 07_functional_annotation/summary/function_abundance.tsv and
    annotated_fraction.tsv, or None."""
    sdir = root / "07_functional_annotation" / "summary"
    path = sdir / "function_abundance.tsv"
    if not path.exists():
        return None
    ab = pd.read_csv(path, sep="\t", dtype={"sample_id": str, "accession": str, "description": str},
                     keep_default_na=False, na_values=[""])
    missing = [c for c in ABUNDANCE_COLUMNS if c not in ab.columns]
    if missing:
        die(f"{path} lacks columns: {', '.join(missing)}")
    for col in ("abundance_tpm", "abundance_cpge"):
        ab[col] = pd.to_numeric(ab[col], errors="coerce")
    ab["description"] = ab["description"].fillna("")
    fpath = sdir / "annotated_fraction.tsv"
    fraction = read_table(fpath, ["sample_id"], sep="\t") if fpath.exists() else None
    ran = set(ab["sample_id"]) | (set(fraction["sample_id"]) if fraction is not None else set())
    return {"abundance": ab, "fraction": fraction, "ran": ran}


def merge_contig_functional(parts):
    parts = [p for p in parts if p is not None]
    if not parts:
        return None
    fr = [p["fraction"] for p in parts if p["fraction"] is not None]
    return {"abundance": pd.concat([p["abundance"] for p in parts], ignore_index=True),
            "fraction": pd.concat(fr, ignore_index=True) if fr else None,
            "ran": set().union(*[p["ran"] for p in parts])}


def load_ko_names(assets):
    """{KO number: name} of assets/report/ko_names.tsv.gz (source and terms: ko_names.NOTICE.md beside it)."""
    path = Path(assets) / "ko_names.tsv.gz"
    if not path.exists():
        warn(f"{path} not found: the KOs of the contig function tables have no names")
        return {}
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
    return dict(zip(d["ko"], d["name"]))


def contig_terms(cf, ko_names):
    """function_abundance.tsv rows with the summary's ontology names (dbCAN's CAZy calls as cazy_dbcan, kept apart
    from eggNOG's, as AGGREGATE_FUNCTIONS' wide tables do), eggNOG CAZy accessions split into family and name
    ('AA10|Auxiliary Activities 10.' -> AA10, Auxiliary Activities 10), COG categories named and KOs named from
    ko_names (load_ko_names; a KO the list lacks stays blank)."""
    ab = cf["abundance"].copy()
    ab.loc[(ab["ontology"] == "cazy") & (ab["backend"] == "run_dbcan"), "ontology"] = "cazy_dbcan"
    caz = (ab["ontology"] == "cazy") & ab["accession"].str.contains("|", regex=False)
    split = ab.loc[caz, "accession"].str.split("|", n=1, expand=True)
    if caz.any():
        ab.loc[caz, "accession"] = split[0]
        ab.loc[caz, "description"] = split[1].str.rstrip(".").str.strip()
    cog = (ab["ontology"] == "cog") & (ab["description"] == "")
    ab.loc[cog, "description"] = ab.loc[cog, "accession"].map(COG_CATEGORIES).fillna("")
    ko = (ab["ontology"] == "ko") & (ab["description"] == "")
    ab.loc[ko, "description"] = ab.loc[ko, "accession"].map(ko_names).fillna("")
    return ab


def contig_function_tables(cf, order, status, ko_names):
    """{ontology: (wide table, unit)} of the contig branch, in CPGE when MicrobeCensus ran (a sample without it is
    NA_no_ags), else in TPM. Built by function_tables with TPM in the place of the read branch's native unit."""
    ab = contig_terms(cf, ko_names).assign(abundance_native=lambda d: d["abundance_tpm"], native_unit="tpm")
    return function_tables({"abundance": ab}, order, status)


def contig_function_long(cf, ko_names):
    """function_abundance.tsv of every batch (contig branch), sample renamed, without the read-only columns."""
    ab = contig_terms(cf, ko_names).rename(columns={"sample_id": "sample", "description": "term_description"})
    return ab.drop(columns=[c for c in ("source", "abundance_native", "native_unit") if c in ab.columns])


def contig_function_sample_columns(cf, order):
    """samples_qc columns: % of the sample's predicted genes with any annotation, and their share of its TPM."""
    out = pd.DataFrame(index=order)
    if cf is None or cf["fraction"] is None:
        return out
    fr = cf["fraction"]
    fr = fr[fr["ontology"] == "any"].drop_duplicates("sample_id").set_index("sample_id")
    out["func_contig_genes_annotated_pct"] = (pd.to_numeric(fr["fraction_by_count"], errors="coerce") * 100
                                              ).round(2).reindex(order)
    out["func_contig_annotated_by_abundance_pct"] = (pd.to_numeric(fr["fraction_by_abundance"], errors="coerce")
                                                     * 100).round(2).reindex(order)
    return out
