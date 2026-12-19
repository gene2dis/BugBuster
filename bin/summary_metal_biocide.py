"""Metal and biocide resistance genes on the contigs (--metal_biocide_contigs; roadmap Phase 36b, MR3).

The summary reads only the stage's own tables, Contig_metal_biocide_genes.tsv and
Contig_metal_biocide_identity_bands.tsv (METAL_BIOCIDE_CONTIG_REPORT): never the STRESS rows of AMRFinderPlus's
raw table, which exist in every --amrfinderplus_prediction run. So a results directory without the flag has no
metal / biocide table. These genes never enter an ARG table, tier, method comparison or count.
"""
import pandas as pd

from summary_common import die, sort_natural

SUMMARY_DIR = ("05_arg_prediction", "contig_level", "summary")
GENES_FILE = "Contig_metal_biocide_genes.tsv"
BANDS_FILE = "Contig_metal_biocide_identity_bands.tsv"
CORE = ["contig", "gene_id", "start", "stop", "gene", "class", "also_drug", "compound", "found_by", "identity",
        "panres_id", "panres_gene", "panres_identity", "panres_coverage", "panres_ecoli_homolog", "panres_source",
        "amrfinderplus_symbol", "amrfinderplus_name", "amrfinderplus_subtype", "amrfinderplus_class",
        "amrfinderplus_subclass", "amrfinderplus_method", "amrfinderplus_identity", "amrfinderplus_coverage"]
# columns a batch has only when the tool ran (absent from the table when no batch has them, blank for a batch
# without the tool)
OPTIONAL = ["bin", "mobile_class", "plasmid_score", "virus_score", "provirus", "integron_id", "integron_type",
            "is_nearest_family", "is_nearest_type", "is_distance_bp"]
ARG = ["is_arg", "arg_called_by", "contig_other_arg_genes", "contig_other_args", "arg_tools"]
BAND_COLUMNS = ["class", "identity_band", "genes", "min_coverage"]
BAND_ORDER = {"50-70": 0, "70-90": 1, ">=90": 2}
COOCCURRENCE_CONTEXT = ["bin", "mobile_class", "integron_id", "integron_type", "is_nearest_family", "is_distance_bp"]


def _read(path, needed):
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        # a stub, or a run whose assemblies all lacked contigs
        return pd.DataFrame(columns=needed)
    missing = [c for c in needed if c not in df.columns]
    if missing:
        die(f"{path}: not the metal / biocide table of METAL_BIOCIDE_CONTIG_REPORT (lacks {', '.join(missing)})")
    return df


def load_metal_biocide(root):
    """(genes, bands) of one results directory, or None when --metal_biocide_contigs did not run. genes: one row
    per metal / biocide gene (assembly, contig, ...); bands: genes per assembly, class and identity band."""
    base = root.joinpath(*SUMMARY_DIR)
    if not (base / GENES_FILE).exists():
        return None
    renames = {"Sample": "assembly", "contig_name": "contig"}
    genes = _read(base / GENES_FILE, ["Sample", "contig_name"] + CORE[1:] + ARG).rename(columns=renames)
    bands = (_read(base / BANDS_FILE, ["Sample"] + BAND_COLUMNS).rename(columns=renames)
             if (base / BANDS_FILE).exists() else pd.DataFrame(columns=["assembly"] + BAND_COLUMNS))
    return genes, bands


def metal_biocide_contig_table(parts):
    """metal_biocide_contig: every metal / biocide gene of the contigs. parts: [(batch label, load_metal_biocide
    result or None)]. None when no batch ran the stage; a table without rows when it ran and found no gene."""
    frames = [d[0].assign(batch=label) for label, d in parts if d is not None]
    if not frames:
        return None
    optional = [c for c in OPTIONAL if any(c in f.columns for f in frames)]
    df = pd.concat(frames, ignore_index=True).reindex(columns=["assembly", "batch"] + CORE + optional + ARG).fillna("")
    df["_start"] = pd.to_numeric(df["start"], errors="coerce")
    return sort_natural(df, ["batch", "assembly", "contig", "_start"]).drop(columns="_start")


def metal_biocide_cooccurrence_table(contig):
    """metal_biocide_cooccurrence: the metal / biocide genes on a contig that also carries an ARG gene, from
    metal_biocide_contig. A gene an ARG tool itself calls an ARG (many biocide genes are multidrug efflux pumps)
    is kept and marked (is_arg) but does not count as co-occurring: cooccurs_with_arg is 1 only for a gene that is
    not itself an ARG and has another ARG gene on its contig."""
    if contig is None:
        return None
    others = pd.to_numeric(contig["contig_other_arg_genes"], errors="coerce").fillna(0)
    keep = (contig["is_arg"] == "1") | (others > 0)
    df = contig[keep].copy()
    df["cooccurs_with_arg"] = ((df["is_arg"] != "1") & (others[keep] > 0)).astype(int).astype(str)
    context = [c for c in COOCCURRENCE_CONTEXT if c in df.columns]
    return df[["assembly", "batch", "contig", "gene_id", "gene", "class", "compound", "found_by", "is_arg",
               "arg_called_by", "cooccurs_with_arg", "contig_other_arg_genes", "contig_other_args", "arg_tools"]
              + context].reset_index(drop=True)


def metal_biocide_identity_table(parts):
    """metal_biocide_contig_identity: per assembly and class, the genes whose best PanRes hit lies in each identity
    band at the coverage cutoff. parts as metal_biocide_contig_table."""
    frames = [d[1].assign(batch=label) for label, d in parts if d is not None]
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)[["assembly", "batch"] + BAND_COLUMNS]
    df["_band"] = df["identity_band"].map(BAND_ORDER).fillna(9)
    df["_class"] = (df["class"] != "metal").astype(int)
    return sort_natural(df, ["batch", "assembly", "_class", "_band"]).drop(columns=["_band", "_class"])
