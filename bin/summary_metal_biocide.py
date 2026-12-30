"""Metal and biocide resistance genes on the contigs (--metal_biocide_contigs; roadmap Phase 36b, MR3), in the
reads (--metal_biocide_reads; Phase 36c, MR2) and per refined bin (--metal_biocide_mags; Phase 36d, MR4).

The summary reads only the stages' own tables. Contigs: Contig_metal_biocide_genes.tsv and
Contig_metal_biocide_identity_bands.tsv (METAL_BIOCIDE_CONTIG_REPORT), never the STRESS rows of AMRFinderPlus's
raw table, which exist in every --amrfinderplus_prediction run. Reads: metal_biocide_read_genes.tsv and
metal_biocide_read_cells.tsv (METAL_BIOCIDE_READ_REPORT), never the SARG tables. So a results directory without
the flags has no metal / biocide table. MAGs: Mag_metal_biocide_genes.tsv (METAL_BIOCIDE_MAG_REPORT), never the
contig table's bin column, which a run without the MAG flag can also have. These genes never enter an ARG table,
tier, method comparison or count, and the read and contig tables are never merged with each other.
"""
import numpy as np
import pandas as pd

from panres_metal_biocide import METALS
from summary_common import die, sort_natural

READ_DIR = ("05_arg_prediction", "read_level", "metal_biocide_summary")
READ_GENES_FILE = "metal_biocide_read_genes.tsv"
READ_CELLS_FILE = "metal_biocide_read_cells.tsv"
READ_GENE_COLUMNS = ["sample", "panres_id", "gene", "class", "also_drug", "compound", "hits", "copies",
                     "copies_per_cell", "copies_per_16S"]
READ_CELL_COLUMNS = ["sample", "nRead", "n16S", "nCell", "hits", "status"]
READ_CLASSES = ("metal", "biocide")
NOT_NORMALISED = "not_normalised"
READ_STATUS_COLUMN = "metal_biocide_read_status"
READ_TOTAL_COLUMNS = [f"{cls}_{unit}" for unit in ("copies_per_cell", "copies_per_16S") for cls in READ_CLASSES]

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
IDENTITY_CUTOFF = "min_identity"  # optional: absent from a bands table made before roadmap Phase 38a
BAND_ORDER = {"50-70": 0, "70-90": 1, ">=90": 2}
MAG_DIR = ("05_arg_prediction", "bin_level", "metal_biocide")
MAG_GENES_FILE = "Mag_metal_biocide_genes.tsv"
MAG_GENE_COLUMNS = ["contig", "gene_id", "gene", "class", "also_drug", "compound", "found_by", "identity"]
MAG_CONTEXT = ["mobile_class", "integron_id", "integron_type", "is_nearest_family", "is_distance_bp"]
# the MAG's GTDB-Tk ranks shown in metal_biocide_mags, prefixed (mags' own 'class' would clash with the gene's)
MAG_RANKS = ["phylum", "family", "genus", "species"]
MAG_COUNT_COLUMNS = ["n_metal_genes", "n_biocide_genes"]
COOCCURRENCE_CONTEXT = ["bin", "mobile_class", "integron_id", "integron_type", "is_nearest_family", "is_distance_bp"]
# The report's compound rows (roadmap Phase 36d, owner decisions 2026-12-19). A gene counts in full under each of
# its compounds. Metals are PanRes's element names; every other compound is a biocide compound, except PanRes's
# antimicrobial drug classes, which a multidrug pump typed as biocide also carries: those are left out of the
# figures by this fixed list (the tables keep every compound; a name that is not listed is shown).
DRUG_CLASSES = frozenset("""Aminocoumarin Aminoglycoside Beta_Lactam Bicyclomycin Cycloserine Elfamycin
    Folate_Pathway_Antagonist Fosfomycin Fusidane Glycopeptide Ionophore Isoniazid Lincosamide Macrolide
    Membrane_Targeting Mupirocin Nitrofuran Nitroimidazole Nucleoside Orthosomycin Oxazolidinone Peptide Phenicol
    Pleuromutilin Polyamine Polymyxin Quinolone Rifamycin Spiropyrimidinetrione Streptogramin Tetracenomycin
    Tetracycline""".split())
# AMRFinderPlus and PanRes name the quaternary ammonium compounds and chromium differently: one row each
COMPOUND_ALIASES = {"Quaternary_Ammonium": "Quaternary_Ammonium_Compounds_(Qacs)", "Chromate": "Chromium"}
COMPOUND_LABELS = {"Quaternary_Ammonium_Compounds_(Qacs)": "Quaternary ammonium compounds"}
NO_COMPOUND = "compound not stated"
ACID_COMPOUND = "Acid"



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
    """metal_biocide_contig_identity: per assembly and class, the genes whose best PanRes hit lies in each fixed
    identity band at the coverage cutoff, whatever the identity cutoff (min_identity, when the directory records
    it). parts as metal_biocide_contig_table."""
    frames = [d[1].assign(batch=label) for label, d in parts if d is not None]
    if not frames:
        return None
    # the run's identity cutoff, written since roadmap Phase 38a (RW3): blank for a results directory made before
    cutoff = [IDENTITY_CUTOFF] if any(IDENTITY_CUTOFF in f.columns for f in frames) else []
    df = pd.concat(frames, ignore_index=True).reindex(columns=["assembly", "batch"] + BAND_COLUMNS + cutoff)
    if cutoff:
        df[IDENTITY_CUTOFF] = df[IDENTITY_CUTOFF].fillna("")
    df["_band"] = df["identity_band"].map(BAND_ORDER).fillna(9)
    df["_class"] = (df["class"] != "metal").astype(int)
    return sort_natural(df, ["batch", "assembly", "_class", "_band"]).drop(columns=["_band", "_class"])


def load_metal_biocide_reads(root):
    """(genes, cells) of one results directory, or None when --metal_biocide_reads did not run. genes: one row
    per sample and PanRes protein with reads; cells: one row per sample the stage ran on, with its outcome."""
    base = root.joinpath(*READ_DIR)
    if not (base / READ_CELLS_FILE).exists():
        return None
    cells = _read_reads(base / READ_CELLS_FILE, READ_CELL_COLUMNS)
    genes = (_read_reads(base / READ_GENES_FILE, READ_GENE_COLUMNS) if (base / READ_GENES_FILE).exists()
             else pd.DataFrame(columns=READ_GENE_COLUMNS))
    for c in ("hits", "copies", "copies_per_cell", "copies_per_16S"):
        genes[c] = pd.to_numeric(genes[c], errors="coerce")
    return genes, cells


def _read_reads(path, needed):
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=needed)
    missing = [c for c in needed if c not in df.columns]
    if missing:
        die(f"{path}: not a table of METAL_BIOCIDE_READ_REPORT (lacks {', '.join(missing)})")
    return df


def metal_biocide_read_tables(parts, order):
    """(metal_biocide_read_long, samples_qc columns, samples the stage ran on), or None when no batch ran it.
    parts: [(batch label, load_metal_biocide_reads result or None)].

    metal_biocide_read_long: one row per sample and PanRes protein with reads, in sample order. The samples_qc
    columns are the class totals, summed from those rows: <class>_copies_per_cell and <class>_copies_per_16S for
    metal and biocide, a gene of class metal+biocide counting in both. 0 for a sample the stage ran on and found
    nothing in; blank for a sample it did not run on, and for one ARGs-OAP could not normalise (no 16S or no
    cells). The last column, metal_biocide_read_status, is the stage's outcome for the sample, blank where it
    did not run."""
    ran = [(label, d) for label, d in parts if d is not None]
    if not ran:
        return None
    genes = pd.concat([d[0].assign(batch=label) for label, d in ran], ignore_index=True)
    cells = pd.concat([d[1] for _label, d in ran], ignore_index=True).drop_duplicates("sample").set_index("sample")
    genes = genes[genes["sample"].isin(order)]
    genes["_o"] = genes["sample"].map({s: i for i, s in enumerate(order)})
    genes["_class"] = genes["class"].map(lambda c: 0 if c == "metal" else 2 if c == "biocide" else 1)
    long = (genes.sort_values(["_o", "_class", "gene", "panres_id"], kind="stable")
            [["sample", "batch", "panres_id", "gene", "class", "also_drug", "compound", "hits", "copies_per_cell",
              "copies_per_16S"]].reset_index(drop=True))
    long["hits"] = long["hits"].astype("Int64")
    totals = pd.DataFrame(index=order)
    measured = [s for s in order if s in cells.index and cells.at[s, "status"] != NOT_NORMALISED]
    for unit in ("copies_per_cell", "copies_per_16S"):
        for cls in READ_CLASSES:
            of_class = genes[in_class(genes["class"], cls)]
            col = of_class.groupby("sample")[unit].sum(min_count=1).reindex(order)
            col.loc[measured] = col.loc[measured].fillna(0.0)
            col.loc[[s for s in order if s not in measured]] = np.nan
            totals[f"{cls}_{unit}"] = col
    totals = totals[READ_TOTAL_COLUMNS]
    # the stage's outcome per sample (ok, no_hit, not_normalised): blank only where it did not run, which the
    # totals cannot say (they are blank for not_normalised too)
    totals[READ_STATUS_COLUMN] = [cells.at[s, "status"] if s in cells.index else "" for s in order]
    return long, totals, set(cells.index)


def in_class(classes, cls):
    return classes.str.split("+").map(lambda parts_: cls in parts_).astype(bool)


def load_metal_biocide_mags(root):
    """The genes of the refined bins of one results directory (one row per bin and gene), or None when
    --metal_biocide_mags did not run."""
    path = root.joinpath(*MAG_DIR) / MAG_GENES_FILE
    if not path.exists():
        return None
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        # a stub
        df = pd.DataFrame(columns=["Sample", "bin", "contig_name"] + MAG_GENE_COLUMNS[1:])
    missing = [c for c in ["Sample", "bin", "contig_name"] + MAG_GENE_COLUMNS[1:] if c not in df.columns]
    if missing:
        die(f"{path}: not the table of METAL_BIOCIDE_MAG_REPORT (lacks {', '.join(missing)})")
    return df.rename(columns={"Sample": "assembly", "contig_name": "contig"})


def metal_biocide_mags_table(parts, mags, clusters):
    """metal_biocide_mags: one row per refined MAG and metal / biocide gene. parts: [(batch label,
    load_metal_biocide_mags result or None)]; mags, clusters: the summary's mags and mag_clusters tables or None.
    None when no batch ran the stage. Each row carries the MAG's quality tier and GTDB-Tk ranks from mags, and its
    cluster only when some batch was dereplicated."""
    frames = [d.assign(batch=label) for label, d in parts if d is not None]
    if not frames:
        return None
    context = [c for c in MAG_CONTEXT if any(c in f.columns for f in frames)]
    df = pd.concat(frames, ignore_index=True)
    key = list(zip(df["batch"], df["assembly"], df["bin"]))
    of_mag = ({(r["batch"], r["assembly"], r["bin"]): r for r in mags.to_dict("records")}
              if mags is not None and len(mags) else {})

    def cell(k, column):
        value = of_mag.get(k, {}).get(column, "")
        return "" if pd.isna(value) else value
    out = pd.DataFrame({"assembly": df["assembly"], "batch": df["batch"], "bin": df["bin"],
                        "mag_tier": [cell(k, "quality_tier") for k in key]})
    for rank in MAG_RANKS:
        out[f"mag_{rank}"] = [cell(k, rank) for k in key]
    if clusters is not None:
        of_cluster = {(r.batch, r.assembly, r.bin): r.cluster for r in clusters.itertuples(index=False)}
        out["cluster"] = [of_cluster.get(k, "") for k in key]
    for c in MAG_GENE_COLUMNS + context + ["is_arg"]:
        out[c] = df[c] if c in df.columns else ""
    out = out.fillna("")
    out["_class"] = out["class"].map(lambda c: 0 if c == "metal" else 2 if c == "biocide" else 1)
    return sort_natural(out, ["batch", "assembly", "bin", "_class", "gene", "gene_id"]).drop(columns="_class")


def add_mag_gene_counts(mags, parts):
    """mags with n_metal_genes and n_biocide_genes, when some batch ran --metal_biocide_mags: the MAG's genes of
    each class (a metal+biocide gene in both), 0 for a MAG without one, blank for the MAGs of a batch the stage did
    not run in. mags unchanged when no batch ran it."""
    ran = {label: d for label, d in parts if d is not None}
    if mags is None or not ran:
        return mags
    mags = mags.copy()
    for cls, column in zip(READ_CLASSES, MAG_COUNT_COLUMNS):
        counts = {}
        for label, d in ran.items():
            for (assembly, bin_name), n in d[in_class(d["class"], cls)].groupby(["assembly", "bin"]).size().items():
                counts[(label, assembly, bin_name)] = int(n)
        mags[column] = pd.array([counts.get((b, a, n), 0) if b in ran else pd.NA
                                 for b, a, n in zip(mags["batch"], mags["assembly"], mags["bin"])], dtype="Int64")
    return mags


def compound_label(name):
    """A compound as the figures write it: 'Disinfecting_Agents_And_Antiseptics' -> 'Disinfecting agents and
    antiseptics'."""
    return COMPOUND_LABELS.get(name) or name.replace("_", " ").capitalize()


def gene_compounds(compound, cls):
    """[(compound, group)] of one gene for the report's compound rows: its compounds without the antimicrobial
    drug classes, each in the group metal (an element name) or biocide. A gene with no compound stated gets one
    row per class it has; a gene whose compounds are all drug classes gets none."""
    names = list(dict.fromkeys(COMPOUND_ALIASES.get(x, x) for x in str(compound).split(";") if x))
    if not names:
        return [(f"{g}: {NO_COMPOUND}", g) for g in READ_CLASSES if g in str(cls).split("+")]
    # a gene of one class puts its compounds in that class (AMRFinderPlus's class names are not all element names)
    only = cls if cls in READ_CLASSES else None
    return [(x, "metal" if x in METALS else only or "biocide") for x in names if x not in DRUG_CLASSES]


def compound_matrix(df, by, value=None):
    """(matrix, groups): compounds x the values of column by; groups: the group of each row (metal, biocide). A
    compound name in both groups (genes of one class each) has a row in each, labelled '<name> (<group> genes)'.
    Cells are the sum of column value (None: the number of rows, i.e. genes) over the genes of a compound, each
    gene counting in full under each of its compounds, so rows do not add up to the class totals. Metals first,
    then biocide compounds, each by its highest value. None when no gene has a compound to show."""
    rows = []
    values = [1.0] * len(df) if value is None else pd.to_numeric(df[value], errors="coerce")
    for compound, cls, key, v in zip(df["compound"], df["class"], df[by], values):
        if pd.isna(v):
            continue
        rows += [(c, g, key, float(v)) for c, g in gene_compounds(compound, cls)]
    if not rows:
        return None
    long = pd.DataFrame(rows, columns=["compound", "group", "by", "value"])
    # one row per compound and group (roadmap Phase 38a, RW4; owner 2026-12-21): a name carried by a metal-only gene
    # and by a biocide-only gene gives two rows, so a row's group never depends on the order of the genes
    mat = long.pivot_table(index=["compound", "group"], columns="by", values="value", aggfunc="sum")
    top = mat.max(axis=1)
    order = sorted(mat.index, key=lambda k: (k[1] != "metal", -top[k], k[0], k[1]))
    mat = mat.loc[order]
    groups = [g for _, g in mat.index]
    # the figures key their rows on the label, so a name in both groups is labelled with its group
    twice = {c for c, _ in mat.index if sum(1 for x, _ in mat.index if x == c) > 1}
    mat.index = pd.Index([f"{c} ({g} genes)" if c in twice else c for c, g in mat.index], name="compound")
    return mat, groups
