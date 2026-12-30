"""Contig-level ARGs for bin/results_summary.py, from ARG_CONTIG_LEVEL_REPORT's
Contig_tax_and_arg_prediction.tsv (--contig_tax_and_arg; geNomad columns with --genomad_prediction): ARG genes on
geNomad's plasmid and virus contigs and inside its proviruses, every ARG hit with the taxon and bin of its contig,
ARG genes per host taxon, and (with --contig_level_functional) each ARG gene's abundance per sample from
DEEPARG_CONTIGS' hits and AGGREGATE_FUNCTIONS' gene_abundance.tsv.

This is linkage: the ARG and the taxon are on the same assembled contig. Counts are genes on contigs, not read
abundances."""

import io

import pandas as pd

from id_columns import read_table
from summary_common import IS_NEAR_BP, die, load_coassembly_groups, sort_natural

CONTIG_TABLE = ("05_arg_prediction", "contig_level", "summary", "Contig_tax_and_arg_prediction.tsv")
NEEDED = {"Sample", "contig_name", "ARG_gene", "predicted_ARG_class"}
GENOMAD = {"mobile_class", "provirus"}
CHECKV = {"checkv_quality"}
AMRFINDERPLUS = {"amrfinderplus_symbol", "amrfinderplus_class"}
INTEGRON = {"integron_id", "integron_type"}
GENOMAD_COUNTS = ["arg_genes_on_plasmid", "arg_genes_on_virus", "arg_genes_in_provirus"]
INTEGRON_COUNTS = ["arg_genes_in_integron"]
IS = {"is_nearest_family", "is_distance_bp"}
RGI_CONTIG = {"rgi_aro_name", "rgi_aro_id", "rgi_cut_off"}
IS_COUNTS = ["arg_genes_near_is"]
ISESCAN_DIR = ("06_contig_taxonomy", "isescan")
ISESCAN_SUFFIX = ".isescan.tsv"
# with --metal_biocide_contigs: the contigs ISEScan read and why (ISESCAN_CONTIG_SUBSET; contig, arg, metal_biocide)
ISESCAN_CONTIGS_SUFFIX = ".isescan_contigs.tsv"
INTEGRONFINDER_DIR = ("06_contig_taxonomy", "integronfinder")
INTEGRON_SUMMARY_SUFFIX = "_filtered_contigs.summary"
# CheckV's quality tiers -> arg_contig_mobile's count columns, best first; a blank tier (no CheckV row) is
# not_determined
CHECKV_TIERS = {"Complete": "high", "High-quality": "high", "Medium-quality": "medium", "Low-quality": "low",
                "Not-determined": "not_determined"}
CHECKV_TIER_ORDER = ["high", "medium", "low", "not_determined"]
CHECKV_COUNTS = [f"arg_genes_viral_checkv_{t}" for t in CHECKV_TIER_ORDER]
RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
MAPPING_COLUMNS = ["#ARG", "read_id", "predicted_ARG-class"]
GENE_ABUNDANCE_COLUMNS = ["sample_id", "gene_id", "assembly_mode", "count", "length_bp", "tpm", "cpge"]


def load_contig_table(root):
    """Every row of the contig table (one per contig and ARG hit; contigs without an ARG have one row with an empty
    ARG_gene), or None when the stage did not run."""
    path = root.joinpath(*CONTIG_TABLE)
    if not path.exists():
        return None
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = NEEDED - set(df.columns)
    if missing:
        raise SystemExit(f"ERROR: {path} lacks columns {sorted(missing)}")
    return df


def arg_rows(table):
    """The contig table's ARG rows (one per ARG gene), or None."""
    if table is None:
        return None
    return table[table["ARG_gene"] != ""].reset_index(drop=True)


def load_contig_args(root):
    """The contig table's ARG rows (one per ARG gene), or None when the stage did not run. The geNomad columns
    (mobile_class, provirus) are there only when --genomad_prediction ran too."""
    return arg_rows(load_contig_table(root))


def has_genomad(df):
    """The contig table carries geNomad's columns."""
    return df is not None and GENOMAD <= set(df.columns)


def has_checkv(df):
    """The contig table carries CheckV's columns (--checkv_prediction, on geNomad's virus calls)."""
    return df is not None and CHECKV <= set(df.columns)


def has_integron(df):
    """The contig table carries IntegronFinder's columns (--integronfinder_prediction)."""
    return df is not None and INTEGRON <= set(df.columns)


def has_isescan(df):
    """The contig table carries ISEScan's columns (--isescan_prediction)."""
    return df is not None and IS <= set(df.columns)


def has_rgi_contig(df):
    """The contig table carries the columns of RGI on the contig genes (--rgi_contig_prediction)."""
    return df is not None and RGI_CONTIG <= set(df.columns)


def has_amrfinderplus(df):
    """The contig table carries AMRFinderPlus' columns (--amrfinderplus_prediction)."""
    return df is not None and AMRFINDERPLUS <= set(df.columns)


def checkv_tier(value):
    """The best CheckV tier of a contig table cell (';'-joined for a gene in several proviruses), as a count
    column suffix."""
    tiers = [CHECKV_TIERS.get(v, "not_determined") for v in str(value).split(";")]
    return min(tiers, key=CHECKV_TIER_ORDER.index)


def contig_mobile_table(parts):
    """arg_contig_mobile: per batch, assembly (sample, or coassembly) and DeepARG class, the ARG genes and how many
    sit on mobile elements: on geNomad's plasmid and virus contigs and inside its proviruses (with CheckV's tier
    counts of the viral ones), inside an IntegronFinder integron, and within IS_NEAR_BP of an ISEScan IS element. parts: [(batch label, contig ARG rows)]. The
    batch is part of the key: every co-assembly is called 'coassembly'. Batches with none of these tools are left
    out (None when no batch has one). A tool's columns appear when a kept batch ran it and are blank in the rows of
    a batch that did not; with geNomad in every batch and no other tool the table is as before IntegronFinder."""
    kept = []
    for label, p in parts:
        if p is None or p.empty:
            continue
        ran = {"genomad": has_genomad(p), "checkv": has_checkv(p), "integron": has_integron(p),
               "isescan": has_isescan(p)}
        if ran["genomad"] or ran["integron"] or ran["isescan"]:
            kept.append(p.assign(batch=label, **{f"_{k}": v for k, v in ran.items()}))
    if not kept:
        return None
    # from the batches kept: a batch without ARG rows adds no column to count on
    tools = [t for t in ("genomad", "checkv", "integron", "isescan") if any(p[f"_{t}"].iat[0] for p in kept)]
    df = pd.concat(kept, ignore_index=True)
    counts = {}
    if "genomad" in tools:
        df["on_plasmid"] = df["mobile_class"] == "plasmid"
        df["on_virus"] = df["mobile_class"] == "virus"
        df["in_provirus"] = df["provirus"].fillna("") != ""
        df["mobile"] = df["on_plasmid"] | df["on_virus"] | df["in_provirus"]
        counts.update(arg_genes_on_plasmid=("on_plasmid", "sum"), arg_genes_on_virus=("on_virus", "sum"),
                      arg_genes_in_provirus=("in_provirus", "sum"), mobile=("mobile", "sum"))
    if "checkv" in tools:
        viral = df["on_virus"] | df["in_provirus"]
        tier = df["checkv_quality"].fillna("").map(checkv_tier)
        for col in CHECKV_COUNTS:
            df[col] = viral & (tier == col.rsplit("_checkv_", 1)[1])
            counts[col] = (col, "sum")
    if "integron" in tools:
        df["arg_genes_in_integron"] = df["integron_id"].fillna("") != ""
        counts["arg_genes_in_integron"] = ("arg_genes_in_integron", "sum")
    if "isescan" in tools:
        dist = pd.to_numeric(df["is_distance_bp"].fillna(""), errors="coerce")
        df["arg_genes_near_is"] = dist <= IS_NEAR_BP
        counts["arg_genes_near_is"] = ("arg_genes_near_is", "sum")
    flags = {f"_{t}": (f"_{t}", "first") for t in tools}
    out = (df.groupby(["batch", "Sample", "predicted_ARG_class"])
             .agg(arg_genes=("ARG_gene", "size"), **counts, **flags)
             .reset_index()
             .rename(columns={"Sample": "assembly", "predicted_ARG_class": "arg_class"}))
    if "genomad" in tools:
        out["pct_mobile"] = (out.pop("mobile") / out["arg_genes"] * 100).round(2)
    groups = {"genomad": GENOMAD_COUNTS + ["pct_mobile"], "checkv": CHECKV_COUNTS, "integron": INTEGRON_COUNTS,
              "isescan": IS_COUNTS}
    for t in tools:
        missing = ~out.pop(f"_{t}").astype(bool)
        if missing.any():
            # a batch without the tool: its counts are blank, not 0
            for col in groups[t]:
                out[col] = out[col].astype("Float64" if col == "pct_mobile" else "Int64").mask(missing)
    order = ["assembly", "batch", "arg_class", "arg_genes"] + [c for t in ("genomad", "checkv", "integron", "isescan")
                                                                if t in tools for c in groups[t]]
    # the geNomad-only layout as before: pct_mobile after the three geNomad counts, CheckV's after it
    out = out[order]
    return sort_natural(out, ["batch", "assembly", "arg_genes"], ascending=[True, True, False])


def load_integrons(root):
    """contig_integrons rows of one results directory: per assembly, IntegronFinder's complete integrons, In0
    (an integrase without attC sites) and CALIN (attC sites without an integrase), and the contigs with any; read
    from each assembly's <assembly>_filtered_contigs.summary (06_contig_taxonomy/integronfinder/). None when
    IntegronFinder did not run."""
    base = root.joinpath(*INTEGRONFINDER_DIR)
    paths = sorted(base.rglob(f"*{INTEGRON_SUMMARY_SUFFIX}")) if base.is_dir() else []
    if not paths:
        return None
    rows = []
    for p in paths:
        assembly = p.name[: -len(INTEGRON_SUMMARY_SUFFIX)]
        with open(p) as fh:
            lines = [line for line in fh if not line.startswith("#") and line.strip()]
        counts = {"complete": 0, "In0": 0, "CALIN": 0}
        contigs = 0
        if lines:
            df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, keep_default_na=False)
            missing = {"ID_replicon", "complete", "In0", "CALIN"} - set(df.columns)
            if missing:
                die(f"{p}: not an IntegronFinder .summary table (lacks {', '.join(sorted(missing))})")
            n = df[["complete", "In0", "CALIN"]].apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
            counts = {k: int(n[k].sum()) for k in counts}
            contigs = int((n.sum(axis=1) > 0).groupby(df["ID_replicon"]).any().sum())
        rows.append({"assembly": assembly, "integrons_complete": counts["complete"], "integrons_in0": counts["In0"],
                     "integrons_calin": counts["CALIN"], "contigs_with_integron": contigs})
    return pd.DataFrame(rows).drop_duplicates("assembly")


def load_is_elements(root):
    """arg_contig_is_elements rows of one results directory: per assembly and IS family, ISEScan's elements on the
    assembly's ARG-bearing contigs, complete and partial (06_contig_taxonomy/isescan/, <assembly>.isescan.tsv; an
    empty table is ISEScan having found none). None when ISEScan did not run. With --metal_biocide_contigs ISEScan
    also reads the contigs with a metal / biocide gene; <assembly>.isescan_contigs.tsv then says which contigs
    carry an ARG, and only their elements are counted, so the table is the one a run without the flag gives."""
    base = root.joinpath(*ISESCAN_DIR)
    paths = sorted(base.rglob(f"*{ISESCAN_SUFFIX}")) if base.is_dir() else []
    if not paths:
        return None
    rows = []
    for p in paths:
        assembly = p.name[: -len(ISESCAN_SUFFIX)]
        try:
            df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        except pd.errors.EmptyDataError:
            continue
        if df.empty:
            continue
        missing = {"seqID", "family", "type"} - set(df.columns)
        if missing:
            die(f"{p}: not an ISEScan table (lacks {', '.join(sorted(missing))})")
        chosen = p.with_name(assembly + ISESCAN_CONTIGS_SUFFIX)
        if chosen.exists():
            why = pd.read_csv(chosen, sep="\t", dtype=str, keep_default_na=False)
            if not {"contig", "arg"} <= set(why.columns):
                die(f"{chosen}: not ISESCAN_CONTIG_SUBSET's contig list (lacks contig or arg)")
            df = df[df["seqID"].isin(set(why.loc[why["arg"] == "1", "contig"]))]
            if df.empty:
                continue
        for fam, g in df.groupby("family", sort=False):
            rows.append({"assembly": assembly, "family": fam, "is_elements": len(g),
                         "complete": int((g["type"] == "c").sum()), "partial": int((g["type"] == "p").sum()),
                         "contigs": int(g["seqID"].nunique())})
    return pd.DataFrame(rows, columns=["assembly", "family", "is_elements", "complete", "partial", "contigs"])


def arg_contig_is_elements_table(parts):
    """arg_contig_is_elements: ISEScan's IS elements on the ARG-bearing contigs per batch, assembly and family.
    parts: [(batch label, load_is_elements result or None)]."""
    frames = [d.assign(batch=label) for label, d in parts if d is not None and not d.empty]
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    df = df[["assembly", "batch", "family", "is_elements", "complete", "partial", "contigs"]]
    return sort_natural(df, ["batch", "assembly", "is_elements"], ascending=[True, True, False])


def contig_integrons_table(parts):
    """contig_integrons: IntegronFinder's integrons per batch and assembly. parts: [(batch label, load_integrons
    result or None)]."""
    frames = [d.assign(batch=label) for label, d in parts if d is not None and not d.empty]
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    df = df[["assembly", "batch", "integrons_complete", "integrons_in0", "integrons_calin", "contigs_with_integron"]]
    return sort_natural(df, ["batch", "assembly"])


def host(row):
    """(rank, taxon) of the lowest rank Metabuli filled for the contig, or ('unclassified', '')."""
    for rank in reversed(RANKS):
        if row.get(rank, ""):
            return rank, row[rank]
    return "unclassified", ""


def _species(gtdb):
    return next((p[3:] for p in str(gtdb).split(";") if p.startswith("s__")), "")


def arg_contig_long_table(parts, mags=None):
    """arg_contig_long: one row per DeepARG hit on a contig of each (batch, assembly), with the contig's length,
    depth, Metabuli taxon (lowest rank reached as host_rank / host_taxon), bin, the bin's MIMAG tier (from mags)
    and GTDB species, and geNomad's class. parts: [(batch label, contig ARG rows)]."""
    frames = []
    for label, df in parts:
        if df is None or df.empty:
            continue
        hosts = [host(r) for r in df.to_dict("records")]
        out = pd.DataFrame({
            "assembly": df["Sample"], "batch": label, "contig": df["contig_name"],
            "contig_length_bp": pd.to_numeric(df.get("contig_length"), errors="coerce"),
            "contig_depth_x": pd.to_numeric(df.get("coverage"), errors="coerce"),
            "arg_gene": df["ARG_gene"], "arg_class": df["predicted_ARG_class"],
            "deeparg_probability": pd.to_numeric(df.get("probability"), errors="coerce"),
            "identity_pct": pd.to_numeric(df.get("identity"), errors="coerce"),
            "host_rank": [h[0] for h in hosts], "host_taxon": [h[1] for h in hosts],
            "phylum": df.get("phylum", ""), "genus": df.get("genus", ""), "species": df.get("species", ""),
            "taxonomy_score": pd.to_numeric(df.get("taxonomy_score"), errors="coerce"),
            "bin": df.get("bin", ""),
            "bin_gtdb_species": df["bin_gtdb_classification"].map(_species) if "bin_gtdb_classification" in df else "",
            "mobile_class": df.get("mobile_class", ""),
        })
        frames.append(out)
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    tier = {}
    if mags is not None:
        tier = {(r.batch, r.assembly, r.bin): r.quality_tier for r in mags.itertuples(index=False)}
    df.insert(df.columns.get_loc("bin") + 1, "mag_tier",
              [tier.get((b, a, x), "") if x else "" for b, a, x in zip(df["batch"], df["assembly"], df["bin"])])
    df["contig_length_bp"] = df["contig_length_bp"].astype("Int64")
    return sort_natural(df, ["batch", "assembly", "arg_class", "arg_gene", "contig"])


def arg_contig_hosts_table(long):
    """arg_contig_hosts: per (batch, assembly, ARG class, host): ARG genes, the contigs carrying them, those on a
    binned contig and those on a geNomad plasmid or virus contig. The host is the contig's genus, or the lowest rank
    above it Metabuli reached (species calls are counted at their genus)."""
    if long is None or long.empty:
        return None
    df = long.copy()
    sp = (df["host_rank"] == "species") & (df["genus"] != "")
    df.loc[sp, "host_rank"] = "genus"
    df.loc[sp, "host_taxon"] = df.loc[sp, "genus"]
    df["on_mag"] = df["bin"] != ""
    df["on_mobile"] = df["mobile_class"].isin(["plasmid", "virus"])
    out = (df.groupby(["batch", "assembly", "arg_class", "host_rank", "host_taxon"])
             .agg(arg_genes=("arg_gene", "size"), arg_contigs=("contig", "nunique"), on_mag=("on_mag", "sum"),
                  on_mobile=("on_mobile", "sum"))
             .reset_index())
    out = out[["assembly", "batch", "arg_class", "host_rank", "host_taxon", "arg_genes", "arg_contigs", "on_mag",
               "on_mobile"]]
    return sort_natural(out, ["batch", "assembly", "arg_class", "arg_genes"], ascending=[True, True, True, False])


def load_arg_gene_abundance(root):
    """DEEPARG_CONTIGS' hits per assembly (05_arg_prediction/contig_level/deeparg/<id>/*.mapping.ARG, read_id =
    the Pyrodigal gene id) joined to gene_abundance.tsv (07_functional_annotation/summary/), keyed on the assembly:
    gene ids repeat across per-sample assemblies (MEGAHIT names every assembly's contigs k141_N), so a per-sample
    assembly's genes are matched to its own sample only, a co-assembly's to every sample (with co-assembly groups,
    a group's to its own samples; their hits are under deeparg/coassembly/<group>/). None without both."""
    ddir = root / "05_arg_prediction" / "contig_level" / "deeparg"
    gpath = root / "07_functional_annotation" / "summary" / "gene_abundance.tsv"
    maps = sorted(ddir.glob("*/*.mapping.ARG")) + sorted(ddir.glob("coassembly/*/*.mapping.ARG")) if ddir.is_dir() \
        else []
    if not maps or not gpath.exists():
        return None
    hits = []
    for p in maps:
        df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        if not set(MAPPING_COLUMNS) <= set(df.columns):
            die(f"{p}: not a DeepARG mapping.ARG table (lacks {sorted(set(MAPPING_COLUMNS) - set(df.columns))})")
        hits.append(pd.DataFrame({"assembly": p.parent.name, "gene_id": df["read_id"], "arg_gene": df["#ARG"],
                                  "arg_class": df["predicted_ARG-class"]}))
    hits = pd.concat(hits, ignore_index=True)
    if hits.empty:
        return None
    wanted = set(hits["gene_id"])
    head = pd.read_csv(gpath, sep="\t", nrows=0).columns.tolist()
    if head != GENE_ABUNDANCE_COLUMNS:
        die(f"{gpath}: unexpected header {head} (expected {GENE_ABUNDANCE_COLUMNS})")
    chunks = [c[c["gene_id"].isin(wanted)]
              for c in read_table(gpath, ["sample_id", "gene_id"], sep="\t", chunksize=500_000)]
    ab = pd.concat(chunks, ignore_index=True)
    groups = load_coassembly_groups(root)
    coassembly = (ab["assembly_mode"] == "coassembly").any() if not ab.empty else "coassembly" in set(hits["assembly"])
    ab["assembly"] = ab["sample_id"].map(groups) if groups else "coassembly" if coassembly else ab["sample_id"]
    out = hits.merge(ab, on=["assembly", "gene_id"], how="inner")
    out = out.rename(columns={"sample_id": "sample"})
    out["contig"] = out["gene_id"].str.rsplit("_", n=1).str[0]
    return out[["sample", "assembly", "gene_id", "contig", "arg_gene", "arg_class", "count", "tpm", "cpge"]]
