"""argNorm's CARD ARO mapping of ARGs-OAP, DeepARG and AMRFinderPlus hits, for bin/results_summary.py (roadmap
Phases 27b, 32b).

ARGNORM_SARG maps every ARGs-OAP stage two hit (05_arg_prediction/read_level/args_oap/argnorm/
<sample>.args_oap.argnorm.tsv) and ARGNORM_DEEPARG every DeepARG contig hit (contig_level/deeparg/<assembly>/
<assembly>.deeparg.argnorm.tsv) to a CARD ARO, with RGI's cut-off for the mapping (Perfect, Strict, Loose; Manual
for argNorm's own curation) and the drug classes. The summary gives each mapped hit the CARD gene family and
mechanism of the K-MARVEL database's CARD metadata (metadata.tsv = CARD aro_index.tsv, snps.txt), the same gene
key (allele numbers collapsed) and tier as the K-MARVEL / RGI calls. Loose mappings often name a homolog (Phase
27a: DeepARG penA -> mecA): they get no tier and never count as a detection. ARGNORM_AMRFINDERPLUS maps the contig
AMRFinderPlus table (contig_level/amrfinderplus/<assembly>/<assembly>.amrfinderplus.argnorm.tsv); its AMR rows give
arg_contig_amrfinderplus its CARD ARO, gene and tier, joined to the contig table's rows by contig and coordinates.

RGI on the contig genes (roadmap Phase 34b) needs no argNorm: its hits carry their CARD ARO. rgi_contig_hits()
gives them the gene key and tier of the read-level calls, arg_contig_rgi_table() the table, and
arg_contig_method_overlap_table() counts the genes by the contig ARG tools that call them.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from summary_args import gene_name, norm_list, tiers_for
from summary_common import die, warn

STRONG = ("Perfect", "Strict", "Manual")
SARG_SUFFIX = ".args_oap.argnorm.tsv"
DEEPARG_SUFFIX = ".deeparg.argnorm.tsv"
NA_LOOSE = "NA_loose_mapping"
NA_NO_CARD = "NA_no_card_metadata"
NA_NOT_IN_CARD = "NA_aro_not_in_card_metadata"
NA_NO_ARO = "NA_no_aro_mapping"
ARGNORM_COLUMNS = ["ARO", "ARO_name", "Cut_Off", "resistance_to_drug_classes_names"]
# ARGs-OAP 4.0.0 blastout.filtered.txt, read by argNorm without its header: columns named 0-17
SARG_ID, SARG_SUBTYPE, SARG_TYPE = "1", "12", "13"
SARG_COPY = "15"  # the hit's share of a SARG copy; the diversity table's abundance (bin/summary_depth.py)
DEEPARG_COLUMNS = ["#ARG", "read_id", "predicted_ARG-class", "best-hit"]
AMRFINDERPLUS_SUFFIX = ".amrfinderplus.argnorm.tsv"
AMRFINDERPLUS_COLUMNS = ["Contig id", "Start", "Stop", "Element symbol", "Type"]


def _read(path, needed):
    """An argNorm output table: its first line is '# argNorm version: <v>', then the header."""
    with open(path) as fh:
        first = fh.readline()
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                     skiprows=1 if first.startswith("# argNorm") else 0)
    if df.empty and not len(df.columns):
        return None
    missing = [c for c in needed if c not in df.columns]
    if missing:
        die(f"{path}: not an argNorm table (lacks {', '.join(missing)})")
    return df


def _classes(text):
    """argNorm's comma-separated drug classes (one per drug it confers resistance to) -> distinct, ';'-joined."""
    seen = []
    for c in str(text).split(","):
        c = c.strip()
        if c and c not in seen:
            seen.append(c)
    return ";".join(seen)


def load_argnorm(root):
    """(SARG hits, samples argNorm ran on; DeepARG hits, assemblies) from one results directory; None, set() for
    a tool without argNorm tables. A table with no hit still counts as run."""
    sdir = root / "05_arg_prediction" / "read_level" / "args_oap" / "argnorm"
    sarg, sran = [], set()
    for p in sorted(sdir.glob(f"*{SARG_SUFFIX}")) if sdir.is_dir() else []:
        sample = p.name[: -len(SARG_SUFFIX)]
        sran.add(sample)
        df = _read(p, ARGNORM_COLUMNS + [SARG_ID, SARG_SUBTYPE, SARG_TYPE])
        if df is None or df.empty:
            continue
        sarg.append(pd.DataFrame({
            "sample": sample, "sarg_type": df[SARG_TYPE], "sarg_subtype": df[SARG_SUBTYPE],
            "sarg_id": df[SARG_ID], "aro_id": df["ARO"], "argnorm_aro_name": df["ARO_name"],
            "cut_off": df["Cut_Off"], "drug_classes": df["resistance_to_drug_classes_names"].map(_classes),
            "copy": df[SARG_COPY] if SARG_COPY in df.columns else ""}))
    ddir = root / "05_arg_prediction" / "contig_level" / "deeparg"
    deep, dran = [], set()
    paths = (sorted(ddir.glob(f"*/*{DEEPARG_SUFFIX}")) + sorted(ddir.glob(f"coassembly/*/*{DEEPARG_SUFFIX}"))
             if ddir.is_dir() else [])
    for p in paths:
        assembly = p.parent.name
        dran.add(assembly)
        df = _read(p, ARGNORM_COLUMNS + DEEPARG_COLUMNS)
        if df is None or df.empty:
            continue
        deep.append(pd.DataFrame({
            "assembly": assembly, "gene_id": df["read_id"], "contig": df["read_id"].str.rsplit("_", n=1).str[0],
            "arg_gene": df["#ARG"], "arg_class": df["predicted_ARG-class"], "best_hit": df["best-hit"],
            "aro_id": df["ARO"], "argnorm_aro_name": df["ARO_name"], "cut_off": df["Cut_Off"],
            "drug_classes": df["resistance_to_drug_classes_names"].map(_classes)}))
    sarg = pd.concat(sarg, ignore_index=True) if sarg else (pd.DataFrame() if sran else None)
    deep = pd.concat(deep, ignore_index=True) if deep else (pd.DataFrame() if dran else None)
    return sarg, sran, deep, dran


def load_argnorm_amrfinderplus(root):
    """(AMRFinderPlus AMR rows with their ARO, assemblies argNorm ran on) from one results directory; None, set()
    without the tables. Keyed by assembly, contig, start, stop and symbol, as the contig table's amrfinderplus_*
    columns are."""
    adir = root / "05_arg_prediction" / "contig_level" / "amrfinderplus"
    rows, ran = [], set()
    paths = (sorted(adir.glob(f"*/*{AMRFINDERPLUS_SUFFIX}")) + sorted(adir.glob(f"coassembly/*/*{AMRFINDERPLUS_SUFFIX}"))
             if adir.is_dir() else [])
    for p in paths:
        assembly = p.parent.name
        ran.add(assembly)
        df = _read(p, ARGNORM_COLUMNS + AMRFINDERPLUS_COLUMNS)
        if df is None or df.empty:
            continue
        df = df[df["Type"] == "AMR"]
        rows.append(pd.DataFrame({
            "assembly": assembly, "contig": df["Contig id"], "start": df["Start"], "stop": df["Stop"],
            "symbol": df["Element symbol"], "aro_id": df["ARO"], "argnorm_aro_name": df["ARO_name"],
            "cut_off": df["Cut_Off"], "drug_classes": df["resistance_to_drug_classes_names"].map(_classes)}))
    out = pd.concat(rows, ignore_index=True) if rows else (pd.DataFrame() if ran else None)
    return out, ran


def card_catalog(kmarvel_db):
    """{ARO: (name, AMR gene family, resistance mechanism)} from the K-MARVEL database's CARD metadata
    (metadata.tsv), or None without it."""
    if not kmarvel_db or not (Path(kmarvel_db) / "metadata.tsv").exists():
        return None
    meta = pd.read_csv(Path(kmarvel_db) / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
    need = {"ARO Accession", "ARO Name", "AMR Gene Family", "Resistance Mechanism"}
    if not need <= set(meta.columns):
        # a custom K-MARVEL database without these columns: the hits keep their ARO, with no family or tier
        warn(f"{kmarvel_db}/metadata.tsv lacks {', '.join(sorted(need - set(meta.columns)))}: argNorm's hits get "
             "no CARD gene family or tier")
        return None
    meta = meta.drop_duplicates("ARO Accession")
    return {a: (n, norm_list(f), norm_list(m)) for a, n, f, m in
            zip(meta["ARO Accession"], meta["ARO Name"], meta["AMR Gene Family"], meta["Resistance Mechanism"])}


def annotate_card(hits, catalog, families, rules, snps):
    """CARD name, family, gene and tier of each mapped hit (a copy). Loose mappings keep their ARO but get tier
    NA_loose_mapping; without CARD metadata every tier is NA_no_card_metadata and the gene is argNorm's ARO name;
    an ARO the staged CARD release lacks (argNorm maps to CARD 4.0.0) keeps argNorm's name and gets
    NA_aro_not_in_card_metadata."""
    df = hits.copy()
    if df.empty:
        for c in ("aro_name", "gene_family", "gene", "tier", "category", "tier_note"):
            df[c] = pd.Series(dtype=object)
        df["strong"] = pd.Series(dtype=bool)
        return df
    known = df["aro_id"].map(lambda a: catalog.get(a) if catalog else None)
    df["aro_name"] = [k[0] if k else n for k, n in zip(known, df["argnorm_aro_name"])]
    df["gene_family"] = [k[1] if k else "" for k in known]
    mech = [k[2] if k else "" for k in known]
    df["gene"] = [gene_name(n, f, families) if n else "" for n, f in zip(df["aro_name"], df["gene_family"])]
    df["strong"] = df["cut_off"].isin(STRONG) & (df["aro_id"] != "")
    # tier holds 1-4 or an NA code: an object column (pandas 3 would make "" a str column)
    df["tier"] = pd.Series([""] * len(df), index=df.index, dtype=object)
    df["category"], df["tier_note"] = "", ""
    if catalog is None:
        df["tier"] = NA_NO_CARD
        df.loc[df["aro_id"] == "", "tier"] = NA_NO_ARO
        return df
    tierable = df["strong"] & known.notna()
    if tierable.any():
        keys = pd.DataFrame({"aro_id": df.loc[tierable, "aro_id"], "aro_full_name": df.loc[tierable, "aro_name"],
                             "gene_family": df.loc[tierable, "gene_family"], "model": "",
                             "resistance_mechanism": pd.Series(mech, index=df.index)[tierable]})
        t = tiers_for(keys, rules, snps)
        df.loc[tierable, "tier"] = pd.Series([int(x) for x in t["tier"]], index=t.index, dtype=object)
        df.loc[tierable, "category"] = t["category"]
        df.loc[tierable, "tier_note"] = t["tier_note"]
    df.loc[~df["strong"], "tier"] = NA_LOOSE
    df.loc[df["aro_id"] == "", "tier"] = NA_NO_ARO
    df.loc[df["strong"] & known.isna(), "tier"] = NA_NOT_IN_CARD
    return df


def _countable(sarg):
    """The SARG hits that count towards a detection: a strong mapping to an ARO of the CARD metadata (so with a
    CARD gene key and a tier)."""
    return sarg[sarg["strong"] & (sarg["gene"] != "") & sarg["tier"].map(lambda t: isinstance(t, int))]


def sarg_calls(sarg, min_hits):
    """ARGs-OAP's calls for the method comparison, one row per sample x gene (the compare_methods frame):
    detected when at least min_hits hits have a strong (Perfect / Strict / Manual) mapping to the gene; the gene
    takes the lowest tier among them."""
    cols = ["sample", "gene", "tier", "category", "gene_family", "supporting_reads", "gene_representative"]
    if sarg is None or sarg.empty:
        return pd.DataFrame(columns=cols)
    s = _countable(sarg)
    if s.empty:
        return pd.DataFrame(columns=cols)
    s = s.assign(_t=s["tier"].astype(int)).sort_values(["sample", "gene", "_t"], kind="stable")
    agg = s.groupby(["sample", "gene"], sort=False).agg(
        supporting_reads=("aro_id", "size"), gene_family=("gene_family", "first"), tier=("_t", "first"),
        category=("category", "first")).reset_index()
    agg = agg[agg["supporting_reads"] >= min_hits].copy()
    agg["gene_representative"] = True
    return agg[cols].reset_index(drop=True)


def arg_sarg_card_table(sarg, min_hits):
    """arg_sarg_card: one row per sample x SARG subtype x ARO x cut-off (one subtype's sequences can reach an ARO by
    different cut-offs: a Loose hit is never a detection), with the hits, the CARD gene and tier, and whether the
    sample x gene counts as an ARGs-OAP detection in the method comparison."""
    if sarg is None or sarg.empty:
        return None
    keys = ["sample", "sarg_type", "sarg_subtype", "aro_id", "cut_off"]
    out = (sarg.groupby(keys, sort=False)
               .agg(aro_name=("aro_name", "first"), gene=("gene", "first"), gene_family=("gene_family", "first"),
                    read_hits=("sarg_id", "size"), tier=("tier", "first"),
                    category=("category", "first"), drug_classes=("drug_classes", "first"))
               .reset_index())
    out = out[["sample", "sarg_type", "sarg_subtype", "aro_id", "aro_name", "gene", "gene_family", "cut_off",
               "read_hits", "tier", "category", "drug_classes"]]
    n = _countable(sarg).groupby(["sample", "gene"]).size()
    detected = set(n[n >= min_hits].index)
    out["in_comparison"] = [(s, g) in detected and isinstance(t, int) for s, g, t in
                            zip(out["sample"], out["gene"], out["tier"])]
    return out


def arg_deeparg_card_table(parts):
    """arg_deeparg_card: one row per DeepARG hit with its CARD ARO, gene and tier and, when the contig is in a
    bin, the bin. parts: [(batch label, annotated hits, {(assembly, contig): bin}, {(assembly, gene id): bin})]."""
    frames = []
    for label, deep, contig_bin, gene_bin in parts:
        if deep is None or deep.empty:
            continue
        d = deep.copy()
        d.insert(1, "batch", label)
        d["bin"] = [contig_bin.get((a, c)) or gene_bin.get((a, g), "") for a, c, g in
                    zip(d["assembly"], d["contig"], d["gene_id"])]
        frames.append(d)
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    cols = ["assembly", "batch", "contig", "gene_id", "arg_gene", "arg_class", "best_hit", "aro_id", "aro_name",
            "gene", "gene_family", "cut_off", "tier", "category", "drug_classes", "bin"]
    return df[cols]


def arg_contig_amrfinderplus_table(parts):
    """arg_contig_amrfinderplus: one row per AMRFinderPlus AMR gene of the contig table (a gene both tools call, or
    AMRFinderPlus alone), with its CARD ARO, gene and tier from argNorm, whether DeepARG calls the same gene, and the
    contig's mobile context and bin where those stages ran. parts: [(batch label, contig table, annotated argNorm
    rows or None)]."""
    frames = []
    for label, ct, card in parts:
        if ct is None or "amrfinderplus_symbol" not in ct:
            continue
        a = ct[ct["amrfinderplus_symbol"] != ""]
        if a.empty:
            continue
        d = pd.DataFrame({
            "assembly": a["Sample"].values, "batch": label, "contig": a["contig_name"].values,
            "gene_id": a["gene_id"].values if "gene_id" in a else "",
            "element_symbol": a["amrfinderplus_symbol"].values, "element_name": a["amrfinderplus_name"].values,
            "amr_class": a["amrfinderplus_class"].values, "amr_subclass": a["amrfinderplus_subclass"].values,
            "method": a["amrfinderplus_method"].values, "identity_pct": a["amrfinderplus_identity"].values,
            "coverage_pct": a["amrfinderplus_coverage"].values, "accession": a["amrfinderplus_accession"].values,
            "_start": a["amrfinderplus_start"].values, "_stop": a["amrfinderplus_stop"].values,
            "deeparg_gene": a["ARG_gene"].values})
        cols = ["aro_id", "aro_name", "gene", "gene_family", "cut_off", "tier", "category", "drug_classes"]
        if card is not None and not card.empty:
            c = card.drop_duplicates(["assembly", "contig", "start", "stop", "symbol"])
            d = d.merge(c[["assembly", "contig", "start", "stop", "symbol"] + cols].rename(
                columns={"start": "_start", "stop": "_stop", "symbol": "element_symbol"}),
                on=["assembly", "contig", "_start", "_stop", "element_symbol"], how="left")
        else:  # no argNorm table for the batch: no ARO, as for a row argNorm left unmapped
            for col in cols:
                d[col] = pd.NA if col == "tier" else ""
        d["tier"] = d["tier"].astype(object).where(d["tier"].notna(), NA_NO_ARO)
        for col in cols:
            if col != "tier":
                d[col] = d[col].fillna("")
        d["found_by_deeparg"] = d.pop("deeparg_gene") != ""
        d["found_by_rgi"] = (a["rgi_aro_name"] != "").values if "rgi_aro_name" in a else pd.NA
        extra = [c for c in ("mobile_class", "integron_id", "integron_type", "is_nearest_family", "is_distance_bp",
                             "bin") if c in a]
        for c in extra:
            d[c] = a[c].values
        frames.append(d.drop(columns=["_start", "_stop"]))
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    base = ["assembly", "batch", "contig", "gene_id", "element_symbol", "element_name", "amr_class", "amr_subclass",
            "method", "identity_pct", "coverage_pct", "accession", "aro_id", "aro_name", "gene", "gene_family",
            "cut_off", "tier", "category", "drug_classes", "found_by_deeparg"]
    if df["found_by_rgi"].isna().all():  # RGI on the contigs ran in no batch
        df = df.drop(columns="found_by_rgi")
    else:
        base.append("found_by_rgi")
    return df[base + [c for c in df.columns if c not in base]]


def rgi_contig_hits(ct, families, rules, snps):
    """The contig table's RGI rows (--rgi_contig_prediction, rgi main on the Pyrodigal proteins) with the gene key
    and tier of the read-level calls: gene_name() on the ARO name and tiers_for() with RGI's own model type. The
    frame keeps the contig table's index; None when the table has no RGI columns."""
    if ct is None or "rgi_aro_name" not in ct:
        return None
    r = ct[ct["rgi_aro_name"] != ""]
    d = pd.DataFrame({"aro_id": r["rgi_aro_id"], "aro_name": r["rgi_aro_name"],
                      "gene_family": r["rgi_gene_family"].map(norm_list),
                      "resistance_mechanism": r["rgi_resistance_mechanism"].map(norm_list),
                      "model_type": r["rgi_model_type"]}, index=r.index)
    d["gene"] = [gene_name(n, f, families) for n, f in zip(d["aro_name"], d["gene_family"])]
    d["tier"] = pd.Series(dtype=object)
    d["category"], d["tier_note"] = "", ""
    if not d.empty:
        t = tiers_for(d.rename(columns={"aro_name": "aro_full_name", "model_type": "model"}), rules, snps)
        d["tier"] = pd.Series([int(x) for x in t["tier"]], index=t.index, dtype=object)
        d["category"], d["tier_note"] = t["category"], t["tier_note"]
    return d


def follow_tiers(frames, leaders):
    """In place: the tiered rows of frames take the tier, category and note their gene has in leaders (the first
    leader that has the gene); a gene no leader has takes its lowest tier among frames. The leaders are not
    changed, so the stage behind frames (RGI on the contigs) never changes another table's tier."""
    table = {}
    for d in list(leaders) + [None] + list(frames):
        if d is None or d.empty:
            continue
        own = d[_tiered(d) & (d["gene"] != "")]
        best = own.assign(_t=own["tier"].astype(int)).sort_values("_t", kind="stable").drop_duplicates("gene")
        for g, t, c, n in zip(best["gene"], best["_t"], best["category"], best["tier_note"]):
            table.setdefault(g, (int(t), c, n))
    # a gene the leaders lack: its lowest tier over every frame, not the first frame's
    lead = set()
    for d in leaders:
        if d is not None and not d.empty:
            lead |= set(d.loc[_tiered(d), "gene"])
    low = {}
    for d in frames:
        if d is None or d.empty:
            continue
        for g, t, c, n in zip(d["gene"], d["tier"], d["category"], d["tier_note"]):
            if g not in lead and (g not in low or int(t) < low[g][0]):
                low[g] = (int(t), c, n)
    table.update(low)
    for d in frames:
        if d is None or d.empty:
            continue
        want = d["gene"].map(table)
        d["tier"] = pd.Series([w[0] for w in want], index=d.index, dtype=object)
        d["category"] = [w[1] for w in want]
        d["tier_note"] = [w[2] for w in want]


def arg_contig_rgi_table(parts):
    """arg_contig_rgi: one row per gene RGI calls on the contigs (rgi main, protein mode: Perfect and Strict hits)
    with its CARD ARO, the gene key and tier of the read-level calls, whether DeepARG and (when it ran in the batch)
    AMRFinderPlus call the same Pyrodigal gene, and the contig's mobile context and bin where those stages ran.
    parts: [(batch label, contig table, rgi_contig_hits() of it or None)]."""
    frames = []
    for label, ct, hits in parts:
        if hits is None or hits.empty:
            continue
        r = ct.loc[hits.index]
        d = pd.DataFrame({
            "assembly": r["Sample"].values, "batch": label, "contig": r["contig_name"].values,
            "gene_id": r["gene_id"].values if "gene_id" in r else "", "aro_id": hits["aro_id"].values, "aro_name": hits["aro_name"].values,
            "gene": hits["gene"].values, "gene_family": hits["gene_family"].values,
            "cut_off": r["rgi_cut_off"].values, "identity_pct": r["rgi_identity"].values,
            "coverage_pct": r["rgi_coverage"].values, "model_type": r["rgi_model_type"].values,
            "snps": r["rgi_snps"].values if "rgi_snps" in r else "",
            "resistance_mechanism": hits["resistance_mechanism"].values,
            "drug_classes": r["rgi_drug_class"].map(norm_list).values,
            "tier": hits["tier"].values, "category": hits["category"].values,
            "found_by_deeparg": (r["ARG_gene"] != "").values})
        d["found_by_amrfinderplus"] = ((r["amrfinderplus_symbol"] != "").values if "amrfinderplus_symbol" in r
                                       else pd.NA)
        for c in ("mobile_class", "integron_id", "integron_type", "bin"):
            if c in r:
                d[c] = r[c].values
        frames.append(d)
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    if df["found_by_amrfinderplus"].isna().all():
        df = df.drop(columns="found_by_amrfinderplus")
    return df


def found_by_tools(found_by):
    """The tools a found_by value of arg_contig_method_overlap names: both and <tool>_only (batches without RGI
    on the contigs), or the tools joined by '+'."""
    if found_by == "both":
        return {"deeparg", "amrfinderplus"}
    if found_by.endswith("_only"):
        return {found_by[:-len("_only")]}
    return set(found_by.split("+"))


def arg_contig_method_overlap_table(parts):
    """arg_contig_method_overlap: per batch, assembly and combination of classes, the ARG genes of the contig table
    by the contig ARG tools that call them (the same Pyrodigal gene id); each tool's class is kept apart (different
    vocabularies). Batches with AMRFinderPlus and no RGI: both, deeparg_only, amrfinderplus_only. Batches where RGI
    ran on the contigs: the tools joined by '+' (deeparg+amrfinderplus+rgi, deeparg+rgi, rgi, ...), with
    rgi_drug_class. Batches with DeepARG alone are left out. parts: [(batch label, contig table)]."""
    frames, any_amr, any_rgi = [], False, False
    for label, ct in parts:
        if ct is None:
            continue
        has_a, has_r = "amrfinderplus_symbol" in ct, "rgi_aro_name" in ct
        if not (has_a or has_r):
            continue
        any_amr, any_rgi = any_amr or has_a, any_rgi or has_r
        d = ct["ARG_gene"] != ""
        a = ct["amrfinderplus_symbol"] != "" if has_a else pd.Series(False, index=ct.index)
        r = ct["rgi_aro_name"] != "" if has_r else pd.Series(False, index=ct.index)
        sub = ct[d | a | r]
        if sub.empty:
            continue
        if has_r:
            found = pd.Series(["+".join(n for n, on in (("deeparg", x), ("amrfinderplus", y), ("rgi", z)) if on)
                               for x, y, z in zip(d[sub.index], a[sub.index], r[sub.index])], index=sub.index)
        else:
            found = pd.Series("deeparg_only", index=sub.index)
            found[d[sub.index] & a[sub.index]] = "both"
            found[~d[sub.index] & a[sub.index]] = "amrfinderplus_only"
        frames.append(pd.DataFrame({
            "assembly": sub["Sample"], "batch": label, "found_by": found,
            "deeparg_class": sub["predicted_ARG_class"],
            "amrfinderplus_class": sub["amrfinderplus_class"] if has_a else "",
            "rgi_drug_class": sub["rgi_drug_class"].map(norm_list) if has_r else ""}))
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    keys = (["assembly", "batch", "found_by", "deeparg_class"] + (["amrfinderplus_class"] if any_amr else [])
            + (["rgi_drug_class"] if any_rgi else []))
    return df.groupby(keys, sort=False).size().reset_index(name="arg_genes")


def _tiered(d):
    return d["tier"].map(lambda t: isinstance(t, (int, np.integer)) and not isinstance(t, bool))


def align_tiers(hit_frames, card_frames, followers=()):
    """One tier per gene, in place: argNorm's tiered hits (ARGs-OAP, DeepARG) of a gene K-MARVEL or RGI also
    called take that gene's tier, category and note from them (card_frames, already one tier per gene by
    unify_gene_tiers); a gene only argNorm's hits have takes its lowest tier among them. followers (the
    AMRFinderPlus hits, Phase 32b) take those tiers too but never set one, so turning AMRFinderPlus on does not
    change the ARGs-OAP and DeepARG tables; a gene only the followers have takes its lowest tier among them."""
    ref = {}
    for d in card_frames:
        if d is None or d.empty:
            continue
        best = d.sort_values("tier", kind="stable").drop_duplicates("gene")
        for g, t, c, n in zip(best["gene"], best["tier"], best["category"], best["tier_note"]):
            ref.setdefault(g, (int(t), c, n))

    def lowest(frames, into):
        own = [d[_tiered(d)] for d in frames if d is not None and not d.empty]
        own = [d for d in own if not d.empty]
        if own:
            best = (pd.concat(own, ignore_index=True).assign(_t=lambda x: x["tier"].astype(int))
                      .sort_values("_t", kind="stable").drop_duplicates("gene"))
            for g, t, c, n in zip(best["gene"], best["_t"], best["category"], best["tier_note"]):
                into.setdefault(g, (int(t), c, n))

    def apply(frames, table):
        for d in frames:
            if d is None or d.empty:
                continue
            rows = _tiered(d) & d["gene"].isin(table)
            if rows.any():
                want = d.loc[rows, "gene"].map(table)
                d.loc[rows, "tier"] = [w[0] for w in want]
                d.loc[rows, "category"] = [w[1] for w in want]
                d.loc[rows, "tier_note"] = [w[2] for w in want]

    lowest(hit_frames, ref)
    follow = dict(ref)
    lowest(followers, follow)
    apply(hit_frames, ref)
    apply(followers, follow)


def unmapped_warning(sarg, deep):
    """A warning when argNorm left hits without an ARO (argNorm 1.1.0 mapped every SARG 4.0.0 sequence but capO
    and every DeepARG v2 feature, Phase 27a)."""
    for name, df in (("ARGs-OAP", sarg), ("DeepARG", deep)):
        if df is not None and not df.empty:
            n = int((df["aro_id"] == "").sum())
            if n:
                warn(f"argNorm mapped {n} of {len(df)} {name} hits to no ARO; they are kept with tier {NA_NO_ARO} and never count as a detection")
