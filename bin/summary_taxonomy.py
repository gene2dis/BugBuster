"""Taxonomy loading, merging and watchlist tables for bin/results_summary.py."""

import numpy as np
import pandas as pd

from id_columns import read_table
from summary_common import ACCESSION, NA_LOW_DEPTH, NA_NOT_EVALUATED, die, norm_taxon, warn


# profilers of --taxonomic_profiler: a table label is <profiler>_<database>
PROFILERS = ("kraken2", "sourmash", "sylph", "motus")
# the profiler's database column in TAXONOMY_REPORT's reads report
DB_COLUMNS = {"kraken2": "Kraken DB", "sourmash": "Sourmash DB", "sylph": "Sylph DB", "motus": "mOTUs DB"}
# TAXONOMY_REPORT's column of a mOTUs reads report: the marker-gene inserts the profile rests on (not a read
# count step)
MOTUS_INSERTS_COLUMN = "Marker inserts"
# GTDB release of the taxonomy of each mOTUs database label (GTDB_VERSION in its taxonomy tables).
# The registry key, and the bare version for a custom database whose directory carries it
MOTUS_GTDB = {"v4.1": "R226", "4.1": "R226"}
PROFILERS_FILE = "taxonomic_profilers.tsv"


def profiler_of(label):
    """kraken2_k2_standard -> kraken2; a label of no known profiler is its own profiler."""
    return next((p for p in PROFILERS if label.startswith(p + "_")), label)


def load_taxonomy(root):
    """(primary, others): the first listed profiler's tables, and {profiler: tables} of the further ones.

    pipeline_info/taxonomic_profilers.tsv (written by a run with two or more profilers) names the primary and
    gives the order; tables of a profiler it does not list were left by an earlier run and are not read. Without
    the file the directory is a one-profiler run's: its one *_otu_table.tsv is the primary, and several stop the
    summary, as before --taxonomic_profiler took a list (nothing says which run each belongs to)."""
    tables = root / "02_taxonomy" / "tables"
    otus = sorted(tables.glob("*_otu_table.tsv"))
    if not otus:
        return None, {}
    listed = listed_profilers(root)
    by_profiler = {}
    for path in otus:
        by_profiler.setdefault(profiler_of(path.name[: -len("_otu_table.tsv")]), []).append(path)
    if listed:
        stale = sorted(p.name for prof, paths in by_profiler.items() if prof not in dict(listed) for p in paths)
        if stale:
            warn(f"{tables}: {', '.join(stale)} not read: pipeline_info/{PROFILERS_FILE} does not list that "
                 "profiler (tables left by an earlier run)")
        by_profiler = {prof: paths for prof, paths in by_profiler.items() if prof in dict(listed)}
    elif len(otus) > 1:
        die(f"{tables} holds more than one *_otu_table.tsv ({[p.name for p in otus]}) and no "
            f"pipeline_info/{PROFILERS_FILE}: a run with several profilers writes that file, so these are the "
            "tables of different runs. Keep one run's tables, or give each run its own results directory")
    entries = {}
    for prof, paths in by_profiler.items():
        if len(paths) > 1:
            die(f"{tables} holds more than one *_otu_table.tsv of {prof}: {[p.name for p in paths]}")
        entries[prof] = load_profiler_tables(root, paths[0])
    if not listed:
        only = next(iter(entries))
        named = reads_report_profiler(root)
        if named is not None and named != only:
            die(f"{tables} holds the tables of {only}, but the reads report is {named}'s: they are from "
                "different runs")
        return entries[only], {}
    primary = next((p for p, is_primary in listed if is_primary), None)
    if primary not in entries:
        die(f"pipeline_info/{PROFILERS_FILE} of {root} names {primary} as the primary profiler, but "
            f"{tables} holds no {primary} tables (its TAXONOMY_PHYLOSEQ task failed, or the run did not finish)")
    return entries[primary], {p: entries[p] for p, _ in listed if p in entries and p != primary}


def load_profiler_tables(root, otu_path):
    tables = otu_path.parent
    label = otu_path.name[: -len("_otu_table.tsv")]
    # taxon ids as text from the start: astype(str) afterwards cannot undo a
    # genome name read as a number (001 -> 1) or a missing value
    otu = read_table(otu_path, index=True, sep="\t")
    tax_path = tables / f"{label}_tax_table.tsv"
    if not tax_path.exists():
        die(f"{tax_path} is missing")
    tax = pd.read_csv(tax_path, sep="\t", index_col=0, dtype=str, keep_default_na=False)
    tax.index = tax.index.astype(str)
    counts_path = tables / f"{label}_read_counts.tsv"
    counts = read_table(counts_path, index=True, sep="\t") if counts_path.exists() else None
    sylph = load_sylph_details(root, label)
    return {"label": label, "profiler": profiler_of(label), "otu": otu, "tax": tax, "counts": counts,
            "sylph": sylph}


def listed_profilers(root):
    """[(profiler, is primary)] in the order of --taxonomic_profiler, from pipeline_info/taxonomic_profilers.tsv
    (written with two or more profilers); [] without the file."""
    path = root / "pipeline_info" / PROFILERS_FILE
    if not path.exists():
        return []
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"profiler", "primary"} <= set(df.columns):
        die(f"{path} needs columns profiler, primary")
    return [(p, flag.strip().lower() == "true") for p, flag in zip(df["profiler"], df["primary"])]


def reads_report_profiler(root):
    """The profiler whose database column is in the primary reads report, or None."""
    for path in (root / "02_taxonomy" / "tables" / "Reads_report_taxonomy.csv",
                 root / "01_quality_control" / "summary" / "Reads_report.csv"):
        if path.exists():
            header = set(pd.read_csv(path, nrows=0).columns)
            named = [p for p in PROFILERS if DB_COLUMNS.get(p) in header]
            return named[0] if len(named) == 1 else None
    return None


def classified_fraction(df):
    """Classified fraction of a TAXONOMY_REPORT reads report, or None without the column. TAXONOMY_REPORT writes
    kraken2's as a percentage (0-100) and sylph's / sourmash's as a fraction; the profiler's DB column tells them
    apart (a value test would misread a batch where every sample is <= 1% classified)."""
    if "Classified" not in df.columns:
        return None
    classified = pd.to_numeric(df["Classified"], errors="coerce")
    if "Kraken DB" in df.columns:
        classified = classified / 100
    return classified


def load_profiler_classified(root, profiler):
    """sample -> classified fraction of a further profiler, from 02_taxonomy/tables/
    Reads_report_taxonomy_<profiler>.csv; None without the file or its Classified column."""
    path = root / "02_taxonomy" / "tables" / f"Reads_report_taxonomy_{profiler}.csv"
    if not path.exists():
        return None
    header = pd.read_csv(path, nrows=0).columns
    df = read_table(path, ["Id"] + [c for c in header if c.endswith(" DB")])
    classified = classified_fraction(df)
    if "Id" not in df.columns or classified is None:
        return None
    return pd.Series(classified.values, index=df["Id"].values)


def load_marker_inserts(root):
    """sample -> marker-gene inserts of mOTUs as a further profiler, from its reads report
    (Reads_report_taxonomy_motus.csv); None without the column. As the primary profiler the column comes
    with load_reads_report()."""
    path = root / "02_taxonomy" / "tables" / "Reads_report_taxonomy_motus.csv"
    if not path.exists():
        return None
    header = pd.read_csv(path, nrows=0).columns
    if MOTUS_INSERTS_COLUMN not in header or "Id" not in header:
        return None
    df = read_table(path, ["Id"] + [c for c in header if c.endswith(" DB")])
    return pd.Series(pd.to_numeric(df[MOTUS_INSERTS_COLUMN], errors="coerce").values, index=df["Id"].values)


def load_sylph_details(root, label):
    """Per-genome ANI and coverage from the raw sylph profile TSVs (sylph runs only)."""
    sylph_dir = root / "02_taxonomy" / "sylph"
    if not label.startswith("sylph_") or not sylph_dir.is_dir():
        return None
    suffix = f"_{label}.tsv"
    frames = []
    for path in sorted(sylph_dir.glob(f"*{suffix}")):
        df = pd.read_csv(path, sep="\t", dtype=str)
        if df.empty:
            continue
        acc = df["Genome_file"].str.extract(ACCESSION, expand=False)
        fallback = df["Genome_file"].str.replace(r".*/", "", regex=True).str.replace(
            r"(_genomic)?\.(fna|fa|fasta)(\.gz)?$", "", regex=True)
        ci = df.get("ANI_5-95_percentile", pd.Series("NA-NA", index=df.index)).fillna("NA-NA")
        ci_low = pd.to_numeric(ci.str.split("-").str[0], errors="coerce")
        frames.append(pd.DataFrame({
            "sample": path.name[: -len(suffix)],
            "taxon_id": acc.fillna(fallback),
            "sequence_abundance": pd.to_numeric(df["Sequence_abundance"], errors="coerce"),
            "adjusted_ani": pd.to_numeric(df["Adjusted_ANI"], errors="coerce"),
            "ani_5_95": ci.where(ci != "NA-NA", ""),
            "true_cov": pd.to_numeric(df["True_cov"], errors="coerce"),
            "eff_lambda": df["Eff_lambda"],
            "species_call_uncertain": ci_low < 95,
        }))
    if not frames:
        return None
    return pd.concat(frames, ignore_index=True)


def load_watchlist(path):
    wl = pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False)
    if not {"taxon", "rank"} <= set(wl.columns):
        die(f"{path} needs columns taxon, rank")
    if "note" not in wl.columns:
        wl["note"] = ""
    return wl


def stop_rank(tax, label):
    """The deepest rank a kraken2 profile names, when it names no species (Bracken at --bracken_tax_level G or
    higher; its tables' Species column is empty); None for a profile with species, or without any taxon. The other
    profilers have no such option: a database whose lineages lack species names (viruses) is not a level."""
    if profiler_of(label) != "kraken2":
        return None
    sp = next((c for c in ("Species", "species") if c in tax.columns), None)
    if sp is None or tax.empty or (tax[sp] != "").any():
        return None
    named = [c for c in tax.columns if (tax[c] != "").any()]
    return named[-1] if named else None


def database_and_level(entry):
    """What must agree for two results directories' profiles to be merged: the database, and the rank they stop at."""
    stop = stop_rank(entry["tax"], entry["label"])
    return entry["label"] + (f" at {stop.lower()} level" if stop else "")


def build_taxonomy(batches, samples, order):
    """The primary profiler's merged taxonomy. Results directories whose primary profiler or database differ
    cannot be merged."""
    tax_batches = [b["taxonomy"] for b in batches if b["taxonomy"] is not None]
    if not tax_batches:
        return None
    labels = {database_and_level(t) for t in tax_batches}
    if len(labels) > 1:
        die(f"results directories use different taxonomy profilers/databases: {sorted(labels)}")
    return merge_taxonomy(tax_batches, order)


def build_other_taxonomies(batches, order):
    """({profiler: merged taxonomy} of the further profilers, in the order first listed; [(profiler, labels)] of
    those left out). A further profiler whose database differs between results directories is left out of the
    merged summary (owner decision 2026-12-10): its tables are not comparable, and the merge still finishes."""
    by_profiler = {}
    for b in batches:
        for profiler, entry in b.get("taxonomy_others", {}).items():
            by_profiler.setdefault(profiler, []).append(entry)
    built, dropped = {}, []
    for profiler, entries in by_profiler.items():
        labels = sorted({database_and_level(t) for t in entries})
        if len(labels) > 1:
            dropped.append((profiler, labels))
            continue
        built[profiler] = merge_taxonomy(entries, order)
    return built, dropped


def merge_taxonomy(tax_batches, order):
    labels = {t["label"] for t in tax_batches}
    otu = pd.concat([t["otu"] for t in tax_batches], axis=1).fillna(0)
    tax = pd.concat([t["tax"] for t in tax_batches])
    tax = tax[~tax.index.duplicated()].reindex(otu.index).fillna("")
    counts = None
    if all(t["counts"] is not None for t in tax_batches):
        counts = pd.concat([t["counts"] for t in tax_batches], axis=1).reindex(otu.index).fillna(0)
        # the outer join made them float. mOTUs' counts are whole numbers in its default -y mode only
        if profiler_of(next(iter(labels))) != "motus" or (counts.values == counts.values.round()).all():
            counts = counts.round().astype("int64")
    sylph = [t["sylph"] for t in tax_batches if t["sylph"] is not None]
    sylph = pd.concat(sylph, ignore_index=True) if sylph else None
    totals = otu.sum(axis=0).replace(0, np.nan)
    rel = otu.div(totals, axis=1) * 100
    cols = [s for s in order if s in rel.columns]
    rel = rel.reindex(columns=cols)
    ranks = list(tax.columns)

    long = rel.stack().rename("relative_abundance").reset_index()
    long.columns = ["taxon_id", "sample", "relative_abundance"]
    long = long[long["relative_abundance"] > 0]
    if counts is not None:
        # mOTUs' counts are (scaled) marker-gene inserts, not read pairs: a column of their own
        count_col = "motus_count" if profiler_of(next(iter(labels))) == "motus" else "est_read_pairs"
        cstack = counts.stack().rename(count_col).reset_index()
        cstack.columns = ["taxon_id", "sample", count_col]
        long = long.merge(cstack, on=["taxon_id", "sample"], how="left")
    if sylph is not None:
        long = long.merge(sylph, on=["sample", "taxon_id"], how="left")
    long = long.merge(tax, left_on="taxon_id", right_index=True, how="left")

    wide = {}
    for rank in ranks:
        names = tax[rank].replace("", np.nan).fillna(f"unassigned {rank.lower()}")
        agg = rel.groupby(names).sum()
        agg = agg.loc[agg.mean(axis=1).sort_values(ascending=False, kind="stable").index]
        agg.index.name = rank
        wide[rank] = agg
    label = labels.pop()
    return {"label": label, "profiler": profiler_of(label), "rel": rel, "tax": tax, "long": long, "wide": wide,
            "ranks": ranks, "sylph": sylph is not None, "stop_rank": stop_rank(tax, label)}


def species_rank(tx):
    for cand in ("Species", "species"):
        if cand in tx["wide"]:
            return cand
    return tx["ranks"][-1]


def genus_rank(tx):
    for cand in ("Genus", "genus"):
        if cand in tx["wide"]:
            return cand
    return tx["ranks"][-2] if len(tx["ranks"]) > 1 else tx["ranks"][-1]


def prevalence_table(wide, samples, group_by, low=()):
    """Per species: detections and abundance. A low-depth sample counts only where the species is detected:
    elsewhere its absence is unknown, so it is left out of the denominator and of the mean."""
    present = wide > 0
    low_cols = pd.Series([c in set(low) for c in wide.columns], index=wide.columns)
    evaluable = present | ~low_cols.values[None, :]
    out = pd.DataFrame({
        "n_samples_detected": present.sum(axis=1),
        "n_samples_evaluable": evaluable.sum(axis=1),
        "pct_samples_detected": present.sum(axis=1) / evaluable.sum(axis=1).replace(0, np.nan) * 100,
        "mean_abundance": wide.where(evaluable).mean(axis=1),
        "median_abundance_when_detected": wide.where(present).median(axis=1),
        "max_abundance": wide.max(axis=1),
    })
    if group_by:
        groups = samples.loc[wide.columns, group_by]
        out.insert(2, f"n_{group_by}_detected", present.T.groupby(groups.values).any().sum(axis=0))
    out = out[out["n_samples_detected"] > 0].sort_values(["n_samples_detected", "mean_abundance"],
                                                          ascending=False)
    return out


def mark_low_depth(wide, low, sample_cols):
    """Copy of a wide table with 0 -> NA_low_depth in the low-depth sample columns (absence there is unknown)."""
    out = wide.copy()
    cols = [s for s in sample_cols if s in low and s in out.columns]
    if cols:  # all columns at once: one assignment per sample fragments a wide frame
        out[cols] = out[cols].astype(object).where(out[cols] != 0, NA_LOW_DEPTH)
    return out


def watchlist_table(tx, watch):
    sp, ge = species_rank(tx), genus_rank(tx)
    long = tx["long"]
    samples = list(tx["rel"].columns)
    # normalise each rank column once, not once per watchlist taxon
    norm = {col: long[col].map(norm_taxon) for col in {sp, ge}}
    has_unc = "species_call_uncertain" in long
    # ranks the profile does not reach (roadmap Phase 41a, RX4): unknown, not absent
    unreached = {col for col in {sp, ge} if tx["stop_rank"] and not (long[col] != "").any()}
    rows, long_rows = [], []
    for w in watch.itertuples(index=False):
        rank_col = sp if w.rank.lower() == "species" else ge
        if rank_col in unreached:
            rows.append({"taxon": w.taxon, "rank": w.rank, "note": w.note, "matched_names": "",
                         "n_samples_detected": pd.NA, **{s: NA_NOT_EVALUATED for s in samples}})
            continue
        hit = long[norm[rank_col] == norm_taxon(w.taxon)]
        by_sample = hit.groupby("sample")
        per_sample = by_sample["relative_abundance"].sum()
        uncertain = (by_sample["species_call_uncertain"].agg(lambda x: bool(x.fillna(False).all()))
                     if has_unc else pd.Series(False, index=per_sample.index))
        row = {"taxon": w.taxon, "rank": w.rank, "note": w.note, "matched_names": "; ".join(sorted(set(hit[rank_col]))),
               "n_samples_detected": int((per_sample > 0).sum())}
        row.update({s: float(per_sample.get(s, 0.0)) for s in samples})
        rows.append(row)
        for s, ab in per_sample.items():
            long_rows.append({"taxon": w.taxon, "sample": s, "relative_abundance": ab, "uncertain": bool(uncertain[s])})
    # typed columns even with no rows (an empty watchlist file)
    wide_cols = ["taxon", "rank", "note", "matched_names", "n_samples_detected"] + samples
    wide = pd.DataFrame(rows, columns=wide_cols)
    if unreached:
        wide["n_samples_detected"] = wide["n_samples_detected"].astype("Int64")
    return (wide,
            pd.DataFrame(long_rows, columns=["taxon", "sample", "relative_abundance", "uncertain"]))
