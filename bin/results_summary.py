#!/usr/bin/env python3
"""
BugBuster results summary: consolidated, cross-batch tables, figures, an HTML report and a PDF.

Usage:
  results_summary.py --results RUN1/results [RUN2/results ...] --outdir summary
                     [--metadata samples.tsv --group-by subject --order-by visit]
                     [--kmarvel-db DIR] [--card-prevalence card_prevalence.txt]

Reads only the files a BugBuster run publishes, so it runs on finished results without
rerunning any tool, and merges any number of results directories (one per batch):
  01_quality_control/summary/Reads_report.csv     read counts per step (single reads)
  02_taxonomy/tables/Reads_report_taxonomy.csv    the same with the classified fraction (when a profiler ran)
  02_taxonomy/tables/Reads_report_taxonomy_<profiler>.csv   a further profiler's classified fraction
  pipeline_info/taxonomic_profilers.tsv           the profilers of a run with several, the first the primary one
  01_quality_control/fastp/*/*.fastp.json         mean read length
  01_quality_control/nonpareil/*/*_nonpareil{,_curve}.tsv   Nonpareil coverage, diversity, curve (--nonpareil)
  02_taxonomy/tables/<label>_{otu,tax}_table.tsv   any taxonomic profiler (+ _read_counts.tsv)
  02_taxonomy/sylph/*_sylph_<db>.tsv              sylph ANI / coverage (optional)
  05_arg_prediction/read_level/kmarvel/*/*_kmarvel.tsv   K-MARVEL ARG calls
  05_arg_prediction/read_level/rgi/*/*_rgi_bwt.allele_mapping_data.txt  RGI bwt (+ rgi_kmer/ pathogen of origin)
  05_arg_prediction/read_level/args_oap_summary/args_oap_{long,cells}.tsv  ARGs-OAP SARG (ARGS_OAP_REPORT)
  05_arg_prediction/read_level/args_oap/argnorm/*.args_oap.argnorm.tsv   argNorm: ARGs-OAP hits mapped to CARD
  05_arg_prediction/read_level/metal_biocide_summary/metal_biocide_read_{genes,cells}.tsv   metal / biocide genes
                                                  in the reads (--metal_biocide_reads)
  07_functional_annotation/summary/read_*.tsv     read-level functional profile (AGGREGATE_READ_FUNCTIONS)
  07_functional_annotation/microbecensus/*/*.ags.tsv   MicrobeCensus average genome size
  03_assembly/{per_sample/*,coassembly,coassembly/*}/*_contig.stats   BBMap contig statistics (+ BBNorm's
                                                  *_read_reduction.tsv)
  pipeline_info/contig_filtering_summary.txt      contigs kept by the length filter
  07_functional_annotation/gene_abundance/*/*.featureCounts.txt.summary   reads on predicted genes
  04_binning/{per_sample/*,coassembly,coassembly/*}/   MAGs: quality/checkm2/ (refined bins), taxonomy/gtdbtk/,
                                                  quality/gunc/ (--gunc_prediction), coverage/*_bin_depth.tsv
  07_functional_annotation/mags/                  Bakta per MAG (--mag_level_functional)
  04_binning/dereplicated/                        mag_clusters.tsv and abundance/ (--dereplicate_mags)
  05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv   contig ARGs, taxa, bins, geNomad
                                                  and CheckV columns (+ deeparg/*/*.mapping.ARG for abundance)
  05_arg_prediction/contig_level/deeparg/*/*.deeparg.argnorm.tsv   argNorm: DeepARG hits mapped to CARD
  05_arg_prediction/contig_level/amrfinderplus/*/*.amrfinderplus.argnorm.tsv   argNorm: AMRFinderPlus AMR rows
  06_contig_taxonomy/{integronfinder,isescan}/    IntegronFinder and ISEScan results (--integronfinder_prediction,
                                                  --isescan_prediction)
  05_arg_prediction/contig_level/summary/Contig_metal_biocide_{genes,identity_bands}.tsv   metal / biocide genes on
                                                  the contigs (--metal_biocide_contigs)
  05_arg_prediction/bin_level/metal_biocide/Mag_metal_biocide_genes.tsv   and per MAG (--metal_biocide_mags)
  05_arg_prediction/bin_level/clustering/Arg_cluster_*_cluster.tsv   MAG ARG clusters (MMseqs2)
  07_functional_annotation/summary/{function_abundance,annotated_fraction,gene_abundance}.tsv   contig-level
                                                  functional profile (AGGREGATE_FUNCTIONS)
  pipeline_info/{coassembly_groups,multisample_groups}.tsv   co-assembly and multi-sample groups
  pipeline_info/software_versions.yml             tool and database versions; which stages ran
The docstring of each summary_*.py module names the exact files it reads. Each section is skipped when its inputs
are absent; README.md and LLM_GUIDE.md list every pipeline stage and whether it ran.

Units: Reads_report.csv counts single reads (both mates); the counts here are in read
pairs (= reads / 2), the unit K-MARVEL and sylph use, except the columns the README's units
list names under "read pairs" (single-read counts such as RGI mapped reads, functional
reads, ARGs-OAP's read_count, ppm and read hits, the metal / biocide read hits; two
detection limits on that scale; mOTUs' counts). Functional profiles are in CPGE, reads per kb per
genome equivalent (genome equivalents from MicrobeCensus; a single-copy gene is about 1000 / read
length, not 1).
ARG abundance is normalised to the
sample's clean read pairs: RPM = supporting read pairs / clean pairs x 1e6, and
RPKM = RPM / (reference gene length in kb), the length being the CARD reference
protein x 3. Samples below --min-clean-pairs are flagged (never dropped): an ARG or
taxon not found there is reported as NA_low_depth, not as absent.

ARGs are assigned a pipeline-defined reporting tier from a user-editable rule table
(assets/arg_priority_tiers.tsv; its basis column says why each tier 1 rule is there):
1 high-concern acquired, 2 other acquired, 3 intrinsic/efflux/regulator, 4 mutation dependent.
Tier 4 calls are checked against CARD snps.txt (from --kmarvel-db): K-MARVEL's
mutation_data lists every difference from the reference, so a variant-model hit is a
resistance call only when a known resistance mutation is among them.

Outputs (in --outdir): tables/*.tsv, results_summary.xlsx (if openpyxl or xlsxwriter
is installed), figures/*.{pdf,svg,png,csv} (bin/figure_style.py), report/ (a multi-page HTML report from
assets/report/html, works offline; results_summary.html opens it), results_summary.pdf (Typst, assets/report/typst),
README.md (what is in the summary) and LLM_GUIDE.md (the summary folder and every column, for a language model or a
script). These name no local path: the summary folder is the part
that is shared, so paths are relative to it and inputs are shown by file name.

Requirements: Python 3 with pandas, numpy, matplotlib >= 3.7, jinja2 and pyyaml; optional: openpyxl or xlsxwriter
(Excel workbook), typst (PDF), altair + vl-convert-python (interactive figures), font-inter (the figures' font). The
pipeline's RESULTS_SUMMARY image has them all. Run the script from a BugBuster checkout: it imports the summary_*.py
modules next to it and reads its default tier rules, watchlist and report templates from ../assets/.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# the summary_* modules sit next to this script; put its directory on the path
# also when the script is loaded by file path (importlib) rather than run, and
# write no __pycache__ into the pipeline's bin/ (read-only in a container image)
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from id_columns import read_table  # noqa: E402
from summary_common import (CPGE_GE_SOURCE, CPGE_LABEL, IS_NEAR_KB, NA_NOT_RUN, die, first_value,  # noqa: E402
                            natural_key, norm_taxon, parse_versions, sample_status, sort_natural, strip_gtdb, warn)
from summary_taxonomy import (MOTUS_GTDB, MOTUS_INSERTS_COLUMN, PROFILERS, build_other_taxonomies,  # noqa: E402
                              build_taxonomy, classified_fraction, load_marker_inserts,
                              load_profiler_classified, load_taxonomy, load_watchlist, mark_low_depth,
                              prevalence_table, species_rank, watchlist_table)
from summary_args import (METHOD_LABELS, annotate_args, annotate_rgi, arg_tables,  # noqa: E402
                          card_families, compare_methods, load_kmarvel, load_prevalence, load_rgi, load_rules,
                          load_snps, rpkg_tables, unify_gene_tiers)
from summary_functional import (cog_matrix, contig_function_long, contig_function_sample_columns,  # noqa: E402
                                contig_function_tables, function_long, function_sample_columns,
                                function_tables, load_contig_functional, load_microbecensus, load_read_functional,
                                merge_contig_functional, merge_read_functional)
from summary_assembly import assembly_stats_table, load_assembly, read_use_frame  # noqa: E402
from summary_mags import (load_dereplication, load_mags, mag_abundance_frame, mag_cluster_abundance_frame,  # noqa: E402
                          mag_clusters_table, mags_table)
from summary_bin_args import arg_cluster_sharing_table, arg_mag_long_table, load_bin_clusters  # noqa: E402
from summary_catalog import stage_status  # noqa: E402
from summary_sarg import load_args_oap, sarg_sample_counts, sarg_status, sarg_tables  # noqa: E402
from summary_argnorm import (NA_NO_CARD, align_tiers, annotate_card, arg_contig_amrfinderplus_table,  # noqa: E402
                             arg_contig_method_overlap_table, arg_contig_rgi_table, arg_deeparg_card_table,
                             arg_sarg_card_table, card_catalog, follow_tiers, load_argnorm,
                             load_argnorm_amrfinderplus, rgi_contig_hits, sarg_calls, unmapped_warning)
from summary_nonpareil import load_nonpareil, low_coverage, merge_nonpareil, sample_columns  # noqa: E402
import summary_depth  # noqa: E402
from summary_metal_biocide import (READ_STATUS_COLUMN, add_mag_gene_counts, load_metal_biocide, load_metal_biocide_mags,
                                   load_metal_biocide_reads, metal_biocide_contig_table,
                                   metal_biocide_cooccurrence_table, metal_biocide_identity_table,
                                   metal_biocide_mags_table, metal_biocide_read_tables)
from summary_contigs import (arg_contig_hosts_table, arg_contig_is_elements_table,  # noqa: E402
                             arg_contig_long_table, arg_rows, contig_integrons_table, contig_mobile_table,
                             has_amrfinderplus, has_checkv, has_genomad, has_integron, has_isescan, has_rgi_contig,
                             load_arg_gene_abundance, load_contig_table, load_integrons, load_is_elements)
from summary_figures import (FigureWriter, fig_args, fig_arg_contig_hosts, fig_cog, fig_mag_abundance,  # noqa: E402
                             fig_arg_rarefaction, fig_mag_quality, fig_method_by_category, fig_method_upset,
                             fig_metal_biocide_contigs, fig_metal_biocide_reads, fig_nonpareil, fig_qc,
                             fig_sarg, fig_taxonomy, fig_watchlist, short_count)
from summary_html import write_excel, write_tables  # noqa: E402
from summary_docs import (set_further_profilers, set_metal_biocide, set_motus,  # noqa: E402
                          undocumented_columns, write_docs)
import summary_report  # noqa: E402
from summary_pdf import write_pdf  # noqa: E402
from summary_site import write_site  # noqa: E402


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_ASSETS = SCRIPT_DIR.parent / "assets"
DEFAULT_REPORT_ASSETS = DEFAULT_ASSETS / "report"


def batch_label(path):
    p = Path(path).resolve()
    return p.parent.name if p.name == "results" else p.name


def with_meta(df, samples, meta_cols, order, sort_cols, ascending=None, lead=()):
    """A long table joined to its samples' batch and metadata, sorted by sample order then sort_cols (ascending
    unless given, one flag per column), with sample, batch, the metadata and lead first."""
    df = df.merge(samples[["batch"] + meta_cols], left_on="sample", right_index=True, how="left")
    df["_o"] = df["sample"].map({s: i for i, s in enumerate(order)})
    asc = [True] + (list(ascending) if ascending is not None else [True] * len(sort_cols))
    df = df.sort_values(["_o"] + list(sort_cols), ascending=asc, kind="stable").drop(columns="_o")
    first = ["sample", "batch"] + meta_cols + list(lead)
    return df[first + [c for c in df.columns if c not in first]]


# Count columns of samples_qc (and sequencing_depth's clean_pairs): a blank in one sample makes pandas hold the column
# as floats, written 3.0; whole_counts() writes them as integers again (roadmap Phase 38a, RW5; review W5-05)
COUNT_COLUMNS = ("raw_pairs", "qc_pass_pairs", "clean_pairs", "acquired_genes", "n_genes_kmarvel", "n_genes_rgi",
                 "n_genes_all_methods", "sarg_n_subtypes", "func_reads_assigned")
COUNT_PREFIXES = ("n_species", "n_arg_calls_tier")


def whole_counts(df):
    """df with each count column that is float only because of blanks (every value a whole number) as Int64."""
    for c in df.columns:
        if c in COUNT_COLUMNS or str(c).startswith(COUNT_PREFIXES):
            col = df[c]
            if pd.api.types.is_float_dtype(col) and col.isna().any():
                vals = col.dropna()
                if (vals == vals.round()).all():
                    df[c] = col.astype("Int64")
    return df


def reads_report_path(root):
    path = root / "02_taxonomy" / "tables" / "Reads_report_taxonomy.csv"
    if not path.exists():
        path = root / "01_quality_control" / "summary" / "Reads_report.csv"
    return path if path.exists() else None


def load_dropped_samples(root):
    """Samples --min_read_sample dropped after fastp: the reads report's Status column, which exists only in a run
    that dropped one (roadmap Phase 41a, RX7)."""
    path = reads_report_path(root)
    if path is None or "Status" not in pd.read_csv(path, nrows=0).columns:
        return []
    df = read_table(path, ["Id", "Status"])
    return df.loc[df["Status"].str.startswith("dropped"), "Id"].tolist()


def load_reads_report(root):
    """Read counts per step; with a taxonomic profiler, TAXONOMY_REPORT's copy (02_taxonomy/tables/
    Reads_report_taxonomy.csv) adds the classified fraction. Results from before it had its own name may hold
    that copy at the QC path instead."""
    path = reads_report_path(root)
    if path is None:
        return None
    # Id and the profiler's "<Tool> DB" label as text: a digit-only label
    # was read as a number and taken for the last read-count step (R5-07)
    header = pd.read_csv(path, nrows=0).columns
    df = read_table(path, ["Id"] + [c for c in header if c.endswith(" DB")])
    if "Id" not in df.columns:
        die(f"{path} has no Id column")
    steps = [
        c for c in df.columns
        if c != "Id" and "singleton" not in c.lower()
        and c not in ("Classified", "Unclassified", MOTUS_INSERTS_COLUMN)
        and pd.api.types.is_numeric_dtype(df[c])
    ]
    if not steps:
        die(f"{path} has no read-count columns")
    raw = "Raw reads" if "Raw reads" in steps else steps[0]
    qc = "Fastp" if "Fastp" in steps else raw
    clean = steps[-1]
    out = pd.DataFrame({
        "sample": df["Id"],
        "raw_pairs": df[raw] // 2,
        "qc_pass_pairs": df[qc] // 2,
        "clean_pairs": df[clean] // 2,
    })
    classified = classified_fraction(df)
    if classified is not None:
        out["classified_fraction"] = classified
    # mOTUs as the primary profiler: the marker-gene inserts its profile rests on
    if MOTUS_INSERTS_COLUMN in df.columns:
        out["motus_marker_inserts"] = pd.to_numeric(df[MOTUS_INSERTS_COLUMN], errors="coerce").astype("Int64")
    # with --quality_control false the report only counts the input reads: one step, and no read QC ran
    out.attrs["qc_ran"] = len(steps) > 1
    return out


def load_fastp_lengths(root):
    rows = []
    for path in sorted((root / "01_quality_control" / "fastp").glob("*/*.fastp.json")):
        try:
            after = json.loads(path.read_text())["summary"]["after_filtering"]
        except (KeyError, ValueError) as err:
            warn(f"cannot read {path}: {err}")
            continue
        lengths = [after.get("read1_mean_length"), after.get("read2_mean_length")]
        lengths = [x for x in lengths if x]
        rows.append({
            "sample": path.name[: -len(".fastp.json")],
            "mean_read_length": float(np.mean(lengths)) if lengths else np.nan,
        })
    return pd.DataFrame(rows, columns=["sample", "mean_read_length"])


def load_versions(root):
    path = root / "pipeline_info" / "software_versions.yml"
    return path.read_text() if path.exists() else ""


# Columns the summary writes next to the metadata columns (samples_qc, taxonomy_long, arg_long,
# arg_method_comparison). A metadata column with one of these names would make the joins fail
# ("columns overlap") or be overwritten, so it is renamed meta_<name>.
RESERVED_COLUMNS = {
    "batch",
    "raw_pairs", "qc_pass_pairs", "clean_pairs", "classified_fraction", "pct_removed_qc", "pct_removed_decontam",
    "pct_clean", "low_depth", "depth_class", "mean_read_length", "nonpareil_coverage", "nonpareil_diversity",
    "nonpareil_depth_95pct", "taxonomy_db", "n_species", "shannon", "arg_status",
    "n_arg_calls_tier1", "n_arg_calls_tier2", "n_arg_calls_tier3", "n_arg_calls_tier4", "acquired_genes",
    "acquired_rpkm", "n_genes_kmarvel", "n_genes_rgi", "n_genes_all_methods",
    "taxon_id", "Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "relative_abundance",
    "est_read_pairs", "sequence_abundance", "adjusted_ani", "ani_5_95", "true_cov", "eff_lambda",
    "species_call_uncertain", "motus_marker_inserts", "motus_count",
    "method", "tier", "category", "gene", "aro_full_name", "aro_id", "gene_family", "drug_class",
    "resistance_mechanism", "model", "identity", "assembly_coverage", "supporting_reads", "median_kmer_depth",
    "gene_length_nt", "rpm", "rpkm", "gene_rpkm", "resistance_snp_status", "resistance_snps_found",
    "kmer_blast_discordant", "blast_predicted_aro_name", "gene_representative", "card_plasmid_associated",
    "candidate_hosts", "rgi_mapped_reads", "rgi_best_ref", "rgi_gene_coverage", "rgi_kmer_hosts", "rgi_host_check",
    "tier_note", "mutation_data",
    "detected_by", "detected_kmarvel", "detected_rgi", "kmarvel_read_pairs", "rgi_read_pairs", "rgi_below_cutoff",
    "rgi_gene_read_pairs", "args_oap_n16S", "args_oap_ncell", "sarg_n_subtypes", "sarg_copies_per_cell",
    "sarg_type", "sarg_subtype", "read_count", "copies_per_cell", "copies_per_16S", "ppm",
    # class totals of --metal_biocide_reads in samples_qc (metal_biocide_read_long itself carries no metadata
    # column, so its class, compound and hits need no entry here; roadmap Phase 36c)
    "metal_copies_per_cell", "biocide_copies_per_cell", "metal_copies_per_16S", "biocide_copies_per_16S",
    "metal_biocide_read_status",
    "mc_avg_genome_size_bp", "mc_genome_equivalents", "func_reads_assigned",
    "func_fraction_annotated", "n_samples_evaluable", "backend",
    "ontology", "accession", "term_description",
    "abundance_cpge", "abundance_native", "native_unit",
    "assembly", "pct_reads_on_contigs", "pct_reads_on_genes", "bin", "mean_depth_x", "pct_sample_bases", "gene_id",
    "contig", "arg_gene", "arg_class", "count", "tpm", "cpge", "abundance_tpm", "func_contig_genes_annotated_pct",
    "func_contig_annotated_by_abundance_pct",
    # mag_cluster_abundance (--dereplicate_mags; roadmap Phase 21, RV13: missing here, a metadata column named
    # cluster stopped the summary). tests/bin/test_results_summary.sh checks that every column of every
    # metadata-joined table is in this set
    "cluster", "relative_abundance_pct", "trimmed_mean_x", "covered_fraction",
    # argNorm's CARD mapping of the ARGs-OAP hits (arg_sarg_card, arg_method_comparison, samples_qc; Phase 27b)
    "n_genes_args_oap", "detected_args_oap", "args_oap_read_hits", "aro_name", "cut_off", "read_hits",
    "drug_classes", "in_comparison",
    # diversity, sequencing_depth and arg_rarefaction (bin/summary_depth.py; roadmap Phase 34e)
    # (named so that an ordinary metadata column such as source, kind, unit or fraction is not renamed meta_*)
    "method_kind", "counted_unit", "counting_rule", "richness", "simpson", "hill_q1", "hill_q2", "pielou",
    "read_fraction", "read_pairs_kept", "expected_richness",
    *(f"{col}_{m}" for m in summary_depth.METHODS
      for col in ("arg_richness", "arg_saturation", "arg_detection_reads")),
}
# the sample columns of a further profiler (--taxonomic_profiler as a list; roadmap Phase 34c)
RESERVED_COLUMNS |= {f"{col}_{profiler}" for profiler in PROFILERS
                     for col in ("taxonomy_db", "n_species", "shannon", "classified_fraction")}


def load_metadata(path):
    """Metadata table -> (DataFrame with a 'sample' column, {original name: new name} of renamed columns)."""
    sep = "," if str(path).lower().endswith(".csv") else "\t"
    # names and values read trimmed, without a byte-order mark, as --coassembly_group_by reads the table
    meta = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    meta.columns = [str(c).strip() for c in meta.columns]
    meta = meta.apply(lambda col: col.str.strip())
    key = "sample" if "sample" in meta.columns else meta.columns[0]
    meta = meta.rename(columns={key: "sample"})
    if meta["sample"].duplicated().any():
        die(f"{path}: duplicate sample names: {sorted(meta.loc[meta['sample'].duplicated(), 'sample'])[:5]}")
    renamed = {c: f"meta_{c}" for c in meta.columns if c in RESERVED_COLUMNS}
    if renamed:
        warn(f"{path}: metadata columns named like summary columns are renamed: "
             + ", ".join(f"{a} -> {b}" for a, b in renamed.items()))
        meta = meta.rename(columns=renamed)
    return meta, renamed


def sample_order(samples, group_by, order_by):
    keys = []
    for s in samples.index:
        g = samples.at[s, group_by] if group_by else ""
        o = samples.at[s, order_by] if order_by else ""
        keys.append((natural_key(g), natural_key(o), natural_key(s), s))
    return [k[-1] for k in sorted(keys)]


def depth_classes(pairs, cuts):
    """Clean read pairs -> '<1M', '1M-10M', '10M-20M', '>=20M' style classes from the sorted cut points."""
    cuts = sorted(set(cuts))
    labels = [f"<{short_count(cuts[0])}"] + [f"{short_count(a)}-{short_count(b)}" for a, b in zip(cuts, cuts[1:])] \
        + [f">={short_count(cuts[-1])}"]
    idx = np.searchsorted(cuts, pairs.fillna(-1).values, side="right")
    return pd.Series([labels[i] if p >= 0 else "" for i, p in zip(idx, pairs.fillna(-1))], index=pairs.index)


def tier1_table(calls, comparison, primary):
    """Tier 1 calls of the primary method with the other method's evidence (when both ran)."""
    t1 = calls[calls["tier"] == 1].copy()
    keep = ["sample", "method", "gene", "aro_full_name", "gene_family", "category", "assembly_coverage",
            "supporting_reads", "rpkm"]
    keep += [c for c in ("rgi_kmer_hosts", "rgi_host_check", "candidate_hosts") if c in t1.columns]
    t1 = t1[keep]
    if comparison is not None:
        c = comparison["comp"]
        cols = ["sample", "gene", "detected_by"] + [x for x in ("rgi_gene_coverage", "rgi_kmer_hosts", "rgi_host_check")
                                                     if x in c.columns]
        t1 = t1.drop(columns=[x for x in ("rgi_kmer_hosts", "rgi_host_check") if x in t1.columns])
        t1 = t1.merge(c[cols], on=["sample", "gene"], how="left")
    return t1


def other_tier1(calls_by, comparison, primary):
    """Tier 1 calls of the methods other than the primary one in the samples the method comparison does not cover
    (where the primary method did not run), in tier1_table's columns with a detected_by note; None when there is
    none. The tier 1 table, a card and the ARG page take them (roadmap Phase 21, RV13; R5-02)."""
    out = outside_comparison(calls_by, comparison)
    if out is None or out.empty:
        return None
    t1 = out[(out["tier"] == 1) & (out["_m"] != primary)].copy()
    if t1.empty:
        return None
    keep = ["sample", "method", "gene", "aro_full_name", "gene_family", "category", "assembly_coverage",
            "supporting_reads", "rpkm"]
    keep += [c for c in ("rgi_kmer_hosts", "rgi_host_check", "candidate_hosts") if c in t1.columns]
    t1["detected_by"] = t1["_m"].map(lambda m: f"{METHOD_LABELS.get(m, m)} (not every method ran)")
    return t1[keep + ["detected_by"]].reset_index(drop=True)


def empty_assemblies(astats, asm_parts, batches):
    """Assemblies BBMAP's length filter left without a contig (contigs_kept 0), which the pipeline drops before
    the contig stages (pipeline_info/empty_assemblies.tsv): [(assembly, its samples, min contig length)]. The
    assembly is prefixed with its results directory when several are merged."""
    out = []
    parts = dict(asm_parts)
    samples_of = {b["label"]: sorted(b["samples"]) for b in batches}
    for row in astats.itertuples():
        if pd.isna(row.contigs_kept) or row.contigs_kept != 0:
            continue
        a = parts.get(row.batch)
        groups = a["groups"] if a is not None else {}
        if groups and row.assembly in set(groups.values()):
            members = sorted(s for s, g in groups.items() if g == row.assembly)
        elif row.assembly == "coassembly":
            members = samples_of.get(row.batch, [])
        else:
            members = [row.assembly]
        name = row.assembly if len(batches) == 1 else f"{row.batch}: {row.assembly}"
        out.append((name, members, None if pd.isna(row.min_contig_length_bp) else int(row.min_contig_length_bp)))
    return out


def outside_comparison(calls_by, comparison):
    """With several ARG methods: the calls (any tier) of every method in the samples the method comparison does not
    cover, where not every method ran, with a _m method column. Every sample when no sample ran every method (a
    merge of results directories whose methods ran on disjoint samples, so comparison is None). None with one
    method. Roadmap Phase 21, RV13 (R5-02): the disjoint case lost the other methods' tier 1 genes."""
    if not calls_by or len(calls_by) < 2:
        return None
    common = comparison["common"] if comparison is not None else set()
    parts = [d[~d["sample"].isin(common)].assign(_m=m) for m, d in calls_by.items() if not d.empty]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["sample", "gene", "tier", "_m"])


def attention_flags(tier1, comparison, low_samples, calls_by=None, low_coverage_samples=(), min_coverage=None,
                    empty_asm=(), dropped_profilers=(), arg_depth=None, named=None, dropped_samples=()):
    """Short findings for the report header: [(kind, text, anchor)].

    named: a list that receives, per finding and in the same order, the samples it names (the per-sample report
    pages show a sample the findings that name it; the text is never searched for a sample id).

    Tier 1 genes come from the method comparison when several ARG methods ran (so a gene only one method found
    is listed too), plus the tier 1 calls (calls_by) in samples outside it, where not every method ran (every
    sample when no sample ran every method); else from the primary method's tier 1 calls.
    """
    flags = []
    named = [] if named is None else named
    rows = None
    outside_all = outside_comparison(calls_by, comparison)
    multi = outside_all is not None
    if multi:
        methods = (comparison["methods"] if comparison is not None
                   else [m for m in ("kmarvel", "rgi") if m in calls_by])
        if comparison is not None:
            rows = comparison["comp"]
            rows = rows[rows["tier"] == 1]
        else:
            rows = pd.DataFrame(columns=["sample", "gene", "tier", "detected_by"])
        outside = outside_all[(outside_all["tier"] == 1) & outside_all["gene_representative"].astype(bool)] \
            if not outside_all.empty else outside_all
        if not outside.empty:
            extra = []
            for (s, g), sub in outside.groupby(["sample", "gene"], sort=False):
                found = " + ".join(METHOD_LABELS.get(m, m) for m in methods if m in set(sub["_m"]))
                rec = {"sample": s, "gene": g, "tier": 1, "detected_by": f"{found} (not every method ran)"}
                for c in ("rgi_kmer_hosts", "rgi_host_check"):
                    if c in sub:
                        vals = sub[c].dropna()
                        rec[c] = vals.iloc[0] if not vals.empty else ""
                extra.append(rec)
            extra = pd.DataFrame(extra)
            rows = (pd.concat([rows, extra], ignore_index=True) if not rows.empty else extra) \
                .sort_values("sample", kind="stable")
    elif tier1 is not None:
        rows = tier1.drop_duplicates(["sample", "gene"])
    if rows is not None and not rows.empty:
        for gene, sub in rows.groupby("gene", sort=True):
            n = len(sub)
            hosts = [h.split(" (")[0] for h in sub.get("rgi_kmer_hosts", pd.Series(dtype=str)).fillna("") if h]
            tops = sorted(((hosts.count(h), h) for h in set(hosts)), key=lambda x: (-x[0], x[1]))
            host_txt = ("; RGI k-mer top host: " + ", ".join(
                f"{h} ({c} sample{'s' if c > 1 else ''})" for c, h in tops[:3])) if tops else ""
            checks = set(sub.get("rgi_host_check", pd.Series(dtype=str)).fillna(""))
            text = f"{gene}: {n} sample{'s' if n > 1 else ''} ({', '.join(sub['sample'])}){host_txt}"
            if multi:
                by = sub["detected_by"].fillna("")
                n_all = int(by.str.contains(r"\+", regex=True).sum())
                single = sorted({b for b in by if "+" not in b})
            if "non_watchlist_host" in checks and "watchlist_host" not in checks:
                kind, note = "homolog", ("the RGI k-mer host is not a watchlist pathogen: possibly a related gene "
                                         "of a commensal")
            elif multi and n_all == 0:
                kind, note = "single", f"found by {' / '.join(single)}"
            elif multi:
                kind, note = "tier1", f"found by every method in {n_all} of {n} sample{'s' if n > 1 else ''}"
            else:
                kind, note = "tier1", ""
            flags.append((kind, text + (f" - {note}" if note else ""), "compare" if kind != "tier1" and
                          comparison is not None else "args"))
            named.append(list(sub["sample"]))
    if dropped_samples:
        n = len(dropped_samples)
        flags.append(("dropped_samples", f"{n} sample{'s' if n > 1 else ''} dropped after fastp: "
                                         f"{', '.join(dropped_samples)} (fewer reads than --min_read_sample): no clean "
                                         "read count and no results after read QC", "qc"))
        named.append(list(dropped_samples))
    if low_samples:
        flags.append(("low_depth", f"{len(low_samples)} low-depth sample{'s' if len(low_samples) > 1 else ''}: "
                                   f"{', '.join(low_samples)} (absence of a gene or taxon there is not informative)",
                      "qc"))
        named.append(list(low_samples))
    if low_coverage_samples:
        n = len(low_coverage_samples)
        flags.append(("low_coverage", f"{n} sample{'s' if n > 1 else ''} with Nonpareil coverage below "
                                      f"{min_coverage:g}: {', '.join(low_coverage_samples)} (a large part of the "
                                      "community is unsampled: a taxon or gene missing there is weak evidence, and "
                                      "an assembly recovers mainly the dominant populations)", "depth"))
        named.append(list(low_coverage_samples))
    for m, hit in ((arg_depth or {}).get("low") or {}).items():
        n, thr = len(hit), arg_depth["threshold"]
        lowd = [s for s in hit if s in set(low_samples)]
        flags.append(("low_arg_saturation",
                      f"{METHOD_LABELS[m]}: {n} sample{'s' if n > 1 else ''} with an ARG half-depth ratio below "
                      f"{thr:g}: {', '.join(hit)} (with half the reads {METHOD_LABELS[m]} would report under "
                      f"{thr * 100:g} % of the genes it reports now, so genes are still being gained with depth and "
                      "a gene missing there is weak evidence"
                      + (f"; low-depth: {', '.join(lowd)}" if lowd else "") + ")", "depth"))
        named.append(list(hit))
    for name, members, minlen in empty_asm:
        flags.append(("empty_assembly",
                      f"assembly {name} ({', '.join(members)}) kept no contig"
                      + (f" of at least {minlen} bp" if minlen is not None else "")
                      + ": it has no binning, contig taxonomy, contig ARG or contig functional results; its samples "
                        "keep their read-level results", "assembly"))
        named.append(list(members))
    for d in dropped_profilers:
        flags.append(("profiler_left_out",
                      f"{d['profiler']} taxonomy left out: the merged results directories ran it against different "
                      f"databases ({', '.join(d['labels'])}), so its tables are not comparable. It is not the "
                      "primary profiler; the other taxonomy tables are unaffected", "taxonomy"))
        named.append([])
    return flags


def method_notes(ctx):
    """(notes, arg_notes): one line per method that ran, for the README's Methods and the report's stage methods.
    arg_notes holds the K-MARVEL, RGI and ARGs-OAP lines: the report describes those methods in its ARG methods
    list and leaves them out of the stage list (R5-23)."""
    s, notes, arg_notes = ctx["summary"], [], []
    ran = ctx.get("stages_found", set())
    partial = ctx.get("partial", {})

    def where(key):
        # merged results directories: a stage that ran in only some of those it applies to
        return " (in the results directories where it ran)" if partial.get(key) else ""

    if "qc" in ran:
        notes.append(f"Read QC{where('qc')}: fastp trims and filters the reads, and the pairs that align to the host "
                     "or phiX genome are removed; the reads left are the clean reads every later step uses.")
    elif any(b["reads"] is not None for b in ctx["batches"]):
        notes.append("Read QC and host removal did not run (--quality_control false): the input reads are taken as "
                     "the clean reads, so 0 % removed in samples_qc and qc_read_fate means not checked, not clean.")
    if s.get("nonpareil"):
        notes.append("Sequencing coverage: Nonpareil in k-mer mode on R1 of each sample's clean reads, with the "
                     "Nonpareil R package's curve fit (samples_qc nonpareil_coverage, nonpareil_diversity and "
                     "nonpareil_depth_95pct, in read pairs).")
    if "K-MARVEL" in s.get("arg_methods", []):
        arg_notes.append("K-MARVEL assembles resistance genes from the reads and reports calls against CARD, with "
                         "their supporting read pairs (RPKM in the summary).")
    if "RGI" in s.get("arg_methods", []):
        arg_notes.append(f"RGI bwt maps the reads to CARD and WildCARD and lists every gene with a mapped read; the "
                         f"summary counts a gene when reads cover >= {ctx['rgi_min_coverage']:g}% of its best "
                         "reference sequence. RGI k-mer assigns a gene's reads to species (pathogen of origin, "
                         "rgi_kmer_hosts).")
    if ctx.get("sarg"):
        arg_notes.append("ARGs-OAP searches ARG-like reads against SARG and divides their copies (reads weighted by "
                         "the share of the reference they cover) by its own cell estimate (copies per cell, also per "
                         "16S copy and per million reads)."
                         + (" argNorm maps each hit's SARG sequence to a CARD ARO: arg_sarg_card gives the hits a "
                            "CARD gene and tier, and ARGs-OAP is compared with the CARD-based methods by detection (at "
                            f"least {ctx['args_oap_min_hits']} hits with a Perfect, Strict or Manual mapping; Loose "
                            "mappings never count)." if ctx.get("args_oap_compared") else
                            " argNorm maps each hit's SARG sequence to a CARD ARO, which gives the hits a CARD gene and "
                            "tier (arg_sarg_card); with no K-MARVEL or RGI run there is no method comparison."
                            if "arg_sarg_card" in ctx["tables"] and ctx.get("argnorm_card") else
                            " argNorm maps each hit's SARG sequence to a CARD ARO (arg_sarg_card); without the CARD "
                            "metadata of the K-MARVEL database the hits get no gene family or tier, and ARGs-OAP is "
                            "not compared with the CARD-based methods." if "arg_sarg_card" in ctx["tables"] else
                            " SARG names differ from CARD's, so it is not compared gene by gene with K-MARVEL and "
                            "RGI."))
    notes += arg_notes
    if s.get("arg_depth"):
        ad = s["arg_depth"]
        rules = {"kmarvel": f"K-MARVEL calls (its coverage cutoff, {ad['kmarvel_min_coverage']:g} %)",
                 "rgi": f"RGI ARO terms covered over at least {ctx['rgi_min_coverage']:g} %",
                 "args_oap": f"SARG subtypes with at least {ctx['args_oap_min_hits']} read hits"}
        notes.append("ARG sequencing depth (sequencing_depth, arg_rarefaction, diversity): computed by the summary "
                     "from each read-level method's own table. Genes counted: "
                     + "; ".join(rules[m] for m in ad["methods"]) + ". Rarefaction: "
                     + ("binomial thinning of each subtype's read hits for ARGs-OAP" if "args_oap" in ad["methods"]
                        else "")
                     + ("; " if "args_oap" in ad["methods"] and len(ad["methods"]) > 1 else "")
                     + ("each gene's coverage of its reference scaled with the reads (Lander-Waterman, at the "
                        "sample's mean read length; 150 bp without a fastp report) for "
                        + " and ".join(METHOD_LABELS[m] for m in ad["methods"] if m != "args_oap")
                        if set(ad["methods"]) - {"args_oap"} else "")
                     + ". The half-depth ratio is the expected genes at half the reads over the genes at full depth"
                     + (("" if ad["threshold"] <= 0 else
                         f"; a sample whose ARGs-OAP ratio is below {ad['threshold']:g} is listed under Attention"
                         if "args_oap" in ad["methods"] else "")
                        + ("; the " + " and ".join(METHOD_LABELS[m] for m in ad["methods"] if m != "args_oap")
                           + (" ratios are model estimates and raise" if len(set(ad["methods"]) - {"args_oap"}) > 1
                              else " ratio is a model estimate and raises") + " no Attention item"
                           if ad["threshold"] > 0 and set(ad["methods"]) - {"args_oap"} else "") + "."))
    if "diversity" in ctx["tables"]:
        # a profile that stops above species has no row there
        units = set(ctx["tables"]["diversity"][0]["counted_unit"])
        sources = (["the profiler's named species"] if "species" in units or not s.get("taxonomy_stop_rank") else []) \
            + ["each read-level ARG method's counted genes"]
        notes.append("Alpha diversity (diversity): richness, Shannon (natural logarithm), Gini-Simpson, Hill numbers "
                     "of order 1 and 2 and Pielou's evenness, per sample and method, from "
                     + " and from ".join(sources) + "; never combined across methods.")
    if ctx.get("functional"):
        f = ctx["functional"]
        notes.append(f"Read functional profile: {f['backend']} ({', '.join(f['ontologies'])}), in "
                     f"{CPGE_LABEL + ', ' + CPGE_GE_SOURCE if f['unit'] == 'cpge' else f['unit']}. "
                     "Reported apart from any contig-level functional profile.")
    t = ctx["tables"]
    if "taxonomy_long" in t:
        # the rank Bracken re-estimated at: species, or the rank a profile without species names stops at
        stops = ctx["summary"].get("taxonomy_stop_rank") or {}
        level = (stops.get("kraken2") or stops.get("") or "species").lower()
        what = {"kraken2": f"Kraken2 read classification re-estimated at {level} level by Bracken (relative abundance "
                           f"= Bracken {level} reads; reads Bracken leaves above {level} are outside it, and the "
                           "classified fraction is Kraken2's, before Bracken"
                           + ("" if level == "species" else
                              f"; the profile stops at {level} (--bracken_tax_level), so there is no species count, "
                              "diversity or species table, and watchlist species are not evaluated") + ")",
                "sourmash": "sourmash gather against genome sketches (relative abundance = abundance-weighted share "
                            "of the k-mers of the matched genomes)",
                "sylph": "sylph against genome sketches (relative abundance = sylph's taxonomic abundance)",
                "motus": "mOTUs 4 against its marker gene database, GTDB taxonomy (relative abundance = share among "
                         "the assigned mOTUs; its classified fraction is the share of marker-gene inserts assigned "
                         "to a mOTU, not a share of reads)"}
        several = ctx["summary"].get("taxonomy_profilers")
        if several:
            # --taxonomic_profiler as a list: one line per profiler, the primary (first listed) named
            for entry in several:
                if entry["profiler"] in what:
                    role = ("primary profiler: samples_qc's taxonomy columns, the taxonomy_* tables"
                            if entry["primary"] else f"tables taxonomy_{entry['profiler']}_*")
                    notes.append(f"Taxonomy ({entry['profiler']}; {role}): {what[entry['profiler']]}.")
            notes.append("Each profiler has its own tables and report section; their abundances and classified "
                         "fractions are not comparable and are never combined.")
        else:
            db = first_value(t["samples_qc"][0], "taxonomy_db")
            prof = next((k for k in what if db.startswith(k)), "")
            if prof:
                notes.append(f"Taxonomy: {what[prof]}. Classified fractions are not comparable between profilers.")
    if "assembly_stats" in t:
        groups = ctx.get("n_coassembly_groups", 0)
        notes.append("Assembly: MEGAHIT, BBMap statistics of all contigs; only contigs of at least "
                     "min_contig_length_bp go on to binning, contig taxonomy, ARGs and functions. Reads not on contigs "
                     "are outside every contig-based table (assembly_read_use)."
                     + (f" Co-assembly{where('groups')}: one per --coassembly_group_by group ({groups} "
                        f"group{'s' if groups != 1 else ''}; assembly_read_use gives each sample's)." if groups else "")
                     + (f" BBNorm{where('bbnorm')} normalised the assembler input only (--assembly_read_reduction "
                        "normalize); alignments, depths and counts use the full clean reads."
                        if ctx.get("bbnorm") else ""))
    if "mags" in t:
        notes.append("MAGs: refined bins (Binette with >= 2 binners) scored by CheckM2, classified by GTDB-Tk and, "
                     "with Bakta, checked for rRNA and tRNA genes: quality_tier follows MIMAG."
                     + (f" GUNC{where('gunc')} checks each MAG for chimerism across lineages (gunc_pass)."
                        if "gunc" in ran else "")
                     + (f" Multi-sample binning{where('multisample')}: MetaBAT2 binned each assembly of a group of two "
                        "or more samples with one depth column per sample of the group, from each sample aligned to "
                        "the concatenation of the group's assemblies." if "multisample" in ran else ""))
    if "mag_clusters" in t and len(t["mag_clusters"][0]):
        ani = ", ".join(f"{v:g}" for v in sorted(t["mag_clusters"][0]["ani_pct"].dropna().unique()))
        notes.append(f"MAG clusters: galah at {ani} % ANI over the run's refined MAGs (the representative has the "
                     "highest completeness − 5 × contamination), and CoverM on the representatives with every "
                     "sample's reads (mag_cluster_abundance).")
    if "arg_contig_long" in t:
        notes.append("Contig ARGs: DeepARG on the predicted proteins of the contigs, with the contig's Metabuli taxon, "
                     "bin and geNomad class: physical linkage of an ARG and its host, counted in genes on contigs."
                     + (f" CheckV{where('checkv')} rates geNomad's viruses and proviruses (arg_contig_mobile "
                        "arg_genes_viral_checkv_*)." if "checkv" in ran else ""))
    if "contig_integrons" in t:
        notes.append(f"Integrons: IntegronFinder{where('integronfinder')} in default mode on the contigs (complete "
                     "integrons, In0, CALIN: contig_integrons); an ARG gene with at least half its length inside an "
                     "integron's span counts as in it (arg_contig_mobile arg_genes_in_integron). The more sensitive "
                     "--local-max search is not used: it adds weak CALIN calls that change with the assembly.")
    if "arg_contig_is_elements" in t or ("arg_contig_mobile" in t and "arg_genes_near_is" in t["arg_contig_mobile"][0]):
        notes.append(f"IS elements: ISEScan{where('isescan')} on the contigs that carry an ARG gene (DeepARG or "
                     "AMRFinderPlus)"
                     + (" or a metal or biocide resistance gene" if "metal_biocide_contigs" in ran else "")
                     + ", not on whole assemblies (arg_contig_is_elements, the ARG-bearing contigs); each ARG "
                     "gene's nearest IS element on its contig and the distance are in the contig table, and arg_contig_mobile counts "
                     f"the ARG genes within {IS_NEAR_KB} of one (arg_genes_near_is). ISEScan's E-value "
                     "cutoffs depend on how much sequence it searches, so elements near the cutoff, and its "
                     "complete / partial call, can change with the set of contigs.")
    if "metal_biocide_contig" in t:
        notes.append(f"Metal and biocide resistance genes on the contigs{where('metal_biocide_contigs')}: two "
                     "sources on the Pyrodigal genes, joined by gene id (metal_biocide_contig, found_by). "
                     "AMRFinderPlus's stress genes of subtype METAL or BIOCIDE at its own curated cutoffs, and "
                     "DIAMOND blastp on the metal / biocide proteins of PanRes, best hit by bit score at the "
                     "identity and coverage cutoffs of the run (90 % and 80 % of the PanRes protein by default). "
                     "At these cutoffs both find genes close to their reference organisms; "
                     "metal_biocide_contig_identity gives the genes whose best PanRes hit lies below. Many PanRes "
                     "entries are chromosomal genes of Enterobacteriaceae (panres_ecoli_homolog = 1): a hint, not "
                     "a filter. metal_biocide_cooccurrence lists the genes on a contig with an ARG gene; a gene "
                     "an ARG tool itself calls an ARG is marked and not counted as co-occurring. The bin, "
                     "plasmid / virus, integron and IS columns are present when those tools ran. These genes are "
                     "in no ARG table, tier or count.")
    if "metal_biocide_mags" in t:
        notes.append(f"Metal and biocide resistance genes per MAG{where('metal_biocide_mags')}: no search of its "
                     "own. metal_biocide_mags holds the contig-level genes whose contig is in a refined bin, with "
                     "the MAG's quality tier, GTDB-Tk classification and, when the MAGs were dereplicated, its "
                     "cluster; mags counts them per MAG (n_metal_genes, n_biocide_genes, a metal+biocide gene in "
                     "both). A gene on an unbinned contig is in metal_biocide_contig only, and a MAG holds only "
                     "the contigs the binner placed in it: plasmids and other mobile elements are often left "
                     "unbinned.")
    if "metal_biocide_read_long" in t:
        notes.append(f"Metal and biocide resistance genes in the reads{where('metal_biocide_reads')}: ARGs-OAP "
                     "with the metal / biocide proteins of PanRes as its database, at its defaults (a read counts "
                     "at identity >= 80 %, >= 25 amino acids, e-value <= 1e-7), normalised as it normalises SARG: "
                     "copies per cell and per 16S copy, from the same cell and 16S estimate. "
                     "metal_biocide_read_long has one row per sample and PanRes protein with reads; the class "
                     "totals in samples_qc (metal_copies_per_cell, biocide_copies_per_cell and the per-16S pair) "
                     "are sums of those rows, a gene of class metal+biocide counting in both; "
                     "metal_biocide_read_status says whether the sample was normalised. Many biocide "
                     "entries are multidrug efflux pumps (also_drug = 1), and with only these proteins in the "
                     "database a read of a related pump that is not in the set can be counted for one. These "
                     "genes are in no ARG table, tier or count, and are not merged with the contig-level genes.")
    if "arg_contig_amrfinderplus" in t:
        notes.append(f"Contig ARGs, second tool: AMRFinderPlus{where('amrfinderplus')} in combined mode (the contigs "
                     "with their Pyrodigal proteins and GFF, so allele and exact matches of the nucleotide sequence "
                     "are kept), with --plus and no organism; its AMR genes are placed on the Pyrodigal genes, "
                     "mapped to CARD by argNorm (arg_contig_amrfinderplus) and compared with DeepARG's gene by "
                     "gene (arg_contig_method_overlap). DeepARG's tables are unchanged.")
    if "arg_contig_rgi" in t:
        notes.append(f"Contig ARGs with RGI: rgi main{where('rgi_contig')} in protein mode on the Pyrodigal proteins "
                     "of each assembly against CARD, with BLAST: Perfect and Strict hits, no Loose hits and no nudge "
                     "(arg_contig_rgi). Each hit carries its CARD ARO; the gene key and tier are those of the "
                     "read-level calls, and a gene another method has keeps that method's tier. The genes are "
                     "compared with the other contig ARG tools' gene by gene (arg_contig_method_overlap). Its hits "
                     "do not select contigs for ISEScan, and DeepARG's tables are unchanged.")
    if "arg_mag_long" in t:
        notes.append("MAG ARGs: the contig DeepARG hits on each refined MAG's contigs, clustered with MMseqs2 at "
                     "90-100 % identity (arg_mag_long; arg_cluster_sharing at 90 %).")
    if ctx.get("contig_functional"):
        c = ctx["contig_functional"]
        notes.append(f"Contig functional profile: eggNOG-mapper and dbCAN on the predicted genes, featureCounts per "
                     f"sample ({', '.join(c['ontologies'])}), in "
                     f"{CPGE_LABEL + ', ' + CPGE_GE_SOURCE if c['unit'] == 'cpge' else 'TPM'}. "
                     "Reported apart from the read-level profile.")
    return notes, arg_notes


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", nargs="+", required=True, help="BugBuster results directories (one per batch)")
    p.add_argument("--batch-labels", nargs="+", metavar="LABEL",
                   help="batch labels, one per --results directory in the same order "
                        "(default: each directory's name, or its parent's when it is called 'results')")
    p.add_argument("--outdir", required=True, help="output directory")
    p.add_argument("--metadata", help="TSV/CSV with a 'sample' column (or sample names in the first column)")
    p.add_argument("--group-by", help="metadata column that groups samples (e.g. subject, site)")
    p.add_argument("--order-by", help="metadata column that orders samples within a group (e.g. visit, time)")
    p.add_argument("--min-clean-pairs", type=int, default=1_000_000,
                   help="flag samples below this many clean read pairs as low depth (default 1,000,000)")
    p.add_argument("--min-nonpareil-coverage", type=float, default=0.6,
                   help="note samples whose Nonpareil coverage (0-1) is below this (default 0.6)")
    p.add_argument("--kmarvel-db", help="K-MARVEL database directory: its CARD snps.txt checks tier 4 calls, and its "
                                        "CARD metadata.tsv gives argNorm's ARGs-OAP / DeepARG hits their gene family "
                                        "and tier")
    p.add_argument("--card-prevalence", help="WildCARD card_prevalence.txt, for candidate ARG hosts")
    p.add_argument("--arg-priority", default=str(DEFAULT_ASSETS / "arg_priority_tiers.tsv"),
                   help="ARG tier rule table (default: assets/arg_priority_tiers.tsv)")
    p.add_argument("--watchlist", default=str(DEFAULT_ASSETS / "summary_watchlist.tsv"),
                   help="watchlist taxa (default: assets/summary_watchlist.tsv)")
    p.add_argument("--rgi-min-coverage", type=float, default=80,
                   help="RGI bwt: a gene is detected when reads cover at least this %% of its best-covered "
                        "reference sequence (default 80). RGI itself reports every gene with any mapped read")
    p.add_argument("--args-oap-min-hits", type=int, default=3,
                   help="ARGs-OAP in the method comparison: a sample x CARD gene counts as detected when at least "
                        "this many filtered read hits map to it with a Perfect, Strict or Manual argNorm mapping "
                        "(default 3; Loose mappings never count)")
    p.add_argument("--kmarvel-min-coverage", type=float, default=90,
                   help="the coverage cutoff (%%) K-MARVEL ran with (--kmarvel_min_coverage, default 90): the "
                        "K-MARVEL rarefaction model and detection limit of sequencing_depth use it")
    p.add_argument("--min-arg-saturation", type=float, default=0.8,
                   help="Attention item for samples whose ARGs-OAP half-depth ratio (expected gene richness at half "
                        "the reads / richness at full depth, sequencing_depth arg_saturation_args_oap) is below "
                        "this (default 0.8; 0 for none); the K-MARVEL and RGI ratios raise no item")
    p.add_argument("--arg-primary", choices=("auto", "kmarvel", "rgi"), default="auto",
                   help="read-level ARG method behind the ARG matrices and figures (default auto: K-MARVEL when "
                        "present, else RGI); every method's calls are in arg_long.tsv")
    p.add_argument("--depth-marks", default="10000000,20000000",
                   help="comma-separated clean read-pair depths marked in the QC figure and counted in the report "
                        "header (default 10000000,20000000; '' for none)")
    p.add_argument("--taxa-per-sample", type=int, default=5,
                   help="the taxonomy heatmaps show the union of each sample's N most abundant taxa (default 5)")
    p.add_argument("--top-n", type=int, default=40, help="maximum rows in the ARG heatmap (default 40)")
    p.add_argument("--title", default="BugBuster results summary", help="HTML report title")
    p.add_argument("--no-excel", action="store_true", help="do not write the Excel workbook")
    p.add_argument("--report-assets", default=str(DEFAULT_REPORT_ASSETS),
                   help="templates, styles and references of the PDF and HTML report (default: assets/report)")
    p.add_argument("--no-pdf", action="store_true", help="do not write results_summary.pdf")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if not 0 <= args.min_arg_saturation <= 1:
        die(f"--min-arg-saturation {args.min_arg_saturation:g}: must be between 0 and 1")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if args.order_by and not args.group_by:
        warn("--order-by without --group-by orders all samples as one series")
    try:
        depth_marks = sorted({int(float(x)) for x in str(args.depth_marks).split(",") if x.strip()})
    except ValueError:
        die(f"--depth-marks: '{args.depth_marks}' is not a comma-separated list of read-pair counts")

    if args.batch_labels is not None:
        if len(args.batch_labels) != len(args.results):
            die(f"--batch-labels has {len(args.batch_labels)} labels for {len(args.results)} --results directories")
        if any(not lab.strip() for lab in args.batch_labels):
            die("--batch-labels: a label is empty")
        dups = sorted({lab for lab in args.batch_labels if args.batch_labels.count(lab) > 1})
        if dups:
            die(f"--batch-labels: {', '.join(dups)} given more than once; batch labels must be unique")

    batches, seen, labels = [], {}, set()
    for i, r in enumerate(args.results):
        root = Path(r)
        if not root.is_dir():
            die(f"{root} is not a directory")
        if args.batch_labels is not None:
            label = args.batch_labels[i]
        else:
            label = batch_label(root)
            if label in labels:
                label = f"{label}_{i + 1}"
        labels.add(label)
        reads = load_reads_report(root)
        fastp = load_fastp_lengths(root)
        nonpareil = load_nonpareil(root)
        # the first listed profiler's tables, and those of the further ones (--taxonomic_profiler as a list)
        taxonomy, taxonomy_others = load_taxonomy(root)
        tax_classified = {p: load_profiler_classified(root, p) for p in taxonomy_others}
        # mOTUs as a further profiler: its marker-gene inserts (as the primary, load_reads_report has them)
        tax_inserts = load_marker_inserts(root) if "motus" in taxonomy_others else None
        kmarvel, kran = load_kmarvel(root)
        rgi, rgi_kmer, rgi_ran, rgi_kmer_ran = load_rgi(root)
        sarg, sarg_cells, sarg_ran = load_args_oap(root)
        an_sarg, an_sran, an_deep, an_dran = load_argnorm(root)
        an_amr, _an_aran = load_argnorm_amrfinderplus(root)
        if an_sarg is not None and sarg_cells is not None:
            # a sample where ARGs-OAP found no SARG hit has no blastout.filtered.txt, so no argNorm table: it ran,
            # with no gene (a not_normalised sample has no hit table either, and stays NA_not_run)
            an_sran = an_sran | set(sarg_cells.loc[sarg_cells["status"] == "no_sarg_hit", "sample"])
        func = load_read_functional(root)
        mc = load_microbecensus(root)
        contig_table = load_contig_table(root)
        integrons = load_integrons(root)
        is_elements = load_is_elements(root)
        metal_biocide = load_metal_biocide(root)
        metal_biocide_reads = load_metal_biocide_reads(root)
        metal_biocide_mags = load_metal_biocide_mags(root)
        mb_reads_ran = set(metal_biocide_reads[1]["sample"]) if metal_biocide_reads is not None else set()
        contig_args = arg_rows(contig_table)
        assembly = load_assembly(root)
        mags = load_mags(root)
        derep = load_dereplication(root)
        clusters = load_bin_clusters(root)
        cfunc = load_contig_functional(root)
        arg_abund = load_arg_gene_abundance(root) if cfunc is not None else None
        names = set()
        if reads is not None:
            names |= set(reads["sample"])
        for t in ([taxonomy] if taxonomy is not None else []) + list(taxonomy_others.values()):
            names |= set(t["otu"].columns)
        names |= kran | rgi_ran | sarg_ran | mb_reads_ran | (func["ran"] if func else set()) | set(mc["sample"])
        names |= cfunc["ran"] if cfunc else set()
        names |= set(nonpareil["values"]["sample"]) if nonpareil else set()
        if not names:
            die(f"{root}: no BugBuster outputs found (expected 01_quality_control/, 02_taxonomy/ or 05_arg_prediction/)")
        for s in names:
            if s in seen:
                die(f"sample {s} is in both {seen[s]} and {root}; sample names must be unique across results directories")
            seen[s] = str(root)
        versions = load_versions(root)
        processes = parse_versions(versions)
        found = {k for k, v in (("qc", reads is not None and reads.attrs["qc_ran"]),
                                   ("taxonomy", taxonomy is not None), ("kmarvel", kran),
                                ("rgi", rgi_ran), ("args_oap", sarg_ran), ("read_functional", func is not None),
                                ("microbecensus", not mc.empty), ("contig_arg", contig_args is not None),
                                ("genomad", has_genomad(contig_args)), ("assembly", assembly is not None),
                                ("binning", mags is not None), ("bin_arg", clusters is not None),
                                ("contig_functional", cfunc is not None),
                                ("mag_functional", mags is not None and mags["bakta"]),
                                ("gunc", mags is not None and mags.get("gunc", False)),
                                ("checkv", has_checkv(contig_args)), ("nonpareil", nonpareil is not None),
                                ("amrfinderplus", has_amrfinderplus(contig_table)),
                                ("rgi_contig", has_rgi_contig(contig_table)),
                                ("integronfinder", integrons is not None or has_integron(contig_table)),
                                ("isescan", is_elements is not None or has_isescan(contig_table)),
                                ("metal_biocide_contigs", metal_biocide is not None),
                                ("metal_biocide_reads", metal_biocide_reads is not None),
                                ("metal_biocide_mags", metal_biocide_mags is not None),
                                ("dereplication", derep is not None),
                                # no table of its own: MetaBAT2's depth columns (the binning tables)
                                ("multisample", "MULTISAMPLE_SPLIT_DEPTH" in processes
                                 or (root / "pipeline_info" / "multisample_groups.tsv").exists()),
                                # report text only: the assembler input's read reduction
                                ("bbnorm", "BBNORM" in processes
                                 or any((root / "03_assembly").glob("**/*_read_reduction.tsv")))) if v}
        batches.append({"label": label, "root": root, "reads": reads, "fastp": fastp, "nonpareil": nonpareil,
                        "taxonomy": taxonomy, "taxonomy_others": taxonomy_others, "tax_classified": tax_classified,
                        "tax_inserts": tax_inserts,
                        "kmarvel": kmarvel, "kmarvel_ran": kran, "rgi": rgi, "rgi_kmer": rgi_kmer, "rgi_ran": rgi_ran,
                        "rgi_kmer_ran": rgi_kmer_ran, "sarg": sarg, "sarg_cells": sarg_cells,
                        "sarg_ran": sarg_ran, "an_sarg": an_sarg, "an_sran": an_sran, "an_deep": an_deep,
                        # AMRFinderPlus' argNorm rows serve only arg_contig_amrfinderplus, built from the contig
                        # table's amrfinderplus columns (--contig_tax_and_arg): without them they are not read
                        "an_dran": an_dran, "an_amr": an_amr if has_amrfinderplus(contig_table) else None,
                        "integrons": integrons, "is_elements": is_elements, "metal_biocide": metal_biocide,
                        "metal_biocide_reads": metal_biocide_reads, "metal_biocide_mags": metal_biocide_mags,
                        "func": func, "mc": mc, "contig_args": contig_args,
                        "contig_table": contig_table, "assembly": assembly, "mags": mags, "derep": derep,
                        "clusters": clusters,
                        "cfunc": cfunc, "arg_abund": arg_abund, "samples": names,
                        "versions": versions,
                        "processes": processes, "found": found})
        print(f"{root}: {len(names)} samples (batch '{label}')")

    samples = pd.DataFrame(
        [{"sample": s, "batch": b["label"]} for b in batches for s in sorted(b["samples"])]).set_index("sample")
    meta_cols, key_meta = [], []
    if args.metadata:
        meta, renamed = load_metadata(args.metadata)
        meta = meta.set_index("sample")
        for opt in ("group_by", "order_by"):
            if getattr(args, opt) in renamed:
                setattr(args, opt, renamed[getattr(args, opt)])
        unknown = sorted(set(meta.index) - set(samples.index))
        missing = sorted(set(samples.index) - set(meta.index))
        if unknown:
            warn(f"{len(unknown)} metadata samples are not in the results (e.g. {unknown[:3]})")
        if missing:
            warn(f"{len(missing)} samples have no metadata (e.g. {missing[:3]})")
        meta_cols = list(meta.columns)
        samples = samples.join(meta, how="left")
        samples[meta_cols] = samples[meta_cols].fillna("")
    for col in (args.group_by, args.order_by):
        if col and col not in samples.columns:
            die(f"--group-by/--order-by column '{col}' is not in the metadata ({meta_cols or 'no --metadata given'})")
    key_meta = [c for c in (args.group_by, args.order_by) if c]
    order = sample_order(samples, args.group_by, args.order_by)
    samples = samples.loc[order]
    # figures: samples by group (--group-by, else the batch when several results directories are merged), then in
    # the table order; the tables keep their own order
    if args.group_by:
        fig_cols, fig_groups = order, [samples.at[s, args.group_by] for s in order]
    elif len(batches) > 1:
        rank = {b["label"]: i for i, b in enumerate(batches)}
        fig_cols = sorted(order, key=lambda s: rank[samples.at[s, "batch"]])
        fig_groups = [samples.at[s, "batch"] for s in fig_cols]
    else:
        fig_cols, fig_groups = order, [""] * len(order)

    # ---- QC
    dropped_samples = {s for b in batches for s in load_dropped_samples(b["root"])}
    reads = [b["reads"] for b in batches if b["reads"] is not None]
    if reads:
        r = pd.concat(reads).set_index("sample")
        samples = samples.join(r, how="left")
        samples["pct_removed_qc"] = (1 - samples["qc_pass_pairs"] / samples["raw_pairs"]) * 100
        samples["pct_removed_decontam"] = (samples["qc_pass_pairs"] - samples["clean_pairs"]) / samples["raw_pairs"] * 100
        samples["pct_clean"] = samples["clean_pairs"] / samples["raw_pairs"] * 100
        # blank, not False, for a sample without a read count (roadmap Phase 38a, RW5; review W5-09)
        samples["low_depth"] = ((samples["clean_pairs"] < args.min_clean_pairs).astype(object)
                                .where(samples["clean_pairs"].notna()))
        samples["depth_class"] = depth_classes(samples["clean_pairs"], [args.min_clean_pairs] + depth_marks)
    else:
        warn("no Reads_report.csv: depth flags and ARG normalisation are unavailable")
    lengths = pd.concat([b["fastp"] for b in batches])
    if not lengths.empty:
        samples = samples.join(lengths.set_index("sample"), how="left")
    # Nonpareil: per-sample coverage of the community (R1 of the clean reads), valid in any batch
    npar = merge_nonpareil([b["nonpareil"] for b in batches])
    if npar is not None:
        samples = samples.join(sample_columns(npar), how="left")
    low = set(samples.index[samples["low_depth"].fillna(False).astype(bool)]) if "low_depth" in samples else set()

    tables = {}
    figs = FigureWriter(outdir, args.min_clean_pairs)
    summary = {"n_samples": len(order), "n_batches": len(batches), "n_low_depth": len(low),
               "low_depth_samples": [s for s in order if s in low]}
    if npar is not None:
        low_cov = low_coverage(samples.loc[order], args.min_nonpareil_coverage)
        summary.update({"nonpareil": True, "min_nonpareil_coverage": args.min_nonpareil_coverage,
                        "n_low_coverage": len(low_cov), "low_coverage_samples": low_cov})
    if "clean_pairs" in samples:
        summary["depth_marks"] = [(m, int((samples["clean_pairs"] >= m).sum())) for m in depth_marks]

    watch = load_watchlist(args.watchlist) if args.watchlist and Path(args.watchlist).exists() else None

    # ---- taxonomy: the primary profiler under the taxonomy_* names, then every further profiler of
    # --taxonomic_profiler under taxonomy_<profiler>_* (roadmap Phase 34c); nothing is combined across profilers
    diversity_parts = []

    def add_taxonomy(tx, other=None):
        """One profiler's sample columns, tables and figures; other: a further profiler's name. Returns
        ({sample: species}, number of species). A profile that stops above species (tx["stop_rank"]; Bracken at
        --bracken_tax_level G or higher) has no species values: blank columns, no species table or figure, no
        diversity row, None species (owner decision, roadmap Phase 41a, RX4)."""
        sfx = f"_{other}" if other else ""
        name = f"taxonomy_{other}_" if other else "taxonomy_"
        by_sample = {}
        sp = species_rank(tx)
        spw = tx["wide"][sp].reindex(columns=order).fillna(0)
        # taxa without a species name are pooled into one 'unassigned species' row: not a species, so it is
        # counted in neither n_species nor the Shannon index (computed over the named species, renormalised)
        named = ~spw.index.astype(str).str.startswith("unassigned ")
        spw = spw[named]
        p = spw / 100 if named.all() else spw / spw.sum(axis=0).replace(0, np.nan)  # columns sum to 100
        with np.errstate(divide="ignore", invalid="ignore"):
            shannon = -(p * np.log(p.where(p > 0))).sum(axis=0) + 0.0  # + 0.0: no "-0.0" for one species
        samples[f"taxonomy_db{sfx}"] = tx["label"]
        samples[f"n_species{sfx}"] = (spw > 0).sum(axis=0).reindex(order)
        samples[f"shannon{sfx}"] = shannon.reindex(order)
        no_tax = [s for s in order if s not in tx["rel"].columns]
        # a merged results directory without a profile: no profiler label either
        samples.loc[no_tax, [f"taxonomy_db{sfx}", f"n_species{sfx}", f"shannon{sfx}"]] = np.nan
        with_tax = [s for s in order if s not in no_tax]
        if tx["stop_rank"]:
            samples[[f"n_species{sfx}", f"shannon{sfx}"]] = np.nan
        else:
            diversity_parts.append(summary_depth.taxonomy_diversity(
                tx["profiler"], p[with_tax].fillna(0), samples.loc[with_tax, f"n_species{sfx}"].to_dict(),
                samples.loc[with_tax, f"shannon{sfx}"].to_dict()))
        long = with_meta(tx["long"], samples, meta_cols, order, ["relative_abundance"], ascending=[False],
                         lead=["taxon_id"] + tx["ranks"])
        tables[f"{name}long"] = (long, False)
        tcols_all = list(tx["rel"].columns)
        for rank, wide in tx["wide"].items():
            if rank == sp and tx["stop_rank"]:
                continue
            tables[f"{name}{rank.lower()}_wide"] = (mark_low_depth(wide[wide.sum(axis=1) > 0], low, tcols_all),
                                                    True)
        # the pooled 'unassigned species' row is not a species: left out here as from n_species (R5-13)
        if not tx["stop_rank"]:
            tables[f"{name}species_prevalence"] = (
                prevalence_table(tx["wide"][sp][~tx["wide"][sp].index.astype(str).str.startswith("unassigned ")],
                                 samples, args.group_by, low).rename_axis(sp), True)
        for s, sub in long.groupby("sample"):
            agg = sub.groupby(sp)["relative_abundance"].sum()
            by_sample[s] = {norm_taxon(n): (strip_gtdb(n), ab) for n, ab in agg.items() if n}
        wl_wide = wl_long = None
        if watch is not None:
            wl_wide, wl_long = watchlist_table(tx, watch)
            tables[f"watchlist{sfx}"] = (mark_low_depth(wl_wide, low, tcols_all), False)
        tcols = [s for s in fig_cols if s in tx["rel"].columns]
        tgroups = [g for s, g in zip(fig_cols, fig_groups) if s in tx["rel"].columns]
        fig_taxonomy(figs, tx, tcols, tgroups, low, args.taxa_per_sample, tx["label"], other)
        fig_watchlist(figs, wl_wide, wl_long, tcols, tgroups, low, Path(args.watchlist).name,
                      ani_interval="species_call_uncertain" in tx["long"].columns, profiler=other)
        return by_sample, None if tx["stop_rank"] else int((spw > 0).any(axis=1).sum())

    tx = build_taxonomy(batches, samples, order)
    species_by_sample = {}
    if tx is not None:
        species_by_sample, summary["n_species"] = add_taxonomy(tx)
        summary["taxonomy_stop_rank"] = {"": tx["stop_rank"]} if tx["stop_rank"] else {}
    other_tx, dropped_tx = build_other_taxonomies(batches, order)
    if tx is None and (other_tx or dropped_tx):
        die("a results directory has a further profiler's tables but no primary profiler's")
    if other_tx:
        summary["taxonomy_profilers"] = [{"profiler": tx["profiler"], "label": tx["label"], "primary": True,
                                          "n_species": summary["n_species"]}]
    for profiler, otx in other_tx.items():
        _, n_species = add_taxonomy(otx, profiler)
        if otx["stop_rank"]:
            summary["taxonomy_stop_rank"][profiler] = otx["stop_rank"]
        cls = [b["tax_classified"][profiler] for b in batches if b["tax_classified"].get(profiler) is not None]
        if cls:
            samples[f"classified_fraction_{profiler}"] = pd.concat(cls).reindex(order)
        ins = [b["tax_inserts"] for b in batches if b.get("tax_inserts") is not None] if profiler == "motus" else []
        if ins:
            samples["motus_marker_inserts"] = pd.concat(ins).reindex(order).astype("Int64")
        summary["taxonomy_profilers"].append({"profiler": profiler, "label": otx["label"], "primary": False,
                                              "n_species": n_species})
    set_further_profilers([(p, otx["label"]) for p, otx in other_tx.items()])
    # mOTUs (roadmap Phase 34d): its classified fraction is a share of marker-gene inserts, and a profile resting
    # on few of them is low-confidence, so the report gets the numbers to say it
    motus_primary = tx is not None and tx["profiler"] == "motus"
    if motus_primary or "motus" in other_tx:
        mtx = tx if motus_primary else other_tx["motus"]
        db_versions = {b["processes"].get("MOTUS_PROFILE", {}).get("motus_db", "") for b in batches} - {""}
        gtdb = {MOTUS_GTDB.get(v, "") for v in db_versions}
        inserts = pd.to_numeric(samples.get("motus_marker_inserts", pd.Series(dtype=float)), errors="coerce").dropna()
        assigned = pd.to_numeric(samples.get("classified_fraction" if motus_primary else "classified_fraction_motus",
                                             pd.Series(dtype=float)), errors="coerce").dropna()
        summary["motus"] = {
            "primary": motus_primary, "label": mtx["label"],
            "gtdb": gtdb.pop() if len(gtdb) == 1 else "",
            "inserts_min": int(inserts.min()) if len(inserts) else None,
            "inserts_median": int(inserts.median()) if len(inserts) else None,
            "inserts_max": int(inserts.max()) if len(inserts) else None,
            "assigned_min": round(float(assigned.min()) * 100, 1) if len(assigned) else None,
            "assigned_max": round(float(assigned.max()) * 100, 1) if len(assigned) else None,
        }
    set_motus(ran="motus" in summary, primary=motus_primary)
    set_metal_biocide(reads=any(b["metal_biocide_reads"] is not None for b in batches),
                      mags=(any(b["metal_biocide_mags"] is not None for b in batches)
                            and any(b["mags"] is not None for b in batches)))
    for profiler, labels in dropped_tx:
        warn(f"{profiler} was run against different databases in the results directories ({', '.join(labels)}): "
             f"it is not the primary profiler, so its tables and report section are left out of this summary")
    if dropped_tx:
        summary["taxonomy_dropped"] = [{"profiler": p, "labels": labels} for p, labels in dropped_tx]

    # ---- argNorm's CARD mapping of the ARGs-OAP and DeepARG hits (roadmap Phase 27b): the CARD gene family,
    # gene key and tier of the K-MARVEL database's CARD metadata; ARGs-OAP joins the method comparison
    an_sarg, an_deep, an_amr, an_catalog = None, {}, {}, None
    an_sran = set().union(*[b["an_sran"] for b in batches])
    if any(b["an_sarg"] is not None or b["an_deep"] is not None or b["an_amr"] is not None for b in batches):
        if args.args_oap_min_hits < 1:
            die(f"--args-oap-min-hits {args.args_oap_min_hits}: must be at least 1")
        an_catalog = card_catalog(args.kmarvel_db)
        if an_catalog is None:
            warn("no --kmarvel-db (CARD metadata): argNorm's ARGs-OAP / DeepARG hits get no CARD gene family or "
                 f"tier ({NA_NO_CARD}) and ARGs-OAP is left out of the method comparison")
        an_rules = load_rules(args.arg_priority)
        an_snps = load_snps(args.kmarvel_db) if an_catalog is not None else None
        an_families = card_families(args.kmarvel_db)
        parts = [b["an_sarg"] for b in batches if b["an_sarg"] is not None]
        if parts:
            an_sarg = annotate_card(pd.concat(parts, ignore_index=True), an_catalog, an_families, an_rules, an_snps)
        an_deep = {b["label"]: annotate_card(b["an_deep"], an_catalog, an_families, an_rules, an_snps)
                   for b in batches if b["an_deep"] is not None}
        an_amr = {b["label"]: annotate_card(b["an_amr"], an_catalog, an_families, an_rules, an_snps)
                  for b in batches if b["an_amr"] is not None}
        unmapped_warning(an_sarg, pd.concat(list(an_deep.values()), ignore_index=True) if an_deep else None)

    # ---- ARGs (read level): K-MARVEL calls, and RGI bwt genes at or above --rgi-min-coverage
    methods_ran = {}
    kran = set().union(*[b["kmarvel_ran"] for b in batches])
    rgi_ran = set().union(*[b["rgi_ran"] for b in batches])
    if kran:
        methods_ran["kmarvel"] = kran
    if rgi_ran:
        methods_ran["rgi"] = rgi_ran
    comparison, comparison_all, rgi_all, calls_by = None, None, None, {}
    tier_leaders = []  # the frames whose gene tiers RGI on the contigs follows, read-level methods first
    if not methods_ran:
        align_tiers([an_sarg, *an_deep.values()], [], list(an_amr.values()))  # one tier per gene among argNorm's hits
    if methods_ran:
        primary = args.arg_primary
        if primary == "auto":
            primary = "kmarvel" if "kmarvel" in methods_ran else "rgi"
        elif primary not in methods_ran:
            die(f"--arg-primary {primary}: no {METHOD_LABELS[primary]} output in the results directories")
        rules = load_rules(args.arg_priority)
        prevalence = load_prevalence(args.card_prevalence) if args.card_prevalence else None
        snps = load_snps(args.kmarvel_db)
        kcalls = alleles = None
        if "kmarvel" in methods_ran:
            kcalls = pd.concat([b["kmarvel"] for b in batches if b["kmarvel"] is not None], ignore_index=True)
        if "rgi" in methods_ran:
            alleles = pd.concat([b["rgi"] for b in batches if b["rgi"] is not None], ignore_index=True)
        # gene names: allele numbers collapsed, unless the collapsed name is another CARD gene
        families = card_families(args.kmarvel_db, (kcalls, "aro_full_name", "gene_family"),
                                 (alleles, "ARO Term", "AMR Gene Family"))
        if "kmarvel" in methods_ran:
            if snps is None:
                warn("no --kmarvel-db: tier 4 calls cannot be checked for resistance mutations")
            calls_by["kmarvel"] = annotate_args(kcalls, samples, rules, snps, prevalence, species_by_sample,
                                                families)
        if "rgi" in methods_ran:
            kmer = pd.concat([b["rgi_kmer"] for b in batches if b["rgi_kmer"] is not None], ignore_index=True)
            kmer_ran = set().union(*[b["rgi_kmer_ran"] for b in batches])
            rgi_all = annotate_rgi(alleles, kmer, kmer_ran, samples, rules, prevalence, species_by_sample, watch,
                                   args.rgi_min_coverage, snps, families)
        # one tier per gene, from the primary method first; RGI's rows below the cutoff follow the same tiers
        frames = dict(calls_by)
        if rgi_all is not None:
            frames["rgi"] = rgi_all
        conflicts = unify_gene_tiers(frames, [primary] + [m for m in frames if m != primary], snps)
        if conflicts:
            warn(f"{len(conflicts)} genes had different tiers in different ARG methods; each takes the "
                 f"{METHOD_LABELS[primary]} tier: {', '.join(conflicts[:10])}")
        # argNorm's hits of the same genes take those tiers too (arg_sarg_card, arg_deeparg_card, the comparison)
        align_tiers([an_sarg, *an_deep.values()], list(frames.values()), list(an_amr.values()))
        tier_leaders = list(frames.values())
        if rgi_all is not None:
            calls_by["rgi"] = rgi_all[rgi_all["rgi_detected"]].copy() if not rgi_all.empty else rgi_all
        summary["arg_primary"] = METHOD_LABELS[primary]
        summary["arg_methods"] = [METHOD_LABELS[m] for m in methods_ran]
        status = sample_status(order, methods_ran[primary], low)
        samples["arg_status"] = [status[s] for s in order]
        not_run = [s for s in order if status[s] == NA_NOT_RUN]
        count_cols = [f"n_arg_calls_tier{t}" for t in (1, 2, 3, 4)] + ["acquired_genes", "acquired_rpkm"]
        arg = calls_by[primary]
        if arg.empty:
            warn(f"{METHOD_LABELS[primary]} found no ARG in any sample: ARG tables and figures are skipped")
            for col in count_cols:
                samples[col] = 0
            samples.loc[not_run, count_cols] = np.nan
            summary["n_tier1"], summary["n_tier1_genes"] = 0, 0
        else:
            mats = arg_tables(arg, samples, order, status, args.group_by, args.order_by)
            for t in (1, 2, 3, 4):
                samples[f"n_arg_calls_tier{t}"] = arg[arg["tier"] == t].groupby("sample").size().reindex(order).fillna(0).astype(int)
            acq = arg[(arg["tier"] <= 2) & arg["gene_representative"]]
            samples["acquired_genes"] = acq.groupby("sample")["gene"].nunique().reindex(order).fillna(0).astype(int)
            samples["acquired_rpkm"] = acq.groupby("sample")["gene_rpkm"].sum().reindex(order).fillna(0)
            samples.loc[not_run, count_cols] = np.nan
            for name, df in mats.items():
                tables[name] = (df, name != "group_arg_detection")
            hit1 = arg[arg["tier"] == 1]
            summary["n_tier1"] = int(hit1["sample"].nunique())
            summary["n_tier1_genes"] = int(hit1["gene"].nunique())
            fig_args(figs, arg[arg["gene_representative"]], mats, samples, fig_cols, fig_groups, low, status,
                     args.top_n, METHOD_LABELS[primary])
        # arg_long: every method's calls, the primary method first
        lead = ["sample", "batch"] + meta_cols + ["method", "tier", "category", "gene", "aro_full_name", "aro_id",
                                                   "gene_family", "drug_class", "resistance_mechanism", "model",
                                                   "identity", "assembly_coverage", "supporting_reads",
                                                   "median_kmer_depth", "gene_length_nt", "rpm", "rpkm", "gene_rpkm",
                                                   "resistance_snp_status", "resistance_snps_found",
                                                   "kmer_blast_discordant", "blast_predicted_aro_name",
                                                   "gene_representative"]
        frames = [calls_by[m] for m in [primary] + [m for m in calls_by if m != primary] if not calls_by[m].empty]
        if frames:
            allc = pd.concat(frames, ignore_index=True)
            extra = [c for c in ("card_plasmid_associated", "candidate_hosts", "rgi_mapped_reads", "rgi_best_ref",
                                 "rgi_gene_coverage", "rgi_gene_read_pairs", "rgi_kmer_hosts", "rgi_host_check")
                     if c in allc.columns]
            allc["_m"] = (allc["method"] != primary).astype(int)  # the primary method's calls first
            allc = with_meta(allc, samples, meta_cols, order, ["_m", "tier", "gene"]).drop(columns="_m")
            tables["arg_long"] = (allc[lead + extra + ["tier_note", "mutation_data"]], False)
        # the CARD methods' comparison: the samples_qc counts, the tier 1 table and the Attention list (ARGs-OAP
        # is compared with them on the comparison page and tables only)
        if len(calls_by) > 1:
            comp, overlap, gene_sets = compare_methods(calls_by, rgi_all, methods_ran)
            if not comp.empty:
                common = set.intersection(*[set(v) for v in methods_ran.values()])
                for m in calls_by:
                    n = comp[comp[f"detected_{m}"]].groupby("sample")["gene"].nunique()
                    samples[f"n_genes_{m}"] = n.reindex(order).fillna(0).astype(int)
                both = comp[comp[[f"detected_{m}" for m in calls_by]].all(axis=1)]
                samples["n_genes_all_methods"] = both.groupby("sample")["gene"].nunique().reindex(order).fillna(0).astype(int)
                outside = [s for s in order if s not in common]
                samples.loc[outside, [f"n_genes_{m}" for m in calls_by] + ["n_genes_all_methods"]] = np.nan
                summary["n_tier1_genes_all_methods"] = int(both.loc[both["tier"] == 1, "gene"].nunique())
                comparison = {"comp": comp, "overlap": overlap, "gene_sets": gene_sets, "common": common,
                              "methods": [m for m in ("kmarvel", "rgi") if m in calls_by]}
                comparison_all = comparison
        # ARGs-OAP's CARD genes (argNorm, >= --args-oap-min-hits strong hits) beside them, on the samples the CARD
        # methods ran on; NA_not_run where ARGs-OAP did not run
        if an_sarg is not None and an_catalog is not None:
            cmp_calls = {**calls_by, "args_oap": sarg_calls(an_sarg, args.args_oap_min_hits)}
            cmp_ran = {**methods_ran, "args_oap": an_sran}
            comp, overlap, gene_sets = compare_methods(cmp_calls, rgi_all, cmp_ran)
            if not comp.empty:
                common = set.intersection(*[set(v) for v in methods_ran.values()])
                n = comp[comp["detected_args_oap"]].groupby("sample")["gene"].nunique()
                n = n.reindex(order).fillna(0).astype("Int64")
                n[[s for s in order if s not in common or s not in an_sran]] = pd.NA  # blank: not compared
                samples["n_genes_args_oap"] = n
                comparison_all = {"comp": comp, "overlap": overlap, "gene_sets": gene_sets, "common": common,
                                  "methods": [m for m in ("kmarvel", "rgi", "args_oap") if m in cmp_calls]}
        if comparison_all is not None:
            comp = comparison_all["comp"]
            out = comp
            if "detected_args_oap" in comp:
                out = comp.copy()
                gone = ~out["sample"].isin(an_sran)
                out["detected_args_oap"] = out["detected_args_oap"].astype(object)
                out.loc[gone, "detected_args_oap"] = NA_NOT_RUN
                out["args_oap_read_hits"] = out["args_oap_read_hits"].astype("Int64")  # blank where not detected
            tables["arg_method_comparison"] = (with_meta(out, samples, meta_cols, order, ["tier", "gene"]), False)
            comparison_all["table"] = out  # the report shows the table as written (NA_not_run, integer hits)
            tables["arg_method_overlap"] = (comparison_all["overlap"], False)
            fig_method_upset(figs, comp, comparison_all["gene_sets"], comparison_all["methods"])
            fig_method_by_category(figs, comp, comparison_all["methods"])

    # ---- ARGs-OAP (SARG): its own tables in SARG's terms (the CARD view of its hits is arg_sarg_card)
    table_units = {}
    sarg_ctx = None
    sarg_ran = set().union(*[b["sarg_ran"] for b in batches])
    if sarg_ran:
        cells = pd.concat([b["sarg_cells"] for b in batches if b["sarg_cells"] is not None])
        sstatus = sarg_status(sample_status(order, sarg_ran, low), cells)
        sarg = pd.concat([b["sarg"] for b in batches if b["sarg"] is not None], ignore_index=True)
        counts = sarg_sample_counts(sarg, cells, order, sstatus)
        for c in counts.columns:
            samples[c] = counts[c]
        sub = sarg.loc[sarg["level"] == "subtype", ["sample", "sarg_type", "sarg_subtype", "read_count",
                                                     "copies_per_cell", "copies_per_16S", "ppm"]]
        tables["arg_sarg_long"] = (with_meta(sub, samples, meta_cols, order, ["sarg_type", "sarg_subtype"]), False)
        for name, df in sarg_tables(sarg, order, sstatus).items():
            tables[name] = (df, True)
        fig_sarg(figs, tables.get("arg_sarg_type_cpc", (None,))[0], fig_cols, fig_groups, low,
                 {s for s in order if sstatus[s] != "ok"})
        sarg_ctx = {"n_samples": len(sarg_ran & set(order)), "n_types": int(sub["sarg_type"].nunique()),
                    "n_subtypes": int(sub["sarg_subtype"].nunique()),
                    "not_normalised": sorted(s for s in order if sstatus[s] == "not_normalised")}

    # ---- argNorm's CARD view of the ARGs-OAP hits: per sample x SARG subtype x ARO
    if an_sarg is not None:
        scard = arg_sarg_card_table(an_sarg, args.args_oap_min_hits)
        if scard is not None:
            tables["arg_sarg_card"] = (with_meta(scard, samples, meta_cols, order,
                                                 ["sarg_type", "sarg_subtype", "aro_id"]), False)

    # ---- alpha diversity and ARG sequencing depth (roadmap Phase 34e): per sample, from the frames above; the
    # tables are new, samples_qc takes nothing from them
    depth_rows, depth_ran = {}, {}
    if "kmarvel" in methods_ran:
        depth_rows["kmarvel"], depth_ran["kmarvel"] = summary_depth.kmarvel_rows(calls_by["kmarvel"]), kran
    if "rgi" in methods_ran:
        depth_rows["rgi"], depth_ran["rgi"] = summary_depth.rgi_rows(rgi_all, args.rgi_min_coverage), rgi_ran
    if an_sran:
        hit_parts = [b["an_sarg"] for b in batches if b["an_sarg"] is not None and not b["an_sarg"].empty]
        depth_rows["args_oap"] = summary_depth.args_oap_rows(
            pd.concat(hit_parts, ignore_index=True) if hit_parts else None, args.args_oap_min_hits)
        depth_ran["args_oap"] = an_sran
    arg_div, arg_depth, arg_curves = summary_depth.arg_depth(
        depth_rows, depth_ran, order,
        samples["clean_pairs"].to_dict() if "clean_pairs" in samples else {},
        samples["mean_read_length"].to_dict() if "mean_read_length" in samples else {},
        args.rgi_min_coverage, args.kmarvel_min_coverage, args.args_oap_min_hits)
    summary["args_oap_ran"] = bool(sarg_ran)
    if sarg_ran and "arg_richness_args_oap" not in arg_depth:
        # ARGs-OAP ran and no results directory has an argNorm table (its samples found no SARG hit, or the directory
        # was made before argNorm): its columns are there, blank, never 0 (roadmap Phase 38a, RW2)
        arg_depth["arg_richness_args_oap"] = pd.Series(pd.NA, index=arg_depth.index, dtype="Int64")
        arg_depth["arg_saturation_args_oap"] = np.nan
        arg_depth["arg_detection_reads_args_oap"] = np.nan
    div = pd.concat([d for d in diversity_parts + [arg_div] if not d.empty], ignore_index=True) \
        if any(not d.empty for d in diversity_parts + [arg_div]) else None
    depth_tables = {}
    if div is not None:
        div["_k"] = (div["kind"] != "taxonomy").astype(int)  # taxonomy first, then the ARG methods; sources as added
        div["_s"] = pd.factorize(div["source"])[0]
        div = div.rename(columns=summary_depth.DIVERSITY_PUBLIC)
        depth_tables["diversity"] = (with_meta(div, samples, meta_cols, order, ["_k", "_s"])
                                     .drop(columns=["_k", "_s"]), False)
    if depth_ran or npar is not None or sarg_ran:
        dcols = [c for c in ("clean_pairs", "nonpareil_coverage", "nonpareil_diversity", "nonpareil_depth_95pct")
                 if c in samples.columns]
        sdepth = whole_counts(samples.loc[order, ["batch"] + meta_cols + dcols].join(arg_depth))
        depth_tables["sequencing_depth"] = (sdepth.reset_index(), False)
    if depth_ran:
        depth_tables["arg_rarefaction"] = (with_meta(arg_curves.rename(columns=summary_depth.RAREFACTION_PUBLIC),
                                                     samples, meta_cols, order, []), False)
        low_sat = summary_depth.low_saturation(arg_depth, args.min_arg_saturation)
        summary["arg_depth"] = {"methods": [m for m in summary_depth.METHODS if m in depth_ran],
                                "threshold": args.min_arg_saturation, "low": low_sat,
                                "flag_methods": list(summary_depth.FLAG_METHODS),
                                "kmarvel_min_coverage": args.kmarvel_min_coverage}

    # ---- contig-level ARGs on geNomad's plasmids, viruses and proviruses (per assembly: a co-assembly is one
    # row set, not a sample)
    integ = contig_integrons_table([(b["label"], b["integrons"]) for b in batches])
    if integ is not None:
        tables["contig_integrons"] = (integ, False)
    ise = arg_contig_is_elements_table([(b["label"], b["is_elements"]) for b in batches])
    if ise is not None:
        tables["arg_contig_is_elements"] = (ise, False)
    mobile = contig_mobile_table([(b["label"], b["contig_args"]) for b in batches])
    if mobile is not None:
        tables["arg_contig_mobile"] = (mobile, False)

    # ---- metal / biocide resistance genes on the contigs (roadmap Phase 36b, MR3): tables of their own, from the
    # stage's own report; nothing here feeds an ARG table, tier or count
    mb_parts = [(b["label"], b["metal_biocide"]) for b in batches]
    mb_contig = metal_biocide_contig_table(mb_parts)
    # results directories that ran the contig stage without the tool behind a context column
    mb_missing = {c: [label for label, d in mb_parts if d is not None and c not in d[0].columns]
                  for c in ("bin", "mobile_class", "integron_id", "is_distance_bp")}
    if mb_contig is not None:
        tables["metal_biocide_contig"] = (mb_contig, False)
        tables["metal_biocide_cooccurrence"] = (metal_biocide_cooccurrence_table(mb_contig), False)
        tables["metal_biocide_contig_identity"] = (metal_biocide_identity_table(mb_parts), False)
        fig_metal_biocide_contigs(figs, mb_contig)

    # ---- metal / biocide resistance genes in the reads (roadmap Phase 36c, MR2): ARGs-OAP on PanRes's metal /
    # biocide proteins, from the stage's own report. Its own long table and class totals in samples_qc; nothing in
    # the ARG tables, the method comparison, the tiers, the depth tables or Attention
    mb_reads = metal_biocide_read_tables([(b["label"], b["metal_biocide_reads"]) for b in batches], order)
    if mb_reads is not None:
        tables["metal_biocide_read_long"] = (mb_reads[0], False)
        for c in mb_reads[1].columns:
            samples[c] = mb_reads[1][c]
        # hatched: the stage did not run on the sample or ARGs-OAP could not normalise it (no_hit is "not detected")
        fig_metal_biocide_reads(figs, mb_reads[0], fig_cols, fig_groups, low,
                                {s for s in order if mb_reads[1].at[s, READ_STATUS_COLUMN] not in ("ok", "no_hit")})

    # ---- read-level functional profile and MicrobeCensus
    func = merge_read_functional([b["func"] for b in batches])
    mc_parts = [b["mc"] for b in batches if not b["mc"].empty]
    mc = pd.concat(mc_parts, ignore_index=True) if mc_parts else None
    func_ctx = None
    fcols = function_sample_columns(func, mc, order)
    for c in fcols.columns:
        samples[c] = fcols[c]
    if func is not None:
        fstatus = sample_status(order, func["ran"], low)
        ftables = function_tables(func, order, fstatus)
        tables["function_read_long"] = (with_meta(function_long(func), samples, meta_cols, order,
                                                  ["ontology", "accession"]), False)
        for ont, (mat, unit) in ftables.items():
            tables[f"function_read_{ont}"] = (mat, True)
            table_units[f"function_read_{ont}"] = unit
        cog, cog_unit = cog_matrix(ftables, order)
        if cog is not None:
            fig_cog(figs, cog, cog_unit, fig_cols, fig_groups, low,
                    {s for s in order if fstatus[s] != "ok" or cog[s].isna().all()}, func["backend"])
        func_ctx = {"backend": func["backend"], "ontologies": sorted(ftables),
                    "unit": next(iter(ftables.values()))[1] if ftables else "",
                    "n_samples": len(func["ran"] & set(order))}

    # ---- ARG RPKM per genome equivalent (RPKG), when MicrobeCensus ran
    if "mc_genome_equivalents" in samples and samples["mc_genome_equivalents"].notna().any() \
            and "clean_pairs" in samples:
        rpkm = {n: tables[n][0] for n in ("arg_gene_rpkm", "arg_family_rpkm", "arg_drug_class_rpkm") if n in tables}
        for name, mat in rpkg_tables(rpkm, samples["clean_pairs"], samples["mc_genome_equivalents"], order).items():
            tables[name] = (mat, tables[name.replace("_rpkg", "_rpkm")][1])

    # ---- assembly: contig statistics, reads on contigs and genes (featureCounts)
    asm_parts = [(b["label"], b["assembly"]) for b in batches]
    astats = assembly_stats_table(asm_parts)
    if astats is not None:
        tables["assembly_stats"] = (astats, False)
        summary["empty_assemblies"] = empty_assemblies(astats, asm_parts, batches)
        use = read_use_frame(asm_parts, {b["label"]: sorted(b["samples"]) for b in batches})
        if use is not None:
            tables["assembly_read_use"] = (with_meta(use, samples, meta_cols, order, []), False)
            num = pd.to_numeric(use.set_index("sample")["pct_reads_on_genes"], errors="coerce")
            samples["pct_reads_on_genes"] = num.reindex(samples.index)

    # ---- MAGs: CheckM2, MIMAG tier, GTDB-Tk, Bakta; depth per sample
    mag_parts = [(b["label"], b["mags"]) for b in batches]
    # n_metal_genes / n_biocide_genes only when --metal_biocide_mags ran (roadmap Phase 36d, MR4)
    mb_mag_parts = [(b["label"], b["metal_biocide_mags"]) for b in batches]
    mags = add_mag_gene_counts(mags_table(mag_parts), mb_mag_parts)
    if mags is not None:
        tables["mags"] = (mags, False)
        fig_mag_quality(figs, mags)
        mc_bases = (mc.drop_duplicates("sample").set_index("sample")["mc_total_bases"] if mc is not None
                    else pd.Series(dtype=float))
        bases = {}
        for smp in order:
            b_ = mc_bases.get(smp, np.nan)
            if pd.isna(b_) and {"clean_pairs", "mean_read_length"} <= set(samples.columns):
                b_ = samples.at[smp, "clean_pairs"] * 2 * samples.at[smp, "mean_read_length"]
            bases[smp] = b_
        ab = mag_abundance_frame(mag_parts, {b["label"]: b["contig_table"] for b in batches}, bases)
        if ab is not None:
            # the sample's batch is the MAG's: with_meta adds it back
            ab = with_meta(ab.drop(columns="batch"), samples, meta_cols, order, ["assembly", "bin"])
            lead = ["assembly", "batch", "bin", "sample"]
            tables["mag_abundance"] = (ab[lead + [c for c in ab.columns if c not in lead]], False)
            fig_mag_abundance(figs, tables["mag_abundance"][0], mags, fig_cols, fig_groups, low)

    # ---- run-level MAG clusters (--dereplicate_mags) and their abundance per sample: per batch, each batch's
    # clusters cover its own samples only
    derep_parts = [(b["label"], b["derep"]) for b in batches]
    mclusters = mag_clusters_table(derep_parts)
    if mclusters is not None:
        tables["mag_clusters"] = (mclusters, False)
        cab = mag_cluster_abundance_frame(derep_parts)
        if cab is not None:
            cab = with_meta(cab.drop(columns="batch"), samples, meta_cols, order, ["cluster"])
            lead = ["cluster", "batch", "assembly", "bin", "sample"]
            tables["mag_cluster_abundance"] = (cab[lead + [c for c in cab.columns if c not in lead]], False)

    # ---- metal / biocide resistance genes per MAG (roadmap Phase 36d, MR4): the stage's own table, with the
    # MAG's tier and GTDB-Tk ranks from mags and its cluster when dereplicated. Only when the stage ran: the contig
    # table's bin column alone (a run with --contig_tax_and_arg) gives no MAG table
    mb_mags = metal_biocide_mags_table(mb_mag_parts, mags, mclusters)
    if mb_mags is not None:
        tables["metal_biocide_mags"] = (mb_mags, False)

    # ---- contig ARGs with their taxon and bin (linkage), and their abundance per sample
    clong = arg_contig_long_table([(b["label"], b["contig_args"]) for b in batches], mags)
    if clong is not None:
        tables["arg_contig_long"] = (clong, False)
        tables["arg_contig_hosts"] = (arg_contig_hosts_table(clong), False)
        fig_arg_contig_hosts(figs, tables["arg_contig_hosts"][0])
    abund = [b["arg_abund"].assign(batch=b["label"]) for b in batches if b["arg_abund"] is not None]
    if abund:
        abund = pd.concat(abund, ignore_index=True).drop(columns="batch")
        tables["arg_contig_abundance"] = (with_meta(abund, samples, meta_cols, order, ["arg_class", "arg_gene",
                                                                                       "gene_id"]), False)

    # ---- bin-level ARG clusters
    known = {b["label"]: set(b["samples"]) | ({"coassembly"} | (set(b["mags"]["mags"]["assembly"])
                                                               if b["mags"] is not None else set()))
             for b in batches}
    mlong = arg_mag_long_table([(b["label"], b["clusters"], known[b["label"]]) for b in batches])
    if mlong is not None:
        tables["arg_mag_long"] = (mlong, False)
        tables["arg_cluster_sharing"] = (arg_cluster_sharing_table(mlong), False)

    # ---- argNorm's CARD view of every DeepARG contig hit, with its bin (from the contig table, else from the bin
    # ARG clusters: the bin hits are rows of the same DeepARG table)
    if an_deep:
        parts = []
        for b in batches:
            ca = b["contig_args"]
            cbin = ({(a, c): x for a, c, x in zip(ca["Sample"], ca["contig_name"], ca["bin"]) if x}
                    if ca is not None and "bin" in ca else {})
            mb = mlong[mlong["batch"] == b["label"]] if mlong is not None else None
            gbin = {(a, g): x for a, g, x in zip(mb["assembly"], mb["gene_id"], mb["bin"])} if mb is not None else {}
            parts.append((b["label"], an_deep.get(b["label"]), cbin, gbin))
        dcard = arg_deeparg_card_table(parts)
        if dcard is not None:
            tables["arg_deeparg_card"] = (sort_natural(dcard, ["batch", "assembly", "contig", "gene_id"]), False)

    # ---- AMRFinderPlus on the contigs (roadmap Phase 32b, CT1): its AMR genes with argNorm's CARD view, and the
    # genes each of the two contig ARG tools finds
    amr = arg_contig_amrfinderplus_table([(b["label"], b["contig_table"], an_amr.get(b["label"])) for b in batches])
    if amr is not None:
        tables["arg_contig_amrfinderplus"] = (sort_natural(amr, ["batch", "assembly", "contig", "gene_id"]), False)

    # ---- RGI on the contig genes (roadmap Phase 34b, CT4): its hits with the gene key and tier of the read-level
    # calls. Its rows follow the other methods' tiers and never set one of theirs
    rgi_contig = None
    if any(has_rgi_contig(b["contig_table"]) for b in batches):
        rc_snps = load_snps(args.kmarvel_db)
        rc_families = card_families(args.kmarvel_db, *[(b["contig_table"], "rgi_aro_name", "rgi_gene_family")
                                                       for b in batches if has_rgi_contig(b["contig_table"])])
        rc_rules = load_rules(args.arg_priority)
        rc_hits = {b["label"]: rgi_contig_hits(b["contig_table"], rc_families, rc_rules, rc_snps) for b in batches}
        follow_tiers([h for h in rc_hits.values() if h is not None],
                     tier_leaders + [an_sarg, *an_deep.values(), *an_amr.values()])
        rgi_contig = arg_contig_rgi_table([(b["label"], b["contig_table"], rc_hits[b["label"]]) for b in batches])
        if rgi_contig is not None:
            tables["arg_contig_rgi"] = (sort_natural(rgi_contig, ["batch", "assembly", "contig", "gene_id"]), False)
    if amr is not None or rgi_contig is not None:
        overlap = arg_contig_method_overlap_table([(b["label"], b["contig_table"]) for b in batches])
        if overlap is not None:
            tables["arg_contig_method_overlap"] = (sort_natural(overlap, ["batch", "assembly", "found_by"]), False)

    # ---- contig-level functional profile (never merged with the read-level one)
    cfunc = merge_contig_functional([b["cfunc"] for b in batches])
    cfunc_ctx = None
    if cfunc is not None:
        cstatus = sample_status(order, cfunc["ran"], low)
        tables["function_contig_long"] = (with_meta(contig_function_long(cfunc), samples, meta_cols, order,
                                                    ["backend", "ontology", "accession"]), False)
        ctables = contig_function_tables(cfunc, order, cstatus)
        for ont, (mat, unit) in ctables.items():
            tables[f"function_contig_{ont}"] = (mat, True)
            table_units[f"function_contig_{ont}"] = unit
        ccols = contig_function_sample_columns(cfunc, order)
        for c in ccols.columns:
            samples[c] = ccols[c]
        ccog, ccog_unit = cog_matrix(ctables, order)
        if ccog is not None:
            fig_cog(figs, ccog, ccog_unit, fig_cols, fig_groups, low,
                    {s for s in order if cstatus[s] != "ok" or ccog[s].isna().all()}, "eggNOG-mapper",
                    key="function_contig_cog_heatmap", section="contig_functional", level="contig")
        cfunc_ctx = {"ontologies": sorted(ctables), "unit": next(iter(ctables.values()))[1] if ctables else "",
                     "n_samples": len(cfunc["ran"] & set(order))}

    prim_arg = None
    if methods_ran:
        prim_arg = calls_by[primary]
    tier1_view = None
    if prim_arg is not None and not prim_arg.empty:
        tier1_view = tier1_table(calls_by[primary], comparison, primary)
    # the other methods' tier 1 calls where the primary method did not run (merged results directories): on the
    # ARG page's tier 1 table and a card of their own
    others_t1 = other_tier1(calls_by, comparison, primary) if methods_ran else None
    if others_t1 is not None:
        tier1_view = (others_t1 if tier1_view is None or tier1_view.empty
                      else pd.concat([tier1_view, others_t1], ignore_index=True))
        summary["n_tier1_other"] = int(others_t1["sample"].nunique())
        summary["tier1_other_methods"] = " / ".join(METHOD_LABELS.get(m, m) for m in sorted(set(others_t1["method"])))
    summary["attention_samples"] = []
    summary["attention"] = attention_flags(tier1_view, comparison, summary["low_depth_samples"], calls_by,
                                           summary.get("low_coverage_samples", ()), args.min_nonpareil_coverage,
                                           summary.get("empty_assemblies", ()),
                                           summary.get("taxonomy_dropped", ()), summary.get("arg_depth"),
                                           named=summary["attention_samples"],
                                           dropped_samples=[s for s in order if s in dropped_samples])

    qc_lead = ["batch"] + meta_cols
    qc = whole_counts(samples[qc_lead + [c for c in samples.columns if c not in qc_lead]].copy())
    tables = {"samples_qc": (qc.reset_index(), False), **depth_tables, **tables}
    # mOTUs as the primary profiler: its classified fraction is a share of marker-gene inserts, so the read
    # fate has no '% classified' panel (owner decision 2026-12-13)
    fig_qc(figs, samples, fig_cols, fig_groups, low, args.min_clean_pairs, depth_marks,
           show_classified=not summary.get("motus", {}).get("primary", False))
    if npar is not None:
        fig_nonpareil(figs, npar, fig_cols, fig_groups, low, args.min_nonpareil_coverage)
    if depth_ran:
        fig_arg_rarefaction(figs, arg_curves, arg_depth, summary["arg_depth"]["methods"], fig_cols, fig_groups, low,
                            args.min_arg_saturation, summary_depth.FLAG_METHODS)

    write_tables(outdir, tables)
    if not args.no_excel:
        write_excel(outdir, tables, args.group_by, table_units)
    missing_docs = undocumented_columns(tables, meta_cols, order, args.group_by)
    if missing_docs:
        warn("columns without documentation (summary_docs.TABLE_DOCS): "
             + ", ".join(f"{t}.{c}" for t, c in missing_docs[:20]))
    # no local paths (the summary folder is shared): batches by label, input files by name (resolved, so a file
    # the pipeline staged under another name shows its own: kmarvel_db -> card_v4.0.1)
    versions = "\n".join(f"# {b['label']}\n{b['versions']}" for b in batches if b["versions"])
    inputs = [f"--results: {', '.join(b['label'] for b in batches)}"]
    file_flags = {"metadata", "kmarvel-db", "card-prevalence", "arg-priority", "watchlist"}
    for flag, val in (("metadata", args.metadata), ("group-by", args.group_by), ("order-by", args.order_by),
                      ("kmarvel-db", args.kmarvel_db), ("card-prevalence", args.card_prevalence),
                      ("arg-priority", args.arg_priority), ("watchlist", args.watchlist),
                      ("min-clean-pairs", args.min_clean_pairs), ("rgi-min-coverage", args.rgi_min_coverage),
                      ("arg-primary", args.arg_primary), ("depth-marks", args.depth_marks),
                      ("taxa-per-sample", args.taxa_per_sample),
                      # listed only when Nonpareil ran, the only stage it applies to
                      ("min-nonpareil-coverage", args.min_nonpareil_coverage if npar is not None else None),
                      # listed only with a read-level ARG method, the stages they apply to
                      ("min-arg-saturation", args.min_arg_saturation if depth_ran else None),
                      ("kmarvel-min-coverage", args.kmarvel_min_coverage if "kmarvel" in depth_ran else None)):
        if val is not None and val != "":  # a 0 cutoff is a setting too
            inputs.append(f"--{flag} {Path(val).resolve().name if flag in file_flags else val}")
    stage_by_batch = {b["label"]: stage_status(b["processes"], b["found"]) for b in batches}
    for b in batches:
        for st, status in stage_by_batch[b["label"]]:
            if status == "ran, no table found":
                warn(f"{b['root']}: {st['title']} ran (software_versions.yml) but its table is not in the results "
                     "directory")
    versions_table = []
    for b in batches:
        for proc, tools in sorted(b["processes"].items()):
            for tool, ver in tools.items():
                row = [proc, tool, ver] if len(batches) == 1 else [f"{b['label']}: {proc}", tool, ver]
                versions_table.append(row)
    ctx = {
        "figures": figs, "tables": tables, "summary": summary, "versions": versions, "inputs": inputs,
        "min_pairs": args.min_clean_pairs, "meta_cols": meta_cols, "key_meta": key_meta,
        "group_by": args.group_by, "comparison": comparison_all, "tier1_view": tier1_view,
        "rgi_min_coverage": args.rgi_min_coverage, "args_oap_min_hits": args.args_oap_min_hits,
        # ARGs-OAP in the method comparison, and argNorm's hits with CARD metadata (gene family, tier)
        "args_oap_compared": bool(comparison_all and "args_oap" in comparison_all["methods"]),
        "argnorm_card": an_catalog is not None, "watchlist": watch, "watchlist_path": Path(args.watchlist).name if args.watchlist else "",
        "arg_priority": args.arg_priority, "arg_priority_name": Path(args.arg_priority).name,
        "sarg": sarg_ctx, "functional": func_ctx, "contig_functional": cfunc_ctx, "table_units": table_units,
        "title": args.title,
        "stage_status": stage_by_batch, "versions_table": versions_table, "batches": batches, "order": order,
        # the stages found in some batch, co-assembly groups (a batch's groups are its own) and BBNorm
        "stages_found": set().union(*(b["found"] for b in batches)),
        "n_coassembly_groups": len({(b["label"], g) for b in batches if b["assembly"] is not None
                                    for g in b["assembly"]["groups"].values()}),
        "bbnorm": any("bbnorm" in b["found"] for b in batches),
        # merged results directories: a stage that ran in only some of those that have the stage it belongs to
        "metal_biocide_missing": mb_missing,
        "partial": {
            "qc": any(b["reads"] is not None and "qc" not in b["found"] for b in batches),
            "bbnorm": any(b["assembly"] is not None and "bbnorm" not in b["found"] for b in batches),
            "groups": any(b["assembly"] is not None and not b["assembly"]["groups"] for b in batches),
            "multisample": any(b["mags"] is not None and "multisample" not in b["found"] for b in batches),
            "gunc": any(b["mags"] is not None and "gunc" not in b["found"] for b in batches),
            "genomad": any("contig_arg" in b["found"] and "genomad" not in b["found"] for b in batches),
            "checkv": any("genomad" in b["found"] and "checkv" not in b["found"] for b in batches),
            "amrfinderplus": any("contig_arg" in b["found"] and "amrfinderplus" not in b["found"] for b in batches),
            "rgi_contig": any("contig_arg" in b["found"] and "rgi_contig" not in b["found"] for b in batches),
            "integronfinder": any((b["assembly"] is not None or "contig_arg" in b["found"])
                                  and "integronfinder" not in b["found"] for b in batches),
            "isescan": any((b["assembly"] is not None or "contig_arg" in b["found"])
                           and "isescan" not in b["found"] for b in batches),
            "metal_biocide_contigs": any((b["assembly"] is not None or "contig_arg" in b["found"])
                                         and "metal_biocide_contigs" not in b["found"] for b in batches),
            "metal_biocide_reads": any("metal_biocide_reads" not in b["found"] for b in batches),
            "metal_biocide_mags": any(b["mags"] is not None and "metal_biocide_mags" not in b["found"]
                                      for b in batches),
        },
    }
    ctx["method_notes"], arg_notes = method_notes(ctx)
    ctx["stage_method_notes"] = [n for n in ctx["method_notes"] if n not in arg_notes]
    model = summary_report.build(ctx, args.report_assets)
    pdf = None if args.no_pdf else write_pdf(outdir, model, args.report_assets, figs.dir)
    ctx["pdf_written"] = model["run"]["pdf"] = pdf is not None
    # an earlier run's files in a reused output directory would not match these tables (README.docx is retired)
    for stale in ([] if pdf else [outdir / "results_summary.pdf"]) + [outdir / "README.docx"]:
        if stale.exists():
            stale.unlink()
    write_site(outdir, model, args.report_assets)
    write_docs(outdir, ctx)
    print(f"{len(order)} samples; {len(tables)} tables, {len(figs.records)} figures written to {outdir}")


if __name__ == "__main__":
    main()
