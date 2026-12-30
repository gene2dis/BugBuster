#!/usr/bin/env python3
"""
ARG blob plots: one figure per assembly (<assembly>_ARG_blob_plot.pdf/.svg/.png + .csv) of the ARG-carrying
contigs in Contig_tax_and_arg_prediction.tsv: those with a DeepARG hit or an AMRFinderPlus AMR call, the two tools
that define the ARG-bearing contig set (a contig only RGI calls is left out, as from that set; roadmap Phase 34b).

One point per contig (the table has one row per ARG hit): a contig whose DeepARG hits fall in several ARG classes is
'multiple classes', and one with an AMRFinderPlus call and no DeepARG hit is 'AMRFinderPlus call only' (the two
tools name their classes differently, so the colours stay DeepARG's classes). Colour: the 8 DeepARG classes with the
most contigs, the rest as 'other'. Left: GC content against
coverage (log scale), area scaled by contig length. Right: each class's share of the assembly's ARG-carrying
contigs. An assembly without ARG hits gets a figure saying so. Drawn with blobplot.py's layout and the shared
style of figure_style.py.

Python port of ARG_blob_plot.R.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import figure_style as fs  # noqa: E402
from blobplot import blob_figure  # noqa: E402

TOP_CLASSES = 8
MULTI = "multiple classes"
AMR_ONLY = "AMRFinderPlus call only"


def _named(col):
    """Rows whose column holds a value (not blank, not NA)."""
    return col.notna() & (col.astype(str).str.strip() != "")


def contig_classes(rows):
    """One row per ARG-carrying contig (a DeepARG hit or an AMRFinderPlus AMR call; roadmap Phase 38a, RW5, review
    W6-10): its DeepARG class, 'multiple classes', or 'AMRFinderPlus call only'. Without AMRFinderPlus columns the
    DeepARG contigs only, as before."""
    deep = _named(rows["predicted_ARG_class"])
    amr = _named(rows["amrfinderplus_class"]) if "amrfinderplus_class" in rows.columns else pd.Series(False, rows.index)
    if not (deep | amr).any():
        return pd.DataFrame(columns=["contig", "length_bp", "gc", "coverage", "arg_class", "arg_genes"])
    hits = rows[deep | amr]
    out = hits.groupby("contig_name", sort=False).agg(length_bp=("contig_length", "first"), gc=("GC", "first"),
                                                       coverage=("coverage", "first"))

    def joined(frame, col):
        """{contig: sorted distinct values of col} over frame's rows."""
        return frame.groupby("contig_name", sort=False)[col].agg(lambda x: sorted({str(v) for v in x if pd.notna(v)}))

    deep_genes = joined(rows[deep], "ARG_gene").reindex(out.index)
    deep_classes = joined(rows[deep], "predicted_ARG_class").reindex(out.index)
    none = pd.Series([[]] * len(out), index=out.index, dtype=object)
    amr_genes = joined(rows[amr], "amrfinderplus_symbol").reindex(out.index) if amr.any() else none
    amr_classes = joined(rows[amr], "amrfinderplus_class").reindex(out.index) if amr.any() else none
    lists = lambda s: [v if isinstance(v, list) else [] for v in s]  # noqa: E731
    deep_genes, deep_classes, amr_genes, amr_classes = map(lists, (deep_genes, deep_classes, amr_genes, amr_classes))
    # a contig's genes and classes are DeepARG's; AMRFinderPlus's only for a contig DeepARG has no hit on
    out["arg_genes"] = [";".join(d or a) for d, a in zip(deep_genes, amr_genes)]
    out["arg_class"] = [c[0] if len(c) == 1 else MULTI if c else AMR_ONLY for c in deep_classes]
    out["arg_classes"] = [";".join(c or a) for c, a in zip(deep_classes, amr_classes)]
    return out.rename_axis("contig").reset_index()


def main():
    try:
        table = pd.read_csv("Contig_tax_and_arg_prediction.tsv", sep="\t", dtype={"Sample": str}, low_memory=False)
    except FileNotFoundError:
        print("ERROR: Contig_tax_and_arg_prediction.tsv not found", file=sys.stderr)
        sys.exit(1)
    for assembly, rows in table.groupby("Sample", sort=True):
        key = f"{assembly}_ARG_blob_plot"
        data = contig_classes(rows)
        if data.empty:
            fs.placeholder(".", key, f"{assembly}: no ARG-carrying contigs")
            print(f"{key}: no ARG-carrying contigs")
            continue
        counts = data[~data["arg_class"].isin([MULTI, AMR_ONLY])]["arg_class"].value_counts()
        keep = list(counts.sort_index(kind="stable").sort_values(ascending=False, kind="stable").index[:TOP_CLASSES])
        data["group"] = np.where(data["arg_class"].isin(keep + [MULTI, AMR_ONLY]), data["arg_class"], "other")
        order = keep + [g for g in (MULTI, AMR_ONLY, "other") if g in set(data["group"])]
        share = (data["group"].value_counts() / len(data) * 100).to_dict()
        fig = blob_figure(data, order, "ARG class (DeepARG)", "% of ARG-carrying contigs", share)
        fs.save(fig, ".", key, data[["contig", "length_bp", "gc", "coverage", "arg_genes", "arg_classes", "group"]]
                .assign(assembly=assembly))
        print(f"{key}: {len(data)} ARG-carrying contigs, classes shown: {', '.join(order)}")


if __name__ == "__main__":
    main()
