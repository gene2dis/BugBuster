#!/usr/bin/env python3
"""Mag_metal_biocide_genes.tsv and Mag_metal_biocide_counts.tsv: the metal / biocide resistance genes of the
refined bins (--metal_biocide_mags; roadmap Phase 36d, MR4).

No search: the rows of Contig_metal_biocide_genes.tsv (METAL_BIOCIDE_CONTIG_REPORT) whose contig is in a bin, by
that table's bin column (BIN_CONTIG_LABELS: the bin's FASTA name without .fa, GTDB-Tk's user_genome and CheckM2's
Name). A gene on an unbinned contig is in neither table.

  Mag_metal_biocide_genes.tsv   one row per bin and gene: Sample (the assembly), bin, then the contig table's
                                columns in its order (the context columns of the tools that ran included)
  Mag_metal_biocide_counts.tsv  one row per bin with a gene: Sample, bin, genes, metal_genes, biocide_genes. A
                                metal+biocide gene counts in both classes, so the two can add up to more than genes

Both are header-only when no gene is in a bin, and also when the contig table has no bin column (no assembly gave
a bin set, so no contig-to-bin table reached the contig report): a warning says so.
"""
import os
import sys

import pandas as pd

INPUT = "Contig_metal_biocide_genes.tsv"
GENES_OUT = "Mag_metal_biocide_genes.tsv"
COUNTS_OUT = "Mag_metal_biocide_counts.tsv"
FIRST = ["Sample", "bin"]
COUNT_COLUMNS = ["Sample", "bin", "genes", "metal_genes", "biocide_genes"]


def die(message):
    sys.exit(f"ERROR: {message}")


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else INPUT
    if not os.path.exists(path):
        die(f"no {path}")
    genes = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) if os.path.getsize(path) else None
    if genes is None:
        die(f"{path} is empty (no header)")
    missing = [c for c in ("Sample", "gene", "class") if c not in genes.columns]
    if missing:
        die(f"{path} is not a metal / biocide contig table (lacks {', '.join(missing)})")
    if "bin" not in genes.columns:
        print(f"WARNING: {path} has no bin column (no contig-to-bin table reached the contig report): "
              "no gene is assigned to a bin", file=sys.stderr)
        genes["bin"] = ""

    binned = genes[genes["bin"] != ""]
    binned[FIRST + [c for c in genes.columns if c not in FIRST]].to_csv(GENES_OUT, sep="\t", index=False)

    rows = []
    for (sample, bin_name), g in binned.groupby(FIRST, sort=True):
        classes = g["class"].str.split("+")
        rows.append([sample, bin_name, len(g), int(classes.map(lambda c: "metal" in c).sum()),
                     int(classes.map(lambda c: "biocide" in c).sum())])
    pd.DataFrame(rows, columns=COUNT_COLUMNS).to_csv(COUNTS_OUT, sep="\t", index=False)


if __name__ == "__main__":
    main()
