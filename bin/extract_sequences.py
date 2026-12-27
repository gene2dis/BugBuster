#!/usr/bin/env python3
"""ARG proteins of one bin for clustering (ARG_FASTA_FORMATTER).

usage: extract_sequences.py <bin>_proteins.faa <bin>_deep_arg.out.mapping.ARG

Writes the proteins with a DeepARG hit to <bin>_ARGs.faa in the current
directory, in the order of the protein file, one line per sequence, under the
header summary_bin_args.py reads:
  <gene>_from_<bin>_gene_<ARG>_ARG_class_<class>
One record per protein: with several hits the header names the first (owner
decision, roadmap Phase 41a, RX8). MMseqs2 cuts a header at the first space,
so a space in an ARG or class name is written as '_'. Without a hit no file is
written.
"""
import csv
import os
import sys

from Bio import SeqIO

COLUMNS = ("read_id", "ARG", "predicted_ARG-class")


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    proteins, mapping = sys.argv[1:]
    bin_id = os.path.basename(proteins).removesuffix("_proteins.faa")

    hits = {}
    with open(mapping, newline="") as fh:
        table = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = [c.lstrip("#") for c in table.fieldnames or []]
        if not set(COLUMNS) <= set(header):
            sys.exit(f"ERROR: {mapping} lacks {sorted(set(COLUMNS) - set(header))} (not a DeepARG .mapping.ARG file)")
        table.fieldnames = header
        for row in table:  # blank lines are skipped by csv.DictReader
            gene, arg, arg_class = (row[c] or "" for c in COLUMNS)
            hits.setdefault(gene, ("_".join(arg.split()), "_".join(arg_class.split())))
    if not hits:
        return

    with open(f"{bin_id}_ARGs.faa", "w") as out:
        for record in SeqIO.parse(proteins, "fasta"):
            if record.id in hits:
                arg, arg_class = hits[record.id]
                out.write(f">{record.id}_from_{bin_id}_gene_{arg}_ARG_class_{arg_class}\n{record.seq}\n")


if __name__ == "__main__":
    main()
