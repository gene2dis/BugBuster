#!/usr/bin/env python3
"""The contigs of an assembly that carry an ARG gene or a metal / biocide resistance gene, for ISEScan (roadmap
Phase 36b, MR3).

With --metal_biocide_contigs and --isescan_prediction this replaces arg_contig_subset.py, which a run without the
flag keeps using unchanged (so -resume finds its ARG_CONTIG_SUBSET and ISEScan tasks cached). The ARG-bearing
contigs are chosen by that script's own readers; the contigs with a metal / biocide gene (--metal-biocide
<assembly>.metal_biocide_genes.tsv, its contig_name column) join the set, and --reasons writes why each contig was
chosen (contig, arg, metal_biocide; 1 or 0), so the summary can count the IS elements of the ARG-bearing contigs
alone.

Usage: isescan_contig_subset.py <contigs FASTA[.gz]> <output FASTA> --metal-biocide <genes.tsv> --reasons <tsv>
                                [--deeparg <mapping.ARG>] [--amrfinderplus <tsv>]
"""

import argparse
import csv
import sys

# write no __pycache__ into the pipeline's bin/
sys.dont_write_bytecode = True
from arg_contig_subset import amrfinderplus_contigs, deeparg_contigs, open_text  # noqa: E402


def metal_biocide_contigs(path):
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return set()
        if "contig_name" not in reader.fieldnames:
            sys.exit(f"ERROR: {path} is not a metal / biocide genes table (no contig_name column)")
        return {r["contig_name"] for r in reader if r["contig_name"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("contigs")
    ap.add_argument("output")
    ap.add_argument("--deeparg", action="append", default=[])
    ap.add_argument("--amrfinderplus", action="append", default=[])
    ap.add_argument("--metal-biocide", action="append", default=[], required=True)
    ap.add_argument("--reasons", required=True)
    a = ap.parse_args()
    if not a.deeparg and not a.amrfinderplus:
        sys.exit("ERROR: no ARG table (--deeparg or --amrfinderplus)")
    arg, metal = set(), set()
    for p in a.deeparg:
        arg |= deeparg_contigs(p)
    for p in a.amrfinderplus:
        arg |= amrfinderplus_contigs(p)
    for p in a.metal_biocide:
        metal |= metal_biocide_contigs(p)
    wanted = arg | metal
    chosen = []
    kept, bases, keep = 0, 0, False
    with open_text(a.contigs) as fh, open(a.output, "w") as out:
        for line in fh:
            if line.startswith(">"):
                keep = line[1:].split()[0] in wanted if line[1:].strip() else False
                kept += keep
                if keep:
                    chosen.append(line[1:].split()[0])
            elif keep:
                bases += len(line.strip())
            if keep:
                out.write(line)
    with open(a.reasons, "w") as out:
        out.write("contig\targ\tmetal_biocide\n")
        for name in chosen:
            out.write(f"{name}\t{int(name in arg)}\t{int(name in metal)}\n")
    print(f"{kept} of the contigs carry an ARG or a metal / biocide gene ({len(arg)} named by the ARG tables, "
          f"{len(metal)} by the metal / biocide table), {bases} bp")


if __name__ == "__main__":
    main()
