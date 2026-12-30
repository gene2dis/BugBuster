#!/usr/bin/env python3
"""The contigs of an assembly that carry an ARG gene, for ISEScan (roadmap Phase 32b, CT3).

ISEScan on a whole assembly costs about 26 h per Gbp at 8 CPUs (Phase 32a); the contig report and the summary use
only the distance from an ARG gene to the nearest IS element on the same contig, so ISEScan runs on the contigs
with an ARG gene: a DeepARG hit (its read_id is the Pyrodigal gene <contig>_<n>) or an AMRFinderPlus AMR row (its
Contig id; the gene's contig when that is NA). Phase 32a: 7-8 % of the bases, the same IS elements on them.

Usage: arg_contig_subset.py <contigs FASTA[.gz]> <output FASTA> [--deeparg <mapping.ARG>] [--amrfinderplus <tsv>]
"""

import argparse
import csv
import gzip
import sys


def open_text(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def deeparg_contigs(path):
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return set()
        if "read_id" not in reader.fieldnames:
            sys.exit(f"ERROR: {path} is not a DeepARG mapping table (no read_id column)")
        return {r["read_id"].rsplit("_", 1)[0] for r in reader if r["read_id"]}


def amrfinderplus_contigs(path):
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return set()
        missing = {"Protein id", "Contig id", "Type"} - set(reader.fieldnames)
        if missing:
            sys.exit(f"ERROR: {path} is not an AMRFinderPlus table (no {', '.join(sorted(missing))})")
        out = set()
        for r in reader:
            if r["Type"] != "AMR":
                continue
            contig = r["Contig id"]
            if contig in ("", "NA"):
                contig = r["Protein id"].rsplit("_", 1)[0]
            out.add(contig)
        return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("contigs")
    ap.add_argument("output")
    ap.add_argument("--deeparg", action="append", default=[])
    ap.add_argument("--amrfinderplus", action="append", default=[])
    a = ap.parse_args()
    if not a.deeparg and not a.amrfinderplus:
        sys.exit("ERROR: no ARG table (--deeparg or --amrfinderplus)")
    wanted = set()
    for p in a.deeparg:
        wanted |= deeparg_contigs(p)
    for p in a.amrfinderplus:
        wanted |= amrfinderplus_contigs(p)
    kept, bases, keep = 0, 0, False
    with open_text(a.contigs) as fh, open(a.output, "w") as out:
        for line in fh:
            if line.startswith(">"):
                keep = line[1:].split()[0] in wanted if line[1:].strip() else False
                kept += keep
            elif keep:
                bases += len(line.strip())
            if keep:
                out.write(line)
    print(f"{kept} of the contigs carry an ARG gene ({len(wanted)} named by the ARG tables), {bases} bp")


if __name__ == "__main__":
    main()
