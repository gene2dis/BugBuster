#!/usr/bin/env python3
"""The metal / biocide resistance genes of one assembly's contigs (roadmap Phase 36b, MR3).

    metal_biocide_genes.py <assembly> <DIAMOND table> <PanRes labels> [--min-identity 90] [--min-coverage 80]

Two sources, joined by Pyrodigal gene id (<contig>_<n>):
  panres         DIAMOND blastp of the Pyrodigal proteins on PanRes's metal / biocide proteins (<DIAMOND table>, with
                 a header): per gene the hit with the highest bit score, kept at identity >= --min-identity and
                 aligned share of the PanRes protein (send - sstart + 1) / slen >= --min-coverage.
  amrfinderplus  the STRESS rows of subtype METAL or BIOCIDE in <assembly>.amrfinderplus.tsv (the working
                 directory), at AMRFinderPlus's own cutoffs, placed on the Pyrodigal genes of <assembly>.gff.gz as
                 the ARG contig report places the AMR rows (one row per gene and subtype, the best-ranked). A
                 gene with a METAL and a BIOCIDE row keeps both: class metal+biocide, the compounds of both, the
                 amrfinderplus_* columns of both joined with ';' (the better-ranked row first). ACID and HEAT rows
                 stay in AMRFinderPlus's table.
identity is a number with one decimal: the PanRes hit's when PanRes found the gene, else AMRFinderPlus's (blank
when AMRFinderPlus gives none, as for an HMM-only call).

Writes <assembly>.metal_biocide_genes.tsv, one row per gene (found_by = amrfinderplus, panres or both), and
<assembly>.metal_biocide_identity_bands.tsv: every gene whose best PanRes hit covers >= --min-coverage of the PanRes
protein, counted per class in the fixed identity bands 50-70, 70-90 and >= 90 % whatever --min-identity (six rows,
zeros included), with the run's two cutoffs as columns. The bands describe all hits by identity: which of them are
reported is the genes table's matter (--min-identity), so with a cutoff other than 90 a band can hold reported and
unreported genes. The genes table is header-only for an assembly without a gene.
"""
import argparse
import csv
import sys

import pandas as pd

# write no __pycache__ into the pipeline's bin/
sys.dont_write_bytecode = True
from arg_contig_level_report import (AMRFINDERPLUS_SUFFIX, amrfinderplus_tables, gene_coordinates,  # noqa: E402
                                     _gff_coordinates, method_rank, to_float)

DIAMOND_COLUMNS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send",
                   "evalue", "bitscore"]
LABEL_COLUMNS = ["id", "gene", "class", "also_drug", "compound", "source", "ecoli_homolog"]
SUBTYPES = {"METAL": "metal", "BIOCIDE": "biocide"}
AMR_COLS = ["amrfinderplus_symbol", "amrfinderplus_name", "amrfinderplus_subtype", "amrfinderplus_class",
            "amrfinderplus_subclass", "amrfinderplus_method", "amrfinderplus_identity", "amrfinderplus_coverage"]
PANRES_COLS = ["panres_id", "panres_gene", "panres_identity", "panres_coverage", "panres_ecoli_homolog",
               "panres_source"]
GENE_COLUMNS = (["Sample", "contig_name", "gene_id", "start", "stop", "gene", "class", "also_drug", "compound",
                 "found_by", "identity"] + PANRES_COLS + AMR_COLS)
BANDS = [("50-70", 50.0, 70.0), ("70-90", 70.0, 90.0), (">=90", 90.0, float("inf"))]
BAND_COLUMNS = ["Sample", "class", "identity_band", "genes", "min_coverage", "min_identity"]


def die(message):
    sys.exit(f"ERROR: {message}")


def read_labels(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in LABEL_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            die(f"{path} is not a PanRes metal / biocide label table (lacks {', '.join(missing)})")
        return {r["id"]: r for r in reader}


def best_hits(path, labels):
    """{gene id: (PanRes id, identity, coverage of the PanRes protein in %)}: the hit with the highest bit score
    (the first on a tie, DIAMOND's order)."""
    best = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            return {}
        missing = [c for c in DIAMOND_COLUMNS if c not in reader.fieldnames]
        if missing:
            die(f"{path} is not the PanRes DIAMOND table (lacks {', '.join(missing)})")
        for r in reader:
            score = float(r["bitscore"])
            if r["qseqid"] not in best or score > best[r["qseqid"]][0]:
                if r["sseqid"] not in labels:
                    die(f"{path}: hit on {r['sseqid']}, which is not in the PanRes label table")
                cover = 100.0 * (int(r["send"]) - int(r["sstart"]) + 1) / int(r["slen"])
                best[r["qseqid"]] = (score, r["sseqid"], float(r["pident"]), cover)
    return {gene: hit[1:] for gene, hit in best.items()}


def classes(label):
    return label.split("+")


# AMRFinderPlus classes that PanRes writes otherwise (its metals are the element names in both)
PANRES_SPELLING = {"Quaternary_Ammonium": "Quaternary_Ammonium_Compounds_(Qacs)"}


def amr_compound(row):
    """AMRFinderPlus's Class in PanRes's spelling: 'COPPER/SILVER' -> ['Copper', 'Silver'] (its Subclass, such as
    ARSENITE or ORGANOMERCURY, stays in amrfinderplus_subclass)."""
    value = row["amrfinderplus_class"]
    if value in ("", "NA"):
        return []
    names = [v.strip().title().replace(" ", "_") for v in value.split("/")]
    return [PANRES_SPELLING.get(n, n) for n in names]


def identity_text(value):
    """AMRFinderPlus's % identity in the genes table's format, one decimal as PanRes's; blank when it is not a
    number (an HMM-only call writes NA) (roadmap Phase 38a, RW5; review W6-05)."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return ""
    return "" if v != v else f"{v:.1f}"


def stress_rank(r):
    """The order amrfinderplus_tables ranks rows of one gene by: exact / allele matches first, then the higher
    coverage and identity."""
    return (method_rank(r["amrfinderplus_method"]), -to_float(r["amrfinderplus_coverage"]),
            -to_float(r["amrfinderplus_identity"]))


def merge_stress(row, r):
    """Merge a second AMRFinderPlus STRESS row of the same gene (the other subtype) into row: both classes and
    compounds; the amrfinderplus_* columns and the gene name of both rows joined with ';', the better-ranked row's
    first; identity from the better-ranked row."""
    first = stress_rank(r) < stress_rank({c: row[c] for c in AMR_COLS})
    for c in AMR_COLS:
        a, b = (r[c], row[c]) if first else (row[c], r[c])
        row[c] = a if a == b else f"{a};{b}"
    row["gene"] = row["amrfinderplus_symbol"]
    if first:
        row["identity"] = identity_text(r["amrfinderplus_identity"])
    cls = SUBTYPES[r["amrfinderplus_subtype"]]
    if cls not in row["_classes"]:
        row["_classes"].append(cls)
    new = [c for c in amr_compound(r) if c not in row["_compound"]]
    # in the order of the joined amrfinderplus_* values: the better-ranked row's first
    row["_compound"] = new + row["_compound"] if first else row["_compound"] + new


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("assembly")
    ap.add_argument("diamond")
    ap.add_argument("labels")
    ap.add_argument("--min-identity", type=float, default=90.0)
    ap.add_argument("--min-coverage", type=float, default=80.0)
    a = ap.parse_args()
    for name in ("min_identity", "min_coverage"):
        if not 0 <= getattr(a, name) <= 100:
            die(f"--{name.replace('_', '-')} must be between 0 and 100")

    labels = read_labels(a.labels)
    best = best_hits(a.diamond, labels)
    panres = {g: h for g, h in best.items() if h[1] >= a.min_identity and h[2] >= a.min_coverage}

    # one call per subtype: amrfinderplus_tables keeps one row per gene, so a gene with a METAL and a BIOCIDE row
    # (a fusion protein) kept one of them; the two are merged below (roadmap Phase 38a, RW5; review W6-04)
    parts = [amrfinderplus_tables(select=lambda df, st=st: (df["Type"] == "STRESS") & (df["Subtype"] == st),
                                  extra={"Subtype": "amrfinderplus_subtype"}).get(a.assembly) for st in SUBTYPES]
    stress = None if all(p is None for p in parts) else pd.concat([p for p in parts if p is not None],
                                                                   ignore_index=True)
    if stress is None:
        die(f"no AMRFinderPlus table for {a.assembly} ({a.assembly}{AMRFINDERPLUS_SUFFIX}): "
            "--metal_biocide_contigs runs AMRFinderPlus on the contigs")
    coords = _gff_coordinates(a.assembly)
    if coords is None and panres:
        coords = gene_coordinates(a.assembly, "PanRes hits")

    rows = {}
    order = []
    for r in stress.to_dict("records"):
        key = r["gene_id"] or f"amrfinderplus:{len(order)}"
        if r["gene_id"] and key in rows:  # the same gene's row of the other subtype
            merge_stress(rows[key], r)
            continue
        start, stop = sorted((int(r["amrfinderplus_start"]), int(r["amrfinderplus_stop"])))
        if r["gene_id"] and coords and r["gene_id"] in coords:
            start, stop = coords[r["gene_id"]]
        row = {"Sample": a.assembly, "contig_name": r["contig_name"], "gene_id": r["gene_id"], "start": start,
               "stop": stop, "gene": r["amrfinderplus_symbol"], "found_by": "amrfinderplus",
               "identity": identity_text(r["amrfinderplus_identity"]),
               "_classes": [SUBTYPES[r["amrfinderplus_subtype"]]],
               "also_drug": "", "_compound": amr_compound(r)}
        row.update({c: r[c] for c in AMR_COLS})
        rows[key] = row
        order.append(key)
    for gene, (pid, identity, cover) in panres.items():
        label = labels[pid]
        if gene not in coords:
            die(f"PanRes hit on {gene}, which is not a gene of {a.assembly}.gff.gz")
        row = rows.get(gene)
        if row is None:
            start, stop = coords[gene]
            row = {"Sample": a.assembly, "contig_name": gene.rsplit("_", 1)[0], "gene_id": gene, "start": start,
                   "stop": stop, "gene": label["gene"], "found_by": "panres", "_classes": [], "_compound": []}
            rows[gene] = row
            order.append(gene)
        else:
            row["found_by"] = "both"
        # the identity of a gene both found is the PanRes alignment's (AMRFinderPlus's is in its own column)
        row["identity"] = f"{identity:.1f}"
        row["_classes"] = row["_classes"] + [c for c in classes(label["class"]) if c not in row["_classes"]]
        # PanRes's compounds first, then AMRFinderPlus's that it does not name
        named = label["compound"].split(";") if label["compound"] else []
        row["_compound"] = named + [c for c in row["_compound"] if c.lower() not in {n.lower() for n in named}]
        row["also_drug"] = label["also_drug"]
        row.update({"panres_id": pid, "panres_gene": label["gene"], "panres_identity": f"{identity:.1f}",
                    "panres_coverage": f"{cover:.1f}", "panres_ecoli_homolog": label["ecoli_homolog"],
                    "panres_source": label["source"]})
    out = []
    for key in order:
        row = rows[key]
        found = row.pop("_classes")
        row["class"] = "+".join(c for c in ("metal", "biocide") if c in found)
        row["compound"] = ";".join(row.pop("_compound"))
        out.append(row)
    genes = pd.DataFrame(out, columns=GENE_COLUMNS).fillna("")
    genes = genes.sort_values(["contig_name", "start", "stop", "gene_id"], kind="stable")
    genes.to_csv(f"{a.assembly}.metal_biocide_genes.tsv", sep="\t", index=False)

    bands = []
    for cls in ("metal", "biocide"):
        for name, low, high in BANDS:
            n = sum(1 for pid, identity, cover in best.values()
                    if cover >= a.min_coverage and low <= identity < high and cls in classes(labels[pid]["class"]))
            bands.append([a.assembly, cls, name, n, f"{a.min_coverage:g}", f"{a.min_identity:g}"])
    pd.DataFrame(bands, columns=BAND_COLUMNS).to_csv(
        f"{a.assembly}.metal_biocide_identity_bands.tsv", sep="\t", index=False)
    print(f"{a.assembly}: {len(genes)} metal / biocide genes "
          f"(AMRFinderPlus {int((genes['found_by'] != 'panres').sum())}, PanRes {len(panres)})", file=sys.stderr)


if __name__ == "__main__":
    main()
