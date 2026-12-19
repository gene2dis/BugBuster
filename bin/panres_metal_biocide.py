#!/usr/bin/env python3
"""The metal / biocide resistance proteins of a PanRes release, with their labels.

    panres_metal_biocide.py <PanRes directory> <out prefix>

Reads PanGenes.tsv, PanProteins.tsv and panres_proteins.faa as Zenodo gives them (the registry download or a
--custom_panres_db directory) and writes <prefix>.faa and <prefix>_labels.tsv: the proteins of the retained genes
(is_discarded 0) whose ResistanceType names a metal or a biocide (roadmap Phase 36a / 36b, MR1).

Labels, one row per protein:
  id             PanProtein id (the FASTA header)
  gene           the gene's display_name
  class          metal, biocide or metal+biocide (a gene with both counts in each class)
  also_drug      1 when PanRes also calls the gene an antimicrobial resistance gene
  compound       metals: the element names of AntibioticResistancePhenotype; biocides: AntibioticResistanceClass,
                 as PanRes writes them (for a gene that is also a drug resistance gene this lists its drug
                 classes too); joined by ';'
  pangene, source (is_from_database), ecoli_homolog (is_ecoli_homolog), length_aa
PanRes has no mechanism column, so none is written.
"""
import csv
import sys
from pathlib import Path

# The element names PanRes uses in AntibioticResistancePhenotype (a gene that is also a drug resistance gene lists
# its drugs in the same column)
METALS = frozenset("""Copper Mercury Zinc Cadmium Nickel Cobalt Iron Arsenic Manganese Chromium Tungsten Silver
    Tellurium Molybdenum Magnesium Lead Gallium Selenium Gold Antimony Bismuth Aluminium Aluminum Vanadium Tin Sodium
    Barium Iridium Palladium Platinum Rhodium Ruthenium Germanium Calcium Lithium""".split())
GENE_COLUMNS = ["PanGene", "display_name", "is_from_database", "is_discarded", "AntibioticResistanceClass",
                "AntibioticResistancePhenotype", "ResistanceType"]
PROTEIN_COLUMNS = ["PanProtein", "translates_from_PanGene", "is_ecoli_homolog", "has_length"]
LABEL_COLUMNS = ["id", "gene", "class", "also_drug", "compound", "pangene", "source", "ecoli_homolog", "length_aa"]
# proteins the subset holds, by release (the first line of version.txt): a different count means other files
EXPECTED = {"3.0.0": 748}


def die(message):
    sys.exit(f"ERROR: {message}")


def read_table(path, columns):
    if not path.is_file():
        die(f"{path.name} not found in {path.parent}: a PanRes directory holds PanGenes.tsv, PanProteins.tsv and "
            "panres_proteins.faa")
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in columns if c not in (reader.fieldnames or [])]
        if missing:
            die(f"{path.name}: not a PanRes table (lacks {', '.join(missing)})")
        return list(reader)


def read_fasta(path):
    if not path.is_file():
        die(f"{path.name} not found in {path.parent}: a PanRes directory holds PanGenes.tsv, PanProteins.tsv and "
            "panres_proteins.faa")
    seqs, name = {}, None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in seqs.items()}


def release(directory):
    """'3.0.0' from version.txt's first line ('# PanRes – version 3.0.0'); '' when there is no such file or line."""
    path = directory / "version.txt"
    if not path.is_file():
        return ""
    with open(path) as handle:
        words = handle.readline().split()
    return words[-1] if "version" in words else ""


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    directory, prefix = Path(sys.argv[1]), sys.argv[2]
    if not directory.is_dir():
        die(f"{directory} is not a directory")
    genes = {r["PanGene"]: r for r in read_table(directory / "PanGenes.tsv", GENE_COLUMNS) if r["is_discarded"] == "0"}
    proteins = read_table(directory / "PanProteins.tsv", PROTEIN_COLUMNS)
    seqs = read_fasta(directory / "panres_proteins.faa")
    rows = []
    for p in proteins:
        gene = genes.get(p["translates_from_PanGene"])
        pid = p["PanProtein"]
        if gene is None or not seqs.get(pid):
            continue
        kind = gene["ResistanceType"]
        classes = [c for c, word in (("metal", "Metal"), ("biocide", "Biocide")) if word in kind]
        if not classes:
            continue
        metals = [x for x in gene["AntibioticResistancePhenotype"].split("|") if x in METALS] if "metal" in classes else []
        biocides = [x for x in gene["AntibioticResistanceClass"].split("|") if x] if "biocide" in classes else []
        rows.append({"id": pid, "gene": gene["display_name"], "class": "+".join(classes),
                     "also_drug": "1" if "Antimicrobial" in kind else "0", "compound": ";".join(metals + biocides),
                     "pangene": gene["PanGene"], "source": gene["is_from_database"],
                     "ecoli_homolog": p["is_ecoli_homolog"], "length_aa": str(len(seqs[pid]))})
    if not rows:
        die(f"no metal or biocide resistance protein in {directory} (ResistanceType of the retained genes)")
    version = release(directory)
    if version in EXPECTED and len(rows) != EXPECTED[version]:
        die(f"PanRes {version}: {len(rows)} metal / biocide proteins, expected {EXPECTED[version]} "
            "(files of another release, or incomplete?)")
    with open(f"{prefix}.faa", "w") as fasta:
        for r in rows:
            fasta.write(f">{r['id']}\n{seqs[r['id']]}\n")
    with open(f"{prefix}_labels.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, LABEL_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"PanRes {version or '(no version.txt)'}: {len(rows)} metal / biocide proteins", file=sys.stderr)


if __name__ == "__main__":
    main()
