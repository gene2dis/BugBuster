#!/usr/bin/env python3
"""
Read-level metal / biocide report (METAL_BIOCIDE_READ_REPORT; --metal_biocide_reads, roadmap Phase 36c): the
per-sample ARGs-OAP directories of the PanRes metal / biocide search as two tables.

Usage: metal_biocide_read_report.py --labels panres_metal_biocide_labels.tsv [--outdir DIR]
                                    <sample>_metal_biocide_args_oap [...]

Each directory holds metadata.txt (nRead single reads, n16S and nCell per ARGs-OAP sample: stage one's own
estimate, or the SARG run's of the same reads), METAL_BIOCIDE_READS' stage_two_status.txt (ok, no_hit or
not_normalised) and, when stage two kept reads, blastout.filtered.txt (one row per read: sseqid = the PanRes
protein, count, copy = count x aligned length / protein length). ARGs-OAP treats the singleton file as a sample
of its own (<id>_tmp_reads_S); as in args_oap_report.py a BugBuster sample is the sum of its rows:
  copies_per_cell = sum(copy) / nCell
  copies_per_16S  = sum(copy) / n16S
A zero denominator leaves the cell blank. gene, class, also_drug and compound come from the labels table
(PANRES_METAL_BIOCIDE), so the genes table can be read, and merged with another run's, without it. Class and
compound totals are sums of these rows: a gene of class metal+biocide counts in both classes, and a gene with
several compounds (';'-separated) in each of them.

Outputs (in --outdir):
  metal_biocide_read_genes.tsv  sample, panres_id, gene, class, also_drug, compound, hits, copies,
                                copies_per_cell, copies_per_16S; one row per sample and PanRes protein with reads
  metal_biocide_read_cells.tsv  sample, nRead, n16S, nCell, hits, status: ok, no_hit (no read left after the
                                search) or not_normalised (no 16S or no cells, so stage two did not run)
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

SUFFIX = "_metal_biocide_args_oap"
GENE_COLUMNS = ["sample", "panres_id", "gene", "class", "also_drug", "compound", "hits", "copies",
                "copies_per_cell", "copies_per_16S"]
CELL_COLUMNS = ["sample", "nRead", "n16S", "nCell", "hits", "status"]
HIT_COLUMNS = {"sseqid", "count", "copy"}
LABEL_COLUMNS = ["id", "gene", "class", "also_drug", "compound"]
STATUSES = ("ok", "no_hit", "not_normalised")


def die(msg):
    sys.exit(f"ERROR: {msg}")


def read_labels(path):
    labels = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [c for c in LABEL_COLUMNS if c not in labels.columns]
    if missing:
        die(f"{path} lacks columns: {', '.join(missing)}")
    if labels["id"].duplicated().any():
        die(f"{path} lists a PanRes protein twice")
    return labels[LABEL_COLUMNS].rename(columns={"id": "panres_id"})


def per_sample(path, labels):
    """-> (cells row, genes table) for one <sample>_metal_biocide_args_oap directory."""
    sample = path.name[:-len(SUFFIX)]
    meta_file = path / "metadata.txt"
    if not meta_file.exists():
        die(f"{meta_file} not found")
    meta = pd.read_csv(meta_file, sep="\t", dtype={"sample": str})
    if meta.empty:
        die(f"{meta_file} has no sample row")
    cells = {c: float(pd.to_numeric(meta[c]).sum()) for c in ("nRead", "n16S", "nCell")}
    cells["nRead"] = int(cells["nRead"])
    hits_file = path / "blastout.filtered.txt"
    if hits_file.exists() and hits_file.stat().st_size:  # a zero-byte hits file is no hits (RW7; review W6-03)
        hits = pd.read_csv(hits_file, sep="\t", dtype={"sseqid": str})
    else:
        hits = pd.DataFrame(columns=sorted(HIT_COLUMNS))
    missing = HIT_COLUMNS - set(hits.columns)
    if missing:
        die(f"{hits_file} lacks columns: {', '.join(sorted(missing))}")
    status_file = path / "stage_two_status.txt"
    if not status_file.exists():
        die(f"{status_file} not found")
    status = status_file.read_text().strip()
    if status not in STATUSES:
        die(f"{status_file}: unknown status '{status}'")
    genes = hits.groupby("sseqid", as_index=False)[["count", "copy"]].sum().rename(
        columns={"sseqid": "panres_id", "count": "hits", "copy": "copies"})
    unknown = sorted(set(genes["panres_id"]) - set(labels["panres_id"]))
    if unknown:
        die(f"{hits_file}: proteins that are not in the labels table: {', '.join(unknown[:5])}")
    genes = genes.merge(labels, on="panres_id", how="left")
    genes.insert(0, "sample", sample)
    nan = float("nan")
    genes["copies_per_cell"] = genes["copies"] / cells["nCell"] if cells["nCell"] else nan
    genes["copies_per_16S"] = genes["copies"] / cells["n16S"] if cells["n16S"] else nan
    genes["hits"] = genes["hits"].astype(int)
    cell_row = {"sample": sample, **cells, "hits": int(hits["count"].sum()) if not hits.empty else 0, "status": status}
    return cell_row, genes.reindex(columns=GENE_COLUMNS)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("dirs", nargs="+", type=Path, help=f"<sample>{SUFFIX} directories")
    ap.add_argument("--labels", type=Path, required=True, help="panres_metal_biocide_labels.tsv")
    ap.add_argument("--outdir", type=Path, default=Path("."))
    a = ap.parse_args()
    for d in a.dirs:
        if not d.is_dir() or not d.name.endswith(SUFFIX) or d.name == SUFFIX:
            die(f"{d} is not a <sample>{SUFFIX} directory")
    names = [d.name[:-len(SUFFIX)] for d in a.dirs]
    if len(set(names)) != len(names):
        die("the same sample is given twice")
    labels = read_labels(a.labels)
    cells, tables = [], []
    for d in sorted(a.dirs, key=lambda p: p.name):
        row, genes = per_sample(d, labels)
        cells.append(row)
        if not genes.empty:
            tables.append(genes)
    genes = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame(columns=GENE_COLUMNS)
    genes = genes.sort_values(["sample", "class", "gene", "panres_id"])
    a.outdir.mkdir(parents=True, exist_ok=True)
    genes.to_csv(a.outdir / "metal_biocide_read_genes.tsv", sep="\t", index=False)
    pd.DataFrame(cells, columns=CELL_COLUMNS).to_csv(a.outdir / "metal_biocide_read_cells.tsv", sep="\t", index=False)
    print(f"{len(cells)} samples, {len(genes)} sample x gene rows")


if __name__ == "__main__":
    main()
