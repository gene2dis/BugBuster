#!/usr/bin/env python3
"""Contig_metal_biocide_genes.tsv: the metal / biocide resistance genes of every assembly with their context
(--metal_biocide_contigs; roadmap Phase 36b, MR3).

One row per gene of the <assembly>.metal_biocide_genes.tsv tables in the working directory (METAL_BIOCIDE_GENES),
with the columns of the tools that ran, found by file name as the ARG contig report finds them:
  bin                       <assembly>_contig_bins.tsv (binning)
  mobile_class, plasmid_score, virus_score, provirus
                            geNomad's summaries: plasmid or virus call of the contig, else chromosome; the provirus
                            regions the gene overlaps
  integron_id, integron_type
                            IntegronFinder's .integrons: the integrons that hold at least half the gene
  is_nearest_family, is_nearest_type, is_distance_bp
                            ISEScan's table: the nearest IS element on the contig (0 = overlapping). ISEScan reads the
                            contigs with an ARG or a metal / biocide gene
  is_arg, arg_called_by     whether an ARG tool calls this same gene an ARG, and which (DeepARG's
                            .out.mapping.ARG, AMRFinderPlus's AMR rows, RGI's rgi main table)
  contig_other_arg_genes, contig_other_args
                            the other genes of the contig an ARG tool calls, their number and names
  arg_tools                 the ARG tools whose tables were read, so an empty ARG column can be told from a tool
                            that did not run
A tool that did not run leaves its columns out. Also writes Contig_metal_biocide_identity_bands.tsv, the
assemblies' identity-band counts in one table, with the run's coverage and identity cutoffs.
"""
import glob
import sys

import pandas as pd

# write no __pycache__ into the pipeline's bin/
sys.dont_write_bytecode = True
from arg_contig_level_report import (GENOMAD_SUFFIX, INTEGRON_COLS, IS_COLS, amrfinderplus_tables, gap,  # noqa: E402
                                     genomad_tables, integron_tables, is_tables, read_tsv, rgi_tables)

GENES_SUFFIX = ".metal_biocide_genes.tsv"
BANDS_SUFFIX = ".metal_biocide_identity_bands.tsv"
DEEPARG_SUFFIX = "_contigs_deep_arg.out.mapping.ARG"
BINS_SUFFIX = "_contig_bins.tsv"
NEEDED = ["Sample", "contig_name", "gene_id", "start", "stop", "gene", "class", "found_by"]
GENOMAD_OUT = ["mobile_class", "plasmid_score", "virus_score", "provirus"]
ARG_OUT = ["is_arg", "arg_called_by", "contig_other_arg_genes", "contig_other_args", "arg_tools"]
OUTPUT = "Contig_metal_biocide_genes.tsv"
BANDS_OUTPUT = "Contig_metal_biocide_identity_bands.tsv"


def die(message):
    sys.exit(f"ERROR: {message}")


def read_genes():
    parts = []
    for path in sorted(glob.glob(f"*{GENES_SUFFIX}")):
        df = read_tsv(path)
        missing = [c for c in NEEDED if c not in df.columns]
        if missing:
            die(f"{path} is not a metal / biocide genes table (lacks {', '.join(missing)})")
        parts.append(df)
    if not parts:
        die(f"no *{GENES_SUFFIX} table in the working directory")
    return pd.concat(parts, ignore_index=True)


def arg_calls():
    """({sample: {contig: {key: (name, [tools])}}}, [tools read]): the genes an ARG tool calls, per contig. The key
    is the Pyrodigal gene id, or for an AMRFinderPlus call on no predicted gene its own coordinates."""
    calls, tools = {}, []

    def add(sample, contig, key, name, tool):
        entry = calls.setdefault(sample, {}).setdefault(contig, {}).setdefault(key, [name, []])
        if tool not in entry[1]:
            entry[1].append(tool)

    deeparg = sorted(glob.glob(f"*{DEEPARG_SUFFIX}"))
    if deeparg:
        tools.append("deeparg")
    for path in deeparg:
        sample = path[:-len(DEEPARG_SUFFIX)]
        df = read_tsv(path)
        if df.empty:
            continue
        if "read_id" not in df.columns or "#ARG" not in df.columns:
            die(f"{path} is not a DeepARG mapping table (no #ARG / read_id column)")
        for name, gene in zip(df["#ARG"], df["read_id"]):
            add(sample, gene.rsplit("_", 1)[0], gene, name, "deeparg")
    amr = amrfinderplus_tables()
    if amr:
        tools.append("amrfinderplus")
    for sample, frame in amr.items():
        for r in frame.to_dict("records"):
            key = r["gene_id"] or f"{r['amrfinderplus_start']}-{r['amrfinderplus_stop']}"
            add(sample, r["contig_name"], key, r["amrfinderplus_symbol"], "amrfinderplus")
    rgi = rgi_tables()
    if rgi:
        tools.append("rgi")
    for sample, frame in rgi.items():
        for r in frame.to_dict("records"):
            add(sample, r["contig_name"], r["gene_id"], r["rgi_aro_name"], "rgi")
    return calls, tools


def main():
    genes = read_genes()
    n = len(genes)
    span = [tuple(sorted((int(a), int(b)))) for a, b in zip(genes["start"], genes["stop"])]
    sample, contig = list(genes["Sample"]), list(genes["contig_name"])
    extra = []

    bin_files = sorted(glob.glob(f"*{BINS_SUFFIX}"))
    if bin_files:
        bins = {}
        for path in bin_files:
            t = read_tsv(path)
            if not t.empty:
                bins[path[:-len(BINS_SUFFIX)]] = dict(zip(t["contig"], t["bin"]))
        genes["bin"] = [bins.get(s, {}).get(c, "") for s, c in zip(sample, contig)]
        extra.append("bin")

    genomad = genomad_tables()
    if genomad:
        cols = {c: [""] * n for c in GENOMAD_OUT}
        for i in range(n):
            if sample[i] not in genomad:
                continue
            scores, proviruses, plasmids, viruses = genomad[sample[i]]
            cols["mobile_class"][i] = ("virus" if contig[i] in viruses else
                                       "plasmid" if contig[i] in plasmids else "chromosome")
            row = scores[scores["contig_name"] == contig[i]] if "plasmid_score" in scores.columns else scores.iloc[0:0]
            if len(row):
                cols["plasmid_score"][i] = str(row.iloc[0]["plasmid_score"])
                cols["virus_score"][i] = str(row.iloc[0]["virus_score"])
            hits = [(a, b) for a, b, _tax in proviruses.get(contig[i], []) if span[i][0] <= b and span[i][1] >= a]
            cols["provirus"][i] = ";".join(f"{a}-{b}" for a, b in hits)
        for c in GENOMAD_OUT:
            genes[c] = [v if v == v and v != "nan" else "" for v in cols[c]]
        extra += GENOMAD_OUT

    integrons = integron_tables()
    if integrons:
        ids, kinds = [""] * n, [""] * n
        for i in range(n):
            gs, ge = span[i]
            hits = [(iid, kind) for iid, kind, a, b in integrons.get(sample[i], {}).get(contig[i], [])
                    if min(ge, b) - max(gs, a) + 1 >= 0.5 * (ge - gs + 1)]
            ids[i] = ";".join(h[0] for h in hits)
            kinds[i] = ";".join(h[1] for h in hits)
        genes["integron_id"], genes["integron_type"] = ids, kinds
        extra += INTEGRON_COLS

    elements = is_tables()
    if elements:
        cols = {c: [""] * n for c in IS_COLS}
        for i in range(n):
            found = sorted(elements.get(sample[i], {}).get(contig[i], []), key=lambda e: e[2])
            if not found:
                continue
            dists = [gap(span[i][0], span[i][1], a, b) for _f, _k, a, b in found]
            best = min(range(len(found)), key=lambda k: (dists[k], k))
            cols["is_nearest_family"][i] = found[best][0]
            cols["is_nearest_type"][i] = found[best][1]
            cols["is_distance_bp"][i] = str(dists[best])
        for c in IS_COLS:
            genes[c] = cols[c]
        extra += IS_COLS

    calls, tools = arg_calls()
    is_arg, called_by, n_other, other = [], [], [], []
    for i in range(n):
        on_contig = calls.get(sample[i], {}).get(contig[i], {})
        key = genes.at[i, "gene_id"] or f"{genes.at[i, 'start']}-{genes.at[i, 'stop']}"
        own = on_contig.get(key)
        is_arg.append("1" if own else "0")
        called_by.append(";".join(own[1]) if own else "")
        others = [v[0] for k, v in sorted(on_contig.items()) if k != key]
        n_other.append(str(len(others)))
        other.append(";".join(others))
    genes["is_arg"], genes["arg_called_by"] = is_arg, called_by
    genes["contig_other_arg_genes"], genes["contig_other_args"] = n_other, other
    genes["arg_tools"] = ";".join(tools)

    base = [c for c in genes.columns if c not in extra + ARG_OUT]
    genes[base + extra + ARG_OUT].to_csv(OUTPUT, sep="\t", index=False)

    bands = [read_tsv(p) for p in sorted(glob.glob(f"*{BANDS_SUFFIX}"))]
    bands = [b for b in bands if not b.empty]
    header = ["Sample", "class", "identity_band", "genes", "min_coverage"]
    # the run's identity cutoff (roadmap Phase 38a, RW3), absent from a per-assembly table made before it
    if all("min_identity" in b.columns for b in bands):
        header.append("min_identity")
    (pd.concat(bands, ignore_index=True)[header] if bands else pd.DataFrame(columns=header)).to_csv(
        BANDS_OUTPUT, sep="\t", index=False)
    print(f"{OUTPUT}: {n} metal / biocide genes in {genes['Sample'].nunique()} assemblies; "
          f"{sum(v == '1' for v in is_arg)} also called ARGs", file=sys.stderr)


if __name__ == "__main__":
    main()
