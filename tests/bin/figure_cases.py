"""Draws figures for test_figure_style.sh (roadmap Phase 45d): figure_cases.py <case> <output dir>

  samples_<n>   every per-sample figure of the summary for n samples of random data (100: groups and low-depth samples)
  odd           heatmaps of edge cases: one value, one row, very small and very large values, long names, hatching
  wrong         figures with one fault each, which figure_check.py has to report (the file name says which)
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import figure_style as fs
import summary_figures as sf
import matplotlib.pyplot as plt

plt.rcParams["savefig.dpi"] = 60  # the PNG is not what is checked here; the layout is still made at fs.PNG_DPI


def samples(fw, n):
    r = np.random.default_rng(3)
    s = [f"sample_{i + 1:03d}" for i in range(n)]
    groups = [f"group {'ABCDE'[i * 5 // n]}" for i in range(n)] if n > 10 else [""] * n
    low = {s[7], s[40], s[41]} if n > 41 else set()
    pairs = pd.Series(10 ** r.uniform(6.2, 8, n), s)
    for x in low:
        pairs[x] = 4e5

    def values(rows, mean=0.0, missing=0.4):
        m = pd.DataFrame(10 ** r.normal(mean, 1, (len(rows), n)), rows, s)
        m[r.random(m.shape) < missing] = 0
        m.iloc[0] = m.iloc[0].where(m.iloc[0] > 0, 1.0)
        return m

    qc = pd.DataFrame({"raw_pairs": pairs * 1.6, "qc_pass_pairs": pairs * 1.5, "clean_pairs": pairs,
                       "classified_fraction": r.uniform(0.3, 1, n)})
    sf.fig_qc(fw, qc, s, groups, low, 1_000_000, [10_000_000, 20_000_000])

    species = [f"Genus{i // 2 + 1:03d} species{i + 1:03d}" for i in range(180)]
    tax = pd.DataFrame({"Phylum": [["Bacillota", "Bacteroidota", "Actinomycetota", "Pseudomonadota"][i // 2 % 4]
                                   for i in range(180)],
                        "Genus": [x.split()[0] for x in species], "Species": species}, species)
    wide = values(species)
    wide = wide / wide.sum() * 100
    genus = wide.groupby(tax["Genus"]).sum()
    tx = {"tax": tax, "ranks": ["Phylum", "Genus", "Species"], "stop_rank": None,
          "wide": {"Species": wide, "Genus": genus}}
    sf.fig_taxonomy(fw, tx, s, groups, low, 5, "sylph_gtdb_r232")

    watch = values(["Escherichia coli", "Klebsiella pneumoniae", "Enterobacter"])
    watch.insert(0, "n_samples_detected", (watch > 0).sum(axis=1))
    watch.insert(0, "rank", ["species", "species", "genus"])
    sf.fig_watchlist(fw, watch.rename_axis("taxon").reset_index(), None, s, groups, low)

    genes = [f"gene{i + 1:03d}" for i in range(75)]
    gene = values(genes, 1.5)
    gene.insert(0, "tier", [1] * 5 + [2] * 70)
    status = {x: "low_depth" if x in low else "ok" for x in s}
    calls = gene.rename_axis("gene").reset_index().melt(["gene", "tier"], var_name="sample", value_name="gene_rpkm")
    sf.fig_args(fw, calls[calls["gene_rpkm"] > 0], {"arg_gene_rpkm": gene}, qc, s, groups, low, status, 70)
    sf.fig_sarg(fw, values(["beta_lactam", "macrolide-lincosamide-streptogramin", "tetracycline"], -2), s, groups, low,
                low)
    cog = values([f"{c}" for c in "CEFGHIJKLMNOP"], 2, 0)
    cog.insert(0, "description", "Posttranslational modification, protein turnover and chaperones")
    sf.fig_cog(fw, cog, "cpge", s, groups, low, low, "woltka")

    metals = pd.DataFrame([{"sample": x, "panres_id": f"P{i}", "gene": g, "class": c, "also_drug": 0, "compound": k,
                            "copies_per_cell": 10 ** r.normal(-3, 1)}
                           for x in s for i, (g, c, k) in enumerate([("copA", "metal", "Copper"),
                                                                     ("merA", "metal", "Mercury"),
                                                                     ("qacE", "biocide", "Peroxide")])])
    sf.fig_metal_biocide_reads(fw, metals, s, groups, low, low)

    bins = [f"binette_bin{i + 1}" for i in range(90)]
    mags = pd.DataFrame({"batch": "run", "assembly": "coassembly", "bin": bins, "phylum": "Bacillota",
                         "genus": [f"Genus{i + 1:03d}" for i in range(90)]})
    ab = values(bins, -1).rename_axis("bin").reset_index().melt("bin", var_name="sample", value_name="pct_sample_bases")
    sf.fig_mag_abundance(fw, ab.assign(batch="run", assembly="coassembly"), mags, s, groups, low)

    x = np.logspace(2, 8, 25)
    half = dict(zip(s, 10 ** r.uniform(5, 6.5, n)))
    curves = pd.concat([pd.DataFrame({"sample": k, "kind": kind, "x_pairs": x, "coverage": x / (x + h),
                                      "coverage_p25": x / (x + h * 1.2), "coverage_p75": x / (x + h / 1.2)})
                        for k, h in half.items() for kind in ("observed", "model")])
    point = pd.DataFrame({"sample": s, "reads": pairs.values, "coverage": [pairs[k] / (pairs[k] + half[k]) for k in s],
                          "depth_95pct_pairs": [19 * half[k] for k in s]})
    sf.fig_nonpareil(fw, {"values": point, "curves": curves}, s, groups, low, 0.6)
    share = np.arange(1, 21) / 20
    arg = pd.concat([pd.DataFrame({"sample": k, "method": m, "fraction": share, "read_pairs": share * pairs[k],
                                   "expected_richness": 60 * share ** 0.5})
                     for k in s for m in ("kmarvel", "rgi", "args_oap")])
    sf.fig_arg_rarefaction(fw, arg, pd.DataFrame({"arg_saturation_args_oap": r.uniform(0.7, 1, n)}, s),
                           ["kmarvel", "rgi", "args_oap"], s, groups, low, 0.8)
    assert {"qc_read_fate", "taxonomy_species_heatmap", "taxonomy_genus_bars", "watchlist", "arg_priority_heatmap",
            "arg_vs_depth",
            "arg_sarg_type_heatmap", "function_cog_heatmap", "metal_biocide_read_heatmap", "mag_abundance_heatmap",
            "nonpareil_curves", "arg_rarefaction_curves"} <= {x["key"] for x in fw.records}


def odd(fw):
    s = ["A", "B", "C"]

    def draw(key, rows, cols=s, hatched=(), **kw):
        m = pd.DataFrame(rows, [f"feature {i + 1}" for i in range(len(rows))], cols, dtype=float)
        sf.heatmap(fw, key, "t", "c", m, kw.pop("labels", list(m.index)), cols, [""] * len(cols), set(), set(hatched),
                   "RPKM", "x", **kw)
    draw("one_value", [[5, 5, 5], [5, 0, 5]])
    draw("one_row", [[1, 20, 300]])
    draw("extremes", [[1e-9, 1, 1e6], [0, 3e-4, 12]])
    draw("narrow_range", [[4.1, 4.2, 4.3]])
    draw("one_sample", [[0.002], [0], [150]], ["A"])
    draw("one_sample_counts", [[3], [0], [12]], ["A"])
    draw("one_sample_one_value", [[1]], ["A"])
    # a low-depth sample on its own keeps its mark, also where no sample is hatched (taxonomy, MAGs)
    sf.heatmap(fw, "one_low_sample", "t", "c", pd.DataFrame({"A": [0.2, 0]}, ["x", "y"]), ["x", "y"], ["A"], [""],
               {"A"}, set(), "RPKM", "x")
    assert fs.DAGGER in fw.records[-1]["caption"], fw.records[-1]["caption"]
    assert fs.DAGGER in (fw.dir / "one_low_sample.svg").read_text()
    draw("all_hatched", [[1, 2, 3], [0, 0, 5]], hatched=s)
    draw("long_names", [[1, 2, 3], [4, 5, 6]], ["a_sample_name_of_more_than_thirty_characters", "B", "C"],
         labels=["a feature with a name that goes on for much longer than any figure has room for", "short"])
    long_taxa = [f"Pseudobutyricicoccus intestinisimiarum{i}" for i in range(8)]
    assert fs.legend_columns(long_taxa, "single", 3) == 1 and fs.legend_columns(["a", "b", "c"], "single", 3) == 3
    draw("long_groups", [[i + 1, 2, 3] for i in range(8)], row_groups=long_taxa, row_group_title="phylum")
    # the row limit keeps every sample's highest row, however small its value is next to other samples'
    m = np.zeros((90, 10))
    m[:80, :9] = np.random.default_rng(1).uniform(50, 99, (80, 9))
    m[80:, 9] = np.linspace(0.1, 1, 10)
    keep, each = sf.pick_rows(pd.DataFrame(m), 60)
    assert len(keep) == 60 and each >= 1 and 89 in keep, (each, keep)
    assert sf.pick_rows(pd.DataFrame(np.eye(90)), 60)[1] == 0
    draw("many_rows", m, [f"s{i}" for i in range(10)])
    said = fw.records[-1]["caption"]
    assert f"Only 60 rows are drawn (every sample's {each} highest, then the highest of all)" in said, (each, said)
    # contigs without a host are in the caption, not a bar, where there are hosts; a bar when there are none
    hosts = pd.DataFrame({"host_taxon": ["Escherichia", "Enterobacterales", "", ""], "arg_genes": [5, 2, 40, 3],
                          "host_rank": ["genus", "order", "", ""],
                          "arg_class": ["beta_lactam", "unclassified", "beta_lactam", "multidrug"]})
    for some, drawn in ((hosts, False), (hosts[2:], True)):
        sf.fig_arg_contig_hosts(fw, some)
        labels = (fw.dir / "arg_contig_hosts.svg").read_text()
        assert ("43 more genes are on contigs without a classification" in fw.records[-1]["caption"]) != drawn
        assert (">43<" in labels) == drawn
        assert ("no contig with an ARG has a host" in fw.records[-1]["caption"]) == drawn
        assert "unclassified" in (fw.dir / "arg_contig_hosts.csv").read_text()
    before = len(fw.records)
    draw("nothing", [[0, 0, 0], [0, np.nan, 0]])
    assert len(fw.records) == before, "a heatmap without a value was drawn"


def wrong(out):
    fs.setup()

    def figure(name, width=fs.WIDTH_MM["single"], **label):
        fig, ax = plt.subplots(figsize=(width / 25.4, 2), layout="constrained")
        ax.plot([1, 2], [1, 2])
        ax.set_xlabel("depth", **label)
        return name, fig, ax

    def save(name, fig):
        fs.save(fig, out, name, pd.DataFrame({"read_pairs": [1, 2]}))
    name, fig, ax = figure("small_text", fontsize=5)
    save(name, fig)
    name, fig, ax = figure("other_font", fontfamily="DejaVu Sans")
    save(name, fig)
    name, fig, ax = figure("wrong_width", 100)
    save(name, fig)
    for name, text in (("ascii_operator", "coverage >= 80 %"), ("log10_label", "log10 RPKM"),
                       ("raw_column", "read_pairs")):
        _, fig, ax = figure(name)
        ax.set_ylabel(text)
        save(name, fig)
    name, fig, ax = figure("cut_label")
    fig.text(0.97, 0.5, "past the edge of the page")
    save(name, fig)


if __name__ == "__main__":
    case, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    if case == "wrong":
        wrong(out)
    else:
        fw = sf.FigureWriter(out, 1_000_000)
        samples(fw, int(case.split("_")[1])) if case.startswith("samples_") else odd(fw)
        Path(out, "captions.json").write_text(json.dumps({x["key"]: x["caption"] for x in fw.records}, indent=1))
