#import "lib.typ": *
#let s = sec("bin_args")

= ARGs of MAGs
The #s.facts.n_genes ARG #pl(s.facts.n_genes, "gene") of the MAGs #pl(s.facts.n_genes, "was", many: "were") clustered at 90-100 % identity; #s.facts.n_shared #pl(s.facts.n_shared, "cluster") at 90 % #pl(s.facts.n_shared, "is", many: "are") found in more than one MAG#refs(s, tabs: ("sharing",)). A cluster in several MAGs is the same sequence in different genomes: consistent with transfer, not evidence of it alone.

#if "card" in s.facts [
  argNorm maps the MAGs' DeepARG hits to CARD: of the #s.facts.n_card_binned #pl(s.facts.n_card_binned, "hit") on a MAG, #s.facts.n_card_loose #pl(s.facts.n_card_loose, "rests", many: "rest") on a Loose mapping (often a homolog) and #pl(s.facts.n_card_loose, "gets", many: "get") no tier#if s.facts.tier1_genes != "" [; tier 1: #s.facts.tier1_genes]. Each hit's CARD gene, tier and drug classes are in arg_deeparg_card.tsv (the rows with a bin).
]

#datatable(s, "sharing")
#datatable(s, "long")
