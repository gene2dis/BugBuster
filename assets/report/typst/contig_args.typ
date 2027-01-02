#import "lib.typ": *
#let s = sec("contig_args")

= ARGs on contigs
#if s.facts.deeparg [DeepARG found #s.facts.n_genes ARG #pl(s.facts.n_genes, "gene") on the contigs of #s.facts.n_assemblies assembl#if s.facts.n_assemblies == 1 [y] else [ies]. Each is shown with its contig's #s.facts.context: the gene and its host are on one contig. These are gene counts on contigs, not read abundances#refs(s, figs: ("arg_contig_hosts",), tabs: ("hosts",)).]

#let f = s.facts
#if "mobile_genes" in f [
  Of the #f.mobile_genes ARG #pl(f.mobile_genes, "gene")#if f.mobile_partial [ in the results directories where geNomad ran], geNomad places #f.on_plasmid on #pl(f.on_plasmid, "a plasmid contig", many: "plasmid contigs"), #f.on_virus on #pl(f.on_virus, "a virus contig", many: "virus contigs") and #f.in_provirus in #pl(f.in_provirus, "a provirus", many: "proviruses")#refs(s, tabs: ("mobile",)). Its plasmid class includes integrative conjugative elements and transposon cargo: an ARG "on a plasmid" sits on a mobile-element contig, not necessarily a plasmid.#if "checkv_viral" in f [ Of the ARG genes on virus contigs or in proviruses (#f.checkv_viral#if f.checkv_partial [, in the results directories where CheckV ran]), CheckV rates the virus complete or high quality for #f.checkv_high, medium for #f.checkv_medium, low for #f.checkv_low and not determined for #f.checkv_not_determined (too short or too novel to judge).]
]

#if f.at("card", default: false) [
  argNorm maps each DeepARG hit's best database hit to a CARD term: #f.n_card_mapped #pl(f.n_card_mapped, "hit") by a Perfect, Strict or Manual mapping, which gives #pl(f.n_card_mapped, "it", many: "them") the CARD gene and reporting tier#if f.tier1_genes != "" [ (tier 1: #f.tier1_genes)], and #f.n_card_loose by a Loose mapping (often a homolog), which #pl(f.n_card_loose, "gets", many: "get") no tier#refs(s, tabs: ("card",)).
]

#if "integrons_complete" in f [
  IntegronFinder#if f.integron_partial [, in the results directories where it ran,] found #f.integrons_complete complete integron#if f.integrons_complete != 1 [s], #f.integrons_in0 In0 (an integrase without cassettes) and #f.integrons_calin CALIN (attC sites without an integrase; a cluster of two weak sites is a candidate, not a confirmed remnant) on the contigs of #f.integron_assemblies assembl#if f.integron_assemblies == 1 [y] else [ies]#refs(s, tabs: ("integrons",)).#if "in_integron" in f [ Of the #f.integron_arg_genes DeepARG #pl(f.integron_arg_genes, "gene") in those assemblies, #f.in_integron #pl(f.in_integron, "lies", many: "lie") inside an integron#refs(s, tabs: ("mobile",)).]
]

#if "is_elements" in f or "near_is" in f [
  ISEScan#if f.at("is_partial", default: false) [, in the results directories where it ran,] searched the contigs that carry an ARG gene (not whole assemblies)#if "is_elements" in f [ and found #f.is_elements IS #pl(f.is_elements, "element") of #f.is_families famil#if f.is_families == 1 [y] else [ies] on them, #f.is_complete complete#refs(s, tabs: ("is_elements",))].#if "near_is" in f [ Of the #f.is_arg_genes DeepARG #pl(f.is_arg_genes, "gene") in those assemblies, #f.near_is #pl(f.near_is, "lies", many: "lie") within #f.near_is_kb of an IS element#refs(s, tabs: ("mobile",)).] Its calls near the E-value cutoff can change with the set of contigs searched.
]

#if "amr_genes" in f [
  AMRFinderPlus#if f.amr_partial [, in the results directories where it ran,] called #f.amr_genes ARG #pl(f.amr_genes, "gene") on the contigs of #f.amr_assemblies assembl#if f.amr_assemblies == 1 [y] else [ies]#if f.amr_alleles > 0 [, #f.amr_alleles of them named to the allele from the nucleotide sequence]#refs(s, tabs: ("amrfinderplus",)). Gene by gene, #f.amr_both #pl(f.amr_both, "is", many: "are") called by both tools, #if f.at("amr_with_rgi", default: false) [#f.amr_only by AMRFinderPlus and not DeepARG, and #f.deeparg_only by DeepARG and not AMRFinderPlus (RGI's calls aside; ] else [#f.amr_only by AMRFinderPlus only and #f.deeparg_only by DeepARG only (]DeepARG's database also covers broad efflux and housekeeping families that AMRFinderPlus does not report as resistance genes)#refs(s, tabs: ("overlap",)).
]

#if "rgi_genes" in f and f.rgi_genes == 0 [
  RGI#if f.rgi_partial [, in the results directories where it ran,] searched the predicted proteins against CARD and reported no Perfect or Strict hit on the genes of the contigs.
]
#if "rgi_genes" in f and f.rgi_genes > 0 [
  RGI#if f.rgi_partial [, in the results directories where it ran,] searched the predicted proteins against CARD and reported #f.rgi_genes gene#if f.rgi_genes != 1 [s] on the contigs of #f.rgi_assemblies assembl#if f.rgi_assemblies == 1 [y] else [ies], #f.rgi_perfect as #pl(f.rgi_perfect, "a Perfect hit", many: "Perfect hits") and the rest as Strict hits#refs(s, tabs: ("rgi",)).#if f.rgi_alone > 0 [ #f.rgi_alone of them #pl(f.rgi_alone, "is", many: "are") called by no other contig ARG tool#if f.rgi_alone_identity != "" [; #pl(f.rgi_alone, "its", many: "their median") identity to the CARD reference is #f.rgi_alone_identity %]#refs(s, tabs: ("overlap",)).] A Strict hit passes the model's bit-score cutoff whatever its identity, so a low-identity hit is a distant homolog of the named gene. For counts, prefer the genes that two tools agree on.
]

#fig(s, "arg_contig_hosts")
#datatable(s, "hosts")
#datatable(s, "mobile")
#datatable(s, "integrons")
#datatable(s, "is_elements")
#datatable(s, "card")
#datatable(s, "amrfinderplus")
#datatable(s, "rgi")
#datatable(s, "overlap")
#datatable(s, "long")
