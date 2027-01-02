#import "lib.typ": *
#let s = sec("compare")

= Comparison of ARG methods
#s.facts.methods on the same samples, gene by gene, with allele numbers removed (KPC-2 and KPC-97 are both KPC)#refs(s, figs: ("arg_method_upset", "arg_method_by_category"), tabs: ("overlap",)).#if s.facts.rgi [ RGI counts a gene when reads cover at least #s.facts.rgi_cov % of its best reference sequence#if s.facts.kmarvel [; "RGI below cutoff" marks K-MARVEL genes that RGI covered only in part, which is not absence].]#if s.facts.args_oap [ ARGs-OAP counts a gene when at least #s.facts.min_hits of its reads #pl(s.facts.min_hits, "maps", many: "map") to it through argNorm with a Perfect, Strict or Manual mapping (Loose mappings, often a homolog, never count). It reports any read with a hit, so it lists more genes than the CARD methods, many of them below their cutoffs. Only detection is compared: copies per cell and read pairs are different units.]

#fig(s, "arg_method_upset")
#fig(s, "arg_method_by_category")
#datatable(s, "overlap")
#datatable(s, "comparison")
