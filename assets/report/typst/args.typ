#import "lib.typ": *
#let s = sec("args")
#let f = s.facts

= #s.title
#takeaway(s)
The ARG figures and matrices use #f.primary#if f.others != "" [; the calls of #f.others are in #if f.comparison [the comparison of methods] else [the table of all ARG calls]]. #if f.rgi_cov != none [RGI genes count when reads cover at least #f.rgi_cov % of their best reference sequence. ]#if f.n_tier1_samples != none [#f.n_tier1_samples #pl(f.n_tier1_samples, "sample carries", many: "samples carry") a tier 1 (high-concern acquired) gene; #f.n_tier1_genes distinct tier 1 #pl(f.n_tier1_genes, "gene").]#if f.n_tier1_other != none [ #f.n_tier1_other more sample#if f.n_tier1_other != 1 [s], where #f.primary did not run, carr#if f.n_tier1_other == 1 [ies] else [y] a tier 1 gene found by #f.tier1_other_methods\; those calls are in the tier 1 table below.]

#interpret(s)

#fig(s, "arg_priority_heatmap")
#fig(s, "arg_drug_class_heatmap")
#fig(s, "arg_vs_depth")
#if has(s, "tables", "tier1") [== Tier 1 calls]
#datatable(s, "tier1")
#datatable(s, "group")
== Mutation-dependent hits and tier 2
#datatable(s, "tier4")
#datatable(s, "tier2")
