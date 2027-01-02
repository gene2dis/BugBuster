#import "lib.typ": *
#let s = sec("functional")
#let f = s.facts

= Functional profile (read level)
#takeaway(s)
#f.backend profiled #f.n_samples #pl(f.n_samples, "sample") (#f.ontologies) in #f.unit. A gene can carry several terms, so the terms of an ontology do not add up to the annotated reads. Each ontology has a table of its own.#if f.contig_too [ This profile is never merged with the contig-level one.] The values are per sample#refs(s, figs: ("function_cog_heatmap",), tabs: ("per_sample",)).

#interpret(s)

#fig(s, "function_cog_heatmap")
#datatable(s, "per_sample")
#datatable(s, "ko")
