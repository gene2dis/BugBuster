#import "lib.typ": *
#let s = sec("contig_functional")
#let f = s.facts

= Functional profile (contig level)
#takeaway(s)
eggNOG-mapper and dbCAN annotated the predicted genes of the assemblies; featureCounts counted them per sample (#f.n_samples #pl(f.n_samples, "sample")\; #f.ontologies) in #f.unit#refs(s, figs: ("function_contig_cog_heatmap",), tabs: ("per_sample",)). A gene with several terms counts for each.

#interpret(s)

#fig(s, "function_contig_cog_heatmap")
#datatable(s, "per_sample")
#datatable(s, "cog")
#datatable(s, "ko")
