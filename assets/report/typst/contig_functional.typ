#import "lib.typ": *
#let s = sec("contig_functional")
#let f = s.facts

= Functional profile (contig level)
eggNOG-mapper and dbCAN annotated the predicted genes of the assemblies; featureCounts counted them per sample (#f.n_samples #pl(f.n_samples, "sample")\; #f.ontologies) in #f.unit#refs(s, figs: ("function_contig_cog_heatmap",), tabs: ("per_sample",)).#if f.unit == "TPM" [ TPM is relative to the reads on predicted genes.] A gene with several terms counts for each.#if f.read_too [ Do not compare this profile row by row with the read-level one.]

#fig(s, "function_contig_cog_heatmap")
#datatable(s, "per_sample")
#datatable(s, "cog")
#datatable(s, "ko")
