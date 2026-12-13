#import "lib.typ": *
#let s = sec("depth")
#let f = s.facts

= Sequencing depth
Whether a sample was sequenced deeply enough depends on the question: its community as a whole#if f.nonpareil [ (Nonpareil)]#if f.arg [, or the resistance genes a read-level method reports (#f.method_names)]. Every value here is computed per sample#refs(s, tabs: ("depth",)).

#if f.nonpareil [
  == Coverage of the community (Nonpareil)
  Nonpareil estimates how much of each sample's community its reads cover, from the redundancy of its R1 reads#refs(s, figs: ("nonpareil_curves",)): #f.n_low_cov of #f.n_samples samples are below #f.min_cov#if f.n_low_cov > 0 [ (#f.low_cov_samples)]. The dashed model reaches the 95 % line at the read pairs a sample would need for 95 % coverage (nonpareil_depth_95pct).

  #fig(s, "nonpareil_curves")
]

#if f.arg [
  == Resistance genes against depth
  The rarefaction curves show how many genes each method would report with a share of the sample's reads#refs(s, figs: ("arg_rarefaction_curves",)). The half-depth ratio is the expected number of genes at half the reads over the number at full depth: near 1, halving the reads would lose few genes, so doubling them would probably add few; a low ratio means genes are still being gained with depth#if f.threshold != "0" [, and a ratio below #f.threshold is listed under Attention]. A sample with no gene has no ratio.

  #bullets(s.lists.methods)

  How far to trust it: for ARGs-OAP the curve is a thinning of its read hits, and it predicted the genes found in real subsamples within about 8 %. For K-MARVEL and RGI it is a coverage model, off by up to 23 % on the one sample tested, and it reads low for RGI (0.63 predicted where the real subsample gave 0.80). The ratio describes the genes a method reports under its own cutoff, not the genes present, and the Attention cutoff is provisional. ARG load is in samples_qc (acquired_rpkm, sarg_copies_per_cell) and the arg_\*_rpkg tables.

  #fig(s, "arg_rarefaction_curves")
]

#datatable(s, "depth")

#if f.diversity [
  == Alpha diversity
  Richness, Shannon, Gini-Simpson, the Hill numbers of order 1 and 2 and Pielou's evenness, for each profiler's species and each read-level ARG method's genes#refs(s, tabs: ("diversity",)). Richness and Shannon of a profiler are samples_qc's n_species and shannon. Richness grows with depth, so compare samples of similar depth, and never one method with another: each has its own unit and cutoff.

  #datatable(s, "diversity")
]
