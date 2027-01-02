#import "lib.typ": *
#let s = sec("depth")
#let f = s.facts

= Sequencing depth
#takeaway(s)
Whether a sample was sequenced deeply enough depends on the question: its community as a whole#if f.nonpareil [ (Nonpareil)]#if f.arg [, or the resistance genes a read-level method reports (#f.method_names)]. Every value here is computed per sample#refs(s, tabs: ("depth",)).

#if f.nonpareil [
  == Coverage of the community (Nonpareil)
  Nonpareil estimates how much of each sample's community its reads cover, from the redundancy of its R1 reads#refs(s, figs: ("nonpareil_curves",)). The dashed model reaches the 95 % line at the read pairs a sample would need for 95 % coverage.

  #interpret(s, slot: "coverage")

  #fig(s, "nonpareil_curves")
]

#if f.arg [
  == Resistance genes against depth
  #if f.curves [The rarefaction curves show how many genes each method would report with a share of the sample's reads#refs(s, figs: ("arg_rarefaction_curves",)). ]#if f.threshold != "0" [An #f.flag_names half-depth ratio below #f.threshold is listed under Attention. ]A sample with no gene has no ratio.

  #bullets(s.lists.methods)

  #f.trust The ratio describes the genes a method reports under its own cutoff, not the genes present. #f.load

  #interpret(s, slot: "arg")

  #fig(s, "arg_rarefaction_curves")
]

#datatable(s, "depth")

#if f.diversity [
  == Alpha diversity
  Richness, Shannon, Gini-Simpson, the Hill numbers of order 1 and 2 and Pielou's evenness, for each profiler's species#if f.arg [ and each read-level ARG method's genes]#refs(s, tabs: ("diversity",)).

  #interpret(s, slot: "diversity")

  #datatable(s, "diversity")
]
