#import "lib.typ": *
#let s = sec("overview")
#let f = s.facts

= Overview
This summary covers #f.n_samples #pl(f.n_samples, "sample") from #f.n_batches results director#if f.n_batches == 1 [y] else [ies] (#f.batches)#if f.at("median_clean", default: none) != none [, with a median of #f.median_clean clean read pairs]. #f.stages_ran of #f.stages_total pipeline stages ran#refs(s, tabs: ("stages",)).

#if s.lists.attention.len() > 0 [
  == Attention
  #for a in s.lists.attention [
    *#a.title*
    #bullets(a.items.map(i => i.text))
  ]
]
#tier-legend(s)

// stage, one column per results directory (sharing at most 48 %), what the summary takes; capped tables lose the last
#let sh = s.tables.stages.pdf.header
#let nb = sh.len() - 2
#datatable(s, "stages", widths: if sh.last() == "In this summary" {
  (24%,) + (calc.min(12%, 48% / nb),) * nb + (1fr,)
} else { auto })

#f.not_run

== Samples and sequencing depth
#f.n_low of #f.n_samples #pl(f.n_samples, "sample") #pl(f.n_low, "has", many: "have") fewer than #f.min_pairs clean read pairs#if f.n_low > 0 [ (#f.low_samples)]#[;] a gene or taxon missing from a low-depth sample is unknown, not absent#refs(s, figs: ("qc_read_fate",), tabs: ("samples",)). The HTML report has one page per sample, listed in #raw("report/samples.html").

#interpret(s)

#fig(s, "qc_read_fate")
#datatable(s, "samples")
