#import "lib.typ": *
#let s = sec("metal_biocide")
#let f = s.facts

= Metal and biocide resistance
#takeaway(s)
#for p in s.lists.intro [
  #p

]
#interpret(s)

#if f.reads [
  == In the reads
  #s.lists.reads.at(0)#refs(s, figs: ("metal_biocide_read_heatmap",), tabs: ("read_samples", "read_genes")).

  #for p in s.lists.reads.slice(1) [
    #p

  ]

  #fig(s, "metal_biocide_read_heatmap")

  #datatable(s, "read_samples")

  #datatable(s, "read_genes")
]

#if f.contigs [
  == On the contigs
  #s.lists.contigs.at(0)#refs(s, figs: ("metal_biocide_contig_heatmap",), tabs: ("contig",)).

  #for p in s.lists.contigs.slice(1) [
    #p

  ]

  #fig(s, "metal_biocide_contig_heatmap")

  #datatable(s, "contig")

  === Mobile context
  #bullets(s.lists.mobile)

  === With resistance genes on the same contig
  #f.cooccurrence#refs(s, tabs: ("cooccurrence",)).

  #datatable(s, "cooccurrence")

  === How close to the reference proteins
  #f.identity#refs(s, tabs: ("identity",)).

  #datatable(s, "identity")
]

#if f.mags [
  == In the MAGs
  #s.lists.mags.at(0)#refs(s, tabs: ("mags",)).

  #for p in s.lists.mags.slice(1) [
    #p

  ]

  #datatable(s, "mags")
]
