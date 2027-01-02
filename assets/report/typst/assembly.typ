#import "lib.typ": *
#let s = sec("assembly")

= Assembly
#takeaway(s)
#s.facts.n_assemblies MEGAHIT assembl#if s.facts.n_assemblies == 1 [y] else [ies]#refs(s, tabs: ("stats",)). Only contigs kept by the length filter go on to binning, contig taxonomy, ARGs and functions, and reads that are not on contigs are outside every contig-based table#refs(s, tabs: ("read_use",)).

#if "n_empty" in s.facts [
  #s.facts.n_empty assembl#if s.facts.n_empty == 1 [y] else [ies] kept no contig after the length filter (#s.facts.empty\; see #tabref(s, "stats")). Such an assembly has no binning, contig taxonomy, contig ARG or contig functional results, and its samples keep only their read-level results.
]

#if "n_groups" in s.facts [
  The co-assemblies#if s.facts.groups_partial [ of the results directories with groups] are one per group of samples (#s.facts.n_groups group#if s.facts.n_groups != 1 [s]): each pools its group's samples#if has(s, "tables", "read_use") [, and #tabref(s, "read_use") gives each sample's group].
]

#if "bbnorm" in s.facts [
  BBNorm normalised the reads given to MEGAHIT#if s.facts.bbnorm_partial [ in the results directories where it ran]. Only the assembler input was reduced: every alignment, depth and count uses the full clean reads.
]

#interpret(s)

#datatable(s, "stats")
#datatable(s, "read_use")
