#import "lib.typ": *

// One profiler's taxonomy section. s is the section's data: "taxonomy" for the primary (or only) profiler,
// "taxonomy_<profiler>" for each further one of --taxonomic_profiler; s.facts.keys holds its figure names.
#let taxonomy-section(s) = {
  let k = s.facts.keys
  [
= #s.title
Community composition from #s.facts.db#if s.facts.n_species != none [; #s.facts.n_species species #pl(s.facts.n_species, "was", many: "were") detected in at least one sample]#if s.facts.at("stops_at", default: none) != none [. The profile stops at #s.facts.stops_at level (`--bracken_tax_level`), so there is no species count, diversity or species table, and species of the watchlist are not evaluated]. The heatmaps show the union of each sample's most abundant taxa on a log scale#refs(s, figs: (k.species, k.genus))\; the bars show proportions#refs(s, figs: (k.bars,)).

#if s.facts.several [
  #if s.facts.primary [#s.facts.profiler is the primary profiler of this summary (the first listed in `--taxonomic_profiler`): the sample table#if s.facts.at("motus", default: none) == none [, the read fate] and the overview use it, and its tables are `taxonomy_*`.] else [#s.facts.profiler is a further profiler of this run; the primary one is #s.facts.primary_profiler. Its tables are #raw(s.facts.table_stem + "*") and its sample columns end in #raw("_" + s.facts.profiler).] Each profiler has its own reference database and its own definition of abundance, so their tables are reported side by side and never combined.
]

#let mo = s.facts.at("motus", default: none)
#if mo != none [
  mOTUs profiles the reads that fall on its marker genes, a small share of a sample. Abundance is the share among the mOTUs it assigned, and one row is a mOTU: two mOTUs can share a species name, and the species tables sum them. Its taxonomy is GTDB#if mo.gtdb != "" [ #mo.gtdb] (the release of the mOTUs database), which can differ from the release another profiler's database uses.#if mo.inserts_text != "" [ #mo.inserts_text] A profile resting on few marker inserts is low-confidence: mOTUs then calls few species and leaves a large unassigned share.
]

#fig(s, k.species)
#fig(s, k.genus)
#fig(s, k.bars)
#if has(s, "figures", k.watchlist) [
  == Watchlist
  Priority pathogens and other watchlist taxa found in the samples#refs(s, figs: (k.watchlist,), tabs: ("watchlist",)). Detection is not culture.
]
#fig(s, k.watchlist)
#datatable(s, "watchlist")
#datatable(s, "prevalence")
  ]
}
