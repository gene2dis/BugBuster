#import "lib.typ": *
#show: setup

#block(below: 4pt, text(19pt, weight: "bold", d.run.title))
#text(9.5pt, fill: muted)[Generated #d.run.generated#if d.run.pipeline_version != "" [ by BugBuster #d.run.pipeline_version] from #d.run.n_samples #pl(d.run.n_samples, "sample") (#d.run.batches.join(", ")).]
#v(6pt)
// the outline's title is a level 1 heading, which starts a page (lib.typ): here it stays on the title page
#{
  show heading: it => block(above: 1.2em, below: 9pt, text(15pt, it.body))
  outline(depth: 2, indent: 1em)
}

// one file per section present, in the order Python gives; the data dictionary and the sample pages with their
// index are in the HTML report only
// (a further profiler's taxonomy section, taxonomy_<profiler>, has no file of its own: the taxonomy template)
#import "taxonomy_section.typ": taxonomy-section
#for s in d.sections {
  if s.id == "dictionary" or s.id == "samples" { } else if s.template == "taxonomy" and s.id != "taxonomy" { taxonomy-section(s) } else { include (s.id + ".typ") }
}
