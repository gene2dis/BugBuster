// Shared layout of the BugBuster summary PDF. Everything shown comes from data.json, written by
// bin/summary_report.py (numbers, captions, table rows, figure and table numbers); the section files hold the
// prose only.
#let d = json("data.json")
#let accent = rgb("#0D6ABB")
#let muted = luma(95)
#let sec(id) = d.sections.find(x => x.id == id)
#let has(s, kind, key) = s.at(kind).at(key, default: none) != none

#let setup(body) = {
  set document(title: d.run.title, date: none)
  set page(paper: "a4", margin: (x: 13.5mm, top: 19mm, bottom: 17mm),
    header: context { if counter(page).get().first() > 1 [
      #set text(7pt, fill: muted); #d.run.title #h(1fr) #d.run.generated ] },
    footer: context [#set text(7pt, fill: muted); #h(1fr) #counter(page).display("1 / 1", both: true)])
  set text(font: "Inter", size: 9pt, lang: "en")
  set par(justify: true, leading: 0.6em, spacing: 0.9em)
  set heading(numbering: "1.1")
  show heading.where(level: 1): it => { pagebreak(weak: true); set text(15pt); block(below: 9pt, it) }
  show heading.where(level: 2): set text(11pt)
  show heading: set block(above: 1.2em, below: 0.6em)
  show link: set text(fill: accent)
  set list(indent: 0.4em, spacing: 0.55em)
  body
}

// "Figure 3" / "Table 5" for the prose (numbers from Python, as in the HTML)
#let figref(s, key) = if has(s, "figures", key) [Figure #s.figures.at(key).no] else []
#let tabref(s, slot) = if has(s, "tables", slot) [Table #s.tables.at(slot).no] else []
// " (Figure 2, Table 5)" for the figures and tables that are drawn; nothing when none is, so no sentence keeps an
// empty parenthesis (R5-05)
#let refs(s, figs: (), tabs: ()) = {
  let items = figs.filter(k => has(s, "figures", k)).map(k => figref(s, k))
  items += tabs.filter(k => has(s, "tables", k)).map(k => tabref(s, k))
  if items.len() > 0 [ (#items.join[, ])] else []
}

// the word that goes with a count: pl(n, "gene"), pl(n, "assembly", many: "assemblies"), pl(n, "is", many: "are").
// Write every count of the run's results with it: a fixed plural reads "1 genes" in a small run
#let pl(n, one, many: none) = if n == 1 { one } else if many != none { many } else { one + "s" }

// a table cell or header with the places where a long name may wrap: after _ : / ; (a zero-width space). Without
// them a name such as aminoglycoside:aminocoumarin runs into the next column
#let wrappable(x) = x.replace(regex("[_:/;]"), m => m.text + "\u{200b}")

#let isnum(x) = {
  let t = x.replace(",", "").replace("%", "").trim()
  t.len() > 0 and t.match(regex("^[-+]?[0-9]*\.?[0-9]+(e[-+]?[0-9]+)?$")) != none
}

// a numbered table: caption above, header repeated on every page, zebra rows, numbers right-aligned, the
// row/column cap note below; landscape page when it is wide
#let datatable(s, slot, size: 6.5pt, widths: auto) = {
  if not has(s, "tables", slot) { return }
  let t = s.tables.at(slot)
  if t.pdf == none { return }
  let p = t.pdf
  if p.rows.len() == 0 {
    // an empty table keeps its number, as in the HTML
    block(above: 8pt, below: 10pt, text(8pt)[*Table #t.no.* #t.caption #text(fill: muted)[No rows.]])
    return
  }
  let n = p.header.len()
  let body = {
    block(breakable: false, below: 4pt, text(8pt)[*Table #t.no.* #t.caption])
    set text(size)
    table(
      columns: if widths == auto { n } else { widths },
      stroke: none, inset: (x: 3.5pt, y: 2.2pt),
      fill: (_, y) => if y > 0 and calc.even(y) { luma(245) },
      align: (x, y) => if y > 0 and isnum(p.rows.at(y - 1).at(x)) { right } else { left },
      table.header(..p.header.map(h => text(weight: "bold", wrappable(h)))),
      table.hline(stroke: 0.5pt),
      ..p.rows.flatten().map(wrappable)
    )
    if p.note != "" { block(above: 3pt, text(7pt, fill: muted, p.note)) }
  }
  if p.landscape { page(flipped: true, body) } else { block(above: 8pt, below: 10pt, body) }
}

// a figure from its SVG at the size it was drawn (89, 120 or 183 mm), caption below, never split from it
#let fig(s, key) = {
  if not has(s, "figures", key) { return }
  let f = s.figures.at(key)
  let img = if f.height_mm > 222 { image("figures/" + key + ".svg", height: 222mm) } else {
    image("figures/" + key + ".svg", width: calc.min(f.width_mm, 183) * 1mm) }
  block(breakable: false, above: 10pt, below: 12pt, {
    align(center, img)
    v(3pt)
    set text(7.5pt)
    set par(justify: false)
    [*Figure #f.no. #f.title.* #f.caption]
  })
}

#let bullets(items) = list(..items.map(x => [#x]))

// the section's one-sentence takeaway, its "How to interpret" box and the ARG tier legend (texts from
// bin/summary_interpret.py)
#let takeaway(s) = if s.takeaway != "" { block(above: 0.9em, below: 1em, text(weight: "semibold", s.takeaway)) }
#let guide(title, rows) = block(breakable: false, above: 10pt, below: 12pt, width: 100%, fill: luma(245), radius: 3pt,
  inset: (x: 9pt, y: 8pt), {
    set text(8pt)
    set par(justify: false)
    text(weight: "semibold", title)
    v(2pt)
    grid(columns: (27mm, 1fr), column-gutter: 8pt, row-gutter: 6pt,
      ..rows.map(((term, body)) => (text(weight: "semibold", term), body)).flatten())
  })
#let interpret(s, slot: "box") = {
  let lines = s.boxes.at(slot, default: ())
  if lines.len() == 0 { return }
  guide("How to interpret", lines.map(l => (l.label, {
    for p in l.parts { p.text; p.refs.map(r => cite(label(r.key))).join() }
  })))
}
#let tier-legend(s) = {
  if s.lists.tier_legend.len() == 0 { return }
  guide("ARG tiers (this pipeline's own groups, not a published ranking; the rules are in Methods)", s.lists.tier_legend)
}
