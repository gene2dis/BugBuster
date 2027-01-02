"""The checks of figure_check.sh, on what poppler read from each figure's PDF and on the SVG beside it.

figure_check.py <directory>: figures.tsv (number, PDF path) and, per number, <n>.fonts (pdffonts) and <n>.bbox
(pdftotext -bbox). The SVG gives the text sizes (the PDF only has boxes) and the full text of every label: text that
lies wholly outside the page is missing from the PDF's words, text that reaches over the edge has a box that does.
"""

import csv
import html
import re
import sys
from collections import Counter
from pathlib import Path

WIDTHS_MM = (89, 120, 183)
MAX_HEIGHT_MM = 247
MIN_PT = 6
PT_MM = 25.4 / 72
OPERATORS = re.compile(r">=|<=|\+/-|->|!=")


def svg_texts(svg):
    """[(text, size in pt)] of every text element; matplotlib writes the size in px at 72 per inch, that is in pt."""
    out = []
    for attrs, body in re.findall(r"<text\b([^>]*)>(.*?)</text>", svg, re.S):
        sizes = [float(x) for x in re.findall(r"(?:font-size:\s*|\bfont:[^;\"]*?)([\d.]+)px", attrs + body)]
        text = " ".join(html.unescape(re.sub(r"<[^>]+>", "", body)).split())
        if text:
            out.append((text, min(sizes) if sizes else None))
    return out


def pdf_words(bbox):
    """(page width, page height, [(word, x0, y0, x1, y1)]) in pt."""
    w, h = (float(x) for x in re.search(r'<page width="([\d.]+)" height="([\d.]+)"', bbox).groups())
    words = [(html.unescape(m[4]), *(float(x) for x in m[:4])) for m in
             re.findall(r'<word xMin="([-\d.]+)" yMin="([-\d.]+)" xMax="([-\d.]+)" yMax="([-\d.]+)">(.*?)</word>', bbox)]
    return w, h, words


def over_edge(words, w, h):
    """The words whose letters reach over the edge. Along the text a box ends with the last letter; across it, the box
    also holds the line's empty space above and below the letters, about a quarter of its thickness."""
    out = []
    for text, x0, y0, x1, y1 in words:
        flat = (x1 - x0) >= (y1 - y0) or len(text) < 3
        slack = 0.25 * min(x1 - x0, y1 - y0)
        sx, sy = (0.3, max(slack, 0.3)) if flat else (max(slack, 0.3), 0.3)
        if x0 < -sx or y0 < -sy or x1 > w + sx or y1 > h + sy:
            out.append(text)
    return out


def column_names(source):
    """The plotted table's column names that are codes, not words."""
    if not source.exists():
        return set()
    with open(source, newline="") as fh:
        return {c for c in next(csv.reader(fh), []) if "_" in c}


def check(pdf, fonts, bbox):
    problems = []
    w, h, words = pdf_words(bbox)
    wmm, hmm = w * PT_MM, h * PT_MM
    if min(abs(wmm - x) for x in WIDTHS_MM) > 0.3:
        problems.append(f"width {wmm:.1f} mm, not {' / '.join(map(str, WIDTHS_MM))}")
    if hmm > MAX_HEIGHT_MM + 0.3:
        problems.append(f"height {hmm:.1f} mm, above {MAX_HEIGHT_MM}")
    rows = [x for x in fonts.splitlines()[2:] if x.strip()]
    for row in rows:
        name, embedded = row.split()[0], row.split()[-5]
        if embedded != "yes" or "TrueType" not in row or "Inter" not in name:
            problems.append(f"font not Inter as embedded TrueType: {' '.join(row.split()[:4])}")
    texts = svg_texts(pdf.with_suffix(".svg").read_text())
    small = sorted({(size, text) for text, size in texts if size is not None and size < MIN_PT - 0.01})
    if small:
        problems.append(f"text under {MIN_PT} pt: " + ", ".join(f"{t!r} ({s:g})" for s, t in small[:4])
                        + (f" and {len(small) - 4} more" if len(small) > 4 else ""))
    if texts and any(size is None for _, size in texts):
        problems.append("text whose size the SVG does not give")
    edge = over_edge(words, w, h)
    lost = Counter("".join("".join(t.split()) for t, _ in texts)) - Counter("".join(x[0] for x in words))
    if edge:
        problems.append("text over the edge of the page: " + ", ".join(repr(x) for x in edge[:4]))
    elif lost:
        problems.append(f"letters of the labels missing from the page: {''.join(sorted(lost.elements()))[:40]!r}")
    codes = column_names(pdf.with_suffix(".csv"))
    for text, _ in texts:
        if OPERATORS.search(text):
            problems.append(f"ASCII operator: {text!r}")
        if "log10" in text:
            problems.append(f"log10 in place of the unit: {text!r}")
        if codes & set(re.findall(r"\w+", text)):
            problems.append(f"column name as a label: {text!r}")
    return problems


def main():
    d = Path(sys.argv[1])
    n = bad = 0
    for line in (d / "figures.tsv").read_text().splitlines():
        i, pdf = line.split("\t")
        n += 1
        problems = check(Path(pdf), (d / f"{i}.fonts").read_text(), (d / f"{i}.bbox").read_text())
        bad += bool(problems)
        for p in problems:
            print(f"{pdf}: {p}")
    print(f"{n} figures checked, {bad} with a problem")
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
