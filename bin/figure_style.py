"""Shared figure style of BugBuster: the run summary's figures (bin/summary_figures.py) and the stage figures
(report_unify.py, taxonomy_report.py, taxonomy_phyloseq.py, blobplot.py, arg_blobplot.py, bin_quality_report.py,
bin_tax_report.py) all draw with it.

- widths: journal columns of 89, 120 and 183 mm, at the exact size (never bbox_inches="tight", which changes it);
  heights follow the content, at most 247 mm (an A4 page less its margins)
- font: Inter, from the static TTFs of conda-forge's font-inter (in the report image's <prefix>/fonts). The package
  also ships CFF .otf files and a variable font; only the static TTFs are registered, so a PDF embeds TrueType
  (pdf.fonttype 42) and every run picks the same files. SVG text stays text, with the faces it uses embedded as
  WOFF2 @font-face data, so the file renders the same without Inter installed and stays editable
- colour: CATEGORY for categories, with MARKERS as a second cue where points or lines carry them; one ramp per kind
  of data for quantities (RAMPS: taxonomy and MAGs blue, ARGs and metals brown, functions purple), white for 'not
  detected'; TIERS and QUALITY for the two ordered classes; HIGHLIGHT (crimson) only for low depth, cutoffs and failed
  checks, always with a dagger, a ring or a dashed line beside it. Checked by tests/bin/test_figure_style.sh
- type: 7 pt base, 6 pt ticks and legends, 8 pt titles, nothing smaller; sample labels up to 80 samples, and above
  that only group labels (the caption names the low-depth samples, the interactive HTML version every one)
- samples: natural order (V2 before V10) inside their group, group brackets; above 60 samples a heatmap has samples
  as rows (with samples as columns, 120 of them at 183 mm leave 1.2 mm each); low-depth samples hatched, with lines
  and not a fill pattern, and their labels marked with a dagger
- files: <key>.pdf, <key>.svg, <key>.png (600 dpi) and <key>.csv (the plotted values) with no timestamp in the
  metadata, so a rerun on the same data writes the same PDF and SVG bytes
"""

import base64
import math
import os
import re
import sys
from pathlib import Path

MM = 1 / 25.4
WIDTH_MM = {"single": 89, "one_half": 120, "double": 183}
MAX_H_MM = 247
FONT = "Inter"
PNG_DPI = 600
INK, MUTED, GRID = "#1A1A1A", "#4B5563", "#E1E4E8"
# Categories: every pair, the highlight included, stays apart in normal vision and under simulated protanopia,
# deuteranopia and tritanopia (OKLab distance 9.4 or more); at least 3:1 on white. Lighter tints follow above seven.
CATEGORY = ["#0D6ABB", "#CC7200", "#804C74", "#25A37E", "#5C2602", "#9284EB", "#391F7F"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]  # the marker of each category where points carry it
OTHER = "#C3C7CD"
NOT_DETECTED = "#FFFFFF"  # an empty cell, framed by the cell grid
HIGHLIGHT = "#C4122F"     # low depth, cutoffs and failed checks; never a category, never in a ramp
LOW_DEPTH = HIGHLIGHT
DETECTED = "#295892"
# Quantities: one hue per kind of data, even lightness steps, the lowest step clear of the white of an empty cell
RAMPS = {"taxonomy": ["#D1EBFB", "#A6D3F2", "#7FBBE8", "#5DA2DB", "#4189C9", "#306FB1", "#295892", "#204173", "#162C56"],
         "arg": ["#F3E4CA", "#E6C89A", "#D9AA6C", "#CB8D41", "#B97113", "#9F5900", "#854300", "#692F00", "#4F1C00"],
         "function": ["#EDE0FD", "#D8C1F6", "#C2A3EC", "#AC86DE", "#956BCC", "#7D54B3", "#644193", "#4D3074", "#361F56"]}
TIERS = {1: "#391F7F", 2: "#8272DD", 3: "#C3BAF3", 4: "#E3E5E9"}        # ordered, darkest = tier 1
QUALITY = {"high": "#162C56", "medium": "#5DA2DB", "low": "#C3C7CD"}     # ordered: the MAG ramp
QUALITY_MARKERS = {"high": "D", "medium": "o", "low": "^"}
DAGGER = "†"
BASE_PT, SMALL_PT, TITLE_PT = 7, 6, 8
LW_THIN = 0.35
VERTICAL_ABOVE = 60   # samples as rows above this many samples
LABELS_UP_TO = 80     # 6 pt labels of 80 samples fit a 247 mm page; above, groups are labelled only
MAX_ROWS = 60         # rows of a heatmap at 6 pt; the source CSV and the interactive version keep the others
_FACES = {("normal", "normal"): "Regular", ("bold", "normal"): "Bold", ("normal", "italic"): "Italic",
          ("bold", "italic"): "BoldItalic", ("500", "normal"): "Medium", ("600", "normal"): "SemiBold"}
_READY = {"done": False, "inter": False}


def font_dir():
    """Directory with Inter's static TTF and WOFF2 files: $BB_FONT_DIR, else <python prefix>/fonts (conda's
    font-inter installs there; CONDA_PREFIX is not set inside the pipeline's containers)."""
    return Path(os.environ.get("BB_FONT_DIR") or Path(sys.prefix) / "fonts")


def font_files(weights=("Regular", "Bold", "Italic", "BoldItalic", "Medium", "SemiBold"), ext="ttf"):
    d = font_dir()
    return [d / f"{FONT}-{w}.{ext}" for w in weights if (d / f"{FONT}-{w}.{ext}").exists()]


def setup():
    """matplotlib with the Agg backend, Inter registered (static TTFs only) and the shared rcParams. Returns True
    when Inter is available; without it (a standalone run outside the report image) the figures use matplotlib's
    default font, with a warning."""
    import matplotlib
    matplotlib.use("Agg")
    if _READY["done"]:
        return _READY["inter"]
    from matplotlib import font_manager
    files = font_files()
    fm = font_manager.fontManager
    if files:
        for f in files:
            fm.addfont(str(f))
        keep = {str(f) for f in files}
        # drop every other Inter file matplotlib may know (.otf, InterVariable): with them, glyphs can come from a
        # CFF font, and the PDF embeds a font of another type
        fm.ttflist = [e for e in fm.ttflist if not (e.name.startswith(FONT) and e.fname not in keep)]
    else:
        print(f"WARNING: no {FONT} TTF in {font_dir()}: figures use matplotlib's default font", file=sys.stderr)
    matplotlib.rcParams.update({
        "font.family": FONT if files else "DejaVu Sans", "font.size": BASE_PT, "axes.titlesize": TITLE_PT,
        "axes.titleweight": "bold", "axes.labelsize": BASE_PT, "xtick.labelsize": SMALL_PT,
        "ytick.labelsize": SMALL_PT, "legend.fontsize": SMALL_PT, "legend.title_fontsize": SMALL_PT,
        "figure.titlesize": TITLE_PT, "figure.titleweight": "bold", "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "text.color": INK, "axes.labelcolor": INK,
        "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.axisbelow": True,
        "xtick.minor.size": 1.2, "ytick.minor.size": 1.2,
        "lines.linewidth": 0.75, "patch.linewidth": 0.5, "pdf.fonttype": 42,
        "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100,
        "savefig.dpi": PNG_DPI, "savefig.facecolor": "white", "legend.frameon": False,
        "axes.titlelocation": "left", "figure.constrained_layout.h_pad": 0.03,
        "figure.constrained_layout.w_pad": 0.03, "svg.hashsalt": "bugbuster",
    })
    _READY.update(done=True, inter=bool(files))
    return _READY["inter"]


def width_class(n_columns, single_up_to=14):
    """'single' (89 mm) for up to single_up_to sample columns or bars, else 'double' (183 mm)."""
    return "single" if n_columns <= single_up_to else "double"


def figsize(width="double", height_mm=100):
    """(width, height) in inches; width is 'single', 'double' or a number of mm; the height is capped."""
    w = WIDTH_MM[width] if isinstance(width, str) else float(width)
    return w * MM, max(20, min(float(height_mm), MAX_H_MM)) * MM


def sample_layout(n):
    """How n samples are drawn on a sample axis: label font size (pt; 0 = no sample labels, groups only), whether a
    heatmap puts samples on rows, and the size of one sample's row or column in mm (a label's height)."""
    fs = SMALL_PT if n <= LABELS_UP_TO else 0
    cell = SMALL_PT * 0.3528 * 1.05 if fs else max(0.8, 175 / n)
    return {"fs": fs, "vertical": n > VERTICAL_ABOVE, "cell_mm": cell, "labels": fs > 0}


def ramp(domain):
    """The colour map of a kind of data ('taxonomy', 'arg' or 'function'); an empty cell is white."""
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list(f"bb_{domain}", RAMPS[domain], N=256)
    cm.set_bad(NOT_DETECTED)
    return cm


def number_label(v):
    """A tick value in its own unit: 0.01, 1, 200, 10\u207b\u2074 (superscript characters, so nothing is under 6 pt)."""
    if v <= 0 or 1e-3 <= v < 1e5:
        return f"{v:g}"
    e = math.floor(math.log10(v) + 1e-9)
    m = v / 10 ** e
    up = str(e).translate(str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079"))
    return ("" if abs(m - 1) < 1e-6 else f"{m:g}\u00d7") + "10" + up


def log_ticks(lo, hi, most=6):
    """Round tick values of a log scale from lo to hi: decades, thinned to `most`; between decades too (1-2-5, 1-3 or
    every digit) when the scale holds fewer than three. At least two ticks, all inside the scale."""
    a, b = math.floor(math.log10(lo)), math.ceil(math.log10(hi))

    def inside(ms):
        return [float(f"{m}e{e}") for e in range(a, b + 1) for m in ms if lo * 0.999 <= m * 10.0 ** e <= hi * 1.001]
    decades = inside((1,))
    if len(decades) >= 3:
        return decades[::math.ceil(len(decades) / most)]
    for ms in ((1, 2, 5), (1, 3), range(1, 10)):
        t = inside(ms)
        if 2 <= len(t) <= most:
            return t
    if len(decades) == 2:
        return decades
    # a narrow range without round values (11.3M to 19.6M): steps of 5, 2 or 1 in the first digit, or a later one
    for digit in range(6):
        for base in (5, 2, 1):
            step = base * 10.0 ** (math.floor(math.log10(lo)) - digit)
            t = [float(f"{k * step:.9g}") for k in range(math.ceil(lo / step), math.floor(hi / step) + 1)]
            if 2 <= len(t) <= most:
                return t
    return [lo]


def log_axis(axis, lo, hi, label=number_label, most=6):
    """Ticks of a log axis that runs from lo to hi, labelled in the values' own unit."""
    from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
    t = log_ticks(lo, hi, most)
    axis.set_major_locator(FixedLocator(t))
    axis.set_major_formatter(FixedFormatter([label(x) for x in t]))
    axis.set_minor_locator(NullLocator())


REST = ("Other", "other", "no-hit", "unassigned", "unclassified", "multiple classes")


def category_colors(names, other=REST):
    """A colour per name in the order given, then the same colours in a lighter tint; names meaning 'the rest' are
    grey and take no slot ('unclassified' a darker grey than the pooled 'other': a figure can have both)."""
    out, i = {}, 0
    for n in names:
        if n in other:
            out[n] = {"no-hit": "#E3E5E9", "multiple classes": "#6B7280", "unclassified": "#9AA1AB",
                      "unassigned": "#9AA1AB"}.get(n, OTHER)
            continue
        out[n] = tint(CATEGORY[i % len(CATEGORY)], min(0.7, 0.45 * (i // len(CATEGORY))))
        i += 1
    return out


def category_markers(names, other=REST):
    """A marker per name, in step with category_colors; 'the rest' is a dot. The lighter tint of a colour gets another
    marker than the colour itself."""
    named = [n for n in names if n not in other]
    k = len(MARKERS)
    return {n: MARKERS[(named.index(n) + 3 * (named.index(n) // k)) % k] if n in named else "o" for n in names}


def tint(color, share=0.6):
    """A colour mixed with white."""
    import matplotlib.colors as mc
    return mc.to_hex(tuple(c + (1 - c) * share for c in mc.to_rgb(color)))


def short_count(n):
    """10000000 -> '10M', 1500000 -> '1.5M', 250000 -> '250k', 2700000000 -> '2.7B' (billion; not 'G', which reads
    as gigabases): the form of samples_qc's depth classes, so figures, report and tables write a count the same
    way."""
    for div, suffix in ((1e9, "B"), (1e6, "M"), (1e3, "k")):
        if abs(n) >= div:
            return f"{n / div:.3g}{suffix}"
    return f"{n:.0f}"


def count_axis(ax, most=6):
    """The x axis of read counts on a log scale, labelled 1M, 10M; called once its limits are final."""
    log_axis(ax.xaxis, *ax.get_xlim(), label=lambda v: short_count(v) if v >= 1 else f"{v:g}", most=most)


def clip_label(text, n=40):
    """A long label cut to n characters in its middle: the end of a gene or function name often tells it from its
    neighbours (the source CSV and the interactive version keep it whole)."""
    text = str(text)
    if len(text) <= n:
        return text
    tail = (n - 1) // 3
    return text[: n - 1 - tail].rstrip() + "\u2026" + text[-tail:].lstrip()


def label_text(s, low):
    return f"{s} {DAGGER}" if s in low else str(s)


def sample_ticks(ax, samples, low, axis, fs, rotation=90):
    """Sample tick labels; low-depth samples in the highlight colour with a dagger. fs 0: no labels."""
    pos = range(len(samples))
    if not fs:
        (ax.set_xticks if axis == "x" else ax.set_yticks)([])
        return
    labels = [label_text(s, low) for s in samples]
    if axis == "x":
        ax.set_xticks(pos, labels, rotation=rotation, fontsize=fs)
        ticks = ax.get_xticklabels()
    else:
        ax.set_yticks(pos, labels, fontsize=fs)
        ticks = ax.get_yticklabels()
    for t, s in zip(ticks, samples):
        if s in low:
            t.set_color(LOW_DEPTH)


def group_spans(samples, groups):
    """[(group, first index, last index)] of consecutive samples with the same group."""
    spans, start = [], 0
    for i in range(1, len(samples) + 1):
        if i == len(samples) or groups[i] != groups[start]:
            spans.append((groups[start], start, i - 1))
            start = i
    return spans


def group_brackets(ax, samples, groups, axis, separator="white", side=None, offset=0.01):
    """Group names beside brackets outside the sample axis, with a separator line between groups. axis 'x': the
    brackets above the plot; 'y': right of it (side 'left' puts them left)."""
    if not any(groups):
        return
    for i, (g, a, b) in enumerate(group_spans(samples, groups)):
        if axis == "x":
            if i and separator:
                ax.axvline(a - 0.5, color=separator, lw=0.8)
            y = 1 + offset
            ax.annotate("", xy=(a - 0.4, y), xytext=(b + 0.4, y), xycoords=("data", "axes fraction"),
                        arrowprops={"arrowstyle": "-", "lw": 0.5, "shrinkA": 0, "shrinkB": 0},
                        annotation_clip=False)
            ax.text((a + b) / 2, y + 0.004, str(g), transform=ax.get_xaxis_transform(), ha="center",
                    va="bottom", fontsize=SMALL_PT, clip_on=False)
        else:
            if i and separator:
                ax.axhline(a - 0.5, color=separator, lw=0.8)
            x = -offset if side == "left" else 1 + offset
            ax.annotate("", xy=(x, a - 0.4), xytext=(x, b + 0.4), xycoords=("axes fraction", "data"),
                        arrowprops={"arrowstyle": "-", "lw": 0.5, "shrinkA": 0, "shrinkB": 0},
                        annotation_clip=False)
            ax.text(x + (-0.008 if side == "left" else 0.008), (a + b) / 2, str(g),
                    transform=ax.get_yaxis_transform(), ha="right" if side == "left" else "left", va="center",
                    rotation=90 if side == "left" else 270, fontsize=SMALL_PT, clip_on=False)


def hatch(ax, x0, x1, y0, y1, spacing_mm=1.3, lw=0.45):
    """Diagonal lines over the box x0..x1, y0..y1 (data units), drawn as lines, not as a fill pattern. They are placed
    by save(), once the layout is final, so they run at 45 degrees at any panel size."""
    ax.figure.__dict__.setdefault("_bb_hatch", []).append((ax, x0, x1, y0, y1, spacing_mm, lw))


def freeze_layout(fig):
    """Lay the figure out once, for all its files. At the PNG's resolution: text is measured in whole pixels, and at
    screen resolution a label comes out too short and is cut at the page's edge."""
    engine = fig.get_layout_engine()
    if engine is None:
        return
    dpi = fig.dpi
    fig.dpi = PNG_DPI
    engine.execute(fig)
    fig.set_layout_engine("none")
    fig.dpi = dpi


def draw_hatches(fig):
    """Draw the lines hatch() asked for, on the final layout: a white line under a grey one, readable on the light and
    the dark end of every ramp."""
    from matplotlib.collections import LineCollection
    todo = fig.__dict__.pop("_bb_hatch", [])
    for ax, x0, x1, y0, y1, spacing, lw in todo:
        (px0, py0), (px1, py1) = ax.transData.transform([(x0, y0), (x1, y1)])
        px0, px1, py0, py1 = min(px0, px1), max(px0, px1), min(py0, py1), max(py0, py1)
        w, h, step = px1 - px0, py1 - py0, spacing * MM * fig.dpi * 2 ** 0.5
        inv, segs, c = ax.transData.inverted(), [], -w + step / 2
        while c < h:
            xa, xb = max(0.0, -c), min(w, h - c)
            if xb > xa:
                segs.append(inv.transform([(px0 + xa, py0 + xa + c), (px0 + xb, py0 + xb + c)]))
            c += step
        for color, width in (("white", lw * 2.4), (MUTED, lw)):
            ax.add_collection(LineCollection(segs, colors=color, linewidths=width, capstyle="butt", zorder=4),
                              autolim=False)


def hatch_samples(ax, samples, hatch_set, n_features, axis):
    """Hatch the cells of the samples in hatch_set ('not detected' there is unknown). axis: the sample axis."""
    for s0, s1 in runs([s in hatch_set for s in samples]):
        box = (s0 - 0.5, s1 + 0.5, -0.5, n_features - 0.5)
        hatch(ax, *(box if axis == "x" else box[2:] + box[:2]))


def runs(flags):
    """[(first, last)] of each run of true flags."""
    out = []
    for i, f in enumerate(flags):
        if f and out and out[-1][1] == i - 1:
            out[-1][1] = i
        elif f:
            out.append([i, i])
    return out


def cell_grid(ax, nx, ny):
    """Thin lines between the cells of a heatmap and around it, so an empty (white) cell is seen as a cell."""
    kw = {"color": GRID, "lw": LW_THIN, "zorder": 3, "clip_on": False}
    ax.vlines([i - 0.5 for i in range(nx + 1)], -0.5, ny - 0.5, **kw)
    ax.hlines([i - 0.5 for i in range(ny + 1)], -0.5, nx - 0.5, **kw)


class HatchPatch:
    """Legend entry of hatched cells or bars, in the same lines."""
    def __init__(self, label, face="white"):
        self.label, self.face = label, face

    def get_label(self):
        return self.label


class _HatchHandler:
    def legend_artist(self, legend, orig, fontsize, box):
        from matplotlib.lines import Line2D
        from matplotlib.patches import Rectangle
        x, y, w, h = box.xdescent, box.ydescent, box.width, box.height
        t = box.get_transform()
        box.add_artist(Rectangle((x, y), w, h, fc=orig.face, ec=MUTED, lw=LW_THIN, transform=t))
        for i in range(1, 4):
            c = -h + (w + h) * i / 4
            xa, xb = max(0, c), min(w, c + h)
            box.add_artist(Line2D([x + xa, x + xb], [y + xa - c, y + xb - c], color=MUTED, lw=0.45, transform=t))


def legend_columns(labels, width, most, handle_em=1.1, gap_em=1.0):
    """The number of legend columns, at most `most`, with which the labels fit a figure of that width (WIDTH_MM name):
    names from the data (species, samples) can be longer than any fixed number of columns has room for. handle_em,
    gap_em: the legend's handlelength and columnspacing."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextPath
    labels = [str(x) for x in labels if str(x)]
    font = FontProperties(size=SMALL_PT)
    size = [TextPath((0, 0), x, prop=font).get_extents().width for x in labels]
    room = WIDTH_MM[width] / 25.4 * 72 - 2 * SMALL_PT
    for n in range(min(most, len(labels)), 1, -1):
        rows = math.ceil(len(size) / n)  # matplotlib fills column by column
        columns = [max(size[i:i + rows]) for i in range(0, len(size), rows)]
        if sum(columns) * 1.03 + len(columns) * SMALL_PT * (handle_em + 0.8 + gap_em) <= room:
            return n
    return 1


def legend(fig, handles, **kw):
    """fig.legend for handles that can hold a HatchPatch."""
    kw.setdefault("handler_map", {HatchPatch: _HatchHandler()})
    return fig.legend(handles=handles, **kw)


def low_depth_handle(min_pairs=None, label=None, face="white"):
    text = label or (f"{DAGGER} below {short_count(min_pairs)} clean read pairs" if min_pairs else
                     f"{DAGGER} low depth")
    return HatchPatch(text, face)


def faces_used(svg_text):
    """Inter faces the text of an SVG uses, as file stems (Regular, Bold, ...). matplotlib writes each text's font
    in its style attribute: font-size, font-family and, when not regular, font-weight / font-style."""
    used = set()
    for m in re.finditer(r'style="([^"]*font-family:[^"]*)"', svg_text):
        css = dict((k.strip(), v.strip()) for k, _, v in (p.partition(":") for p in m.group(1).split(";")) if k)
        if FONT not in css.get("font-family", ""):
            continue
        style = "italic" if css.get("font-style") in ("italic", "oblique") else "normal"
        weight = {"400": "normal", "700": "bold", "800": "bold", "900": "bold"}.get(css.get("font-weight", "normal"),
                                                                                  css.get("font-weight", "normal"))
        used.add(_FACES.get((weight, style), "Regular" if weight in ("normal", "300", "200", "100") else "Bold"))
    return used or {"Regular"}


def embed_svg_fonts(path):
    """Add the WOFF2 data of the Inter faces an SVG's text uses as @font-face rules."""
    text = Path(path).read_text()
    faces = []
    for stem in sorted(faces_used(text)):
        f = font_dir() / f"{FONT}-{stem}.woff2"
        if not f.exists():
            continue
        style = "italic" if "Italic" in stem else "normal"
        weight = {"Bold": 700, "BoldItalic": 700, "Medium": 500, "SemiBold": 600}.get(stem, 400)
        faces.append(f"@font-face{{font-family:'{FONT}';font-weight:{weight};font-style:{style};"
                     f"src:url(data:font/woff2;base64,{base64.b64encode(f.read_bytes()).decode()}) "
                     "format('woff2')}")
    if faces:
        text = re.sub(r"(<svg\b[^>]*>)", lambda m: m.group(1) + "<style>" + "".join(faces) + "</style>", text,
                      count=1)
        Path(path).write_text(text)


def save(fig, outdir, key, source=None, formats=("pdf", "svg", "png")):
    """<key>.pdf / .svg / .png (600 dpi) at the figure's exact size, plus <key>.csv from source (a DataFrame of the
    plotted values), with no timestamps in the metadata. Returns the paths written."""
    import matplotlib.pyplot as plt
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    meta = {"pdf": {"CreationDate": None, "Producer": None}, "svg": {"Date": None}, "png": {"Software": None}}
    freeze_layout(fig)
    draw_hatches(fig)
    paths = []
    for ext in formats:
        p = outdir / f"{key}.{ext}"
        fig.savefig(p, facecolor="white", metadata=meta.get(ext, {}))
        paths.append(p)
    plt.close(fig)
    if "svg" in formats and _READY["inter"]:
        embed_svg_fonts(outdir / f"{key}.svg")
    if source is not None:
        p = outdir / f"{key}.csv"
        source.to_csv(p, index=False)
        paths.append(p)
    return paths


def placeholder(outdir, key, message, formats=("pdf", "svg", "png")):
    """A single-column figure holding only a message (a stage with nothing to plot), with an empty source CSV."""
    import matplotlib.pyplot as plt
    import pandas as pd
    setup()
    fig = plt.figure(figsize=figsize("single", 30))
    fig.text(0.5, 0.5, message, ha="center", va="center", fontsize=BASE_PT)
    return save(fig, outdir, key, pd.DataFrame({"message": [message]}), formats)
