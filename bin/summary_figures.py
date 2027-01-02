"""Figures of bin/results_summary.py, in the shared style of bin/figure_style.py: each figure is written as PDF,
SVG and PNG (600 dpi) at an exact journal width, with its plotted values as CSV. FigureWriter keeps one record per
figure (title, caption, report section, source data and, for the large figures, the data of their interactive
Vega-Lite version, built by bin/summary_interactive.py for the HTML report)."""

import math
import re

import numpy as np
import pandas as pd

import figure_style as fs

fs.setup()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

from summary_args import METHOD_LABELS  # noqa: E402
from summary_common import CPGE_LABEL, NA_NOT_RUN, strip_gtdb  # noqa: E402
from summary_docs import profile_words, tool_label  # noqa: E402
from summary_metal_biocide import compound_label, compound_matrix  # noqa: E402
from summary_taxonomy import genus_rank, species_rank  # noqa: E402


class FigureWriter:
    def __init__(self, outdir, min_pairs=None):
        self.dir = outdir / "figures"
        self.dir.mkdir(parents=True, exist_ok=True)
        self.records = []
        self.min_pairs = min_pairs

    def save(self, fig, key, title, caption, source, section, interactive=None):
        """Write the figure files and keep its record. interactive: the data of the HTML's Vega-Lite version
        ({'kind': 'heatmap' | 'read_fate', ...}; None for a figure shown static only)."""
        w, h = fig.get_size_inches()
        fs.save(fig, self.dir, key, source)
        self.records.append({"key": key, "title": title, "caption": caption, "section": section,
                             "width_mm": round(w * 25.4, 1), "height_mm": round(h * 25.4, 1),
                             "interactive": interactive})


short_count = fs.short_count  # also the depth classes of samples_qc (results_summary.py)


# the three parts of a sample's raw read pairs, with their colours: the read-fate figure and the bar of a sample's
# report page (bin/summary_samples.py) name and colour them the same way
READ_FATE_PARTS = (("clean", fs.CATEGORY[0]), ("removed: host / contaminant", fs.CATEGORY[1]),
                   ("removed: read QC", fs.OTHER))


def display_names(names):
    """GTDB suffixes removed for display, except where two names would then look alike."""
    disp = [strip_gtdb(n) for n in names]
    dup = {d for d in disp if disp.count(d) > 1}
    return [n if d in dup else d for n, d in zip(names, disp)]


def low_legend(fw, hatch_label=None, labels=True):
    """labels: the samples are labelled, so the dagger of a low-depth one is in the figure."""
    text = fs.low_depth_handle(fw.min_pairs, hatch_label).get_label()
    return fs.HatchPatch(text if labels else text.replace(f"{fs.DAGGER} ", ""))


def low_note(cols, low):
    """The caption's list of low-depth samples, for a figure of more samples than it has labels for."""
    names = [s for s in cols if s in low]
    if not names or fs.sample_layout(len(cols))["labels"]:
        return ""
    more = f" and {len(names) - 20} more" if len(names) > 20 else ""
    return (f" Above {fs.LABELS_UP_TO} samples only groups are labelled; the low-depth samples are "
            f"{', '.join(names[:20])}{more}.")


def one_sample_bars(fw, key, title, caption, data, shown, sample, domain, value_label, section, src, row_groups, pal,
                    italic, hatched, empty):
    """The rows of a heatmap as bars, for one sample: a single column of colours would say less. Counts on a linear
    axis, other values on a log axis."""
    v = data.iloc[:, 0].fillna(0).values
    pos = v[v > 0]
    counts = bool((pos == np.round(pos)).all())
    lo = 0 if counts else 10 ** math.floor(math.log10(pos.min()) - 1e-9)
    hi = pos.max() * 1.12 if counts else 10 ** math.ceil(math.log10(pos.max() * 1.05))
    m = len(v)
    fig, ax = plt.subplots(figsize=fs.figsize("one_half", m * 2.9 + 22), layout="constrained")
    color = [pal[g] for g in row_groups] if row_groups is not None else fs.RAMPS[domain][5]
    ax.barh(range(m), np.where(v > 0, v, lo) - lo, left=lo, color=color, height=0.72, ec=fs.INK, lw=fs.LW_THIN)
    if counts:
        ax.set_xlim(0, hi)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    else:
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        fs.log_axis(ax.xaxis, lo, hi)
    for i, x in enumerate(v):
        text = empty if x <= 0 else f"{x:.0f}" if counts or x >= 100 else f"{x:.2g}"
        ax.annotate(text, (max(x, lo), i), xytext=(2, 0), textcoords="offset points", va="center",
                    fontsize=fs.SMALL_PT, color=fs.INK if x > 0 else fs.MUTED, annotation_clip=False)
    ax.set_yticks(range(m), shown, fontstyle="italic" if italic else "normal")
    ax.set_ylim(m - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(f"{value_label}{'' if counts else ', log scale'}: {sample}{' ' + fs.DAGGER if hatched else ''}")
    if row_groups is not None:
        names = list(dict.fromkeys(row_groups))
        fs.legend(fig, [Patch(fc=pal[x], ec=fs.INK, lw=fs.LW_THIN, label=d)
                        for x, d in zip(names, display_names(names))],
                  loc="outside lower left", ncol=fs.legend_columns(display_names(names), "one_half", 4),
                  handlelength=1.0, handleheight=0.8)
    fw.save(fig, key, title, caption, src, section)


def pick_rows(data, limit):
    """(positions of the rows to draw, k): every sample's k highest rows for the largest k that fits the limit, then
    the rows with the highest values; k is 0 when one row per sample is already too many."""
    values = data.fillna(0).values
    rank = np.argsort(np.argsort(-values, axis=0, kind="stable"), axis=0, kind="stable")
    best = np.where(values > 0, rank, len(data)).min(axis=1)  # a row's best place in any sample
    k = 0
    while (best <= k).sum() <= limit and k < len(data):
        k += 1
    first = np.flatnonzero(best < k)
    rest = [i for i in np.argsort(-values.max(axis=1), kind="stable") if best[i] >= k]
    return np.sort(np.concatenate([first, rest[:limit - len(first)]]).astype(int)), k


def heatmap(fw, key, title, caption, mat, row_labels, cols, groups, low, hatch_cols, cbar_label, section,
            vmin=None, vmax=None, row_groups=None, row_group_title="", feature_name="feature", value_name="value",
            italic=False, hatch_label=None, domain="arg", display=None, strip=None, empty="not detected",
            hatched="", label_chars=42, ranked=False):
    """Heatmap of mat (features x samples) on a log colour scale, the colour bar in the values' own unit. Up to 60
    samples they are columns, above that rows; one sample is drawn as bars. Low-depth and not-run samples
    (hatch_cols) are hatched; domain names the colour ramp (figure_style.RAMPS); row_groups (one label per feature,
    e.g. phylum) adds a colour strip with its legend; strip = (labels, {label: colour}) does so without a column in
    the source data; display: row labels of the figure, when they are not row_labels. Above MAX_ROWS pick_rows()
    chooses the rows that are drawn (ranked: the rows come in order of importance, and the first are drawn). The caption gets
    the key of what was drawn: empty and hatched say what a cell without a colour and a hatched one mean. The source
    data and the interactive version keep every row."""
    data = mat.reindex(columns=cols).apply(pd.to_numeric, errors="coerce").astype(float)
    if not (data > 0).any().any():
        return
    long = data.copy()
    long.index = list(row_labels)
    long.index.name = feature_name
    src = long.reset_index().melt(id_vars=feature_name, var_name="sample", value_name=value_name)
    src.insert(1, "group", src["sample"].map(dict(zip(cols, groups))))
    src["low_depth"] = src["sample"].isin(low)
    src["hatched"] = src["sample"].isin(hatch_cols)
    if row_groups is not None:
        disp = dict(zip(dict.fromkeys(row_groups), display_names(list(dict.fromkeys(row_groups)))))
        src["row_group"] = src[feature_name].map(dict(zip(row_labels, [disp[g] for g in row_groups])))
    src = src[[feature_name, "sample", "group", "low_depth", "hatched"]
              + (["row_group"] if row_groups is not None else []) + [value_name]]
    shown = list(display if display is not None else row_labels)
    sgroups, pal = strip if strip else (row_groups, None)
    if sgroups is not None and pal is None:
        pal = fs.category_colors(list(dict.fromkeys(sgroups)))
    lowest, highest = float(data[data > 0].min().min()), float(data.max().max())
    vmin = math.log10(lowest) if vmin is None else vmin
    vmax = math.log10(highest) if vmax is None else vmax
    if vmax - vmin < 0.3:
        vmin, vmax = vmin - 0.15, vmax + 0.15
    interactive = {"kind": "heatmap", "frame": src, "feature": feature_name, "value": value_name,
                   "features": list(row_labels), "samples": list(cols), "groups": list(groups), "low": sorted(low),
                   "domain": [10 ** float(vmin), 10 ** float(vmax)], "legend": cbar_label, "ramp": domain,
                   "row_group": "row_group" if row_groups is not None else None,
                   "row_group_title": row_group_title, "italic": italic}
    n = len(cols)
    has_empty = not (data.drop(columns=[c for c in cols if c in hatch_cols]) > 0).all().all()
    if n > 1:
        caption += (" Colour: log scale" + (f"; white: {empty}" if has_empty else "") + (f"; hatched: {hatched}" if hatched and hatch_cols else "")
                    + (f"; {fs.DAGGER} and red labels: low-depth samples" if low and fs.sample_layout(n)["labels"]
                       else "") + "." + low_note(cols, low))
    elif hatched and hatch_cols:
        caption += f" {fs.DAGGER}: {hatched}."
    elif cols[0] in low:
        caption += f" {fs.DAGGER}: low-depth sample, where '{empty.split(',')[0]}' can mean missed."
    if len(data) > fs.MAX_ROWS:
        keep, each = (np.arange(fs.MAX_ROWS), 0) if ranked else pick_rows(data, fs.MAX_ROWS)
        which = f"the first {fs.MAX_ROWS} rows" if ranked else f"{fs.MAX_ROWS} rows" if each else \
            f"the {fs.MAX_ROWS} rows with the highest values"
        more = "" if not each else \
            f" (every sample's {f'{each} highest' if each > 1 else 'highest'}, then the highest of all)"
        caption += f" Only {which} are drawn{more}; the source data hold all {len(data)}."
        data, shown = data.iloc[keep], [shown[i] for i in keep]
        sgroups = [sgroups[i] for i in keep] if sgroups is not None else None
    shown = [fs.clip_label(x, label_chars) for x in shown]
    m = len(data)
    if n == 1:
        one_sample_bars(fw, key, title, caption, data, shown, cols[0], domain, cbar_label, section, src,
                        sgroups, pal, italic, cols[0] in hatch_cols or cols[0] in low, empty.split(",")[0])
        return
    lay = fs.sample_layout(n)
    vertical = lay["vertical"]
    pt = fs.SMALL_PT * 0.3528
    longest = max((len(x) for x in shown), default=4) * pt * 0.52  # feature label length, mm
    width = "double" if vertical or n > 14 else "one_half" if longest > 26 or n > 8 else "single"
    slong = max((len(fs.label_text(s, low)) for s in cols), default=4) * pt * 0.55 if lay["labels"] else 0
    names = list(dict.fromkeys(sgroups)) if sgroups is not None else []
    keys = display_names(names) + ([empty.split(",")[0]] if has_empty else []) \
        + ([low_legend(fw, hatch_label).get_label()] if hatch_cols else [])
    ncol = fs.legend_columns(keys, width, 4 if width != "single" else 3)
    legend_mm = 13 + 3.2 * math.ceil((len(names) + 1 + bool(hatch_cols)) / ncol) + (3 if row_group_title else 0)
    if vertical:
        h_mm = n * lay["cell_mm"] + longest + legend_mm + 6
    else:
        h_mm = m * pt * 1.2 + slong + legend_mm + (5 if any(groups) else 0) + 4
    fig = plt.figure(figsize=fs.figsize(width, h_mm), layout="constrained")
    if vertical:
        gs = fig.add_gridspec(2 if names else 1, 1, height_ratios=[2, max(n * lay["cell_mm"], 20)] if names else [1])
    else:
        gs = fig.add_gridspec(1, 2 if names else 1, width_ratios=[2, fs.WIDTH_MM[width] - longest - 4] if names else [1])
    ax = fig.add_subplot(gs[-1, -1])
    z = np.ma.masked_invalid(data.where(data > 0).values.T if vertical else data.where(data > 0).values)
    im = ax.imshow(z, aspect="auto", cmap=fs.ramp(domain), norm=LogNorm(10 ** vmin, 10 ** vmax, clip=True),
                   interpolation="nearest")
    if not vertical or lay["cell_mm"] >= 1.5:
        fs.cell_grid(ax, *((m, n) if vertical else (n, m)))
    fs.hatch_samples(ax, cols, hatch_cols, m, "y" if vertical else "x")
    fs.sample_ticks(ax, cols, low, "y" if vertical else "x", lay["fs"])
    style = "italic" if italic else "normal"
    if names:
        idx = np.array([names.index(g) for g in sgroups])
        sax = fig.add_subplot(gs[0, 0], sharex=ax if vertical else None, sharey=None if vertical else ax)
        sax.imshow(idx[None, :] if vertical else idx[:, None], aspect="auto", interpolation="nearest",
                   cmap=ListedColormap([pal[x] for x in names]), vmin=-0.5, vmax=len(names) - 0.5)
        for sp in sax.spines.values():
            sp.set_visible(False)
        sax.tick_params(length=0, labelbottom=False, labelleft=False, bottom=False)
        for i in np.flatnonzero(np.diff(idx)):  # a white gap between two groups: told apart without their colour
            (sax.axvline if vertical else sax.axhline)(i + 0.5, color="white", lw=1.4)
            (ax.axvline if vertical else ax.axhline)(i + 0.5, color=fs.MUTED, lw=0.5, zorder=3.5)
    lax = sax if names else ax  # the labels stand outside the strip
    if vertical:
        lax.set_xticks(range(m), shown, rotation=90, fontsize=fs.SMALL_PT, fontstyle=style)
        lax.tick_params(axis="x", top=False, labeltop=True, labelbottom=False, length=0)
        if names:
            ax.tick_params(labelbottom=False, bottom=False)
    else:
        lax.set_yticks(range(m), shown, fontsize=fs.SMALL_PT, fontstyle=style)
        lax.tick_params(axis="y", labelleft=True)
        if names:
            ax.tick_params(labelleft=False)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    fs.group_brackets(ax, cols, groups, "y" if vertical else "x", separator=fs.INK)
    cb = fig.colorbar(im, ax=ax, location="bottom", shrink=0.45 if width == "double" else 0.8, aspect=25,
                      pad=max(0.02, 3 / h_mm),  # 3 mm: the sample labels of a figure of one or two rows need it
                      anchor=(0, 1))
    ticks = fs.log_ticks(10 ** vmin, 10 ** vmax)
    labels = [fs.number_label(t) for t in ticks]
    if ticks and lowest < 10 ** vmin * 0.999 and abs(math.log10(ticks[0]) - vmin) < 1e-6:
        labels[0] = "\u2264" + labels[0]
    cb.set_ticks(ticks, labels=labels)
    cb.minorticks_off()
    cb.set_label(f"{cbar_label}, log scale", fontsize=fs.SMALL_PT)
    cb.ax.tick_params(labelsize=fs.SMALL_PT, width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    handles = [Patch(fc=pal[x], ec="none", label=d) for x, d in zip(names, display_names(names))]
    if has_empty:
        handles.append(Patch(fc="white", ec=fs.MUTED, lw=fs.LW_THIN, label=empty.split(",")[0]))
    if hatch_cols:
        handles.append(low_legend(fw, hatch_label, lay["labels"]))
    if handles:
        fs.legend(fig, handles, title=row_group_title or None, loc="outside lower left",
                  ncol=ncol, handlelength=1.1, handleheight=0.8, columnspacing=0.9,
                  alignment="left")
    fw.save(fig, key, title, caption, src, section, interactive)


def plain_label(text):
    """A category name as a figure shows it: spaces for the underscores of the tables' codes (mutation_dependent)."""
    return str(text).replace("_", " ")


def label_rows(positions, widths, gap=1.0):
    """The row (0 = nearest the axis) of each label of a line of centred labels, so that no two of one row overlap.
    positions: label centres in ascending order, widths: label widths, gap: the least space between two labels, all
    in one unit."""
    ends, rows = [], []
    for x, w in zip(positions, widths):
        row = next((i for i, end in enumerate(ends) if x - w / 2 >= end + gap), len(ends))
        ends[row:row + 1] = [x + w / 2]
        rows.append(row)
    return rows


def fig_qc(fw, qc, cols, groups, low, min_pairs, depth_marks=(), show_classified=True):
    """Read fate per sample: share of raw read pairs kept / removed, clean read pairs (log), % classified
    (show_classified=False leaves the last panel out: mOTUs' value is not a share of reads)."""
    if "raw_pairs" not in qc or qc["raw_pairs"].isna().all():
        return
    q = qc.reindex(cols)
    n = len(cols)
    lay = fs.sample_layout(n)
    has_cls = show_classified and "classified_fraction" in q and q["classified_fraction"].notna().any()
    clean = (q["clean_pairs"] / q["raw_pairs"] * 100).values
    host = ((q["qc_pass_pairs"] - q["clean_pairs"]) / q["raw_pairs"] * 100).values
    qcr = (100 - q["qc_pass_pairs"] / q["raw_pairs"] * 100).values
    width = "double" if has_cls or n > 14 else "single"
    depth_marks = sorted({m for m in depth_marks if m > 0})
    ratios = [1.4, 1, 0.8][: 3 if has_cls else 2]
    pairs = q["clean_pairs"].astype(float).values
    finite = pairs[np.isfinite(pairs) & (pairs > 0)]
    xlim = None
    if len(finite):
        xlim = (10 ** math.floor(math.log10(min([finite.min(), min_pairs or finite.min()] + depth_marks) / 1.5)),
                10 ** math.ceil(math.log10(max(finite.max(), max(depth_marks, default=0)) * 1.05)))
    # the depth marks' labels are centred over their lines; labels that would touch go on separate rows
    mark_rows = [0] * len(depth_marks)
    if xlim:
        # a low estimate of the panel's width, after the sample names and the gaps between the panels
        names_mm = max((len(fs.label_text(s, low)) for s in cols), default=4) * (lay["fs"] or 0) * 0.3528 * 0.6
        panel_mm = max(5, fs.WIDTH_MM[width] - names_mm - 12) * ratios[1] / sum(ratios)
        per_decade = panel_mm / math.log10(xlim[1] / xlim[0])
        mark_rows = label_rows([math.log10(m) * per_decade for m in depth_marks],
                               [len(fs.short_count(m)) * fs.SMALL_PT * 0.3528 * 0.65 for m in depth_marks])
    h_mm = n * lay["cell_mm"] + 26 + (4 + 2.7 * max(mark_rows) if depth_marks else 0)
    fig, axes = plt.subplots(1, len(ratios), figsize=fs.figsize(width, h_mm), sharey=True, layout="constrained",
                             gridspec_kw={"width_ratios": ratios})
    y = np.arange(n)
    a1, a2 = axes[0], axes[1]
    parts = [(vals, lab, col) for vals, (lab, col) in zip((clean, host, qcr), READ_FATE_PARTS)]
    left = np.zeros(n)
    for vals, lab, col in parts:
        v = np.nan_to_num(vals)
        a1.barh(y, v, left=left, color=col, label=lab, height=0.8, ec="white", lw=fs.LW_THIN)
        left += v
    a1.set_xlim(0, 100)
    a1.set_xlabel("% of raw read pairs")
    fs.sample_ticks(a1, cols, low, "y", lay["fs"])
    a1.set_ylim(n - 0.5, -0.5)
    bars = a2.barh(y, pairs, color=fs.CATEGORY[0], height=0.8, lw=0)
    for b, s in zip(bars, cols):
        if s in low:
            b.set_facecolor(fs.OTHER)
            fs.hatch(a2, xlim[0] if xlim else 1, b.get_width(), b.get_y(), b.get_y() + b.get_height())
    a2.set_xscale("log")
    if xlim:
        a2.set_xlim(*xlim)
    fs.count_axis(a2)
    if min_pairs > 0:  # --min-clean-pairs 0 flags nothing, and 0 is off a log axis
        a2.axvline(min_pairs, color=fs.LOW_DEPTH, ls="--", lw=0.6)
    for mark, row in zip(depth_marks, mark_rows):
        a2.axvline(mark, color=fs.MUTED, ls=":", lw=0.6)
        a2.annotate(fs.short_count(mark), (mark, 1.0), xycoords=a2.get_xaxis_transform(), xytext=(0, 1 + 7.5 * row),
                    textcoords="offset points", color=fs.MUTED, fontsize=fs.SMALL_PT, va="bottom", ha="center",
                    annotation_clip=False)
    a2.set_xlabel("clean read pairs (log scale)")
    if has_cls:
        a3 = axes[2]
        pct = (q["classified_fraction"] * 100).values
        a3.barh(y, np.nan_to_num(pct), color=fs.CATEGORY[2], height=0.8, lw=0)
        a3.set_xlim(0, 100)
        a3.set_xlabel("% classified (profiler)")
    for ax in axes:
        ax.tick_params(axis="y", length=0)
        for g, a, b in fs.group_spans(cols, groups)[1:] if any(groups) else []:
            ax.axhline(a - 0.5, color=fs.INK, lw=0.4)
    fs.group_brackets(axes[-1], cols, groups, "y", separator=None, offset=0.03)
    handles, labels = a1.get_legend_handles_labels()
    if low:
        h = low_legend(fw, labels=bool(lay["labels"]))
        handles.append(h)
        labels.append(h.get_label() + " (dashed line)")
    fs.legend(fig, handles, labels=labels, loc="outside lower center", ncol=4 if width == "double" else 2, handlelength=1.2,
               columnspacing=1.0)
    src = pd.DataFrame({"sample": cols, "group": groups, "low_depth": [s in low for s in cols],
                        "raw_pairs": q["raw_pairs"].values, "qc_pass_pairs": q["qc_pass_pairs"].values,
                        "clean_pairs": q["clean_pairs"].values, "pct_clean": clean, "pct_removed_host": host,
                        "pct_removed_qc": qcr})
    if has_cls:
        src["pct_classified"] = (q["classified_fraction"] * 100).values
    marks = f"; dotted lines mark {', '.join(fs.short_count(m) for m in depth_marks)} clean read pairs" \
        if depth_marks else ""
    fw.save(fig, "qc_read_fate", "Read fate per sample",
            "Left: share of raw read pairs kept (clean), removed as host or contaminant, and removed by read QC. "
            f"{'Middle' if show_classified else 'Right'}: clean read pairs (log scale); the dashed line is the low-depth "
            f"cutoff ({min_pairs:,} pairs), "
            f"and hatched bars{f' and {fs.DAGGER} labels' if lay['labels'] else ''} mark samples below it{marks}." + low_note(cols, low)
            + (" Right: % of reads the taxonomic profiler classified." if has_cls else ""),
            src, "overview", {"kind": "read_fate", "frame": src, "samples": list(cols), "groups": list(groups),
                        "low": sorted(low), "min_pairs": min_pairs, "depth_marks": depth_marks,
                        "classified": bool(has_cls)})


def pick_taxa(wide, per_sample_k, cap=None):
    """Union of each sample's per_sample_k most abundant taxa (unassigned excluded), by maximum abundance."""
    chosen = set()
    for s in wide.columns:
        top = wide[s][wide[s] > 0].nlargest(per_sample_k).index
        chosen.update(top)
    chosen = [t for t in wide.index if t in chosen and not t.startswith("unassigned")]
    ranked = wide.loc[chosen].max(axis=1).sort_values(ascending=False, kind="stable")
    return list(ranked.index[:cap] if cap else ranked.index)


def parent_of(tx, rank, parent):
    """{taxon name at rank: its parent-rank name} from the lineage table."""
    tax = tx["tax"]
    if parent not in tax.columns or rank not in tax.columns:
        return {}
    pairs = tax[[rank, parent]].replace("", np.nan).dropna().drop_duplicates(rank)
    return dict(zip(pairs[rank], pairs[parent]))


def lineage_order(taxa, tx, rank):
    """Taxa grouped by phylum (largest phylum first), alphabetical within each phylum (GTDB suffixes ignored)."""
    phylum = next((r for r in tx["ranks"] if r.lower() == "phylum"), None)
    to_phylum = parent_of(tx, rank, phylum) if phylum else {}
    ph = {t: to_phylum.get(t, "unassigned") for t in taxa}
    ph_size = pd.Series(ph).value_counts()
    ordered = sorted(taxa, key=lambda t: (-ph_size[ph[t]], ph[t], strip_gtdb(t).lower(), t))
    return ordered, [ph[t] for t in ordered], phylum or "phylum"


def fig_taxonomy(fw, tx, cols, groups, low, per_sample, label, profiler=None):
    """profiler: a further profiler of --taxonomic_profiler, whose figures and section carry its name
    (taxonomy_<profiler>_species_heatmap, section taxonomy_<profiler>); None for the primary one."""
    sp, ge = species_rank(tx), genus_rank(tx)
    stem = f"taxonomy_{profiler}_" if profiler else "taxonomy_"
    section = f"taxonomy_{profiler}" if profiler else "taxonomy"
    # a profile that stops above species (tx["stop_rank"]) has no species figure, one above genus no genus figure
    named = {r for r in (sp, ge) if not tx["stop_rank"] or (tx["tax"][r] != "").any()}
    for rank, key in ((sp, f"{stem}species_heatmap"), (ge, f"{stem}genus_heatmap")):
        if rank not in named:
            continue
        wide = tx["wide"][rank].reindex(columns=cols).fillna(0)
        taxa = pick_taxa(wide, per_sample)
        if not taxa:
            continue
        taxa, phyla, phylum_label = lineage_order(taxa, tx, rank)
        heatmap(fw, key, f"{rank} relative abundance ({profile_words(label)})",
                f"Union of each sample's {per_sample} most abundant {rank.lower()} taxa ({len(taxa)} row"
                f"{'s' if len(taxa) != 1 else ''}), grouped by "
                f"{phylum_label.lower()} (colour strip, largest group first) and alphabetical within each.",
                wide.loc[taxa], display_names(taxa), cols, groups, low, set(), "relative abundance (%)",
                section, vmin=-2, vmax=2, row_groups=phyla, row_group_title=phylum_label,
                feature_name=rank.lower(), value_name="relative_abundance_pct", italic=True, domain="taxonomy")
    if ge not in named:
        return
    wide = tx["wide"][ge].reindex(columns=cols).fillna(0)
    taxa = pick_taxa(wide, 3, 12)
    if not taxa:
        return
    plot = wide.loc[taxa]
    other = (100 - plot.sum(axis=0)).clip(lower=0)
    # no Other bar when the named taxa cover every sample (below 0.01 points the rest is the profiler's rounding)
    has_other = bool((other >= 0.01).any())
    n = len(cols)
    lay = fs.sample_layout(n)
    width = fs.width_class(n)
    names = display_names(taxa)
    ncol = fs.legend_columns(names + ["Other"], width, 3)
    fig, ax = plt.subplots(figsize=fs.figsize(width, n * lay["cell_mm"] + 22 + 3 * math.ceil(len(taxa) / ncol)),
                           layout="constrained")
    pal = fs.category_colors(names + ["Other"])
    y = np.arange(n)
    left = np.zeros(n)
    for t, disp in zip(taxa, names):
        ax.barh(y, plot.loc[t].values, left=left, color=pal[disp], height=0.85, label=disp, ec="white",
                lw=fs.LW_THIN)
        left += plot.loc[t].values
    if has_other:
        ax.barh(y, other.values, left=left, color=pal["Other"], height=0.85, label="Other", ec="white",
                lw=fs.LW_THIN)
    ax.set_xlim(0, 100)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xlabel("relative abundance (%)")
    fs.sample_ticks(ax, cols, low, "y", lay["fs"])
    ax.tick_params(axis="y", length=0)
    for g, a, b in fs.group_spans(cols, groups)[1:] if any(groups) else []:
        ax.axhline(a - 0.5, color="white", lw=0.8)
    fs.group_brackets(ax, cols, groups, "y", separator=None, offset=0.02)
    leg = fig.legend(loc="outside lower center", ncol=ncol, handlelength=1.0, handleheight=0.8, columnspacing=0.8)
    for t in leg.get_texts():
        if t.get_text() != "Other":
            t.set_fontstyle("italic")
    src = plot.copy()
    src.index = names
    if has_other:
        src.loc["Other"] = other
    src = src.rename_axis(ge.lower()).reset_index().melt(id_vars=ge.lower(), var_name="sample",
                                                         value_name="relative_abundance_pct")
    src.insert(2, "group", src["sample"].map(dict(zip(cols, groups))))
    rest = "everything else is 'Other'" if has_other else "together they make up every sample"
    fw.save(fig, f"{stem}genus_bars", f"{ge} composition ({profile_words(label)})",
            f"Stacked {ge.lower()} abundance on a linear scale: the {len(taxa)} {ge.lower()} "
            f"{'taxon is' if len(taxa) == 1 else 'taxa are'} the union of "
            f"each sample's 3 most abundant (at most 12, by maximum abundance), each with one colour; {rest}. "
            f"Unlike the log-scale heatmap, the bars show proportions: which {ge.lower()} dominates a "
            "sample and how much of the community the named taxa cover." + low_note(cols, low), src, section)


def fig_watchlist(fw, wl_wide, wl_long, cols, groups, low, ani_interval=True, profiler=None):
    if wl_wide is None or wl_wide.empty:
        return
    det = wl_wide[wl_wide["n_samples_detected"] > 0]
    if det.empty:
        return
    n, m = len(cols), len(det)
    lay = fs.sample_layout(n)
    vertical = lay["vertical"]
    labels = [f"{t} (genus)" if r == "genus" else t for t, r in zip(det["taxon"], det["rank"])]
    width = fs.width_class(n) if not vertical else "double"
    h_mm = (n * lay["cell_mm"] + 45) if vertical else (m * 3.0 + 30 + (6 if any(groups) else 0))
    fig, ax = plt.subplots(figsize=fs.figsize(width, h_mm), layout="constrained")
    rows = []
    for i in range(m):
        vals = det.iloc[i][cols].astype(float).values
        unc = set()
        if wl_long is not None and not wl_long.empty:
            sub = wl_long[(wl_long["taxon"] == det.iloc[i]["taxon"]) & wl_long["uncertain"]]
            unc = set(sub["sample"])
        for j, v in enumerate(vals):
            rows.append({"taxon": labels[i], "sample": cols[j], "group": groups[j], "low_depth": cols[j] in low,
                         "relative_abundance_pct": v, "species_call_uncertain": cols[j] in unc})
        idx = np.where(vals > 0)[0]
        if not len(idx):
            continue
        sizes = 2 + 8 * (np.log10(vals[idx]) + 3).clip(0, 5)
        face = ["none" if cols[j] in unc else fs.DETECTED for j in idx]
        xs, ys = (np.full(len(idx), i), idx) if vertical else (idx, np.full(len(idx), i))
        ax.scatter(xs, ys, s=sizes, facecolors=face, edgecolors=fs.DETECTED, linewidths=0.5)
    feat_axis, samp_axis = ("x", "y") if vertical else ("y", "x")
    if vertical:
        ax.set_xticks(range(m), labels, rotation=90, fontsize=fs.SMALL_PT, fontstyle="italic")
        ax.xaxis.tick_top()
        ax.set_xlim(-0.5, m - 0.5)
        ax.set_ylim(n - 0.5, -0.5)
    else:
        ax.set_yticks(range(m), labels, fontsize=fs.SMALL_PT, fontstyle="italic")
        ax.set_ylim(m - 0.5, -0.5)
        ax.set_xlim(-0.5, n - 0.5)
    fs.sample_ticks(ax, cols, low, samp_axis, lay["fs"])
    ax.grid(axis=feat_axis, color=fs.GRID, lw=0.4)
    ax.tick_params(length=0)
    fs.group_brackets(ax, cols, groups, samp_axis, separator=fs.MUTED)
    handles = [Line2D([], [], ls="", marker="o", markersize=math.sqrt(2 + 8 * (math.log10(v) + 3)),
                      color=fs.DETECTED, label=lab) for v, lab in ((0.01, "0.01 %"), (1, "1 %"), (50, "50 %"))]
    # hollow dots exist only where the profiler reports an ANI interval (sylph)
    if ani_interval:
        handles.append(Line2D([], [], ls="", marker="o", markersize=3, markerfacecolor="none", color=fs.DETECTED,
                              label="species call uncertain"))
    fig.legend(handles=handles, title="relative abundance", loc="outside lower center", ncol=4, columnspacing=1.0)
    fw.save(fig, f"watchlist_{profiler}" if profiler else "watchlist",
            f"Watchlist taxa ({profiler})" if profiler else "Watchlist taxa",
            f"Watchlist taxa found in at least one sample ({len(det)} of the {len(wl_wide)} on the watchlist; the "
            "default list holds the ESKAPE pathogens and other WHO and CDC priority bacteria, see Methods for each "
            "taxon's source). Dot area scales with log abundance."
            + (" Hollow dots: sylph's ANI interval reaches below 95 %, so the species-level call is uncertain."
               if ani_interval else "")
            + " Low abundance can be index hopping or a related strain." + low_note(cols, low), pd.DataFrame(rows),
            f"taxonomy_{profiler}" if profiler else "taxonomy")


def gene_label(g):
    """A CARD gene name as a figure shows it: 'vanH gene in vanB cluster' is 'vanH (vanB cluster)'."""
    return re.sub(r"^(\S+) gene in (\S+) cluster$", r"\1 (\2 cluster)", str(g))


def fig_args(fw, arg, tables, samples, cols, groups, low, status, top_n, method="K-MARVEL"):
    gene = tables["arg_gene_rpkm"]
    num = gene[cols].apply(pd.to_numeric, errors="coerce")
    hatch = {s for s in cols if status[s] != "ok"}
    sel = gene["tier"] <= 2
    t1 = list(gene.index[(gene["tier"] == 1) & (num.max(axis=1) > 0)])
    t2 = num[sel & (gene["tier"] == 2)]
    t2 = list((t2 > 0).sum(axis=1).sort_values(ascending=False, kind="stable").index[: max(0, top_n - len(t1))])
    rows = t1 + t2
    if rows:
        labels = [f"{g} [T{int(gene.at[g, 'tier'])}]" for g in rows]
        best = " (its best-supported allele)" if method == "K-MARVEL" else " (summed over its CARD terms)"
        heatmap(fw, "arg_priority_heatmap", "Acquired ARGs: tier 1 and the most prevalent tier 2 genes",
                "RPKM (supporting read pairs per kb of reference gene per million clean read pairs), one "
                f"value per gene{best}, from {method}; every tier 1 gene found, then the tier 2 genes found in the "
                f"most samples (at most {top_n} rows).",
                num.loc[rows], labels, cols, groups, low, hatch, "RPKM", "args",
                feature_name="gene", value_name="rpkm", hatch_label=f"{fs.DAGGER} low depth or not run",
                hatched=f"low depth or {method} not run, where 'not detected' means unknown", ranked=True,
                display=[gene_label(g) for g in rows],
                strip=([f"tier {int(gene.at[g, 'tier'])}" for g in rows],
                       {f"tier {t}": c for t, c in fs.TIERS.items()}))
    dc = tables.get("arg_drug_class_rpkm")
    if dc is not None and not dc.empty and "acquired (tiers 1-2)" in dc.index.get_level_values(0):
        acq = dc.xs("acquired (tiers 1-2)", level="tier_group")
        if not acq.empty:
            acqn = acq[cols].apply(pd.to_numeric, errors="coerce")
            acqn = acqn.loc[acqn.max(axis=1).sort_values(ascending=False, kind="stable").index]
            heatmap(fw, "arg_drug_class_heatmap", "Acquired ARG abundance by drug class",
                    "Sum of the RPKM of the acquired genes (tiers 1-2) conferring resistance to each class. A gene "
                    "that confers resistance to several classes counts in each, so the rows are not additive.",
                    acqn, list(acqn.index), cols, groups, low, hatch, "RPKM", "args",
                    hatched="low depth or not run",
                    feature_name="drug_class", value_name="rpkm", hatch_label=f"{fs.DAGGER} low depth or not run")
    if "clean_pairs" not in samples:
        return
    acq_calls = arg[arg["tier"] <= 2]
    n_genes = acq_calls.groupby("sample")["gene"].nunique().reindex(cols).fillna(0)
    load = acq_calls.groupby("sample")["gene_rpkm"].sum().reindex(cols)
    depth = samples.loc[cols, "clean_pairs"].astype(float)
    ran = [s for s in cols if status[s] != NA_NOT_RUN]
    if not ran:
        return
    fig, axes = plt.subplots(1, 2, figsize=fs.figsize("one_half", 54), layout="constrained")
    kinds = [("sample", [s for s in ran if s not in low], fs.CATEGORY[0], "o"),
             ("low depth", [s for s in ran if s in low], fs.LOW_DEPTH, "^")]
    rpkm = load.fillna(0) + 1e-3
    for name, some, color, marker in kinds:
        axes[0].scatter(depth[some], n_genes[some], color=color, marker=marker, s=12, lw=0, label=name)
        axes[1].scatter(depth[some], rpkm[some], color=color, marker=marker, s=12, lw=0)
    axes[0].set_ylabel("distinct acquired genes")
    axes[0].yaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    # a log axis has no 0: a sample without an acquired gene, or whose calls have no RPKM, is drawn at 0.001, and the
    # caption says so (R5-10)
    zero = int((load[ran].fillna(0) == 0).sum())
    axes[1].set_yscale("log")
    fs.log_axis(axes[1].yaxis, *axes[1].get_ylim())
    axes[1].set_ylabel("total acquired RPKM (log scale)")
    for ax in axes:
        ax.set_xscale("log")
        fs.count_axis(ax, 5)
        ax.set_xlabel("clean read pairs (log scale)")
    if low:
        fig.legend(handles=[Line2D([], [], ls="", marker=marker, markersize=3.5, mew=0, color=color, label=name)
                            for name, _, color, marker in kinds], loc="outside lower center", ncol=2)
    src = pd.DataFrame({"sample": ran, "group": [groups[cols.index(s)] for s in ran],
                        "low_depth": [s in low for s in ran], "clean_pairs": depth[ran].values,
                        "acquired_genes": n_genes[ran].values, "acquired_rpkm": load[ran].fillna(0).values})
    fw.save(fig, "arg_vs_depth", "ARG detection versus sequencing depth",
            "Acquired genes (tiers 1-2) per sample against its clean read pairs. If the number of genes found rises "
            "with depth (left), shallow samples under-report ARGs: compare presence and absence only between samples "
            "of similar depth. Total RPKM (right) is normalised to depth and plotted as RPKM + 0.001, so a sample "
            "with total RPKM 0 (no acquired gene, or calls without an RPKM) sits at 0.001"
            + (f" ({zero} here)" if zero else "")
            + "; the source data hold the unshifted values. Red triangles: below the low-depth threshold.",
            src, "args")


def fig_method_upset(fw, comp, gene_sets, methods):
    """UpSet plot of the distinct genes each read-level ARG method detected (in any sample), bars split by tier."""
    if not gene_sets:
        return
    tier = comp.drop_duplicates("gene").set_index("gene")["tier"]
    inter = {}
    for g, ms in gene_sets.items():
        inter.setdefault(ms, []).append(g)
    combos = sorted(inter, key=lambda c: (-len(inter[c]), -len(c)))
    names = [METHOD_LABELS.get(m, m) for m in methods]
    nc = len(combos)
    fig = plt.figure(figsize=fs.figsize("one_half", 55 + 4 * len(methods)), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1, max(1.6, 0.7 * nc)], height_ratios=[3, 0.3 * len(methods) + 0.2])
    bar = fig.add_subplot(gs[0, 1])
    dots = fig.add_subplot(gs[1, 1], sharex=bar)
    sizes = fig.add_subplot(gs[1, 0], sharey=dots)
    bottom = np.zeros(nc)
    rows = []
    for t in (1, 2, 3, 4):
        h = np.array([sum(1 for g in inter[c] if tier.get(g) == t) for c in combos])
        for c, v in zip(combos, h):
            rows.append({"methods": " + ".join(METHOD_LABELS.get(m, m) for m in methods if m in c), "tier": t,
                         "genes": int(v)})
        if h.any():
            bar.bar(range(nc), h, bottom=bottom, color=fs.TIERS[t], width=0.62, label=f"tier {t}", ec=fs.INK,
                    lw=fs.LW_THIN)
            bottom += h
    for x, total in enumerate(bottom):
        bar.text(x, total, f"{int(total)}", ha="center", va="bottom", fontsize=fs.SMALL_PT)
    bar.set_ylabel("distinct genes")
    bar.legend(loc="upper right", handlelength=1.0)
    bar.tick_params(labelbottom=False, bottom=False)
    for x, c in enumerate(combos):
        ys = [i for i, m in enumerate(methods) if m in c]
        dots.scatter([x] * len(methods), range(len(methods)), s=14, color=fs.GRID, zorder=1, lw=0)
        dots.scatter([x] * len(ys), ys, s=14, color=fs.INK, zorder=2, lw=0)
        if len(ys) > 1:
            dots.plot([x, x], [min(ys), max(ys)], color=fs.INK, lw=1, zorder=2)
    dots.set_ylim(len(methods) - 0.5, -0.5)
    dots.set_xlim(-0.6, nc - 0.4)
    dots.set_xticks([])
    dots.tick_params(labelleft=False, length=0)
    for sp in dots.spines.values():
        sp.set_visible(False)
    totals = [sum(1 for ms in gene_sets.values() if m in ms) for m in methods]
    sizes.barh(range(len(methods)), totals, color=fs.MUTED, height=0.5, lw=0)
    # the axis runs to the left: the counts stand left of the bars, in the space kept for them
    for i, v in enumerate(totals):
        sizes.text(v, i, f"{v} ", va="center", ha="right", fontsize=fs.SMALL_PT, color=fs.INK)
    sizes.set_xlim(max(totals + [1]) * 1.9, 0)
    sizes.set_yticks(range(len(methods)), names)
    sizes.yaxis.tick_right()
    sizes.tick_params(axis="y", length=0)
    sizes.set_xlabel("genes per\nmethod")  # two lines: one is wider than this panel and was cut at the figure's edge
    sizes.spines["left"].set_visible(False)
    sizes.spines["right"].set_visible(True)
    fw.save(fig, "arg_method_upset", "Distinct ARGs found by each read-level method",
            "UpSet plot: each column is one combination of methods (filled dots), and its bar counts the distinct "
            "genes (alleles collapsed: KPC-2 and KPC-97 are both KPC) that exactly those methods detected in at "
            "least one sample, coloured by tier. Left: genes per method. [[rgi|RGI counts a gene when reads cover "
            "at least <<rgi_cov>> % of its best reference sequence. ]]Only samples every CARD method ran on are "
            "compared."
            + ARGS_OAP_NOTE * ("args_oap" in methods), pd.DataFrame(rows), "compare")


# the comparison figures' caption note when ARGs-OAP is compared (roadmap Phase 27b)
ARGS_OAP_NOTE = (" ARGs-OAP counts a CARD gene when at least <<min_hits>> of its hits map to it through argNorm (Loose "
                 "mappings never count).")


def fig_method_by_category(fw, comp, methods):
    """Distinct genes per tier/category: found by every method, or by one only (and, for K-MARVEL-only genes,
    whether RGI saw reads below its coverage cutoff)."""
    if comp.empty or len(methods) < 2:
        return
    flags = comp.groupby("gene").agg(tier=("tier", "first"), category=("category", "first"),
                                    **{m: (f"detected_{m}", "any") for m in methods})
    flags["below"] = comp.groupby("gene")["rgi_below_cutoff"].any() if "rgi_below_cutoff" in comp else False
    flags["label"] = "T" + flags["tier"].astype(str) + " " + flags["category"]
    allm = flags[methods].all(axis=1)
    parts = [(" + ".join(METHOD_LABELS.get(m, m) for m in methods), allm, fs.MUTED, False)]
    if len(methods) > 2:
        # with ARGs-OAP beside the two CARD methods: genes two of the three found
        some = (flags[methods].sum(axis=1) > 1) & ~allm
        parts.append(("two of the methods", some, fs.OTHER, False))
    colors = fs.CATEGORY
    for i, m in enumerate(methods):
        only = flags[m] & ~flags[[x for x in methods if x != m]].any(axis=1)
        if m == "kmarvel" and "rgi" in methods:
            parts.append((f"{METHOD_LABELS[m]} only, RGI below cutoff", only & flags["below"], colors[i], True))
            parts.append((f"{METHOD_LABELS[m]} only, RGI no reads", only & ~flags["below"], colors[i], False))
        else:
            parts.append((f"{METHOD_LABELS.get(m, m)} only", only, colors[i], False))
    cats = flags.groupby("label").agg(tier=("tier", "first"), n=("tier", "size"))
    cats = cats.sort_values(["tier", "n"], ascending=[True, False])
    labels = list(cats.index)
    n = len(labels)
    fig, ax = plt.subplots(figsize=fs.figsize("double", n * 2.6 + 24), layout="constrained")
    left = np.zeros(n)
    rows = []
    handles = []
    for name, mask, color, hatched in parts:
        vals = np.array([int((mask & (flags["label"] == lab)).sum()) for lab in labels])
        rows += [{"category": lab, "found_by": name, "genes": int(v)} for lab, v in zip(labels, vals)]
        # an empty part is not drawn: its outline would look like a count; the part keeps its legend entry
        face = fs.tint(color) if hatched else color
        ax.barh(range(n), np.where(vals > 0, vals, np.nan), left=left, color=face, height=0.7, ec="white",
                lw=fs.LW_THIN)
        if hatched:
            for i in np.flatnonzero(vals):
                fs.hatch(ax, left[i], left[i] + vals[i], i - 0.35, i + 0.35)
        handles.append(fs.HatchPatch(name, face) if hatched else Patch(fc=face, label=name))
        left += vals
    ax.set_yticks(range(n), [plain_label(x) for x in labels])
    for i in np.flatnonzero(np.diff(cats["tier"].values)):  # a line between two tiers
        ax.axhline(i + 0.5, color=fs.MUTED, lw=0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xlabel("distinct genes")
    fs.legend(fig, handles, loc="outside lower center", ncol=len(parts), handlelength=1.2, columnspacing=1.0)
    fw.save(fig, "arg_method_by_category", "ARG method agreement by tier and category",
            "Distinct genes per reporting tier and category, split by which methods found them in at least one "
            "sample.[[kmarvel&rgi| Hatched: K-MARVEL calls where RGI had reads below the coverage cutoff (partial "
            "coverage, not absence).]] T1 to T4: the reporting tier, with a line between two tiers." + ARGS_OAP_NOTE * ("args_oap" in methods),
            pd.DataFrame(rows), "compare")


def fig_sarg(fw, mat, cols, groups, low, hatch):
    """ARGs-OAP copies per cell per SARG type, samples as columns."""
    if mat is None or mat.empty:
        return
    num = mat[cols].apply(pd.to_numeric, errors="coerce")
    num = num[num.fillna(0).gt(0).any(axis=1)]
    if num.empty:
        return
    num = num.loc[num.max(axis=1).sort_values(ascending=False, kind="stable").index]
    heatmap(fw, "arg_sarg_type_heatmap", "ARGs-OAP (SARG): resistance gene copies per cell by type",
            "Copies per cell: SARG copies (reads weighted by the share of the reference they cover) summed "
            "per type, divided by the ARGs-OAP cell estimate; types ordered by their highest value.",
            num, [str(t).replace("_", " ") for t in num.index], cols, groups, low, hatch, "copies per cell",
            "sarg", feature_name="sarg_type", value_name="copies_per_cell",
            hatched="low depth, ARGs-OAP not run or no cell estimate",
            hatch_label=f"{fs.DAGGER} low depth, not run or not normalised")


def fig_metal_biocide_reads(fw, long, cols, groups, low, hatch):
    """Metal / biocide resistance gene copies per cell by compound, samples as columns (roadmap Phase 36d)."""
    if long is None or long.empty:
        return
    res = compound_matrix(long[long["sample"].isin(cols)], "sample", "copies_per_cell")
    if res is None:
        return
    mat, row_groups = res
    keep = mat.fillna(0).gt(0).any(axis=1)
    mat, row_groups = mat[keep], [g for g, k in zip(row_groups, keep) if k]
    if mat.empty:
        return
    heatmap(fw, "metal_biocide_read_heatmap", "Metal and biocide resistance genes in the reads, by compound",
            "Copies per cell (ARGs-OAP on the metal / biocide proteins of PanRes), summed over the genes of "
            "each compound. A gene with several compounds counts in full under each, so rows do not add up to the "
            "class totals. Antimicrobial drug classes are not shown: they come from multidrug pumps that PanRes "
            "also types as biocide, which still count under their biocide compound.",
            mat, [compound_label(c) for c in mat.index], cols, groups, low, hatch, "copies per cell",
            "metal_biocide", row_groups=row_groups, row_group_title="", feature_name="compound",
            value_name="copies_per_cell", hatch_label="not run or not normalised",
            hatched="not run on the sample, or ARGs-OAP could not normalise it")


def fig_metal_biocide_contigs(fw, contig):
    """Metal / biocide resistance genes per compound and assembly (gene counts)."""
    if contig is None or contig.empty:
        return
    several = contig["batch"].nunique() > 1
    df = contig.assign(_asm=(contig["batch"] + ": " + contig["assembly"]) if several else contig["assembly"])
    res = compound_matrix(df, "_asm")
    if res is None:
        return
    mat, row_groups = res
    cols = list(dict.fromkeys(df["_asm"]))
    heatmap(fw, "metal_biocide_contig_heatmap", "Metal and biocide resistance genes on the contigs, by compound",
            "Number of genes per compound and assembly (AMRFinderPlus stress genes and hits on PanRes). A "
            "gene with several compounds counts under each; antimicrobial drug classes are not shown. Only "
            "assemblies with a gene are drawn. Gene counts depend on how much of each community was "
            "assembled: compare assemblies with care. In the source data the column sample holds the assembly.",
            mat, [compound_label(c) for c in mat.index], cols, [""] * len(cols), set(), set(), "genes",
            "metal_biocide", row_groups=row_groups, row_group_title="", feature_name="compound",
            value_name="genes", empty="no gene")


def fig_cog(fw, mat, unit, cols, groups, low, hatch, backend, key="function_cog_heatmap", section="functional",
            level="read"):
    """COG functional categories x samples (read- or contig-level profile)."""
    num = mat.reindex(columns=cols).apply(pd.to_numeric, errors="coerce")
    if num.fillna(0).le(0).all().all():
        return
    unit_txt = CPGE_LABEL if unit == "cpge" else unit.upper() if unit == "tpm" else unit
    desc = mat["description"] if "description" in mat.columns else pd.Series("", index=mat.index)
    labels = [f"{a} {d}".strip() if isinstance(d, str) else str(a) for a, d in zip(mat.index, desc)]
    what = (f"the read-level profile ({tool_label(backend)})" if level == "read" else
            "the contig-level profile (eggNOG-mapper on the predicted genes)")
    heatmap(fw, key, f"Functional profile ({tool_label(backend)}): COG categories" if level == "read"
            else "Contig functional profile: COG categories",
            f"{unit_txt[0].upper()}{unit_txt[1:]} of each COG functional category, from {what}. A gene in several categories counts in "
            "each, so the categories do not add up.",
            num, labels, cols, groups, low, hatch, 'CPGE' if unit == 'cpge' else unit_txt, section,
            domain="function", feature_name="cog_category", value_name=unit if unit in ("cpge", "tpm") else "abundance",
            hatch_label=f"{fs.DAGGER} low depth or no estimate", empty="not found", label_chars=60,
            hatched=f"low depth, no MicrobeCensus estimate or no {'functional' if level == 'read' else 'contig'} "
                    "profile")


def fig_mag_quality(fw, mags):
    """CheckM2 completeness against contamination of every refined MAG, coloured by MIMAG tier."""
    if mags is None or mags.empty:
        return
    m = mags.copy()
    m["completeness_pct"] = pd.to_numeric(m["completeness_pct"], errors="coerce")
    m["contamination_pct"] = pd.to_numeric(m["contamination_pct"], errors="coerce")
    fig, ax = plt.subplots(figsize=fs.figsize("one_half", 74), layout="constrained")
    for tier in ("low", "medium", "high"):
        sub = m[m["quality_tier"] == tier]
        if len(sub):
            ax.scatter(sub["contamination_pct"], sub["completeness_pct"], s=11, color=fs.QUALITY[tier],
                       marker=fs.QUALITY_MARKERS[tier], ec="white", lw=0.35, clip_on=False,
                       zorder=3 + (tier == "high"), label=f"{tier} ({len(sub)})")
    gunc = "gunc_pass" in m.columns
    note = ""
    if gunc:
        # GUNC (--gunc_prediction) flags likely chimeras without changing the tier: an open circle around them
        fail = m[m["gunc_pass"].eq(False).fillna(False)]
        # a MAG without CheckM2 values is not drawn, so neither is its circle
        drawn = fail.dropna(subset=["completeness_pct", "contamination_pct"])
        if len(drawn):
            ax.scatter(drawn["contamination_pct"], drawn["completeness_pct"], s=30, facecolors="none",
                       edgecolors=fs.HIGHLIGHT, lw=0.7, clip_on=False, zorder=5, label=f"GUNC fail ({len(drawn)})")
            note = " Open circles: MAGs that fail GUNC (likely chimeras across lineages; the tier is unchanged)."
        elif m["gunc_pass"].notna().any():
            note = " No MAG failed GUNC."
    for x, y in ((5, 90), (10, 50)):
        ax.axhline(y, color=fs.MUTED, lw=0.5, ls=":", zorder=0)
        ax.axvline(x, color=fs.MUTED, lw=0.5, ls=":", zorder=0)
    ax.set_xlabel("contamination (%, CheckM2)")
    ax.set_ylabel("completeness (%, CheckM2)")
    ax.set_xlim(left=0)
    ax.set_ylim(top=101)
    # with GUNC the circles are in the legend too: the title names both
    handles, names = ax.get_legend_handles_labels()
    place = {"high": 0, "medium": 1, "low": 2}
    at = sorted(range(len(names)), key=lambda i: place.get(names[i].split()[0], 3))
    fig.legend([handles[i] for i in at], [names[i] for i in at], loc="outside right upper",
               title="MIMAG tier; circles: GUNC fail" if gunc else "MIMAG tier")
    src = m[["assembly", "batch", "bin", "completeness_pct", "contamination_pct", "quality_tier", "tier_basis"]
            + (["gunc_pass"] if gunc else [])]
    n_ass = m["assembly"].nunique()
    fw.save(fig, "mag_quality", "MAG quality",
            f"CheckM2 completeness against contamination of the {len(m)} refined MAG{'' if len(m) == 1 else 's'} of "
            f"{n_ass} assembl{'y' if n_ass == 1 else 'ies'}, coloured by MIMAG tier (high: > 90 % complete, < 5 % "
            "contaminated, with the 23S, 16S and 5S rRNA genes and at least 18 tRNA types; medium: ≥ 50 %, < 10 "
            "%). Dotted lines: the MIMAG cutoffs. [[!mag_functional|rRNA and tRNA genes were not checked, so no MAG "
            "is high.]]" + note, src, "mags")


def fig_mag_abundance(fw, ab, mags, cols, groups, low, max_rows=80):
    """Share of each sample's sequenced bases on each MAG (rows: MAGs, grouped by phylum)."""
    if ab is None or ab.empty or mags is None or mags.empty:
        return
    a = ab.copy()
    a["pct_sample_bases"] = pd.to_numeric(a["pct_sample_bases"], errors="coerce")
    # a MAG is batch + assembly + bin: two merged co-assemblies are both called 'coassembly'
    multi = mags["batch"].nunique() > 1

    def mag_key(d):
        key = d["assembly"].astype(str) + " " + d["bin"].astype(str)
        return d["batch"].astype(str) + ": " + key if multi else key
    a["mag"] = mag_key(a)
    mat = a.pivot_table(index="mag", columns="sample", values="pct_sample_bases", aggfunc="first")
    mat = mat.reindex(columns=[c for c in cols if c in mat.columns])
    if mat.empty or mat.fillna(0).le(0).all().all():
        return
    info = mags.assign(mag=mag_key(mags)).drop_duplicates("mag").set_index("mag")
    top = mat.max(axis=1).sort_values(ascending=False, kind="stable").index[:max_rows]
    ph = {k: (strip_gtdb(str(info.at[k, "phylum"])) if k in info.index and str(info.at[k, "phylum"]) not in
              ("", "nan") else "unclassified") for k in top}
    size = pd.Series(ph).value_counts()
    rows = sorted(top, key=lambda k: (-size[ph[k]], ph[k], -float(mat.loc[k].max())))
    genus = {k: strip_gtdb(str(info.at[k, "genus"])) if k in info.index and str(info.at[k, "genus"]) not in ("", "nan")
             else "" for k in rows}
    labels = [f"{k} {genus[k]}".strip() for k in rows]
    several = len(mags[["batch", "assembly"]].drop_duplicates()) > 1

    def short(k):
        """The figure's label: genus first, then the assembly (where there are several) and the bin."""
        return f"{genus[k] or 'no genus'}, {(k if several else k.split(' ', 1)[1]).replace('binette_', '')}"
    scols = list(mat.columns)
    sgroups = [groups[cols.index(s)] for s in scols]
    capped = len(mat) > max_rows
    heatmap(fw, "mag_abundance_heatmap", "MAG abundance per sample",
            "Share of each sample's sequenced bases on each MAG, "
            + (f"the {max_rows} MAGs with the highest share of the {len(mat)}, " if capped else f"{len(mat)} MAG{'' if len(mat) == 1 else 's'}, ")
            + "grouped by GTDB phylum (colour strip) and labelled by genus, "
            + ("assembly and bin." if several else "and bin."),
            mat.loc[rows], labels, scols, sgroups, low, set(), "% of sample bases", "mags",
            row_groups=[ph[k] for k in rows], row_group_title="phylum", domain="taxonomy", feature_name="mag",
            value_name="pct_sample_bases", display=[short(k) for k in rows],
            empty="no reads on the MAG, or (per-sample assembly) a MAG of another sample's assembly")


def fig_arg_contig_hosts(fw, hosts, top=20, top_classes=8):
    """ARG genes on contigs per host genus (all assemblies), stacked by ARG class."""
    if hosts is None or hosts.empty:
        return
    h = hosts.copy()
    h["arg_genes"] = pd.to_numeric(h["arg_genes"], errors="coerce").fillna(0)
    h["host"] = np.where(h["host_taxon"].fillna("").astype(str) == "", "unclassified", h["host_taxon"].astype(str))
    h.loc[(h["host_rank"] != "genus") & (h["host"] != "unclassified"), "host"] = \
        h["host"] + " (" + h["host_rank"].astype(str) + ")"
    by_host = h.groupby("host")["arg_genes"].sum().sort_values(ascending=False, kind="stable")
    hosts_kept = [x for x in by_host.index if x != "unclassified"][:top]
    n_hosts = len(hosts_kept)  # counted before the 'unclassified' row is added (R5-11)
    largest = by_host[hosts_kept].max() if hosts_kept else 0
    unclassified = "unclassified" in by_host.index
    if unclassified:
        hosts_kept.append("unclassified")
    classes = h.groupby("arg_class")["arg_genes"].sum().sort_values(ascending=False, kind="stable").index
    keep_cls = list(classes[:top_classes])
    h["class"] = np.where(h["arg_class"].isin(keep_cls), h["arg_class"], "other")
    mat = h[h["host"].isin(hosts_kept)].pivot_table(index="host", columns="class", values="arg_genes", aggfunc="sum",
                                                    fill_value=0)
    mat = mat.reindex(index=hosts_kept, columns=keep_cls + (["other"] if "other" in set(h["class"]) else []),
                      fill_value=0)
    # a bar of the unclassified contigs far longer than every host's would squeeze the hosts: the caption has its number
    apart = unclassified and 0 < 1.5 * largest < by_host["unclassified"]
    drawn = mat.drop(index="unclassified") if apart else mat
    n = len(drawn)
    fig, ax = plt.subplots(figsize=fs.figsize("one_half", n * 3.0 + 28), layout="constrained")
    pal = fs.category_colors(list(mat.columns))
    left = np.zeros(n)
    for c in mat.columns:
        ax.barh(range(n), drawn[c].values, left=left, color=pal[c], height=0.75, label=plain_label(c), ec="white",
                lw=fs.LW_THIN)
        left += drawn[c].values
    for i, v in enumerate(left):
        ax.annotate(f"{v:.0f}", (v, i), xytext=(2, 0), textcoords="offset points", va="center", fontsize=fs.SMALL_PT)
    ax.margins(x=0.08)
    ax.set_xlim(left=0)
    ax.set_yticks(range(n), drawn.index)
    for t in ax.get_yticklabels():
        if t.get_text() != "unclassified" and "(" not in t.get_text():
            t.set_fontstyle("italic")
    ax.set_ylim(n - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("ARG genes on contigs")
    fig.legend(title="ARG class (DeepARG)", loc="outside lower center", handlelength=1.0, columnspacing=0.8,
               ncol=fs.legend_columns([plain_label(c) for c in mat.columns], "one_half", 4))
    src = mat.rename_axis("host").reset_index().melt(id_vars="host", var_name="arg_class", value_name="arg_genes")
    fw.save(fig, "arg_contig_hosts", "ARG genes on contigs by host",
            f"ARG genes (DeepARG) on assembled contigs per host genus (Metabuli, the contig's lowest rank at genus or "
            f"above in brackets), summed over the assemblies: the {n_hosts} host{'' if n_hosts == 1 else 's'} with "
            f"the most genes{', plus contigs without a classification' if unclassified and not apart else ''}; colour: "
            f"the {len(keep_cls)} most common ARG classes, the rest as 'other'."
            + (f" {by_host['unclassified']:.0f} more genes are on contigs without a classification (not drawn)."
               if apart else "") + " Physical linkage on one contig, counted in genes, not reads.", src, "contig_args")


def fig_nonpareil(fw, npar, cols, groups, low, threshold):
    """Nonpareil coverage curves: each sample's estimated coverage against read pairs (log), the model's projection
    (dashed), its sequenced depth (point), and the 95 % and low-coverage lines. Coloured by sample (with a
    marker each) up to 7 samples, else by group (one colour without groups)."""
    vals = npar["values"].drop_duplicates("sample").set_index("sample")
    curves = npar["curves"]
    samples = [s for s in cols if s in vals.index and (curves["sample"] == s).any()]
    if not samples:
        return
    group_of = dict(zip(cols, groups))
    by_sample = len(samples) <= len(fs.CATEGORY)
    gnames = list(dict.fromkeys(group_of[s] for s in samples if group_of[s] != ""))
    if by_sample:
        color = {s: fs.CATEGORY[i] for i, s in enumerate(samples)}
        mark = {s: fs.MARKERS[i] for i, s in enumerate(samples)}
    elif gnames:
        pal = fs.category_colors(gnames)
        color = {s: pal.get(group_of[s], fs.OTHER) for s in samples}
        gmark = fs.category_markers(gnames)
        mark = {s: gmark.get(group_of[s], "o") for s in samples}
    else:
        color = {s: fs.CATEGORY[0] for s in samples}
        mark = {s: "o" for s in samples}
    fig, ax = plt.subplots(figsize=fs.figsize("double", 90), layout="constrained")
    alpha = 1.0 if by_sample else 0.55
    xs, rows = [], []
    for s in samples:
        c = curves[(curves["sample"] == s)]
        obs = c[(c["kind"] == "observed") & (c["x_pairs"] > 0)].sort_values("x_pairs")
        mod = c[(c["kind"] == "model") & (c["x_pairs"] > 0)].sort_values("x_pairs")
        if by_sample and len(obs):
            ax.fill_between(obs["x_pairs"], obs["coverage_p25"], obs["coverage_p75"], color=color[s], alpha=0.18,
                            lw=0)
        ax.plot(obs["x_pairs"], obs["coverage"], color=color[s], lw=0.9, alpha=alpha)
        if len(mod):
            ax.plot(mod["x_pairs"], mod["coverage"], color=color[s], lw=0.7, ls="--", alpha=alpha)
        r, cov = vals.at[s, "reads"], vals.at[s, "coverage"]
        if np.isfinite(r) and np.isfinite(cov):
            ax.plot([r], [cov], mark[s], color=color[s], ms=4.2, mec="white", mew=0.4, alpha=alpha, zorder=3)
            xs.append(r)
        xs += list(obs.loc[obs["coverage"] > 0.001, "x_pairs"])  # the axis starts where a curve leaves 0
        for kind, d in (("observed", obs), ("model", mod)):
            for x, y, lo, hi in zip(d["x_pairs"], d["coverage"], d["coverage_p25"], d["coverage_p75"]):
                rows.append({"sample": s, "group": group_of[s], "kind": kind, "read_pairs": x, "coverage": y,
                             "coverage_p25": lo, "coverage_p75": hi})
        rows.append({"sample": s, "group": group_of[s], "kind": "sequenced", "read_pairs": r, "coverage": cov,
                     "coverage_p25": np.nan, "coverage_p75": np.nan})
    xs = [x for x in xs if np.isfinite(x) and x > 0]
    if not xs:  # no curve leaves 0 and no sequenced depth: nothing to draw on a log axis
        plt.close(fig)
        return
    depth = vals.loc[samples, "depth_95pct_pairs"].astype(float)
    hi = max(xs) * 10
    if depth.notna().any():  # show the projection to 95 % coverage, up to 1000x the deepest sample
        hi = min(max(hi, float(depth.max()) * 1.5), max(xs) * 1000)
    ax.set_xscale("log")
    ax.set_xlim(10 ** math.floor(math.log10(min(xs))), 10 ** math.ceil(math.log10(hi)))
    fs.count_axis(ax)
    ax.set_ylim(0, 1.02)
    ax.axhline(0.95, color=fs.MUTED, ls=":", lw=0.6)
    ax.text(1.0, 0.95, " 95 %", transform=ax.get_yaxis_transform(), color=fs.MUTED, fontsize=fs.SMALL_PT, va="center",
            ha="left", clip_on=False)
    if threshold > 0:
        ax.axhline(threshold, color=fs.LOW_DEPTH, ls="--", lw=0.6)
        ax.text(1.0, threshold, f" {threshold:g}", transform=ax.get_yaxis_transform(), color=fs.LOW_DEPTH,
                fontsize=fs.SMALL_PT, va="center", ha="left", clip_on=False)
    ax.set_xlabel("read pairs (R1 reads, log scale)")
    ax.set_ylabel("estimated average coverage")
    if by_sample:
        handles = [Line2D([], [], color=color[s], lw=1.2, marker=mark[s], ms=4.2, label=fs.label_text(s, low))
                   for s in samples]
    elif gnames:
        handles = [Line2D([], [], color=pal[g], lw=1.2, marker=gmark[g], ms=4.2, label=g) for g in gnames]
    else:
        handles = []
    handles += [Line2D([], [], color=fs.MUTED, lw=0.9, label="observed"),
                Line2D([], [], color=fs.MUTED, lw=0.7, ls="--", label="model"),
                Line2D([], [], color=fs.MUTED, marker="o", ls="", ms=3.2, label="sequenced depth")]
    fig.legend(handles=handles, loc="outside lower center", handlelength=1.6, columnspacing=1.0,
               ncol=fs.legend_columns([h.get_label() for h in handles], "double", 6, 1.6))
    src = pd.DataFrame(rows)
    n_low = sum(1 for s in samples if vals.at[s, "coverage"] < threshold)
    fw.save(fig, "nonpareil_curves", "Sequencing coverage per sample (Nonpareil)",
            "Estimated average coverage of each sample's community against sequencing effort in read pairs (log "
            "scale), from the redundancy of R1 k-mers (Nonpareil): observed curve"
            + (" with its 25th-75th percentiles" if by_sample else "") + ", the fitted model (dashed) and the "
                                                                         "sample's sequenced depth (point: its "
                                                                         "coverage). Where the dashed line crosses "
                                                                         "the dotted 95 % line is the depth for 95 "
                                                                         "% coverage; "
            + (f"the dashed red line is the low-coverage note's cutoff ({threshold:g}; {n_low} of "
               f"{len(samples)} sample{'' if len(samples) == 1 else 's'} below). " if threshold > 0 else "")
            + "No model is drawn for a sample whose curve Nonpareil could not fit.",
            src, "depth", {"kind": "nonpareil", "frame": src, "samples": samples,
                              "groups": [group_of[s] for s in samples], "low": sorted(low),
                              "threshold": threshold, "by_sample": by_sample,
                              "colors": [color[s] for s in samples] if by_sample else None})


def fig_arg_rarefaction(fw, curves, depth, methods, cols, groups, low, threshold, flag_methods=("args_oap",)):
    """ARG richness rarefaction (bin/summary_depth.py): one panel per read-level ARG method, one line per sample,
    the genes the method would report against the read pairs kept; the point is the sample at its full depth, ringed
    when its half-depth ratio is below the Attention cutoff, for the methods that raise the Attention item
    (flag_methods: ARGs-OAP). Colours as the Nonpareil curves."""
    methods = [m for m in methods if (curves["method"] == m).any()]
    ringed = [m for m in methods if m in flag_methods] if threshold > 0 else []
    has = curves[curves["expected_richness"] > 0].groupby("sample")["method"].nunique()
    samples = [s for s in cols if s in has.index]
    if not methods or not samples:
        return
    group_of = dict(zip(cols, groups))
    by_sample = len(samples) <= len(fs.CATEGORY)
    gnames = list(dict.fromkeys(group_of[s] for s in samples if group_of[s] != ""))
    if by_sample:
        color = {s: fs.CATEGORY[i] for i, s in enumerate(samples)}
        mark = {s: fs.MARKERS[i] for i, s in enumerate(samples)}
    elif gnames:
        pal = fs.category_colors(gnames)
        color = {s: pal.get(group_of[s], fs.OTHER) for s in samples}
        gmark = fs.category_markers(gnames)
        mark = {s: gmark.get(group_of[s], "o") for s in samples}
    else:
        color = {s: fs.CATEGORY[0] for s in samples}
        mark = {s: "o" for s in samples}
    alpha = 1.0 if by_sample else 0.55
    fig, axes = plt.subplots(1, len(methods), figsize=fs.figsize("double", 72), layout="constrained", squeeze=False)
    rows, n_low = [], 0
    # without a read count for every sample (no reads report) the x axis is the share of the reads
    has_pairs = bool(curves.loc[curves["sample"].isin(samples), "read_pairs"].notna().all())
    for ax, m in zip(axes[0], methods):
        sub = curves[curves["method"] == m]
        sat = depth.get(f"arg_saturation_{m}", pd.Series(dtype=float)).astype(float)
        for s in samples:
            c = sub[sub["sample"] == s].sort_values("fraction")
            if c.empty or not (c["expected_richness"] > 0).any():
                continue
            x = c["read_pairs"] if has_pairs else c["fraction"]
            ax.plot(x, c["expected_richness"], color=color[s], lw=0.9, alpha=alpha)
            flagged = bool(m in ringed and np.isfinite(sat.get(s, np.nan)) and sat[s] < threshold)
            n_low += flagged
            ax.plot([x.iloc[-1]], [c["expected_richness"].iloc[-1]], mark[s], color=color[s], ms=4.2,
                    mec=fs.LOW_DEPTH if flagged else "white", mew=0.9 if flagged else 0.4, alpha=alpha, zorder=3)
            for f, xv, y in zip(c["fraction"], c["read_pairs"], c["expected_richness"]):
                rows.append({"sample": s, "group": group_of[s], "method": METHOD_LABELS[m], "fraction": f,
                             "read_pairs": xv, "expected_richness": y,
                             "half_depth_ratio": sat.get(s, np.nan), "below_cutoff": flagged})
        ax.set_title(METHOD_LABELS[m])
        ax.set_ylim(bottom=0)
        if has_pairs:
            # samples of one run can differ tenfold in depth: a log axis keeps the shallow ones readable
            ax.set_xscale("log")
            fs.count_axis(ax)
            ax.set_xlabel("read pairs kept")
        else:
            ax.set_xlim(0, 1)
            ax.set_xlabel("share of the reads kept")
    axes[0][0].set_ylabel("expected genes reported")
    if by_sample:
        handles = [Line2D([], [], color=color[s], lw=1.2, marker=mark[s], ms=4.2, label=fs.label_text(s, low))
                   for s in samples]
    elif gnames:
        handles = [Line2D([], [], color=pal[g], lw=1.2, marker=gmark[g], ms=4.2, label=g) for g in gnames]
    else:
        handles = []
    handles.append(Line2D([], [], color=fs.MUTED, marker="o", ls="", ms=3.2, label="full depth"))
    ring_names = " and ".join(METHOD_LABELS[m] for m in ringed)
    if ringed:
        handles.append(Line2D([], [], color=fs.MUTED, marker="o", ls="", ms=3.2, mec=fs.LOW_DEPTH, mew=0.9,
                              label=f"{ring_names} half-depth ratio < {threshold:g}"))
    fig.legend(handles=handles, loc="outside lower center", handlelength=1.6, columnspacing=1.0,
               ncol=fs.legend_columns([h.get_label() for h in handles], "double", 6, 1.6))
    src = pd.DataFrame(rows)
    names = ", ".join(METHOD_LABELS[m] for m in methods)
    fw.save(fig, "arg_rarefaction_curves", "ARG richness against sequencing depth",
            f"Expected number of resistance genes each read-level method ({names}) would report with a share of the "
            "sample's reads, against the read pairs kept; the point is the sample at its full depth.[[args_oap| "
            "ARGs-OAP: binomial thinning of each SARG subtype's read hits.]][[kmarvel,rgi| <<kmarvel_rgi>>: a "
            "coverage model, which moves in steps and is less exact.]] A curve that is still rising at full depth "
            "means more reads would add genes; the half-depth ratio is the curve's value at half the reads over its "
            "value at full depth"
            + (f", and a ringed point marks an {ring_names} ratio below {threshold:g}, the one listed under "
               f"Attention ({n_low} sample{'s' if n_low != 1 else ''})." if ringed else "."),
            src, "depth", {"kind": "arg_rarefaction", "frame": src, "samples": samples,
                           "groups": [group_of[s] for s in samples], "by_sample": by_sample,
                           "methods": [METHOD_LABELS[m] for m in methods],
                           "colors": [color[s] for s in samples] if by_sample else None})
