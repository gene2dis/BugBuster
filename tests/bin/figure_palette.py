"""The colours of bin/figure_style.py, measured (roadmap Phase 45d, RX44): test_figure_style.sh runs it.

Distances are OKLab x 100, for normal vision and under simulated protanopia, deuteranopia and tritanopia (Machado et al.
2009, severity 1). 8 is the least at which two marks are told apart without a second cue; contrast is WCAG's.
"""

import re
from pathlib import Path

import numpy as np

import figure_style as fs

SIGHT = {
    "normal": np.eye(3),
    "protanopia": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
    "deuteranopia": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.01182, 0.04294, 0.968881]],
    "tritanopia": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.3039]],
}


def linear(hex_color):
    c = np.array([int(hex_color[i:i + 2], 16) for i in (1, 3, 5)]) / 255
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def oklab(rgb):
    lms = np.cbrt(np.array([[0.4122214708, 0.5363325363, 0.0514459929], [0.2119034982, 0.6806995451, 0.1073969566],
                            [0.0883024619, 0.2817188376, 0.6299787005]]) @ np.clip(rgb, 0, 1))
    return 100 * np.array([[0.2104542553, 0.7936177850, -0.0040720468], [1.9779984951, -2.4285922050, 0.4505937099],
                           [0.0259040371, 0.7827717662, -0.8086757660]]) @ lms


def distance(a, b, sight):
    m = np.array(SIGHT[sight])
    return float(np.linalg.norm(oklab(m @ linear(a)) - oklab(m @ linear(b))))


def contrast_on_white(c):
    return 1.05 / (float(np.dot([0.2126, 0.7152, 0.0722], linear(c))) + 0.05)


def lightness(c):
    return float(oklab(np.repeat(np.dot([0.2126, 0.7152, 0.0722], linear(c)), 3))[0])


def closest(colors):
    """The two closest colours of a list: (distance, sight, a, b)."""
    return min((distance(a, b, s), s, a, b) for s in SIGHT for i, a in enumerate(colors) for b in colors[i + 1:])


def categories():
    assert np.allclose(oklab(linear("#FFFFFF")), [100, 0, 0], atol=0.01), "the OKLab conversion is wrong"
    d = closest(fs.CATEGORY + [fs.HIGHLIGHT])
    assert d[0] >= 8, f"two categories, or one and the highlight, look alike: {d}"
    for c in fs.CATEGORY + [fs.HIGHLIGHT]:
        assert contrast_on_white(c) >= 3, (c, contrast_on_white(c))
        assert lightness(c) > 25, f"{c} reads as black"
    assert len(fs.MARKERS) == len(set(fs.MARKERS)) == len(fs.CATEGORY)
    names = [f"c{i}" for i in range(2 * len(fs.CATEGORY))]
    col, mark = fs.category_colors(names), fs.category_markers(names)
    assert len(set(col.values())) == len(names), col
    for a, b in zip(names, names[len(fs.CATEGORY):]):  # a colour and its lighter tint
        assert mark[a] != mark[b], (a, b, mark[a])
    grey = fs.category_colors(["other", "unclassified", "multiple classes", "no-hit"])
    assert closest(list(grey.values()))[0] >= 8, f"two kinds of 'the rest' look alike: {grey}"
    assert fs.category_colors(["a", "Other", "b"])["b"].upper() == fs.CATEGORY[1], "'Other' takes no colour slot"


def ramps():
    for name, r in fs.RAMPS.items():
        light = [lightness(c) for c in r]
        steps = -np.diff(light)
        assert (steps > 0).all() and steps.max() - steps.min() < 2, f"{name}: uneven lightness steps {steps}"
        for s in SIGHT:
            assert min(distance(a, b, s) for a, b in zip(r, r[1:])) >= 6, (name, s)
        assert distance(r[0], fs.NOT_DETECTED, "normal") >= 8, f"{name}: the lowest value looks like an empty cell"
    for classes in (fs.TIERS, fs.QUALITY):
        c = list(classes.values())
        light = [lightness(x) for x in c]
        assert light == sorted(light), f"ordered classes, not ordered in greyscale: {classes}"
        assert all(distance(a, b, s) >= 8 for s in SIGHT for a, b in zip(c, c[1:])), classes
        assert fs.HIGHLIGHT not in c
    assert len(set(fs.QUALITY_MARKERS.values())) == len(fs.QUALITY)


def one_source(code):
    """Colours are written in figure_style.py only; the page styles repeat two of them."""
    for p in sorted((code / "bin").glob("*.py")):
        text = p.read_text()
        if p.name != "figure_style.py" and re.search(r"^\s*import figure_style|^from figure_style", text, re.M):
            found = re.findall(r"[\"'](#[0-9A-Fa-f]{6})[\"']|(viridis)", text)
            assert not found, f"{p.name} has its own colours: {found}"
    css = (code / "assets/report/static/site.css").read_text()
    assert f"--accent: {fs.CATEGORY[0]}" in css and f"--warn: {fs.HIGHLIGHT}" in css, "site.css: accent or warn"
    assert f'accent = rgb("{fs.CATEGORY[0]}")' in (code / "assets/report/typst/lib.typ").read_text(), "lib.typ: accent"


def ticks():
    """Every log axis has at least two ticks, inside its range, and at most six."""
    for lo, hi in ((1.13e7, 1.96e7), (3.05e7, 3.9e7), (1.13e7, 1.15e7), (4.1, 4.3), (9.7, 10.4), (1, 1e6), (1e-9, 1e6),
                   (0.0021, 0.0099), (2, 2.9e3), (980, 1.01e3), (5, 7)):
        t = fs.log_ticks(lo, hi)
        assert 2 <= len(t) <= 6 and t == sorted(set(t)), (lo, hi, t)
        assert lo * 0.999 <= t[0] and t[-1] <= hi * 1.001, f"ticks outside {lo:g} to {hi:g}: {t}"


def sizes():
    assert fs.WIDTH_MM == {"single": 89, "one_half": 120, "double": 183}
    for n in (1, 60, 61, 80, 81, 110, 400):
        size = fs.sample_layout(n)["fs"]
        assert size == 0 or size >= 6, f"{n} samples: labels of {size} pt"


if __name__ == "__main__":
    import os
    import sys
    {"categories": categories, "ramps": ramps, "sizes": sizes, "ticks": ticks,
     "one_source": lambda: one_source(Path(os.environ["CODE_DIR"]))}[sys.argv[1]]()
