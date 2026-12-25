"""Draw the plots of a benchmark run as SVG files.

Each plot is one SVG document: open it in a viewer or a browser to look at the
results, with no website and no server. The same files fit the website, which
shows them in its Benchmark section. The drawing needs no library.
"""

import html
from typing import Iterable

from common import CLASSES, LOWEST_CLASS

# The colors of the DockQ classes, as the website uses them: one for the lowest
# class, then one for each class of CLASSES, from the lowest limit up.
PALETTE = ("#cccccc", "#c7e9c0", "#74c476", "#238b45")
COLORS = dict(zip((LOWEST_CLASS, *(name for name, _ in CLASSES)), PALETTE))
BAR_COLOR = PALETTE[2]
AXIS = "#cbd5e1"
TEXT = "#475569"
FONT = "system-ui, sans-serif"

# The DockQ of the lowest class that still counts as a hit
ACCEPTABLE = CLASSES[0][1]

WIDTH = 640
HEIGHT = 400
Y_LABEL_X = 20

# The space around the drawing area, in pixels
TOP, BOTTOM, RIGHT = 50, 60, 20


def document(title: str, body: Iterable[str]) -> str:
    """Wrap the parts of one plot in an SVG document with a white background."""
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" '
        f'viewBox="0 0 {WIDTH} {HEIGHT}" font-family="{FONT}">'
        f"<title>{html.escape(title)}</title>"
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="#ffffff" />'
        f'<text x="{WIDTH / 2:.0f}" y="24" font-size="15" font-weight="600" '
        f'text-anchor="middle" fill="#1e293b">{html.escape(title)}</text>'
        f"{''.join(body)}</svg>\n"
    )


def frame(left: int) -> tuple[int, int, float, float]:
    """Give the drawing area of one plot: its corner, its width and its height."""
    return left, TOP, WIDTH - left - RIGHT, HEIGHT - TOP - BOTTOM


def axis_line(x1: float, y1: float, x2: float, y2: float) -> str:
    """Draw one axis line."""
    return (
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{AXIS}" />'
    )


def y_label(text: str, middle: float) -> str:
    """Draw the name of the vertical axis, turned a quarter to the left."""
    return (
        f'<text x="{Y_LABEL_X}" y="{middle:.0f}" font-size="12" fill="{TEXT}" '
        f'text-anchor="middle" transform="rotate(-90 {Y_LABEL_X} '
        f'{middle:.0f})">{html.escape(text)}</text>'
    )


def bar_chart(title: str, bars: list[tuple[str, int, str]]) -> str:
    """Draw a column chart. Each bar gives its label, its count and its color."""
    left, top, plot_width, plot_height = frame(60)
    most = max((count for _, count, _ in bars), default=0) or 1
    step = plot_width / len(bars) if bars else plot_width

    parts = []
    for index, (label, count, color) in enumerate(bars):
        bar_height = plot_height * count / most
        x = left + index * step + step * 0.15
        y = top + plot_height - bar_height
        parts.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{step * 0.7:.1f}" '
            f'height="{bar_height:.1f}" fill="{color}" stroke="#94a3b8" '
            f'stroke-width="0.5" />'
        )
        parts.append(
            f'<text x="{x + step * 0.35:.1f}" y="{y - 6:.1f}" font-size="12" '
            f'text-anchor="middle" fill="#1e293b">{count}</text>'
        )
        parts.append(
            f'<text x="{x + step * 0.35:.1f}" y="{top + plot_height + 20:.1f}" '
            f'font-size="12" text-anchor="middle" fill="{TEXT}">'
            f"{html.escape(label)}</text>"
        )

    parts.append(
        axis_line(left, top + plot_height, left + plot_width, top + plot_height)
    )
    parts.append(y_label("cases", top + plot_height / 2))
    return document(title, parts)


def scatter_chart(title: str, cases: list[dict]) -> str:
    """Draw the best DockQ of each case against its run time."""
    points = [
        (float(case["time_s"]), float(case["best_dockq"]), str(case["category"]))
        for case in cases
        if case.get("time_s") is not None
    ]
    left, top, plot_width, plot_height = frame(70)
    longest = max((time for time, _, _ in points), default=0) or 1

    parts = []
    # The DockQ scale of the left side
    for tick in (0.0, 0.25, 0.5, 0.75, 1.0):
        y = top + plot_height - plot_height * tick
        parts.append(
            axis_line(left - 4, y, left, y)
            + f'<text x="{left - 8}" y="{y + 4:.1f}" font-size="11" '
            f'text-anchor="end" fill="{TEXT}">{tick:.2f}</text>'
        )

    # The limit of an acceptable model
    y_limit = top + plot_height - plot_height * ACCEPTABLE
    parts.append(
        f'<line x1="{left}" y1="{y_limit:.1f}" x2="{left + plot_width}" '
        f'y2="{y_limit:.1f}" stroke="#94a3b8" stroke-dasharray="4 4" />'
    )
    parts.append(
        f'<text x="{left + 6}" y="{y_limit - 6:.1f}" font-size="11" '
        f'fill="{TEXT}">acceptable, DockQ {ACCEPTABLE}</text>'
    )
    for time, dockq, category in points:
        x = left + plot_width * time / longest
        y = top + plot_height - plot_height * min(dockq, 1.0)
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" '
            f'fill="{COLORS[category]}" fill-opacity="0.8" '
            f'stroke="#64748b" stroke-width="0.5" />'
        )

    parts.append(
        axis_line(left, top + plot_height, left + plot_width, top + plot_height)
        + axis_line(left, top, left, top + plot_height)
        + f'<text x="{left}" y="{top + plot_height + 20:.0f}" font-size="12" '
        f'fill="{TEXT}" text-anchor="middle">0</text>'
        f'<text x="{left + plot_width:.0f}" y="{top + plot_height + 20:.0f}" '
        f'font-size="12" fill="{TEXT}" text-anchor="middle">{longest:.0f}</text>'
        f'<text x="{left + plot_width / 2:.0f}" y="{HEIGHT - 18}" font-size="12" '
        f'fill="{TEXT}" text-anchor="middle">run time (s)</text>'
        + y_label("best DockQ", top + plot_height / 2)
    )
    return document(title, parts)


def plots_of(data: dict) -> dict[str, str]:
    """Give the SVG of each plot of one report, by its file name."""
    version = data["version"]
    timing = data.get("timing") or {}

    bands = [
        (str(band["label"]), int(band["cases"]), COLORS[str(band["label"])])
        for band in data["dockq_bands"]
    ]
    files = {
        "plot_dockq_categories.svg": bar_chart(
            f"DockQ of the best model, gdock {version}", bands
        ),
        "plot_dockq_vs_time.svg": scatter_chart(
            f"DockQ against run time, gdock {version}", data["complexes"]
        ),
    }

    histogram = [
        (str(bar["label"]), int(bar["cases"]), BAR_COLOR)
        for bar in timing.get("histogram", [])
    ]
    if histogram:
        files["plot_timing_histogram.svg"] = bar_chart(
            f"Run time, gdock {version}", histogram
        )
    return files
