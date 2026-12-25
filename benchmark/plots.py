"""Draw the plots of a benchmark run as SVG files.

Each plot is one SVG document: open it in a viewer or a browser to look at the
results, with no website and no server. The same files fit the website, which
shows them in its Benchmark section. The drawing needs no library.
"""

import html
from typing import Iterable

# The colors of the DockQ classes, as the website uses them
COLORS = {
    # "none" is the word of summary.csv for a case below the acceptable limit.
    "none": "#cccccc",
    "incorrect": "#cccccc",
    "acceptable": "#c7e9c0",
    "medium": "#74c476",
    "high": "#238b45",
}
BAR_COLOR = "#74c476"
AXIS = "#cbd5e1"
TEXT = "#475569"
FONT = "system-ui, sans-serif"


def document(width: int, height: int, title: str, body: Iterable[str]) -> str:
    """Wrap the parts of one plot in an SVG document with a white background."""
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="{FONT}">'
        f"<title>{html.escape(title)}</title>"
        f'<rect width="{width}" height="{height}" fill="#ffffff" />'
        f'<text x="{width / 2:.0f}" y="24" font-size="15" font-weight="600" '
        f'text-anchor="middle" fill="#1e293b">{html.escape(title)}</text>'
        f"{''.join(body)}</svg>\n"
    )


def bar_chart(
    title: str,
    bars: list[tuple[str, int, str]],
    y_label: str,
    width: int = 640,
    height: int = 400,
) -> str:
    """Draw a column chart. Each bar gives its label, its count and its color."""
    top, bottom, left, right = 50, 60, 60, 20
    plot_height = height - top - bottom
    plot_width = width - left - right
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
        f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" '
        f'y2="{top + plot_height}" stroke="{AXIS}" />'
    )
    parts.append(
        f'<text x="18" y="{top + plot_height / 2:.0f}" font-size="12" fill="{TEXT}" '
        f'text-anchor="middle" transform="rotate(-90 18 '
        f'{top + plot_height / 2:.0f})">{html.escape(y_label)}</text>'
    )
    return document(width, height, title, parts)


def scatter_chart(
    title: str,
    cases: list[dict],
    width: int = 640,
    height: int = 400,
) -> str:
    """Draw the best DockQ of each case against its run time."""
    points = [
        (float(case["time_s"]), float(case["best_dockq"]), str(case["category"]))
        for case in cases
        if case.get("time_s") is not None
    ]
    top, bottom, left, right = 50, 60, 70, 20
    plot_height = height - top - bottom
    plot_width = width - left - right
    longest = max((time for time, _, _ in points), default=0) or 1

    parts = []
    # The DockQ scale of the left side
    for tick in (0.0, 0.25, 0.5, 0.75, 1.0):
        y = top + plot_height - plot_height * tick
        parts.append(
            f'<line x1="{left - 4}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" '
            f'stroke="{AXIS}" />'
            f'<text x="{left - 8}" y="{y + 4:.1f}" font-size="11" '
            f'text-anchor="end" fill="{TEXT}">{tick:.2f}</text>'
        )

    # The limit of an acceptable model
    y_limit = top + plot_height - plot_height * 0.23
    parts.append(
        f'<line x1="{left}" y1="{y_limit:.1f}" x2="{left + plot_width}" '
        f'y2="{y_limit:.1f}" stroke="#94a3b8" stroke-dasharray="4 4" />'
    )
    parts.append(
        f'<text x="{left + 6}" y="{y_limit - 6:.1f}" font-size="11" '
        f'fill="{TEXT}">acceptable, DockQ 0.23</text>'
    )
    for time, dockq, category in points:
        x = left + plot_width * time / longest
        y = top + plot_height - plot_height * min(dockq, 1.0)
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" '
            f'fill="{COLORS.get(category, BAR_COLOR)}" fill-opacity="0.8" '
            f'stroke="#64748b" stroke-width="0.5" />'
        )

    parts.append(
        f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" '
        f'y2="{top + plot_height}" stroke="{AXIS}" />'
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" '
        f'stroke="{AXIS}" />'
        f'<text x="{left}" y="{top + plot_height + 20:.0f}" font-size="12" '
        f'fill="{TEXT}" text-anchor="middle">0</text>'
        f'<text x="{left + plot_width:.0f}" y="{top + plot_height + 20:.0f}" '
        f'font-size="12" fill="{TEXT}" text-anchor="middle">{longest:.0f}</text>'
        f'<text x="{left + plot_width / 2:.0f}" y="{height - 18}" font-size="12" '
        f'fill="{TEXT}" text-anchor="middle">run time (s)</text>'
        f'<text x="20" y="{top + plot_height / 2:.0f}" font-size="12" fill="{TEXT}" '
        f'text-anchor="middle" transform="rotate(-90 20 '
        f'{top + plot_height / 2:.0f})">best DockQ</text>'
    )
    return document(width, height, title, parts)


def plots_of(data: dict) -> dict[str, str]:
    """Give the SVG of each plot of one report, by its file name."""
    version = data["version"]
    timing = data.get("timing") or {}

    bands = []
    for band in data["dockq_bands"]:
        label = str(band["label"])
        bands.append((label, int(band["cases"]), COLORS.get(label, BAR_COLOR)))
    files = {
        "plot_dockq_categories.svg": bar_chart(
            f"DockQ of the best model, gdock {version}", bands, "cases"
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
            f"Run time, gdock {version}", histogram, "cases"
        )
    return files
