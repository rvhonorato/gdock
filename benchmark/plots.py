"""Draw the plots of a benchmark run as SVG files.

Each plot is one SVG document: open it in a viewer or a browser to look at the
results, with no website and no server. The same files fit the website, which
shows them in its Benchmark section. The drawing needs no library.
"""

import html
from typing import Iterable

from common import CLASSES

# The greens of the website. The dark one draws the line a reader follows
# first; the light one the second line, which is why both lines carry a name.
PALETTE = ("#cccccc", "#c7e9c0", "#74c476", "#238b45")
AXIS = "#cbd5e1"
GRID = "#e2e8f0"
LINE_COLOR = PALETTE[3]
SECOND_COLOR = PALETTE[2]
TEXT = "#475569"
FONT = "system-ui, sans-serif"


# The number of steps of the time axis of the curve
TIME_TICKS = 6

# The curve reads as the wait on one machine, not as core-seconds. The runs
# used 30 cores, so the CPU time divides by this number. It assumes the work
# scales with the cores, which nothing here measures.
CORES = 8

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


def steps(values: list[float], x_of, y_of, from_x: float) -> str:
    """Give the path of a falling step curve: the share that reach each value.

    `values` is sorted. Each case that drops out takes the line down by one
    step, so the height at any x is the share of cases at or above it.
    """
    cases = len(values)
    path = [f"M {x_of(from_x):.1f} {y_of(100):.1f}"]
    for index, value in enumerate(values, start=1):
        path.append(f"H {x_of(value):.1f}")
        path.append(f"V {y_of(100 * (cases - index) / cases):.1f}")
    return " ".join(path)


def dockq_chart(title: str, top1: list[float], best: list[float]) -> str:
    """Draw what share of the cases reach each DockQ, for both model choices.

    The CAPRI classes hold one another: every high model is also medium and
    acceptable. A falling curve says that by itself, and the three lines of the
    class limits turn it into the three rates we quote.
    """
    left, top, plot_width, plot_height = frame(60)
    base = top + plot_height
    top1, best = sorted(top1), sorted(best)

    def x_of(value: float) -> float:
        return left + plot_width * value

    def y_of(percent: float) -> float:
        return base - plot_height * percent / 100

    def share(values: list[float], limit: float) -> float:
        return 100 * sum(1 for value in values if value >= limit) / len(values)

    parts = []
    for percent in (0, 25, 50, 75, 100):
        y = y_of(percent)
        parts.append(
            f'<line x1="{left}" y1="{y:.1f}" x2="{left + plot_width:.1f}" '
            f'y2="{y:.1f}" stroke="{GRID}" />'
        )
        parts.append(
            f'<text x="{left - 8}" y="{y + 4:.1f}" font-size="11" '
            f'text-anchor="end" fill="{TEXT}">{percent}%</text>'
        )

    for tick in range(0, 11, 2):
        parts.append(
            f'<text x="{x_of(tick / 10):.1f}" y="{base + 18:.0f}" font-size="11" '
            f'text-anchor="middle" fill="{TEXT}">{tick / 10:.1f}</text>'
        )

    # The class limits, and what share of the best-scoring models reach each.
    for name, limit in CLASSES:
        x = x_of(limit)
        parts.append(
            f'<line x1="{x:.1f}" y1="{top:.1f}" x2="{x:.1f}" y2="{base:.1f}" '
            f'stroke="{AXIS}" stroke-dasharray="3 3" />'
        )
        # The name and the rate go together at the top. They stand on the side
        # of the line that the curves leave free: while almost every case is
        # still above the limit, the curves run through the top right.
        rate = share(top1, limit)
        side, anchor = (-5, "end") if rate > 90 else (5, "start")
        for text, dy, size, weight in (
            (html.escape(name), 11, 11, "400"),
            (f"{rate:.1f}%", 27, 13, "600"),
        ):
            parts.append(
                f'<text x="{x + side:.1f}" y="{top + dy:.0f}" font-size="{size}" '
                f'font-weight="{weight}" text-anchor="{anchor}" '
                f'fill="{"#1e293b" if weight == "600" else TEXT}">{text}</text>'
            )
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y_of(share(top1, limit)):.1f}" r="4" '
            f'fill="{LINE_COLOR}" stroke="#ffffff" stroke-width="2" />'
        )

    for values, color, width in ((best, SECOND_COLOR, 2), (top1, LINE_COLOR, 2)):
        parts.append(
            f'<path d="{steps(values, x_of, y_of, 0)}" fill="none" '
            f'stroke="{color}" stroke-width="{width}" />'
        )

    # Each line is named where the two are furthest apart: the label of the
    # upper line goes above it, and the label of the lower line below it.
    gap_x = 0.6
    parts.append(
        f'<text x="{x_of(gap_x) + 6:.1f}" y="{y_of(share(best, gap_x)) - 9:.1f}" '
        f'font-size="12" fill="#1e293b">best of the five models</text>'
    )
    parts.append(
        f'<text x="{x_of(gap_x) - 6:.1f}" y="{y_of(share(top1, gap_x)) + 15:.1f}" '
        f'font-size="12" text-anchor="end" fill="#1e293b">best-scoring model</text>'
    )

    parts.append(axis_line(left, base, left + plot_width, base))
    parts.append(
        f'<text x="{left + plot_width / 2:.0f}" y="{HEIGHT - 24}" font-size="12" '
        f'text-anchor="middle" fill="{TEXT}">DockQ</text>'
    )
    parts.append(y_label("cases at or above", top + plot_height / 2))
    return document(title, parts)


def axis_top(limit: float) -> tuple[int, int]:
    """Give the end of the time axis and its step, both round numbers.

    The axis holds `limit`, which is the 95th percentile: a few long cases stay
    outside, and the plot says how many. Without that, one case of six hours
    would squeeze every other case into the first centimeter.
    """
    for step in (1, 2, 5, 10, 15, 20, 30, 60, 120, 300, 600):
        if step * TIME_TICKS >= limit:
            return step * TIME_TICKS, step
    return 1200 * TIME_TICKS, 1200


def curve_chart(title: str, minutes: list[float]) -> str:
    """Draw the time of every case as one rising curve.

    Each step up is one case, so the curve reads as a sentence: this share of
    the cases finished within this much time.
    """
    left, top, plot_width, plot_height = frame(60)
    base = top + plot_height
    cases = len(minutes)
    percentile_95 = minutes[min(cases - 1, int(cases * 0.95))] if minutes else 1
    x_max, x_step = axis_top(percentile_95)

    def x_of(value: float) -> float:
        return left + plot_width * value / x_max

    def y_of(percent: float) -> float:
        return base - plot_height * percent / 100

    parts = []
    for percent in (0, 25, 50, 75, 100):
        y = y_of(percent)
        parts.append(
            f'<line x1="{left}" y1="{y:.1f}" x2="{left + plot_width:.1f}" '
            f'y2="{y:.1f}" stroke="{GRID}" />'
        )
        parts.append(
            f'<text x="{left - 8}" y="{y + 4:.1f}" font-size="11" '
            f'text-anchor="end" fill="{TEXT}">{percent}%</text>'
        )

    for tick in range(0, x_max + 1, x_step):
        parts.append(
            f'<text x="{x_of(tick):.1f}" y="{base + 18:.0f}" font-size="11" '
            f'text-anchor="middle" fill="{TEXT}">{tick}</text>'
        )

    # One horizontal run to the time of the next case, then one step up.
    path = [f"M {x_of(0):.1f} {y_of(0):.1f}"]
    for index, value in enumerate(minutes, start=1):
        if value > x_max:
            break
        path.append(f"H {x_of(value):.1f}")
        path.append(f"V {y_of(100 * index / cases):.1f}")
    parts.append(
        f'<path d="{" ".join(path)}" fill="none" stroke="{LINE_COLOR}" '
        f'stroke-width="2" />'
    )

    for percent, label in ((50, "half finish by"), (90, "9 in 10 by")):
        value = minutes[min(cases - 1, round(cases * percent / 100) - 1)]
        x, y = x_of(value), y_of(percent)
        parts.append(
            f'<line x1="{x:.1f}" y1="{base:.1f}" x2="{x:.1f}" y2="{y:.1f}" '
            f'stroke="{TEXT}" stroke-width="1" stroke-dasharray="3 3" />'
        )
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{LINE_COLOR}" '
            f'stroke="#ffffff" stroke-width="2" />'
        )
        # Below and right of the dot: the curve never goes there.
        shown = f"{value:.1f}" if value < 10 else f"{value:.0f}"
        parts.append(
            f'<text x="{x + 9:.1f}" y="{y + 17:.1f}" font-size="12" '
            f'fill="#1e293b">{label} {shown} min</text>'
        )

    longer = sum(1 for value in minutes if value > x_max)
    if longer:
        parts.append(
            f'<text x="{left + plot_width:.0f}" y="{top - 8}" font-size="11" '
            f'text-anchor="end" fill="{TEXT}">{longer} cases run longer than '
            f"{x_max} min, up to {minutes[-1]:.0f} min</text>"
        )

    parts.append(axis_line(left, base, left + plot_width, base))
    parts.append(
        f'<text x="{left + plot_width / 2:.0f}" y="{HEIGHT - 24}" font-size="12" '
        f'text-anchor="middle" fill="{TEXT}">'
        f"minutes of one docking, on {CORES} cores</text>"
    )
    parts.append(y_label("cases finished", top + plot_height / 2))
    return document(title, parts)


def plots_of(data: dict) -> dict[str, str]:
    """Give the SVG of each plot of one report, by its file name."""
    version = data["version"]
    timing = data.get("timing") or {}

    cases = data["complexes"]
    files = {
        "plot_dockq.svg": dockq_chart(
            f"Quality of the models, gdock {version}",
            [float(case["top1_dockq"]) for case in cases],
            [float(case["best_dockq"]) for case in cases],
        ),
    }

    minutes = [float(value) / CORES for value in timing.get("cpu_minutes", [])]
    if minutes:
        files["plot_cpu_time.svg"] = curve_chart(
            f"Benchmark 5.5: time of one docking on {CORES} cores, gdock {version}",
            minutes,
        )
    return files
