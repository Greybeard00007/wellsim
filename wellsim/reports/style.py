"""The wellsim visual system: one palette and one type stack for the app, the PDF, the Word file and
every report figure, so a chart in a procedure looks like the chart on the page that made it.

Chart colours are the validated reference palette's first three categorical slots (blue, orange,
aqua; adjacent CVD dE 12.6, normal-vision 28.1 on white, checked with the dataviz validator). Two of
them sit under 3:1 on white, so every report chart carries a legend, distinct markers or dashes, and
a table of the same numbers beside it. Status colours are reserved for limits and failures.
"""

from __future__ import annotations

import os
from functools import lru_cache

__all__ = ["NAVY", "PRIMARY", "INK", "INK2", "HAIRLINE", "ZEBRA", "PLANE", "SERIES", "CRITICAL", "WARNING", "GOOD",
           "GOOD_TEXT", "TINT_CRITICAL", "TINT_WARNING", "TINT_NOTE", "LIMIT", "fonts", "apply_mpl", "figure",
           "save_png"]

# brand
NAVY = "#0E2A47"  # bands, headings, table headers
PRIMARY = "#1B64BE"  # interactive / accent blue (white text 5.6:1)
# ink and surfaces
INK = "#16202C"
INK2 = "#5B6675"
HAIRLINE = "#DDE3EA"
ZEBRA = "#F4F6F9"
PLANE = "#F7F9FB"
# chart series (validated, fixed order) and status
SERIES = ["#257DE0", "#F47230", "#00B894"]
LIMIT = "#8A94A3"  # neutral reference lines
CRITICAL = "#DC3C3D"
WARNING = "#FBB315"
GOOD = "#0AAC23"
GOOD_TEXT = "#006C10"
TINT_CRITICAL = "#FDECEC"
TINT_WARNING = "#FFF6E0"
TINT_NOTE = "#EAF2FC"

_WIN_FONTS = os.path.join(os.environ.get("WINDIR", r"C:\Windows"), "Fonts")
_FACES = {"regular": "segoeui.ttf", "bold": "segoeuib.ttf", "italic": "segoeuii.ttf", "semibold": "seguisb.ttf",
          "light": "segoeuil.ttf"}


@lru_cache(maxsize=1)
def fonts() -> dict[str, str]:
    """ReportLab font names for regular / bold / italic / semibold / light: Segoe UI when the system has
    it (registered once), otherwise the Helvetica built-ins, so a PDF renders anywhere."""
    paths = {k: os.path.join(_WIN_FONTS, f) for k, f in _FACES.items()}
    if all(os.path.isfile(p) for p in paths.values()):
        try:
            from reportlab.lib.fonts import addMapping
            from reportlab.pdfbase import pdfmetrics
            from reportlab.pdfbase.ttfonts import TTFont

            names = {k: f"WS-{k}" for k in paths}
            for k, p in paths.items():
                pdfmetrics.registerFont(TTFont(names[k], p))
            addMapping("WS-regular", 0, 0, "WS-regular")
            addMapping("WS-regular", 1, 0, "WS-bold")
            addMapping("WS-regular", 0, 1, "WS-italic")
            addMapping("WS-regular", 1, 1, "WS-bold")
            return names
        except Exception:  # noqa: BLE001  (a font that will not load falls back, never fails the report)
            pass
    return {"regular": "Helvetica", "bold": "Helvetica-Bold", "italic": "Helvetica-Oblique",
            "semibold": "Helvetica-Bold", "light": "Helvetica"}


def apply_mpl() -> None:
    """matplotlib defaults for report figures: the system sans, recessive axes, hairline grid."""
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import font_manager

    fam = ["DejaVu Sans"]
    reg = os.path.join(_WIN_FONTS, _FACES["regular"])
    if os.path.isfile(reg):
        for f in ("regular", "bold", "semibold", "italic"):
            p = os.path.join(_WIN_FONTS, _FACES[f])
            if os.path.isfile(p):
                font_manager.fontManager.addfont(p)
        fam = ["Segoe UI", "DejaVu Sans"]
    matplotlib.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": fam, "font.size": 8.5,
        "axes.edgecolor": "#C2C9D2", "axes.linewidth": 0.8, "axes.labelcolor": INK2, "axes.labelsize": 8.5,
        "axes.titlesize": 9.5, "axes.titleweight": "semibold", "axes.titlecolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.axisbelow": True,
        "axes.prop_cycle": matplotlib.cycler(color=SERIES),
        "grid.color": "#E7EAEE", "grid.linewidth": 0.6, "grid.linestyle": "-",
        "xtick.color": INK2, "ytick.color": INK2, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "xtick.major.size": 0, "ytick.major.size": 0, "xtick.major.pad": 4, "ytick.major.pad": 4,
        "legend.frameon": False, "legend.fontsize": 7.5, "legend.labelcolor": INK2,
        "lines.linewidth": 2.0, "lines.markersize": 5.5, "lines.markeredgecolor": "white", "lines.markeredgewidth": 0.8,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "figure.dpi": 150, "savefig.dpi": 200,
    })


def figure(w: float = 6.4, h: float = 4.0, **kw):
    """A styled figure and axes."""
    apply_mpl()
    import matplotlib.pyplot as plt

    return plt.subplots(figsize=(w, h), **kw)


def save_png(fig) -> bytes:
    import io

    import matplotlib.pyplot as plt

    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


@lru_cache(maxsize=4)
def mark_png(px: int = 96, bg: str = PRIMARY, fg: str = "#FFFFFF") -> bytes:
    """The wellsim mark as a transparent PNG (for Word and the app); the same geometry as
    document.draw_mark."""
    import io

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyBboxPatch, PathPatch
    from matplotlib.path import Path

    fig = plt.figure(figsize=(1, 1), dpi=px)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((0.0, 0.0), 1.0, 1.0, boxstyle="round,pad=0,rounding_size=0.22", fc=bg, ec="none"))
    lw = 0.085 * 72.0  # points: 8.5% of the 1-inch tile, at any dpi
    ax.plot([0.20, 0.52], [0.80, 0.80], color=fg, lw=lw, solid_capstyle="round")
    verts = [(0.36, 0.80), (0.36, 0.56), (0.36, 0.34), (0.50, 0.26), (0.70, 0.26)]
    codes = [Path.MOVETO, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]
    ax.add_patch(PathPatch(Path(verts, codes), fc="none", ec=fg, lw=lw, capstyle="round"))
    ax.add_patch(Circle((0.74, 0.26), 0.075, fc=fg, ec="none"))
    buf = io.BytesIO()
    fig.savefig(buf, format="png", transparent=True, dpi=px)
    plt.close(fig)
    return buf.getvalue()


def finish(ax, legend: bool = True, ncol: int = 3) -> None:
    """Common finish for a report chart: the legend below the plot (never over the data) and thousands
    separators on large linear axes."""
    from matplotlib.ticker import FuncFormatter

    for axis, scale in ((ax.xaxis, ax.get_xscale()), (ax.yaxis, ax.get_yscale())):
        lo, hi = (ax.get_xlim() if axis is ax.xaxis else ax.get_ylim())
        if scale == "linear" and max(abs(lo), abs(hi)) >= 1000:
            axis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:,.0f}"))
    if legend:
        handles, labels = ax.get_legend_handles_labels()
        if handles:
            ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=min(ncol, len(handles)),
                      handlelength=2.2, columnspacing=1.6)
