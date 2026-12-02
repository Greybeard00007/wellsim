"""Static figures for procedures (matplotlib, PNG): the well schematic and the pressure window."""

from __future__ import annotations

import io

import numpy as np

from wellsim.reports import style as _S

__all__ = ["schematic_png", "window_png"]


def _fig():
    import matplotlib

    _S.apply_mpl()
    import matplotlib.pyplot as plt

    return plt


def schematic_png(case) -> bytes:
    plt = _fig()
    well, dr = case.well, case.drilling
    td_tvd = well.md_to_tvd(well.total_depth_md)
    fig, ax = plt.subplots(figsize=(2.6, 5.6))
    xmax = max(h.id for h in well.hole) / 2
    x0, x1 = -xmax - 2.0, xmax + 6.8
    ax.fill_betweenx([0, td_tvd * 1.02], x0, x1, color="#F4EFE7", lw=0)  # formation
    for h in well.hole:
        t0, t1 = well.md_to_tvd(h.top_md), well.md_to_tvd(h.bottom_md)
        ax.fill_betweenx([t0, t1], -h.flow_id / 2.0, h.flow_id / 2.0, color="#EAF2FC", lw=0)  # mud
    for h in well.hole:
        t0, t1 = well.md_to_tvd(h.top_md), well.md_to_tvd(h.bottom_md)
        r = h.id / 2.0
        if h.kind in ("casing", "liner"):
            for sgn in (-1, 1):
                ax.fill_betweenx([t0, t1], sgn * r, sgn * (r + 0.5), color="#0E2A47", lw=0)
            ax.plot([-r - 0.9, -r], [t1, t1 - 0.012 * td_tvd], color="#0E2A47", lw=1)
            ax.plot([r + 0.9, r], [t1, t1 - 0.012 * td_tvd], color="#0E2A47", lw=1)
            ax.text(r + 1.1, t1, f"{h.id:g} in {h.kind}\nshoe {h.bottom_md:,.0f} ft MD", fontsize=6.2, va="center",
                    color="#16202C")
        else:
            rc = h.flow_id / 2.0
            for sgn in (-1, 1):
                ax.plot([sgn * rc, sgn * rc], [t0, t1], color="#9A6B3F", lw=1.2, ls=(0, (4, 2)))
            ax.text(rc + 0.6, 0.5 * (t0 + t1), f"{h.id:g} in hole", fontsize=6.2, va="center", color="#7A5230")
    if dr is not None:
        z = well.total_depth_md
        for c in dr.string:
            length = c.length if c.length is not None else z
            top = max(z - length, 0.0)
            t0, t1 = well.md_to_tvd(top), well.md_to_tvd(z)
            for sgn in (-1, 1):
                ax.fill_betweenx([t0, t1], sgn * c.id / 2.0, sgn * c.od / 2.0, color="#8A94A3", lw=0)
            z = top
            if z <= 0:
                break
    ax.invert_yaxis()
    ax.set_ylim(td_tvd * 1.02, 0)
    ax.set_xlim(x0, x1)
    ax.set_xticks([])
    ax.grid(False)
    _S.finish(ax, legend=False)
    ax.set_ylabel("TVD, ft")
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    ax.set_title("Well schematic", fontsize=8.5)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def window_png(case, q_gpm: float, pull_ft_min: float, run_ft_min: float) -> bytes:
    """Pore, fracture, pore + trip margin, mud weight, ECD at ``q_gpm``, and the swab and surge EMW at
    the given average speeds (times the peak factor), bit on bottom."""
    from wellsim.core.hydraulics import surge

    plt = _fig()
    well, dr = case.well, case.drilling
    hb = surge.mud_model(dr.mud)
    geom = surge.build_geometry(well, dr, well.total_depth_md)
    mds = list(np.linspace(0.0, well.total_depth_md, 61)[1:])
    pf = dr.trip.peak_factor
    fig, ax = plt.subplots(figsize=(5.0, 5.6))
    tv = [well.md_to_tvd(m) for m in mds]
    pores, fracs = zip(*[surge._window(dr, t, []) for t in tv])
    ax.fill_betweenx(tv, pores, fracs, color="#EAF2FC", label="drilling window")
    ax.plot(pores, tv, color="#DC3C3D", lw=1.6, label="pore pressure")
    ax.plot([p + dr.trip.swab_margin for p in pores], tv, color="#F18A59", lw=1, ls="--", label="pore + trip margin")
    ax.plot(fracs, tv, color="#0E2A47", lw=1.6, label="fracture pressure")
    for lab, vp, q, sty in (("static mud column (ESD)", 0.0, 0.0, ("#16202C", "-")),
                            (f"ECD at {q_gpm:g} gpm", 0.0, q_gpm / surge.GPM_PER_FT3S, ("#257DE0", "-")),
                            (f"swab EMW at {pull_ft_min:g} ft/min", pull_ft_min / 60.0 * pf, 0.0, ("#F47230", ":")),
                            (f"surge EMW at {run_ft_min:g} ft/min", -run_ft_min / 60.0 * pf, 0.0, ("#00B894", ":"))):
        p = surge.profile(well, dr, hb, geom, vp, q, mds, [])
        ax.plot([pt["emw"] for pt in p.points], [pt["tvd"] for pt in p.points], color=sty[0], ls=sty[1], lw=1.4, label=lab)
    if well.shoe_md:
        st = well.md_to_tvd(well.shoe_md)
        ax.axhline(st, color="#8A94A3", lw=0.8, ls=(0, (2, 2)))
        ax.text(ax.get_xlim()[0], st, f" shoe {st:,.0f} ft TVD", fontsize=6.8, va="bottom", ha="left", color="#5B6675")
    ax.invert_yaxis()
    ax.set_xlabel("Equivalent mud weight, ppg")
    ax.set_ylabel("TVD, ft")
    _S.finish(ax, ncol=2)
    ax.set_title("Pressure window, bit on bottom", fontsize=9)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()
