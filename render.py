r"""
Rendering of the affine growth diagram with colored shadow lines.

* svg_diagram(w)    -> an SVG string (a faithful figure in the style of the
                       paper's Figure for w = [10,3,-3,12]).
* html_page(w)      -> a self-contained HTML page wrapping the SVG plus the
                       computed tuple (Pbar, Qbar, lambda, N0).

Coordinates: matrix coordinates, x = column j (rightward), y = row i (downward),
matching the paper.  Each tile (i,j) is drawn as the unit square with corners
(j-1,i-1) [NW] .. (j,i) [SE]; it is marked iff w(j)=i.  Inside each tile we draw
the shadow-line segments:

    cross : a straight vertical and a straight horizontal segment,
    bump  : a NE quarter-arc and a SW quarter-arc,
    mark  : a dot plus the SW quarter-arc (the label-1 line being born),

each colored by the colour of the shadow line carrying it.
"""

from __future__ import annotations

from typing import List

from dual_affine_rs import (
    AffinePerm, dual_affine_rs, AffineGrowthDiagram, trim, part_str,
)

# Okabe-Ito palette (same as the paper's diagram.tex)
PALETTE = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
    "#56B4E9", "#117733", "#882255", "#999999", "#440154",
]


def _color(c: int) -> str:
    return PALETTE[(c - 1) % len(PALETTE)]


def _render_region(D: AffineGrowthDiagram, N0: int):
    """Return (jmin, jmax, imin, imax) bounding box of nonzero edges within the
    rows we want to display (from the top down through window N0+1)."""
    n = D.ap.n
    imin = D.i_top + 1
    imax = (N0 + 1) * n
    jmax = 1
    for i in range(imin, imax + 1):
        for j in range(0, D.j_right + 1):
            if D.Vlab.get((i, j), 0) or D.Hlab.get((i, j), 0):
                if j > jmax:
                    jmax = j
    return 0, jmax + 1, imin - 1, imax


def svg_diagram(w: AffinePerm, scale: float = 22.0, show_labels: bool = True) -> str:
    n = w.n
    res = dual_affine_rs(w)
    D = res.diagram
    N0 = res.N0
    jmin, jmax, imin, imax = _render_region(D, N0)

    pad_left = 4.0      # room for window labels (in tile units)
    pad = 1.2
    W = (jmax - jmin + pad_left + pad) * scale
    H = (imax - imin + 2 * pad) * scale

    def X(j):
        return (j - jmin + pad_left) * scale

    def Y(i):
        return (i - imin + pad) * scale

    out: List[str] = []
    out.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.0f}" '
        f'height="{H:.0f}" viewBox="0 0 {W:.0f} {H:.0f}" '
        f'font-family="ui-monospace,Menlo,monospace">')
    out.append(f'<rect width="{W:.0f}" height="{H:.0f}" fill="white"/>')

    # grid
    for j in range(jmin, jmax + 1):
        out.append(f'<line x1="{X(j):.1f}" y1="{Y(imin):.1f}" x2="{X(j):.1f}" '
                   f'y2="{Y(imax):.1f}" stroke="#e8e8e8" stroke-width="1"/>')
    for i in range(imin, imax + 1):
        out.append(f'<line x1="{X(jmin):.1f}" y1="{Y(i):.1f}" x2="{X(jmax):.1f}" '
                   f'y2="{Y(i):.1f}" stroke="#e8e8e8" stroke-width="1"/>')

    # standard windows Omega^m (columns 1..n), rows (m-1)n+1..mn
    m_lo = (imin) // n
    m_hi = N0 + 1
    for m in range(m_lo, m_hi + 1):
        top = (m - 1) * n
        bot = m * n
        if bot <= imin or top >= imax:
            continue
        is_stable = (m == N0)
        col = "#111" if is_stable else "#9aa0a6"
        sw = 2.0 if is_stable else 1.0
        out.append(
            f'<rect x="{X(0):.1f}" y="{Y(max(top, imin)):.1f}" '
            f'width="{X(n) - X(0):.1f}" height="{Y(min(bot, imax)) - Y(max(top, imin)):.1f}" '
            f'fill="none" stroke="{col}" stroke-width="{sw}"/>')
        if top >= imin and top + n <= imax + 1:
            out.append(
                f'<text x="{X(0) - 6:.1f}" y="{Y((top + bot) / 2) + 4:.1f}" '
                f'text-anchor="end" font-size="{0.7*scale:.0f}" '
                f'fill="{col}">{("Ω" )}<tspan font-size="{0.5*scale:.0f}" '
                f'baseline-shift="sub">{m}</tspan>{" ★" if is_stable else ""}</text>')

    r = 0.5  # arc radius in tile units
    sw_line = 2.2

    def seg(x1, y1, x2, y2, color):
        out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                   f'stroke="{color}" stroke-width="{sw_line}" stroke-linecap="round"/>')

    def arc(x1, y1, x2, y2, cx, cy, color):
        # quarter circle from (x1,y1) to (x2,y2); sweep chosen to bulge toward (cx,cy)
        # determine sweep flag by cross product
        sweep = 1 if ((x2 - x1) * (cy - y1) - (y2 - y1) * (cx - x1)) < 0 else 0
        out.append(
            f'<path d="M {x1:.2f} {y1:.2f} A {r*scale:.2f} {r*scale:.2f} 0 0 {sweep} '
            f'{x2:.2f} {y2:.2f}" fill="none" stroke="{color}" '
            f'stroke-width="{sw_line}" stroke-linecap="round"/>')

    # draw tile contents
    for i in range(imin + 1, imax + 1):
        for j in range(1, jmax + 1):
            nL = D.Hlab.get((i - 1, j), 0)
            sL = D.Hlab.get((i, j), 0)
            wL = D.Vlab.get((i, j - 1), 0)
            eL = D.Vlab.get((i, j), 0)
            if not (nL or sL or wL or eL) and w(j) != i:
                continue
            # midpoints (in pixel coords)
            nmx, nmy = X(j - 0.5), Y(i - 1)
            smx, smy = X(j - 0.5), Y(i)
            wmx, wmy = X(j - 1), Y(i - 0.5)
            emx, emy = X(j), Y(i - 0.5)
            cx, cy = X(j - 0.5), Y(i - 0.5)
            marked = (w(j) == i)
            if marked:
                col = _color(D.color_of_edge(('H', i, j)))   # the S/W label-1 line
                arc(wmx, wmy, smx, smy, cx, cy, col)
                out.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{0.13*scale:.2f}" '
                           f'fill="#111"/>')
            elif nL == eL and nL != 0:                       # bump
                colNE = _color(D.color_of_edge(('H', i - 1, j)))
                colSW = _color(D.color_of_edge(('H', i, j)))
                arc(nmx, nmy, emx, emy, cx, cy, colNE)   # NE quarter (concave toward NE corner)
                arc(wmx, wmy, smx, smy, cx, cy, colSW)   # SW quarter (concave toward SW corner)
            elif nL != eL:                                   # cross
                if nL:
                    seg(nmx, nmy, smx, smy, _color(D.color_of_edge(('H', i, j))))
                if eL:
                    seg(wmx, wmy, emx, emy, _color(D.color_of_edge(('V', i, j))))

    # boundary label/colour annotations on the west side of the drawn band
    if show_labels:
        for i in range(imin + 1, imax + 1):
            lab = D.Vlab.get((i, 0), 0)
            if lab:
                col = _color(D.color_of_edge(('V', i, 0)))
                out.append(
                    f'<text x="{X(0) - 22:.1f}" y="{Y(i - 0.5) + 4:.1f}" '
                    f'text-anchor="end" font-size="{0.45*scale:.0f}" '
                    f'fill="{col}">{lab}</text>')

    out.append('</svg>')
    return "\n".join(out)


def html_page(w: AffinePerm) -> str:
    res = dual_affine_rs(w)
    svg = svg_diagram(w)

    def tab_html(t):
        rows = "".join(
            "<tr>" + "".join(f"<td>{x}</td>" for x in row) + "</tr>"
            for row in t.rows)
        return f'<table class="tab">{rows}</table>'

    return f"""<!doctype html><html><head><meta charset="utf-8">
<title>Dual affine RS  {w.window_str()}</title>
<style>
 body{{font-family:ui-monospace,Menlo,monospace;margin:24px;color:#111}}
 .tab{{border-collapse:collapse;display:inline-block;margin:0 18px;vertical-align:top}}
 .tab td{{border:1px solid #888;width:26px;height:26px;text-align:center}}
 h2{{font-weight:600}} .k{{color:#555}}
</style></head><body>
<h2>Dual affine Robinson&ndash;Schensted &nbsp; w = {w.window_str()} &nbsp;
    <span class="k">(index i = {w.index()})</span></h2>
<p>RS(w) = (P&#772;, Q&#772;, &lambda;, N<sub>0</sub>) with
   &lambda; = {part_str(res.lam)}, &nbsp; N<sub>0</sub> = {res.N0}, &nbsp;
   &mu; = shape = {part_str(res.mu)}.</p>
<div>P&#772; = {tab_html(res.Pbar)} &nbsp;&nbsp; Q&#772; = {tab_html(res.Qbar)}</div>
<div style="margin-top:18px">{svg}</div>
</body></html>"""


if __name__ == "__main__":
    import sys
    win = [10, 3, -3, 12]
    if len(sys.argv) > 1:
        win = [int(x) for x in sys.argv[1:]]
    w = AffinePerm(win)
    fname = "diagram_" + "_".join(str(x) for x in win).replace("-", "m") + ".html"
    with open(fname, "w") as f:
        f.write(html_page(w))
    print("wrote", fname)
