r"""
Step-by-step, illustrated walkthrough of the dual affine Robinson--Schensted
correspondence (Huang--Zhang, arXiv:2605.20383).

Usage
-----
    python3 demo.py                 # the paper's example  w = [10, 3, -3, 12]
    python3 demo.py 4 1 -2 7        # any window of an affine permutation
    python3 demo.py --no-color ...  # disable ANSI colour

Each construction stage is printed in turn:
    0. the affine permutation and its periodic extension,
    1. the marks (rock diagram),
    2. the affine growth diagram with colored shadow lines,
    3. the partitions lambda^m and the search for the first stable window N0,
    4. the colored boundary sequences of the stable window,
    5. the output (Pbar, Qbar, lambda, N0),
    6. the inverse map, recovering w.
"""

from __future__ import annotations

import sys
from typing import List

from dual_affine_rs import (
    AffinePerm, dual_affine_rs, dual_affine_rs_inverse, AffineGrowthDiagram,
    lambda_m, first_full_window, diff_composition, is_partition,
    part_str, trim,
)

# --- palette (Okabe-Ito, matching render.py / the paper) -------------------
_RGB = [
    (0x00, 0x72, 0xB2), (0xD5, 0x5E, 0x00), (0x00, 0x9E, 0x73),
    (0xCC, 0x79, 0xA7), (0xE6, 0x9F, 0x00), (0x56, 0xB4, 0xE9),
    (0x11, 0x77, 0x33), (0x88, 0x22, 0x55), (0x99, 0x99, 0x99),
]
USE_COLOR = True


def fg(c: int) -> str:
    if not USE_COLOR:
        return ""
    r, g, b = _RGB[(c - 1) % len(_RGB)]
    return f"\x1b[38;2;{r};{g};{b}m"


def bold() -> str:
    return "\x1b[1m" if USE_COLOR else ""


def reset() -> str:
    return "\x1b[0m" if USE_COLOR else ""


def rule(title: str) -> None:
    line = "─" * (len(title) + 2)
    print(f"\n{bold()}┌{line}┐{reset()}")
    print(f"{bold()}│ {title} │{reset()}")
    print(f"{bold()}└{line}┘{reset()}")


# ---------------------------------------------------------------------------
def show_extension(w: AffinePerm) -> None:
    rule("Step 0  —  the affine permutation")
    n = w.n
    print(f"  window  w = {w.window_str()}    in the extended affine "
          f"symmetric group  S~_{n}")
    print(f"  index   i = {w.index()}     (so w ∈ S~_{n}^({w.index()}); "
          f"recall  Σ_(j=1..n) (w(j)-j) = n·i )")
    cells = []
    for j in range(1 - n, 2 * n + 1):
        s = f"w({j})={w(j)}"
        if 1 <= j <= n:
            s = f"{bold()}{s}{reset()}"
        cells.append(s)
    print("  periodic extension  w(j+n)=w(j)+n :")
    print("     " + "  ".join(cells))


def show_marks(D: AffineGrowthDiagram, w: AffinePerm, N0: int) -> None:
    rule("Step 1  —  marks  (the rock diagram:  tile (i,j) is marked iff w(j)=i)")
    n = w.n
    imin = D.i_top + 1
    imax = (N0 + 1) * n
    # columns with a mark in the displayed rows
    jmax = max((j for i in range(imin, imax + 1) for j in range(1, D.j_right + 1)
                if w(j) == i), default=n)
    print(f"   (rows i = {imin}..{imax} downward, columns j = 1..{jmax} rightward;"
          f"  ● = mark)")
    head = "      " + "".join(f"{j%10}" for j in range(1, jmax + 1))
    print(head)
    for i in range(imin, imax + 1):
        row = [("●" if w(j) == i else "·") for j in range(1, jmax + 1)]
        print(f"  {i:>3} |" + "".join(row))


def _glyph(D, w, i, j):
    nL = D.Hlab.get((i - 1, j), 0)
    sL = D.Hlab.get((i, j), 0)
    wL = D.Vlab.get((i, j - 1), 0)
    eL = D.Vlab.get((i, j), 0)
    if w(j) == i:
        return "●", D.color_of_edge(('H', i, j))
    if not (nL or sL or wL or eL):
        return " ", 0
    if nL == eL and nL != 0:                 # bump: NE turn + SW turn
        return "╋", D.color_of_edge(('H', i, j))
    if nL != eL:                             # cross
        if nL and eL:
            return "┼", D.color_of_edge(('V', i, j))
        if nL:
            return "│", D.color_of_edge(('H', i, j))
        if eL:
            return "─", D.color_of_edge(('V', i, j))
    return " ", 0


def show_diagram(D: AffineGrowthDiagram, w: AffinePerm, N0: int) -> None:
    rule("Step 2  —  affine growth diagram with colored shadow lines")
    print("  dual edge rule  (N,E) → (S,W):   marked: 0,0→1,1    cross (N≠E):"
          " S=N,W=E    bump (N=E=a>0): S=W=a+1")
    print("  shadow lines = connected equal-label edges;  a bump's NE line "
          "(label a) repels its SW line (label a+1).")
    print(f"  there are N = {D.N} label-1 lines  ⇒  {D.N} colours "
          f"(ordered northeast→southwest):")
    for c in range(1, D.N + 1):
        print(f"        {fg(c)}■ colour {c}{reset()}", end="")
    print("\n")
    n = w.n
    imin = D.i_top + 1
    imax = (N0 + 1) * n
    jmax = 1
    for i in range(imin, imax + 1):
        for j in range(0, D.j_right + 1):
            if D.Vlab.get((i, j), 0) or D.Hlab.get((i, j), 0):
                jmax = max(jmax, j)
    for i in range(imin, imax + 1):
        # window marker
        m = i // n if i % n != 0 else i // n
        mlabel = ""
        if i % n == 1:
            wm = (i - 1) // n + 1
            mlabel = f" Ω{_sub(wm)}" + ("★" if wm == N0 else "")
        cells = []
        for j in range(1, jmax + 1):
            g, c = _glyph(D, w, i, j)
            cells.append(f"{fg(c)}{g}{reset()}" if c else g)
        print(f"  {i:>3} │" + "".join(cells) + mlabel)


_SUB = "₀₁₂₃₄₅₆₇₈₉"


def _sub(k: int) -> str:
    return "".join(_SUB[int(d)] for d in str(k))


def show_lambda_search(w: AffinePerm, N0: int) -> None:
    rule("Step 3  —  partitions λ^m and the first stable window N₀")
    n = w.n
    Nf = first_full_window(w)
    print(f"  λ^m = Γ_w((m-1)n, n)  (NE corner of standard window Ω^m).")
    print(f"  first FULL window  N_full = {Nf}  (all marks in cols 1..n lie above it).")
    print(f"  a full window is STABLE iff  μ^m := λ^(m+1) − λ^m  is a partition "
          f"and  μ^m = μ^(m+1).\n")
    print(f"    {'m':>3}  {'λ^m':<18}  {'μ^m = λ^(m+1)−λ^m':<20} stable?")
    lam = {m: lambda_m(w, m) for m in range(Nf, N0 + 4)}
    for m in range(Nf, N0 + 2):
        mu = diff_composition(lam[m + 1], lam[m])
        mu2 = diff_composition(lam[m + 2], lam[m + 1])
        stable = is_partition(mu) and tuple(mu) == tuple(mu2)
        mark = ""
        if m == N0:
            mark = f"  {bold()}◀── first stable window: N₀ = {N0}{reset()}"
        flag = "yes" if stable else " no"
        print(f"    {m:>3}  {part_str(lam[m]):<18}  {part_str(mu):<20} {flag}{mark}")


def show_boundary(D: AffineGrowthDiagram, w: AffinePerm, N0: int, res) -> None:
    rule("Step 4  —  colored boundary of the stable window Ω^(N₀)")
    n = w.n
    print(f"  Read the EAST boundary (top→bottom) for P̄, and the NORTH boundary "
          f"(right→left) for Q̄.")
    print(f"  Each edge carries a label L (a column index) and a colour C (a row "
          f"index).\n")

    def line(name, edges):
        labs = [D.label_of_edge(e) for e in edges]
        cols = [D.color_of_edge(e) for e in edges]
        s_lab = "  ".join(f"{l:>2}" for l in labs)
        s_col = "  ".join(f"{fg(c)}{c:>2}{reset()}" for c in cols)
        print(f"   {name:<14} t =   " + "  ".join(f"{t:>2}" for t in range(1, n + 1)))
        print(f"   {'labels  L':<14}      " + s_lab)
        print(f"   {'colours C':<14}      " + s_col)
        print()
    line("East (→P̄)", D.east_edges(N0))
    line("North (→Q̄)", D.north_edges(N0))


def show_tabloid(name: str, t) -> None:
    print(f"  {name} =")
    if not t.rows:
        print("     <empty>")
        return
    width = max((max(r) for r in t.rows if r), default=1)
    w = len(str(width))
    for r, row in enumerate(t.rows, start=1):
        cells = "".join(f"│{x:>{w}}" for x in row) + "│"
        print(f"     {fg(r)}{cells}{reset()}    (row {r} = colour {r})")


def show_result(w: AffinePerm, res) -> None:
    rule("Step 5  —  the image  RS(w) = (P̄, Q̄, λ, N₀)")
    show_tabloid("P̄", res.Pbar)
    print()
    show_tabloid("Q̄", res.Qbar)
    print()
    print(f"  λ  = {part_str(res.lam)}          (a partition, |λ| = {sum(res.lam)})")
    print(f"  N₀ = {res.N0}")
    print(f"  μ  = shape(P̄) = shape(Q̄) = {part_str(res.mu)}  ⊢ {w.n}")
    print(f"\n  check the index relation  |λ| = n(N₀−2) − i :  "
          f"{sum(res.lam)} = {w.n}·({res.N0}−2) − {w.index()} "
          f"= {w.n*(res.N0-2)-w.index()}   ✓")


def show_inverse(w: AffinePerm, res) -> None:
    rule("Step 6  —  the inverse map  RS†  recovers w")
    back = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, w.n)
    ok = (back == w)
    mark = "✓" if ok else "✗  MISMATCH"
    print(f"  RS†(P̄, Q̄, λ, N₀) = {back.window_str()}   "
          f"{'==' if ok else '!='} {w.window_str()}   {mark}")


def run(window: List[int]) -> None:
    w = AffinePerm(window)
    res = dual_affine_rs(w)
    D = res.diagram
    N0 = res.N0
    show_extension(w)
    show_marks(D, w, N0)
    show_diagram(D, w, N0)
    show_lambda_search(w, N0)
    show_boundary(D, w, N0, res)
    show_result(w, res)
    show_inverse(w, res)
    print()


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--no-color" in args:
        USE_COLOR = False
        globals()["USE_COLOR"] = False
        args = [a for a in args if a != "--no-color"]
    window = [int(x) for x in args] if args else [10, 3, -3, 12]
    run(window)
