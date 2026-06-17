r"""
Dual Affine Robinson--Schensted correspondence
==============================================

A from-scratch, dependency-free implementation of the *dual affine
Robinson--Schensted correspondence* of

    Daoji Huang and Sylvester W. Zhang,
    "Dual Affine Robinson--Schensted Correspondence", arXiv:2605.20383.

The map is a bijection

        RS :  S~_n  -->  { (Pbar, Qbar, lambda, N0) }

from the *extended affine symmetric group* S~_n to tuples where

    * Pbar, Qbar  are tabloids of a common shape  mu |- n,
    * lambda      is a partition,
    * N0          is an integer (the index of the first stable window),

subject to the compatibility conditions of the main theorem (`thm:main`).

Conventions (matrix coordinates, exactly as in the paper)
---------------------------------------------------------
* i = row index, increasing downward (south); j = column index, increasing
  rightward (east).
* The (i,j)-tile has corners (i-1,j-1) [NW], (i-1,j) [NE], (i,j-1) [SW],
  (i,j) [SE].  It is *marked* iff  w(j) = i.
* The construction uses the **dual** growth rules (Figure 4): edge labels are
  column indices, the diagram is grown from the north/east (which carry 0)
  toward the south/west.

The local rule sends (north N, east E) of a tile to (south S, west W):

    marked tile (w(j)=i):   N=E=0  -->  S=W=1
    cross  (N != E)      :  S=N, W=E
    bump   (N = E = a>0)  : S=W=a+1
    empty  (N=E=0)        : S=W=0

Shadow lines are the connected components of equal-label edges; each line has a
*constant* label.  At a bump tile the {north,east} line (label a) **repels**
the {south,west} line (label a+1).  Colours are assigned by following the
repelling chains down to the (at most n) label-1 lines, which are ordered from
northeast to southwest.

This file contains:
    * classical RSK (used for the cleaner insertion-based computation and as an
      independent cross-check, see `lem:affine_insertion` and
      `lem:color=row`),
    * the affine growth diagram with colored shadow lines,
    * the forward map  dual_affine_rs(...),
    * the reverse map  dual_affine_rs_inverse(...),
    * helpers for pretty-printing.

Author: generated for S. Zhang's project on his paper with D. Huang.
"""

from __future__ import annotations

import bisect
import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple


# ===========================================================================
#  Partitions / compositions
# ===========================================================================

Partition = Tuple[int, ...]


def trim(seq: Sequence[int]) -> Partition:
    """Drop trailing zeros."""
    s = list(seq)
    while s and s[-1] == 0:
        s.pop()
    return tuple(s)


def is_partition(seq: Sequence[int]) -> bool:
    """True iff `seq` is weakly decreasing and nonnegative (a partition shape)."""
    s = trim(seq)
    return all(x >= 0 for x in s) and all(s[k] >= s[k + 1] for k in range(len(s) - 1))


def conjugate(part: Sequence[int]) -> Partition:
    """Conjugate (transpose) of a partition given by row lengths."""
    p = trim(part)
    if not p:
        return tuple()
    out = []
    for c in range(1, p[0] + 1):
        out.append(sum(1 for r in p if r >= c))
    return tuple(out)


def part_from_column_heights(heights: Sequence[int]) -> Partition:
    """A partition is described in the paper by its column heights
    (the k-th column has `heights[k-1]` boxes).  Return its row lengths."""
    return conjugate(trim(heights))


def diff_composition(big: Sequence[int], small: Sequence[int]) -> Tuple[int, ...]:
    """Componentwise big - small, padded with zeros (a composition)."""
    L = max(len(big), len(small))
    b = list(big) + [0] * (L - len(big))
    s = list(small) + [0] * (L - len(small))
    return trim(tuple(b[k] - s[k] for k in range(L)))


def contains(big: Sequence[int], small: Sequence[int]) -> bool:
    """True iff Young diagram `small` is contained in `big`."""
    b = list(big)
    s = list(small)
    if len(s) > len(b):
        return False
    return all(s[k] <= b[k] for k in range(len(s)))


# ===========================================================================
#  Classical RSK (row insertion)
# ===========================================================================

def rsk_insert(rows: List[List[int]], x: int) -> int:
    """Row-insert `x` into the list-of-rows tableau `rows` (in place).

    Returns the index of the row whose length increased (0-based)."""
    cur = x
    r = 0
    while True:
        if r == len(rows):
            rows.append([cur])
            return r
        row = rows[r]
        pos = bisect.bisect_left(row, cur)  # values are distinct here
        if pos == len(row):
            row.append(cur)
            return r
        row[pos], cur = cur, row[pos]
        r += 1


def rsk_tableau(word: Sequence[int]) -> List[List[int]]:
    """Insertion tableau P(word) of a word with distinct entries."""
    rows: List[List[int]] = []
    for x in word:
        rsk_insert(rows, x)
    return rows


def rsk_shape(word: Sequence[int]) -> Partition:
    """Shape of the RSK insertion tableau of `word`."""
    return tuple(len(r) for r in rsk_tableau(word))


# ===========================================================================
#  Extended affine symmetric group
# ===========================================================================

class AffinePerm:
    r"""An element of the extended affine symmetric group  S~_n.

    Stored by its *window*  [w(1), ..., w(n)]; extended by the rule
    w(j + n) = w(j) + n.

    A list is a valid window iff its entries are pairwise distinct modulo n and
    realise every residue exactly once (equivalently {w(1),...,w(n)} is a system
    of distinct representatives of Z/nZ).
    """

    __slots__ = ("w", "n")

    def __init__(self, window: Sequence[int]):
        self.w = list(window)
        self.n = len(self.w)
        self._validate()

    # -- basics -------------------------------------------------------------
    def _validate(self) -> None:
        n = self.n
        if n == 0:
            raise ValueError("empty window")
        residues = sorted(v % n for v in self.w)
        if residues != list(range(n)):
            raise ValueError(
                f"{self.w} is not a valid extended affine permutation window "
                f"(entries must hit each residue mod {n} exactly once)"
            )

    def __call__(self, j: int) -> int:
        n = self.n
        q, r = divmod(j - 1, n)  # floor division, works for negative j
        return self.w[r] + n * q

    def __repr__(self) -> str:
        return f"AffinePerm({self.w})"

    def __eq__(self, other) -> bool:
        return isinstance(other, AffinePerm) and self.w == other.w

    def window_str(self) -> str:
        return "[" + ", ".join(str(v) for v in self.w) + "]"

    # -- invariants ---------------------------------------------------------
    def index(self) -> int:
        r"""The integer i with  sum_{j=1}^n (w(j) - j) = n*i, i.e. w in S~_n^{(i)}."""
        s = sum(self.w[j - 1] - j for j in range(1, self.n + 1))
        assert s % self.n == 0
        return s // self.n

    def inverse(self) -> "AffinePerm":
        n = self.n
        # w^{-1}(i) = j with w(j) = i.  Since w(j)-j is n-periodic and bounded by
        # D = max_k |w(k)-k|, the preimage of i satisfies |j-i| <= D.
        D = max(abs(self.w[k] - (k + 1)) for k in range(n))
        spread = D + 1
        inv_window = []
        for i in range(1, n + 1):
            found = None
            for j in range(i - spread, i + spread + 1):
                if self(j) == i:
                    found = j
                    break
            if found is None:
                raise RuntimeError("inverse search failed (bug)")
            inv_window.append(found)
        return AffinePerm(inv_window)


# ===========================================================================
#  lambda^m and the first stable window N0  (insertion-based, robust)
# ===========================================================================

def _window_word_below(ap: AffinePerm, threshold: int) -> List[int]:
    r"""The word  (w(k))_{k>n, w(k) <= threshold}  read in increasing k.

    By `lem:affine_insertion`, the shape of its RSK insertion tableau is Gamma_w((i),(n))
    for threshold = i; in particular  lambda^m = shape for threshold = n(m-1).
    """
    n = ap.n
    word: List[int] = []
    k = n + 1
    misses = 0
    while misses < n:          # a full period above threshold => stop
        v = ap(k)
        if v <= threshold:
            word.append(v)
            misses = 0
        else:
            misses += 1
        k += 1
    return word


def lambda_m(ap: AffinePerm, m: int) -> Partition:
    r"""The partition lambda^m = Gamma_w((m-1)n, n) at the NE corner of the
    m-th standard window (`lem:affine_insertion`)."""
    return rsk_shape(_window_word_below(ap, ap.n * (m - 1)))


def first_full_window(ap: AffinePerm) -> int:
    r"""Smallest m with  w(j) <= n(m-1) for all 1<=j<=n  (the first *full*
    standard window: all marks in columns 1..n lie strictly above it)."""
    n = ap.n
    Wmax = max(ap.w)
    return math.ceil(Wmax / n) + 1


def find_first_stable_window(ap: AffinePerm, search: int = None
                             ) -> Tuple[int, Partition, Partition]:
    r"""Return (N0, lambda^{N0}, mu) where Omega^{N0} is the first stable window.

    By `lem:stable-partition`, for full windows Omega^m
    (m >= first_full_window) the window is stable iff
        mu^m := lambda^{m+1} - lambda^m   is a partition  and  mu^m = mu^{m+1}.
    N0 is the smallest such m.  mu = mu^{N0} is the common shape of Pbar, Qbar.
    """
    n = ap.n
    N_full = first_full_window(ap)
    if search is None:
        search = 6 * n + 40
    lam = {m: lambda_m(ap, m) for m in range(N_full, N_full + search + 3)}
    for m in range(N_full, N_full + search):
        mu1 = diff_composition(lam[m + 1], lam[m])
        mu2 = diff_composition(lam[m + 2], lam[m + 1])
        if is_partition(mu1) and tuple(mu1) == tuple(mu2):
            return m, lam[m], trim(mu1)
    raise RuntimeError(
        "no stable window found within search range; increase `search`")


# ===========================================================================
#  The affine growth diagram with colored shadow lines
# ===========================================================================

# An edge is keyed as
#     ('H', r, c)  : horizontal edge on row-line r, spanning columns (c-1, c)
#                    -- the SOUTH edge of tile (r, c) / NORTH edge of (r+1, c)
#     ('V', r, c)  : vertical edge on column-line c, spanning rows (r-1, r)
#                    -- the EAST edge of tile (r, c) / WEST edge of (r, c+1)
Edge = Tuple[str, int, int]


class _UF:
    """Tiny union-find over hashable items."""

    def __init__(self):
        self.parent: Dict[Edge, Edge] = {}

    def find(self, x: Edge) -> Edge:
        self.parent.setdefault(x, x)
        root = x
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[x] != root:
            self.parent[x], x = root, self.parent[x]
        return root

    def union(self, a: Edge, b: Edge) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[ra] = rb


@dataclass
class AffineGrowthDiagram:
    r"""The (finite truncation of the) affine growth diagram Gamma_w.

    Fields the caller usually wants:
        Hlab[(i,j)] : label of the SOUTH edge of tile (i,j)
        Vlab[(i,j)] : label of the EAST edge of tile (i,j)
        color_of_edge(edge) -> int (>=1)   the colour of the shadow line on `edge`
        N           : number of label-1 shadow lines (= number of colours)
    """

    ap: AffinePerm
    N0: int

    # region bounds (tiles): i in [i_top, i_bot], j in [1, j_right]
    i_top: int = 0
    i_bot: int = 0
    j_right: int = 0

    Hlab: Dict[Tuple[int, int], int] = field(default_factory=dict)
    Vlab: Dict[Tuple[int, int], int] = field(default_factory=dict)

    _uf: _UF = field(default_factory=_UF)
    _members: Dict[Edge, List[Edge]] = field(default_factory=dict)
    _comp_label: Dict[Edge, int] = field(default_factory=dict)
    _repel_parent: Dict[Edge, Edge] = field(default_factory=dict)  # root -> root
    _color_of_root: Dict[Edge, int] = field(default_factory=dict)
    N: int = 0

    # ----- construction ----------------------------------------------------
    @classmethod
    def build(cls, ap: AffinePerm, N0: int) -> "AffineGrowthDiagram":
        n = ap.n
        Wmin = min(ap.w)
        i_top = Wmin - 1
        i_bot = N0 * n + n
        # choose j_right so the entire right boundary is in the empty region,
        # i.e. min_{b >= j_right} w(b) > i_bot.
        j_right = (N0 + 2) * n
        while True:
            tail_min = min(ap(b) for b in range(j_right, j_right + n))
            if tail_min > i_bot:
                break
            j_right += n
        self = cls(ap=ap, N0=N0, i_top=i_top, i_bot=i_bot, j_right=j_right)
        self._fill_labels()
        self._build_components()
        self._color()
        return self

    def _fill_labels(self) -> None:
        ap = self.ap
        n = ap.n
        i_top, i_bot, j_right = self.i_top, self.i_bot, self.j_right
        H, V = self.Hlab, self.Vlab

        # north boundary: south edges of tiles in row i_top-1 are all 0
        for j in range(1, j_right + 1):
            H[(i_top - 1, j)] = 0
        # east boundary: east edges of tiles in column j_right are all 0
        for i in range(i_top, i_bot + 1):
            V[(i, j_right)] = 0

        for i in range(i_top, i_bot + 1):
            for j in range(j_right, 0, -1):       # decreasing j (right to left)
                north = H[(i - 1, j)]
                east = V[(i, j)]
                marked = (ap(j) == i)
                if marked:
                    if north != 0 or east != 0:
                        raise AssertionError(
                            f"marked tile ({i},{j}) has N={north}, E={east}; "
                            f"expected 0,0 (region too small or bug)")
                    south, west = 1, 1
                elif north != east:               # cross
                    south, west = north, east
                else:                             # north == east
                    a = north
                    south, west = (0, 0) if a == 0 else (a + 1, a + 1)
                H[(i, j)] = south
                V[(i, j - 1)] = west

    # ----- shadow-line components & colouring ------------------------------
    def _tile_edges(self, i: int, j: int) -> Tuple[Edge, Edge, Edge, Edge]:
        north: Edge = ('H', i - 1, j)
        south: Edge = ('H', i, j)
        west: Edge = ('V', i, j - 1)
        east: Edge = ('V', i, j)
        return north, east, south, west

    def _build_components(self) -> None:
        ap = self.ap
        H, V = self.Hlab, self.Vlab
        uf = self._uf
        for i in range(self.i_top, self.i_bot + 1):
            for j in range(1, self.j_right + 1):
                north, east, south, west = self._tile_edges(i, j)
                nL, eL = H[(i - 1, j)], V[(i, j)]
                sL, wL = H[(i, j)], V[(i, j - 1)]
                marked = (ap(j) == i)
                if nL == 0 and eL == 0 and sL == 0 and wL == 0:
                    continue
                if marked:                              # S=W=1 corner
                    uf.union(south, west)
                elif nL == eL:                          # bump
                    uf.union(north, east)               # label a
                    uf.union(south, west)               # label a+1
                else:                                   # cross
                    if nL != 0:
                        uf.union(north, south)          # vertical line, label nL
                    if eL != 0:
                        uf.union(east, west)            # horizontal line, label eL

        # collect members & component labels
        def lab(e: Edge) -> int:
            kind, r, c = e
            return H[(r, c)] if kind == 'H' else V[(r, c)]

        for e in list(uf.parent.keys()):
            root = uf.find(e)
            self._members.setdefault(root, []).append(e)
            self._comp_label[root] = lab(e)

        # Two shadow lines *cross* iff they share a cross tile (one is the
        # vertical N-S line, the other the horizontal E-W line).  Per the
        # paper, lines that cross are NOT a repelling pair even if they also
        # share a bump tile.  Record all crossing (unordered) component pairs.
        crossing_pairs = set()
        for i in range(self.i_top, self.i_bot + 1):
            for j in range(1, self.j_right + 1):
                north, east, south, west = self._tile_edges(i, j)
                nL, eL = H[(i - 1, j)], V[(i, j)]
                marked = (ap(j) == i)
                if (not marked) and nL != eL and nL != 0 and eL != 0:  # cross
                    vroot = uf.find(north)   # vertical line  (N-S)
                    hroot = uf.find(east)    # horizontal line (E-W)
                    crossing_pairs.add(frozenset((vroot, hroot)))

        # repelling parents (recorded at bump tiles, but only when the two
        # lines do not cross globally -- `def:coloring-rule` / `lem:unique-repel`).
        for i in range(self.i_top, self.i_bot + 1):
            for j in range(1, self.j_right + 1):
                north, east, south, west = self._tile_edges(i, j)
                nL, eL = H[(i - 1, j)], V[(i, j)]
                marked = (ap(j) == i)
                if (not marked) and nL == eL and nL != 0:   # bump
                    ne_root = uf.find(north)                # label a
                    sw_root = uf.find(south)                # label a+1
                    if frozenset((ne_root, sw_root)) in crossing_pairs:
                        continue                            # they cross: skip
                    if sw_root in self._repel_parent and \
                            self._repel_parent[sw_root] != ne_root:
                        raise AssertionError(
                            "non-unique repeller found (region/logic bug)")
                    self._repel_parent[sw_root] = ne_root

    def _color(self) -> None:
        uf = self._uf
        # the label-1 shadow lines, identified by where they cross column-line 0
        crossings: List[Tuple[int, Edge]] = []   # (row i, component root)
        seen_roots = set()
        for i in range(self.i_top, self.i_bot + 1):
            e: Edge = ('V', i, 0)
            if self.Vlab.get((i, 0), 0) == 1:
                root = uf.find(e)
                if self._comp_label.get(root) == 1 and root not in seen_roots:
                    seen_roots.add(root)
                    crossings.append((i, root))
        crossings.sort(key=lambda t: t[0])       # northeast (small i) first
        self.N = len(crossings)
        for color, (_, root) in enumerate(crossings, start=1):
            self._color_of_root[root] = color

    def color_of_root(self, root: Edge) -> int:
        if root in self._color_of_root:
            return self._color_of_root[root]
        # follow repelling chain down to a label-1 line, then memoize
        chain = [root]
        cur = root
        while self._comp_label.get(cur) != 1:
            if cur not in self._repel_parent:
                raise RuntimeError(
                    f"shadow line (label {self._comp_label.get(cur)}) has no "
                    f"repelling parent in the computed region")
            cur = self._repel_parent[cur]
            chain.append(cur)
        col = self._color_of_root.get(cur)
        if col is None:
            raise RuntimeError("label-1 line was not assigned a colour")
        for r in chain:
            self._color_of_root[r] = col
        return col

    def color_of_edge(self, edge: Edge) -> int:
        return self.color_of_root(self._uf.find(edge))

    def label_of_edge(self, edge: Edge) -> int:
        kind, r, c = edge
        return self.Hlab[(r, c)] if kind == 'H' else self.Vlab[(r, c)]

    # ----- boundary readers of a standard window ---------------------------
    def east_edges(self, m: int) -> List[Edge]:
        r"""Omega^m_east(t), t=1..n, top to bottom (the Omega_east definition)."""
        n = self.ap.n
        return [('V', (m - 1) * n + t, n) for t in range(1, n + 1)]

    def north_edges(self, m: int) -> List[Edge]:
        r"""Omega^m_north(t), t=1..n, indexed RIGHT to LEFT (the Omega_north definition)."""
        n = self.ap.n
        return [('H', (m - 1) * n, n - t + 1) for t in range(1, n + 1)]

    def lambda_at(self, m: int) -> Partition:
        r"""lambda^m read off the diagram: column c of lambda^m has as many
        boxes as there are label-c vertical edges on column-line n strictly
        above row (m-1)n (i.e. rows t <= (m-1)n)."""
        n = self.ap.n
        top = (m - 1) * n
        heights: Dict[int, int] = {}
        for t in range(self.i_top, top + 1):
            c = self.Vlab.get((t, n), 0)
            if c > 0:
                heights[c] = heights.get(c, 0) + 1
        if not heights:
            return tuple()
        maxc = max(heights)
        return part_from_column_heights([heights.get(c, 0) for c in range(1, maxc + 1)])


# ===========================================================================
#  Tabloids
# ===========================================================================

class Tabloid:
    r"""A tabloid: a filling of a partition shape of size n by 1..n, each
    number once, strictly increasing along rows; rows are unordered sets, so we
    store each row as a sorted list."""

    __slots__ = ("rows",)

    def __init__(self, rows: Sequence[Sequence[int]]):
        self.rows = [sorted(r) for r in rows]

    @property
    def shape(self) -> Partition:
        return tuple(len(r) for r in self.rows)

    def __eq__(self, other) -> bool:
        return isinstance(other, Tabloid) and self.rows == other.rows

    def __repr__(self) -> str:
        return "Tabloid(" + repr(self.rows) + ")"


# ===========================================================================
#  lambda |-> Pbar    (the  lambda ↬ Pbar  operation)
# ===========================================================================

@dataclass
class SkewTableau:
    """A skew standard tableau: dict cell (row, col) -> entry, 0-based rows/cols.
    `outer`/`inner` are the row-length partitions of the outer/inner shapes."""
    cells: Dict[Tuple[int, int], int]
    inner: Partition
    outer: Partition

    def col_of(self, value: int) -> int:
        for (r, c), v in self.cells.items():
            if v == value:
                return c + 1          # 1-based column index (paper convention)
        raise KeyError(value)

    def row_of(self, value: int) -> int:
        for (r, c), v in self.cells.items():
            if v == value:
                return r + 1
        raise KeyError(value)


def looparrow(lam: Sequence[int], tab: Tabloid) -> SkewTableau:
    r"""lambda ↬ Pbar : the row-increasing filling of the skew
    shape (lambda + mu)/lambda whose i-th row has the content of the i-th row of
    the tabloid, where mu = shape(tab)."""
    lam = list(lam)
    mu = list(tab.shape)
    L = max(len(lam), len(mu))
    lam += [0] * (L - len(lam))
    mu += [0] * (L - len(mu))
    outer = tuple(lam[k] + mu[k] for k in range(L))
    cells: Dict[Tuple[int, int], int] = {}
    for r in range(L):
        content = sorted(tab.rows[r]) if r < len(tab.rows) else []
        for k, val in enumerate(content):
            cells[(r, lam[r] + k)] = val
    return SkewTableau(cells=cells, inner=trim(lam), outer=trim(outer))


# ===========================================================================
#  FORWARD MAP
# ===========================================================================

@dataclass
class DualAffineRSResult:
    Pbar: Tabloid
    Qbar: Tabloid
    lam: Partition
    N0: int
    mu: Partition                 # common shape of Pbar, Qbar
    diagram: Optional[AffineGrowthDiagram] = None
    trace: List[str] = field(default_factory=list)

    def as_tuple(self):
        return (self.Pbar, self.Qbar, self.lam, self.N0)


def dual_affine_rs(ap: AffinePerm, verbose: bool = False) -> DualAffineRSResult:
    r"""The dual affine Robinson--Schensted map  w |-> (Pbar, Qbar, lambda, N0)
    (Definition `def:dars`)."""
    n = ap.n
    log: List[str] = []

    N0, lam_rsk, mu = find_first_stable_window(ap)
    log.append(f"first full window N_full = {first_full_window(ap)}")
    log.append(f"first STABLE window  N0 = {N0}")
    log.append(f"lambda = lambda^{N0} = {lam_rsk}  (|lambda| = {sum(lam_rsk)})")
    log.append(f"mu = lambda^{N0+1} - lambda^{N0} = {mu}  (common shape of Pbar,Qbar)")

    diagram = AffineGrowthDiagram.build(ap, N0)

    # lambda cross-check: column-heights read off the diagram vs. the
    # insertion computation (Lemma `lem:affine_insertion`)
    lam_diag = diagram.lambda_at(N0)
    if tuple(lam_diag) != tuple(lam_rsk):
        raise AssertionError(
            f"lambda mismatch: diagram {lam_diag} vs insertion {lam_rsk}")

    # read Pbar from east-boundary colours, Qbar from north-boundary colours
    east_rows: Dict[int, List[int]] = {}
    for t, e in enumerate(diagram.east_edges(N0), start=1):
        east_rows.setdefault(diagram.color_of_edge(e), []).append(t)
    north_rows: Dict[int, List[int]] = {}
    for t, e in enumerate(diagram.north_edges(N0), start=1):
        north_rows.setdefault(diagram.color_of_edge(e), []).append(t)

    Pbar = Tabloid([east_rows.get(r, []) for r in range(1, max(east_rows, default=0) + 1)])
    Qbar = Tabloid([north_rows.get(r, []) for r in range(1, max(north_rows, default=0) + 1)])

    lam = trim(lam_rsk)

    # sanity: shapes agree and equal mu
    if Pbar.shape != Qbar.shape:
        raise AssertionError(f"Pbar shape {Pbar.shape} != Qbar shape {Qbar.shape}")
    if tuple(Pbar.shape) != tuple(mu):
        raise AssertionError(f"shape {Pbar.shape} != mu {mu}")

    # sanity: |lambda| = n(N0-2) - index   (Lemma `lem:affine_perm_signature`)
    expect = n * (N0 - 2) - ap.index()
    if sum(lam) != expect:
        raise AssertionError(
            f"|lambda|={sum(lam)} but n(N0-2)-i={expect}")

    res = DualAffineRSResult(Pbar=Pbar, Qbar=Qbar, lam=lam, N0=N0, mu=trim(mu),
                             diagram=diagram, trace=log)
    if verbose:
        print("\n".join(log))
    return res


# ===========================================================================
#  REVERSE MAP
# ===========================================================================

def dual_affine_rs_inverse(Pbar: Tabloid, Qbar: Tabloid,
                           lam: Sequence[int], N0: int, n: int) -> AffinePerm:
    r"""The reverse map RS^dagger (Definition `def:reverse`).

    From the tuple (Pbar, Qbar, lambda, N0) reconstruct w in S~_n.
    """
    if Pbar.shape != Qbar.shape:
        raise ValueError("Pbar and Qbar must have the same shape")
    mu = Pbar.shape
    if sum(mu) != n:
        raise ValueError(f"shape must be a partition of n={n}, got {mu}")

    P = looparrow(lam, Pbar)      # skew SYT, col_P(i) on the east boundary
    Q = looparrow(lam, Qbar)      # skew SYT, col_Q(i) on the north boundary

    colP = [P.col_of(i) for i in range(1, n + 1)]
    colQ = [Q.col_of(i) for i in range(1, n + 1)]

    # We reconstruct edge labels window-by-window.
    # H[(i,j)] = south edge of tile (i,j); V[(i,j)] = east edge of tile (i,j).
    H: Dict[Tuple[int, int], int] = {}
    V: Dict[Tuple[int, int], int] = {}

    # North boundary of Omega^{N0} (row-line (N0-1)n), columns 1..n.
    # Omega_north(t) = ('H',(N0-1)n, n-t+1) carries label colQ[t-1].
    base = (N0 - 1) * n
    for t in range(1, n + 1):
        H[(base, n - t + 1)] = colQ[t - 1]
    # East boundary of Omega^{N0} (column-line n), rows (N0-1)n+1 .. N0 n.
    # Omega_east(t) = ('V',(N0-1)n+t, n) carries label colP[t-1].
    for t in range(1, n + 1):
        V[(base + t, n)] = colP[t - 1]

    marks: Dict[int, int] = {}   # column j (1..n) -> row i with w(j)=i

    # --- fill windows ABOVE N0 (m = N0-1, N0-2, ...) until empty ----------
    # For window m we know its SOUTH boundary (= north of window m+1) and its
    # WEST boundary (= east of window m+1, by Omega^m_west = Omega^{m+1}_east).
    # We invert the local rule: (S,W) -> (N,E).
    m = N0 - 1
    while True:
        top = (m - 1) * n          # row-line at the top of window m
        bottom = m * n             # row-line at the bottom
        # south boundary: H[(bottom, j)] for j=1..n  (already set from window m+1's north)
        # west boundary : V[(i, 0)] for i=top+1..bottom (= east of window m+1)
        #   relation: V[(i,0)] in window m  ==  V[(i+n, n)] in window m+1
        for i in range(top + 1, bottom + 1):
            V[(i, 0)] = V.get((i + n, n), 0)
        # process tiles bottom-to-top, left-to-right
        any_nonzero = False
        for i in range(bottom, top, -1):                 # i = bottom .. top+1
            for j in range(1, n + 1):
                south = H.get((i, j), 0)
                west = V.get((i, j - 1), 0)
                # inverse rule  (S,W) -> (N,E)
                if south != west:                        # cross
                    north, east = south, west
                elif south == 0:                         # empty
                    north, east = 0, 0
                elif south == 1:                         # marked tile!
                    north, east = 0, 0
                    marks[j] = i                         # columns of a window are 1..n
                else:                                    # bump
                    north, east = south - 1, south - 1
                H[(i - 1, j)] = north                    # north of (i,j) = south of (i-1,j)
                V[(i, j)] = east                         # east of (i,j) = west of (i,j+1)
                if north or east or south or west:
                    any_nonzero = True
        # set up south boundary for the next window up (m-1): its south = our north
        # (these are the H[(top, j)] we just wrote, already in H)
        if not any_nonzero and len(marks) >= n:
            break
        m -= 1
        if (N0 - m) > 4 * n + max(abs(x) for x in lam or [0]) + 60:
            raise RuntimeError("reverse fill did not terminate (bug)")

    # marks give one row per column 1..n
    window = []
    for j in range(1, n + 1):
        if j not in marks:
            raise RuntimeError(f"reverse map: no mark found in column {j}")
        window.append(marks[j])
    return AffinePerm(window)


# ===========================================================================
#  Convenience
# ===========================================================================

def part_str(p: Sequence[int]) -> str:
    p = trim(p)
    return "(" + ", ".join(map(str, p)) + ")" if p else "()"


def tabloid_str(t: Tabloid) -> str:
    if not t.rows:
        return "<empty>"
    width = max((max(r) for r in t.rows if r), default=1)
    w = len(str(width))
    lines = []
    for row in t.rows:
        lines.append(" ".join(f"{x:>{w}}" for x in row))
    return "\n".join(lines)


if __name__ == "__main__":
    # quick smoke test on the paper's running example, w = [10, 3, -3, 12]
    w = AffinePerm([10, 3, -3, 12])
    res = dual_affine_rs(w, verbose=True)
    print("\nPbar:")
    print(tabloid_str(res.Pbar))
    print("Qbar:")
    print(tabloid_str(res.Qbar))
    print("lambda =", part_str(res.lam), " N0 =", res.N0)
    back = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, w.n)
    print("reverse:", back.window_str(), "== original?", back == w)
