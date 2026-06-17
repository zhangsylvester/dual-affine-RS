# Dual Affine Robinson–Schensted Correspondence

A from-scratch, dependency-free Python implementation of the **dual affine
Robinson–Schensted (RS) correspondence** of

> Daoji Huang and Sylvester W. Zhang,
> *Dual Affine Robinson–Schensted Correspondence*, arXiv:2605.20383.

The map is a bijection

```
RS :  S̃ₙ  ⟶  { (P̄, Q̄, λ, N₀) }
```

from the extended affine symmetric group `S̃ₙ` to tuples where `P̄, Q̄` are
tabloids of a common shape `μ ⊢ n`, `λ` is a partition, and `N₀ ∈ ℤ`, subject to
the compatibility conditions of the main theorem (`thm:main`). The construction realizes the
paper's **affine growth diagram with colored shadow lines**, and the package also
implements the inverse map `RS†`.

## Files

| file | what it is |
|------|------------|
| `dual_affine_rs.py` | the core library (no dependencies): affine permutations, the growth diagram, colored shadow lines, the forward map `dual_affine_rs`, the inverse `dual_affine_rs_inverse`, and classical RSK helpers |
| `demo.py` | a **step-by-step, ANSI-colored terminal walkthrough** of the whole construction for a given window |
| `render.py` | an **SVG / HTML renderer** that draws the colored growth diagram in the style of the paper's figure |
| `tests.py` | the test suite (paper example, bijectivity, insertion cross-check, finite-`Sₙ` embedding) |
| **`applet.html`** | a **self-contained interactive applet** — open it in any browser, type a window, and the tabloids, `λ`, `N₀`, the stable-window search, and the colored growth diagram update live (hover a shadow line to highlight it) |
| `dars.js` | the algorithm ported to JavaScript (powers the applet; validated against the Python on 600+ cases) |
| `build_applet.py` | rebuilds `applet.html` by inlining `dars.js` (run after editing `dars.js`) |

## Interactive applet

Just open **`applet.html`** in a browser (double-click it) — no server, no install. Type the window
of an affine permutation (e.g. `10, 3, -3, 12`) and everything recomputes instantly:

- `P̄`, `Q̄` as color-coded tabloids, `λ` as a Young diagram, `N₀`, `μ`, and the index relation;
- the `λ^m` table showing where the window becomes stable (`N₀`);
- the **affine growth diagram** with colored shadow lines, marks, and the stable window boxed —
  hover any shadow line to highlight the whole line and see its label/colour;
- a `RS†` round-trip indicator confirming the inverse recovers `w`.

Presets and a "Random" button are provided. The JS in `dars.js` is a faithful port of the Python
core and is checked against it (forward **and** inverse) on 600+ cases; `applet.html` also runs a
small self-test on load.

## Quick start

```bash
# the paper's running example  w = [10, 3, -3, 12]
python3 demo.py

# any affine permutation, given by its window  [w(1), …, w(n)]
python3 demo.py 4 1 -2 7
python3 demo.py --no-color 4 1 -2 7

# draw the colored diagram (writes a self-contained .html you can open)
python3 render.py 10 3 -3 12

# run the verification suite
python3 tests.py
```

Programmatically:

```python
from dual_affine_rs import AffinePerm, dual_affine_rs, dual_affine_rs_inverse

w   = AffinePerm([10, 3, -3, 12])      # window notation; w(j+n) = w(j)+n
res = dual_affine_rs(w)

res.Pbar       # Tabloid([[1, 3], [2], [4]])
res.Qbar       # Tabloid([[1, 2], [3], [4]])
res.lam        # (6, 6, 5)
res.N0         # 7
res.mu         # (2, 1, 1)  = shape(P̄) = shape(Q̄)

w2 = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, n=4)
assert w2 == w
```

## How it works (the construction, briefly)

Everything is in **matrix coordinates**: `i` = row (increasing **downward**),
`j` = column (increasing **rightward**). The `(i,j)`-tile is *marked* iff
`w(j) = i`.

1. **Edge labels (dual growth rule).** Far to the north/east everything is `0`.
   Each tile turns its `(north, east)` labels into `(south, west)`:
   - marked tile: `0,0 → 1,1`
   - cross (`N ≠ E`): `S = N,  W = E`
   - bump (`N = E = a > 0`): `S = W = a+1`

   The label of a vertical edge is a *column index*; reading them off recovers
   the insertion tableaux `P_{i,j}` of the insertion lemma (`lem:affine_insertion`).

2. **Shadow lines = connected components of equal-label edges.** Each line has a
   single constant label. At a *bump* tile the `{north,east}` line (label `a`)
   **repels** the `{south,west}` line (label `a+1`) — *provided the two lines do
   not cross elsewhere* (lines that cross are not a repelling pair).

3. **Colors.** There are at most `n` shadow lines labeled `1`. Order them
   northeast→southwest = colors `1..N`. Follow the repelling chains upward in
   label: every line inherits the color of the label-`1` line at the bottom of
   its chain. Equivalently (the colour=row lemma (`lem:color=row`)) the color of the `k`-th edge along a
   column line is the **row** of `k` in the limiting insertion tableau `P⃗ⱼ`.

4. **The first stable window `N₀`.** A full standard window `Ωᵐ` is *stable* iff
   `μᵐ := λ^{m+1} − λᵐ` is a partition and `μᵐ = μ^{m+1}`; `N₀` is the first such
   `m`. Then `λ = λ^{N₀}`, and `P̄` (resp. `Q̄`) records the colors of the east
   (resp. north) boundary of `Ω^{N₀}`.

The implementation truncates the (doubly-infinite, diagonally periodic) diagram
to a finite region that provably contains all the data needed to read off the
answer.

## Validation

`python3 tests.py` checks, among other things:

- **the paper's example** `w = [10,3,-3,12]` reproduces `P̄, Q̄, λ=(6,6,5), N₀=7`
  exactly;
- **bijectivity**: `RS† ∘ RS = id` on 2000 random affine permutations (`n ≤ 6`);
- **independent insertion cross-check**: the colors read from the diagram match
  the row-in-`P⃗ₙ` characterization of the colour=row lemma (`lem:color=row`);
- **finite `Sₙ` embedding**: for `w ∈ Sₙ ↪ S̃ₙ^{(0)}` one gets `λ = ∅` and
  `N₀ = 2` (paper's Remark), on all permutations of `[n]`, `n ≤ 5`;
- the index relation `|λ| = n(N₀−2) − i` (the index/size lemma (`lem:affine_perm_signature`)).

## Notes

- A *window* `[w(1),…,w(n)]` is valid iff its entries hit each residue mod `n`
  exactly once; the constructor checks this.
- Tabloid rows are colored by their row index in `demo.py`, which is exactly the
  shadow-line color — so the picture and the tabloids share one color scheme.
- The geometric conjecture of §6 (Jordan types of a topologically nilpotent
  operator on `Eᵢ/(Eᵢ∩Fⱼ)`) is not implemented here; this package is the
  combinatorial map.
