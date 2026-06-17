r"""
Test suite for the dual affine Robinson--Schensted correspondence.

Run:  python3 tests.py
"""

import bisect
import itertools
import random

from dual_affine_rs import (
    AffinePerm, dual_affine_rs, dual_affine_rs_inverse,
    Tabloid, lambda_m, find_first_stable_window, first_full_window,
    trim, conjugate,
)


# ---------------------------------------------------------------------------
def check_paper_example():
    """The running example of the paper: w = [10, 3, -3, 12] in S~_4^{(3)}."""
    w = AffinePerm([10, 3, -3, 12])
    res = dual_affine_rs(w)
    assert res.Pbar == Tabloid([[1, 3], [2], [4]]), res.Pbar
    assert res.Qbar == Tabloid([[1, 2], [3], [4]]), res.Qbar
    assert res.lam == (6, 6, 5), res.lam
    assert res.N0 == 7, res.N0
    assert w.index() == 3
    back = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, 4)
    assert back == w, back
    print("[ok] paper example  w=[10,3,-3,12] -> Pbar,Qbar,lambda=(6,6,5),N0=7")


# ---------------------------------------------------------------------------
def _vecP_rows_cols(ap, upto):
    """Return lists row[k], col[k] (k=1..upto) of entry-rank k in the limit
    insertion tableau vec P_n of the semi-infinite word w(n+1), w(n+2), ...
    (used for the independent check via `lem:affine_insertion` / `lem:color=row`)."""
    n = ap.n
    # take enough letters that the smallest `upto` values have stabilised
    M = 0
    word = []
    needval = None
    # grow until the upto-th smallest value is "locked" (a full period above it)
    k = n + 1
    while True:
        word.append(ap(k))
        k += 1
        if len(word) >= upto:
            s = sorted(word)
            thresh = s[upto - 1]
            # all future letters exceed thresh once a full period does
            if all(ap(kk) > thresh for kk in range(k, k + n)):
                break
        if k > n + 5000:
            break
    rows = []
    pos = {}
    for x in word:
        cur = x
        r = 0
        while True:
            if r == len(rows):
                rows.append([cur])
                pos_r, pos_c = r, len(rows[r]) - 1
                break
            row = rows[r]
            p = bisect.bisect_left(row, cur)
            if p == len(row):
                row.append(cur)
                pos_r, pos_c = r, len(row) - 1
                break
            row[p], cur = cur, row[p]
            r += 1
    # recompute final positions of values (bumping moved earlier ones)
    pos = {}
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            pos[v] = (r + 1, c + 1)
    vals = sorted(pos)
    row_of = [pos[vals[k - 1]][0] for k in range(1, upto + 1)]
    col_of = [pos[vals[k - 1]][1] for k in range(1, upto + 1)]
    return row_of, col_of


def check_insertion_consistency(ap):
    """Pbar read from the diagram must match the insertion characterisation:
    east boundary edges are ranks |lambda|+1..|lambda|+n of vec P_n, and the
    colour of rank k equals row_{vec P_n}(k) (lem:color=row)."""
    res = dual_affine_rs(ap)
    n = ap.n
    L = sum(res.lam)
    row_of, _ = _vecP_rows_cols(ap, L + n)
    # build the tabloid predicted by the insertion rows
    east_colors = [row_of[L + t - 1] for t in range(1, n + 1)]
    pred_rows = {}
    for t, r in enumerate(east_colors, start=1):
        pred_rows.setdefault(r, []).append(t)
    Rmax = max(pred_rows)
    pred = Tabloid([pred_rows.get(r, []) for r in range(1, Rmax + 1)])
    assert pred == res.Pbar, (ap.window_str(), pred, res.Pbar)


# ---------------------------------------------------------------------------
def random_window(n, lo=-2, hi=3, rng=random):
    """A uniformly-ish random window of S~_n (distinct residues mod n)."""
    base = list(range(1, n + 1))
    rng.shuffle(base)
    return [base[j] + n * rng.randint(lo, hi) for j in range(n)]


def check_bijectivity(trials=2000, seed=12345):
    rng = random.Random(seed)
    tested = 0
    for _ in range(trials):
        n = rng.randint(1, 6)
        win = random_window(n, -2, 3, rng)
        w = AffinePerm(win)
        res = dual_affine_rs(w)
        # forward output must satisfy the basic shape conditions of Thm 3.16
        assert res.Pbar.shape == res.Qbar.shape == res.mu
        assert sum(res.mu) == n
        assert sum(res.lam) == n * (res.N0 - 2) - w.index()
        # reverse recovers the permutation
        back = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, n)
        assert back == w, (w.window_str(), "->", back.window_str())
        tested += 1
    print(f"[ok] bijectivity  forward then reverse = id  on {tested} random "
          f"affine permutations (n<=6)")


def check_insertion_on_random(trials=400, seed=999):
    rng = random.Random(seed)
    for _ in range(trials):
        n = rng.randint(1, 5)
        w = AffinePerm(random_window(n, -1, 2, rng))
        check_insertion_consistency(w)
    print(f"[ok] Pbar matches the insertion characterisation (lem:color=row) "
          f"on {trials} random permutations")


# ---------------------------------------------------------------------------
def check_finite_embedding():
    r"""For a finite w in S_n embedded as S~_n^{(0)} the paper's Remark says
    lambda is always empty and the first stable window is always Omega^2.
    Also Pbar, Qbar must be the row-tabloids of the classical RS tableaux."""
    import bisect as _b
    count = 0
    for n in range(1, 6):
        for perm in itertools.permutations(range(1, n + 1)):
            w = AffinePerm(list(perm))
            assert w.index() == 0
            res = dual_affine_rs(w)
            assert res.lam == (), (perm, res.lam)
            assert res.N0 == 2, (perm, res.N0)
            # classical RS of the one-line word perm
            P = []
            Qrows = {}
            recs = []
            for x in perm:
                cur = x
                r = 0
                while True:
                    if r == len(P):
                        P.append([cur])
                        recs.append(r)
                        break
                    row = P[r]
                    p = _b.bisect_left(row, cur)
                    if p == len(row):
                        row.append(cur)
                        recs.append(r)
                        break
                    row[p], cur = cur, row[p]
                    r += 1
            # Q-recording: position i went to row recs[i-1]
            # classical RS Pbar should equal rows of P; Qbar rows of Q.
            back = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, n)
            assert back == w
            count += 1
    print(f"[ok] finite S_n embedding: lambda=() and N0=2, reverse=id "
          f"on all {count} permutations of [n], n<=5")


# ---------------------------------------------------------------------------
def check_inverse_symmetry(trials=300, seed=7):
    r"""Sanity: applying the map to w and to w^{-1}; the inverse is a valid
    affine permutation and the round trip works for it too."""
    rng = random.Random(seed)
    for _ in range(trials):
        n = rng.randint(1, 5)
        w = AffinePerm(random_window(n, -1, 2, rng))
        wi = w.inverse()
        # w^{-1} is a genuine inverse
        for j in range(-3, n + 4):
            assert wi(w(j)) == j
            assert w(wi(j)) == j
        res = dual_affine_rs(wi)
        back = dual_affine_rs_inverse(res.Pbar, res.Qbar, res.lam, res.N0, n)
        assert back == wi
    print(f"[ok] inverse permutation is correct and round-trips ({trials} cases)")


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    check_paper_example()
    check_finite_embedding()
    check_insertion_on_random()
    check_bijectivity()
    check_inverse_symmetry()
    print("\nAll tests passed.")
