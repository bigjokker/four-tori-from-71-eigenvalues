"""Check the finite-group link test along the entire positive ray.

Run python -I -B links.py. Requires python-flint. The bounded strips and
last six parameters use exact rational ranks. The intervening tests use
linear algebra modulo 10007.
No decision depends on a previous output or on a table of candidate slopes.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from math import gcd, isqrt, lcm, factorial, prod
from pathlib import Path
import sys

import flint

flint.ctx.threads = 1
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from arithmetic import require, vectors, squares, multiply
from link_shells import DEG, EX, EY, check_monomials, tabular, moment, verify_geometry, check_rows
from symmetry import at, run as isometries

P = 10007
TARGET = 137
require(all(P % i for i in range(2, isqrt(P) + 1)), "prime")


def matrix(rows):
    return flint.nmod_mat(rows, P)


def split_operator(axis):
    """Monomial matrix of R times the Laplacian for the chosen summand.
    We use a nonzero constant multiple to avoid fractions.
    """
    exponents = [x + y for x, y in DEG]
    coeff = (1, 3, 12, 3, 13)
    d = lcm(*(coeff[i] for i in axis))
    data = [[0] * 140 for _ in range(140)]
    pieces = defaultdict(list)
    for i, e in enumerate(exponents):
        pieces[sum(e[j] for j in axis)].append(i)
        for j in axis:
            if e[j] < 2:
                continue
            for k in axis:
                v = tuple(x + 2 * (l == k) - 2 * (l == j) for l, x in enumerate(e))
                data[exponents.index(v)][i] += e[j] * (e[j] - 1) * (d // coeff[j]) * coeff[k]
    for i in range(70):
        data[i + 70][70:] = data[i][:70]
    return [v + [u + 70 for u in v] for v in pieces.values()], flint.fmpz_mat(data)


def zero_rows(x_fixed, fixed, zero):
    """At zero we cannot divide by a positive power of the free norm.

    Add two rows for the constant harmonic terms after taking one or two
    Laplacians in the free variables. Scale by 156 per Laplacian.
    """
    coeff = (3, 13) if x_fixed else (1, 3, 12)
    exps = EY if x_fixed else EX

    def evaluate(e, d):
        if sum(e) != d or any(j % 2 for j in e):
            return 0
        return factorial(d // 2) * prod(
            factorial(j) // factorial(j // 2) * (156 // q) ** (j // 2)
            for j, q in zip(e, coeff, strict=True)
        )

    for d in (2, 4):
        trace = {key: [evaluate(e, d) for e in exps] for key in zero}
        yield moment(fixed, trace) if x_fixed else moment(trace, fixed)


def strip(x_fixed, T, U):
    """Prove the cumulative span assertion for each prefix of the short side."""
    if x_fixed:
        fixed, free, stop, inside, axis = T, U, 96, 8784, (3, 4)
        expected = [
            (0, 5),
            (16, 71),
            (24, 91),
            (40, 104),
            (48, 128),
            (64, 133),
            (88, 135),
            (96, 137),
        ]
    else:
        fixed, free, stop, inside, axis = U, T, 256, 768, (0, 1, 2)
        expected = [
            (0, 4),
            (16, 34),
            (40, 57),
            (48, 78),
            (64, 102),
            (88, 110),
            (120, 116),
            (144, 116),
            (160, 124),
            (192, 131),
            (208, 135),
            (256, 137),
        ]
    parts, D = split_operator(axis)
    short, full = [], []
    result = []
    for a, f in fixed.items():
        if a > stop:
            break
        prev = len(full)
        for b, g in free.items():
            if not f.keys() & g.keys():
                continue
            row = moment(f, g) if x_fixed else moment(g, f)
            full.append(row)
            if b <= inside:
                short.append(row)
        if prev == len(full):
            continue
        full.extend(zero_rows(x_fixed, f, free[0]))
        k = matrix(short).rank()
        # Over Q the row space splits by degree and is stable under the
        # adjoint action on rows of R times the Laplacian on polynomials.
        m = flint.fmpz_mat(full)
        sub = sum(
            flint.fmpz_mat([[r[i] for i in part] for r in full]).rank() for part in parts
        )
        extra = flint.fmpz_mat(full + (m * D).tolist()).rank()
        require(m.rank() == sub == extra == k, "strip", x_fixed, a, k, sub, extra)
        result.append((a, k))
    require(result == expected, "ranks in strip", axis, result)
    for a in fixed:
        if a <= stop and a:
            # Every occupied coordinate in the fixed list is paired at
            # least once. Projection is surjective onto these residues.
            require(a in dict(result), "unseen coordinate", a)
    print("Fixed", "A" if x_fixed else "B", "ranks", *(k for a, k in result), flush=True)


def small_rows():
    check_monomials()
    T = tabular(True, 768)
    U = tabular(False, 8960)
    strip(True, T, U)
    strip(False, T, U)
    R = {}
    for a, X in T.items():
        if a > 768:
            break
        for b, Y in U.items():
            if b > 8784:
                break
            if a + b and X.keys() & Y.keys():
                R[a, b] = [x % P for x in moment(X, Y)]
    require(len(R) == 7361, "box rows")
    return R


def minimal(R):
    """At each fixed a, scan all possible predecessors in order of b.

    The basis in use is an ascending list of b values. Discarding a
    vector in the span of earlier ones does not change any later span.
    """
    keep = []
    for a in sorted({a for a, b in R}):
        batch = sorted(keep + [t for t in R if t[0] == a], key=lambda t: (t[1], t[0]))
        basis = []
        for u in batch:
            test = basis + [R[u]]
            if matrix(test).rank() > len(basis):
                basis = test
                if u[0] == a:
                    keep.append(u)
                if len(basis) == TARGET:
                    break
    require(
        len(keep) == 462 and matrix([R[u] for u in keep]).rank() == TARGET, "minimal rows"
    )
    candidates = {Fraction(d - b, a - c) for a, b in keep for c, d in keep if a > c and d > b}
    require(len(candidates) == 8526, "collision count")
    print(len(keep), "retained rows and", len(candidates), "collision parameters", flush=True)
    return keep, sorted(candidates)


def grouped_loss(t, H, R):
    """First cost at which the sum of tied rows loses a dimension."""
    levels = {}
    for a, b in H:
        levels.setdefault(a * t.numerator + b * t.denominator, []).append((a, b))
    prior = []
    for cost, items in sorted(levels.items()):
        if len(items) > 1:
            before = prior + [R[x] for x in items]
            total = [sum(v) for v in zip(*(R[x] for x in items), strict=True)]
            after = matrix(prior + [total]).rank()
            if after == TARGET:
                return False
            if matrix(before).rank() > after:
                return True
        prior.extend(R[x] for x in items)
    return False


def test_box(t, R):
    a, b = t.numerator, t.denominator
    cutoff = min(769 * a, 8785 * b)
    levels = {}
    for (i, j), r in R.items():
        n = i * a + j * b
        if n < cutoff:
            levels.setdefault(n, []).append(r)
    rows = []
    for n, items in sorted(levels.items()):
        rows.append(
            items[0] if len(items) == 1 else [sum(x) for x in zip(*items, strict=True)]
        )
        if (
            len(rows) in (148, 208, 452, 908, 1800, len(levels))
            and matrix(rows).rank() == TARGET
        ):
            return True
    return False


def extended(pending):
    """Widen the two ends once. Any positive cutoff is admissible as
    long as the complete rows actually attain the required rank.
    """
    # The new cost threshold at p/q is 172p + 496q.
    lo, hi = min(pending), max(pending)
    low = 172 + int(496 / lo)
    high = 496 + int(172 * hi)
    T = tabular(True, low)
    U = tabular(False, high)
    require(all(a % 8 == 0 for a in T) and all(b % 8 == 0 for b in U), "costs")
    by_residue = {r: [b for b in U if b % 16 == r] for r in (0, 8)}

    @lru_cache(maxsize=30000)
    def line(a, b):
        return [v % P for v in moment(T[a], U[b])]

    def trial(t):
        u, v = t.numerator, t.denominator
        levels = defaultdict(list)
        bound = 172 * u + 496 * v
        require(bound // u <= low and bound // v <= high, "extension range")
        # Every nonempty shell has A and B equal modulo 16.
        for a, X in T.items():
            if a * u > bound:
                break
            for b in by_residue[a % 16]:
                n = a * u + b * v
                if n > bound:
                    break
                if n and X.keys() & U[b].keys():
                    levels[n].append((a, b))
        rows = []
        for key, items in sorted(levels.items()):
            rows.append(
                line(*items[0])
                if len(items) == 1
                else [sum(z) for z in zip(*(line(*h) for h in items), strict=True)]
            )
            if len(rows) in (160, 236, 400, 640, 1024, 1800, 3000, len(levels)):
                if matrix(rows).rank() == TARGET:
                    return True
        return False

    result = [t for t in pending if not trial(t)]
    line.cache_clear()
    return result


def vectors_at(H, t, limit):
    groups = defaultdict(list)
    for e, u in vectors(squares(at(H, t)), limit):
        groups[e].append(multiply([u], H)[0])
    return groups


POWERS = tuple(combinations_with_replacement(range(5), 4))


def values(x):
    return [x[a] * x[b] * x[c] * x[d] for a, b, c, d in POWERS]


def universal():
    """Three coefficient columns of the common pairs (A^2, AB, B^2)."""
    a, b = (1, 3, 0, 0, 12), (0, 0, 3, 13, 0)
    ans = []
    for p, q in [(a, a), (a, b), (b, b)]:
        c = [0]*len(POWERS)
        for i in range(5):
            for j in range(5):
                k = POWERS.index(tuple(sorted((i, i, j, j))))
                c[k] += p[i]*q[j]
        ans.append(c + c)
    return ans


def clean(v):
    """Primitive row on the same line, with positive leading coefficient."""
    first = next((x for x in v if x), 0)
    if not first:
        return ()
    g = gcd(*v)
    if first < 0:
        g = -g
    return tuple(x//g for x in v)


def coordinates(rows, rank):
    """Integral columns spanning the rational kernel, universal columns first."""
    m = flint.fmpz_mat(rows)
    n, d = m.nullspace()
    cols = universal()
    for row in n.transpose().tolist()[:d]:
        trial = clean(tuple(map(int, row)))
        if flint.fmpz_mat(cols + [list(trial)]).rank() > len(cols):
            cols.append(list(trial))
    k = flint.fmpz_mat(cols).transpose()
    require(m.rank()==rank==140-d and len(cols)==k.rank()==d, "direct kernel rank")
    require((m*k).rank() == 0, "direct kernel membership")
    return k, d


def clear(x, row, p):
    if not x[p]:
        return x
    a, b = row[p], x[p]
    return tuple(a*s-b*t for s,t in zip(x,row))


def add(state, v):
    """Return the reduced row space, or None if the choice is automatic."""
    for p, row in state:
        v = clear(v, row, p)
    v = clean(v)
    if not v:
        return None
    p = next(i for i, x in enumerate(v) if x)
    ans = [(i, clean(clear(row,v,p)) if row[p] else row) for i, row in state]
    ans.append((p, v))
    return tuple(sorted(ans))


def done(state, d):
    """The kernel is in U iff every column from 3 onward is a pivot.

    A free tail column gives a solution outside U. When none is free,
    tail pivot rows have only the pivot entry and all tail values vanish.
    """
    return sum(p>=3 for p, _ in state) == d-3


def confront(H, t, limit, goal):
    """Use exact integers for the last six parameters, including choices."""
    X, Y = [vectors_at(H[n], t, limit) for n in ("L2", "F")]
    require(X.keys() == Y.keys(), "occupied shells", t)
    full = []
    small = []
    for e in sorted(X):
        a = [values(x) for x in X[e]]
        b = [[-c for c in values(x)] for x in Y[e]]
        require(len(a) == len(b), "shell size", t, e)
        full.append([sum(c) for c in zip(*a)] + [sum(c) for c in zip(*b)])
        if 2 <= len(a) <= 16:
            small.append((e, a, b))

    K, d = coordinates(full, goal)
    live = {()}
    if done((), d):
        print(t, "direct rank", goal, flush=True)
        return
    peak = 1
    steps = 0
    for e, a, b in sorted(small, key=lambda f: (len(f[1]), f[0])):
        for source, target, reverse in [(a, b, False), (b, a, True)]:
            for x in source:
                rows = [y+x if reverse else x+y for y in target]
                opts = (flint.fmpz_mat(rows)*K).tolist()
                options = list(dict.fromkeys(clean(tuple(map(int,v))) for v in opts))
                if () in options:
                    continue
                after = set()
                for state in live:
                    children = []
                    for v in options:
                        sub = add(state, v)
                        if sub is None:
                            # The union already contains the whole parent.
                            after.add(state)
                            break
                        if not done(sub, d):
                            children.append(sub)
                    else:
                        after.update(children)
                live = after
                steps += 1
                peak = max(peak, len(live))
                if not live:
                    print(t, "direct rank", goal, "choices", steps,
                          "largest list", peak, flush=True)
                    return
    raise ArithmeticError(("unresolved choice", t, len(live)))

DIRECT = {
    Fraction(1, 2): (1600, 137),
    Fraction(3, 5): (4000, 137),
    Fraction(1, 9): (3850, 128),
    Fraction(13, 9): (23300, 128),
    Fraction(9): (5800, 134),
    Fraction(117): (24500, 134),
}


def run(short=False):
    special = {Fraction(t) for t, _, _ in isometries()}
    if not short:
        verify_geometry()
        print("Joint rows checked by two methods", check_rows(), flush=True)
        R = small_rows()
        H, candidates = minimal(R)
        lost = [t for t in candidates if grouped_loss(t, H, R)]
        require(len(lost) == 1997, "tied rows", len(lost))
        pending = [t for t in lost if not test_box(t, R)]
        require(len(pending) == 624, "short box", len(pending))
        print(len(lost), "ties with loss and", len(pending), "longer checks", flush=True)
        last = extended(pending)
        require(set(last) == special | set(DIRECT), "remaining fractions", last)
        print("Last fractions", *(str(t) for t in last), flush=True)
    basis = json.loads((here / "examples.json").read_bytes())["spectra"]["P"]["ambient"]
    for t, (limit, r) in DIRECT.items():
        confront(basis, t, limit, r)
    print("DIRECT ONLY" if short else "PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Verify the link test.")
    parser.add_argument("--direct", action="store_true", help="only the six direct checks")
    run(parser.parse_args().direct)
