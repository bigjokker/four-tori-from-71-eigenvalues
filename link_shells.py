"""Factor the coefficient sums by the 16 possible glue values on each side."""

from collections import defaultdict
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from arithmetic import require


def monomials(n):
    return [
        tuple(p.count(i) for i in range(n))
        for d in range(5)
        for p in combinations_with_replacement(range(n), d)
    ]


EX = monomials(3)
EY = monomials(2)
DEG = [(u, v) for u in EX for v in EY if sum(u) + sum(v) == 4]
LINK = [(EX.index(u), EY.index(v)) for u, v in DEG]
require(len(LINK) == 70, "quartic columns")


def tabular(xside, limit):
    """All integer triples or pairs through the bound, with both signs.

    Group by cost, then by the two labels for L2 and F. Only equal labels
    can be joined. The first component of a label distinguishes L2 (0..3)
    from F (4..5). The short unrolled lists below are checked directly.
    """
    ss = defaultdict(dict)

    def add(E, flags, pt):
        d = ss[E]
        if xside:
            x, y, z = pt
            xx = x * x
            yy = y * y
            zz = z * z
            mon = (
                1,
                x,
                y,
                z,
                xx,
                x * y,
                x * z,
                yy,
                y * z,
                zz,
                xx * x,
                xx * y,
                xx * z,
                x * yy,
                x * y * z,
                x * zz,
                yy * y,
                yy * z,
                y * zz,
                zz * z,
                xx * xx,
                xx * x * y,
                xx * x * z,
                xx * yy,
                xx * y * z,
                xx * zz,
                x * yy * y,
                x * yy * z,
                x * y * zz,
                x * zz * z,
                yy * yy,
                yy * y * z,
                yy * zz,
                y * zz * z,
                zz * zz,
            )
        else:
            x, y = pt
            xx = x * x
            yy = y * y
            mon = (
                1,
                x,
                y,
                xx,
                x * y,
                yy,
                xx * x,
                xx * y,
                x * yy,
                yy * y,
                xx * xx,
                xx * x * y,
                xx * yy,
                x * yy * y,
                yy * yy,
            )
        for key in flags:
            old = d.get(key)
            if old is None:
                d[key] = list(mon)
            else:
                for i, n in enumerate(mon):
                    old[i] += n

    if xside:
        for x in range(-isqrt(limit), isqrt(limit) + 1):
            h = isqrt((limit - x * x) // 3)
            for y in range(-h + (x + h) % 4, h + 1, 4):
                n = x * x + 3 * y * y
                k = isqrt((limit - n) // 12)
                for z in range(-k + (x + k) % 2, k + 1, 2):
                    a = n + 12 * z * z
                    key = x % 4, (-3 * x + y + 4 * z) % 16
                    keyf = 4 + (y - x) // 4 % 2, (x + 2 * z) % 8
                    add(a, (key, keyf), (x, y, z))
    else:
        for r in range(-isqrt(limit // 3), isqrt(limit // 3) + 1):
            h = isqrt((limit - 3 * r * r) // 13)
            for s in range(-h + (r + h) % 4, h + 1, 4):
                b = 3 * r * r + 13 * s * s
                key = r % 4, (r + s) % 16
                keyf = 4 + s % 2, ((r - s) // 4 - 2 * s) % 8
                add(b, (key, keyf), (r, s))
    return dict(sorted(ss.items()))


def moment(X, Y):
    """Recover a full 140-entry row, using the glue condition in each product."""
    values = [0] * 140
    for k in X.keys() & Y.keys():
        x, y = X[k], Y[k]
        offset = 70 if k[0] >= 4 else 0
        for i, (a, b) in enumerate(LINK):
            values[i + offset] += x[a] * y[b]
    return values


def check_monomials():
    from math import prod

    # Evaluate a dense grid and independently sum monomials.
    for is_x, exp, dim in [(True, EX, 3), (False, EY, 2)]:
        from itertools import product

        bound = 350
        small = tabular(is_x, bound)
        compare = {}
        for t in product(
            *[
                range(-isqrt(bound // w), isqrt(bound // w) + 1)
                for w in ((1, 3, 12) if is_x else (3, 13))
            ]
        ):
            if is_x:
                x, y, z = t
                cost = x * x + 3 * y * y + 12 * z * z
                if (x - y) % 4 or (x - z) % 2:
                    continue
                key = (x % 4, (x + y - 4 * (x - z)) % 16)
            else:
                r, s = t
                cost = 3 * r * r + 13 * s * s
                if (r - s) % 4:
                    continue
                key = (r % 4, (r + s) % 16)
            if cost > bound:
                continue
            v = compare.setdefault((cost, key), [0] * len(exp))
            for i, e in enumerate(exp):
                v[i] += prod(y**d for y, d in zip(t, e, strict=True))
        require(
            compare
            == {(e, k): v for e, row in small.items() for k, v in row.items() if k[0] < 4},
            "monomial order",
            dim,
        )


def verify_geometry():
    """Rebuild the glue and pure lattices of pages 4-5 without a theta library."""
    from itertools import product
    from arithmetic import det, form
    from symmetry import adjugate, contains

    def clauses(x, y, r, s, z):
        return (
            "L2" if (x - r) % 4 == (-3 * x + y + 4 * z - r - s) % 16 == 0 else None,
            "F" if ((y - x) // 4 - s) % 2 == (x + 2 * z - (r - s) // 4 + 2 * s) % 8 == 0 else None,
        )

    # Common periods of membership for x,y,z are 16,16,4 and for r,s are 32,32.
    T = [(x, y, z) for x, y, z in product(range(16), range(16), range(4))
         if (x - y) % 4 == (x - z) % 2 == 0]
    U = [(r, s) for r, s in product(range(32), repeat=2) if (r - s) % 4 == 0]
    found = {"L2": 0, "F": 0}
    for (x, y, z), (r, s) in product(T, U):
        pt = (x, y, r, s, z)
        left = [name for name in ("L2", "F") if contains(name, pt)]
        right = list(filter(None, clauses(*pt)))
        require(left == right, "bad glue", pt)
        if left:
            a, b = x * x + 3 * y * y + 12 * z * z, 3 * r * r + 13 * s * s
            require(a % 8 == (a - b) % 16 == 0, "modular cost")
        for name in left:
            found[name] += 1
    require(all(d * 512 == 16 * 16 * 4 * 32 * 32 for d in found.values()), found)
    pure = {
        "L2": (((1, -1, 0), (0, 2, 1), (4, 0, 0)), ((4, -4), (16, 0))),
        "F": (((2, 0, 0), (-3, 1, 1), (2, 2, 0)), ((4, 4), (-10, 6))),
    }
    for name, (T0, U0) in pure.items():
        ta = lambda v: (v[0], v[1], 0, 0, v[2])
        ub = lambda v: (0, 0, v[0], v[1], 0)
        raw = [[4 * x, 4 * y, 2 * z] for x, y, z in T0]
        for base, local, period, put, diag, want, level in (
            (raw, T, 16 * 16 * 4, ta, (1, 3, 12),
             [[4, -6, 4], [-6, 15, 0], [4, 0, 16]], 24),
            (U0, U, 32 * 32, ub, (3, 13), [[16, 12], [12, 48]], 312),
        ):
            require(all(contains(name, put(v)) for v in base), "pure vectors")
            n = sum(contains(name, put(v)) for v in local)
            require(abs(det(base)) * n == period, "pure index")
            require(all(contains(name, put([8 * x for x in v])) for v in local), "shifts")
            Q = [[d * (i == j) for i in range(len(diag))] for j, d in enumerate(diag)]
            require(form(base, Q) == [[16 * t for t in row] for row in want], "Gram")
            G = [[2 * t for t in row] for row in want]
            for i, row in enumerate(adjugate(G)):
                for j, t in enumerate(row):
                    require(level * t % ((1 + (i == j)) * det(G)) == 0, "level", level)


def check_rows():
    """Verify a finite rectangle against direct enumeration in two full bases."""
    import json
    from fractions import Fraction
    from math import prod
    from arithmetic import multiply, squares, vectors
    from symmetry import A, B, at

    bases = json.loads((Path(__file__).resolve().parent / "examples.json").read_bytes())
    base = bases["spectra"]["P"]["ambient"]
    t, u = 224, 288
    T = tabular(True, t)
    U = tabular(False, u)
    via = {(a, b): moment(x, y) for a, x in T.items() for b, y in U.items()
           if a + b and x.keys() & y.keys()}
    raw = {}
    for side, name in enumerate(("L2", "F")):
        L = base[name]
        for n, w in vectors(squares(at(L, Fraction(1))), t + u):
            x = multiply([w], L)[0]
            a, b = A(x, x), B(x, x)
            require(a + b == n, "length", name)
            if a > t or b > u:
                continue
            dest = raw.setdefault((a, b), [0] * 140)
            v = (x[0], x[1], x[4], x[2], x[3])
            for i, (r, s) in enumerate(DEG):
                dest[70 * side + i] += 2 * prod(c**j for c, j in zip(v, r + s, strict=True))
    require(via == raw, "two ways of computing joint rows")
    return len(raw)


if __name__ == "__main__":
    check_monomials()
    verify_geometry()
    print("Joint rows checked by two methods", check_rows())
    print("PASS")
