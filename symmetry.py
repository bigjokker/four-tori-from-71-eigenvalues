"""Isometries over the entire open parameter ray of Section 6.

Only the four bases and the small exact ellipsoid routine are required.
"""

from fractions import Fraction as Rat
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from arithmetic import det, form, multiply, require, squares, vectors


def A(x, y):
    return x[0] * y[0] + 3 * x[1] * y[1] + 12 * x[4] * y[4]


def B(x, y):
    return 3 * x[2] * y[2] + 13 * x[3] * y[3]


def contains(name, x):
    a, b, r, s, z = x
    if name == "F":
        h, d = divmod(r - s, 4)
        return (
            d == 0
            and (z - h) % 2 == 0
            and (a - h + 2 * s + 2 * z) % 8 == (b - h - 2 * s + 2 * z) % 8 == 0
        )
    return (
        all((q - a) % 4 == 0 for q in (b, r, s))
        and (z - a) % 2 == 0
        and (a + 2 * x[int(name[1]) - 1] - b - r - s - 4 * (a - z)) % 16 == 0
    )


def extends(rows, x):
    v = rows + [x]
    return any(det([[a[j] for j in S] for a in v]) for S in combinations(range(5), len(v)))


def tails(name):
    # On either end the shorter summand can be spanned below the first
    # positive contribution of the other summand.
    left = []
    right = []
    for i, j, k in product(range(-16, 17, 4), range(-16, 17, 4), range(0, 5, 2)):
        x = i, j, 0, 0, k
        if len(left) < 3 and contains(name, x) and A(x, x) <= 112 and extends(left, x):
            left.append(x)
    for i, j in product(range(-16, 17), repeat=2):
        x = 0, 0, i, j, 0
        if len(right) < 2 and contains(name, x) and B(x, x) <= 640 and extends(right, x):
            right.append(x)
    require(len(left) == 3 and len(right) == 2, "ends", name, left, right)
    return left, right


def at(H, t):
    return [[t.numerator * A(x, y) + t.denominator * B(x, y) for y in H] for x in H]


def make_frame(H, t):
    M = at(H, t)
    # Choose any five independent vectors, using short ones for efficiency.
    frame = []
    for n, u in sorted(vectors(squares(M), max(M[i][i] for i in range(5)))):
        x = tuple(multiply([u], H)[0])
        if extends(frame, x):
            frame.append(x)
            if len(frame) == 5:
                return frame
    raise ArithmeticError("frame")


def unique_root(x, y, u, v):
    # Find t such that t*A(x,y)+B(x,y) = t*A(u,v)+B(u,v).
    a, b = A(x, y) - A(u, v), B(u, v) - B(x, y)
    if not a:
        return None if not b else -1
    return Rat(b, a)


def adjugate(R):
    return [
        [
            (-1) ** (i + j)
            * det([[x[k] for k in range(len(R)) if k != i] for l, x in enumerate(R) if l != j])
            for j in range(len(R))
        ]
        for i in range(len(R))
    ]


def tests(H, J, a, b):
    """a<=t<=b. Every unpaired image must occur in one endpoint ellipsoid."""
    R = make_frame(H, (a + b) / 2)
    S = []
    systems = [(p, squares(at(J, p))) for p in (a, b)]
    maxima = [max(at(R, p)[i][i] for i in range(5)) for p, _ in systems]
    pool = sorted(
        {
            tuple(multiply([v], J)[0])
            for (p, D), limit in zip(systems, maxima)
            for _, v in vectors(D, limit)
        }
    )
    for x in R:
        options = []
        for y in pool:
            u = unique_root(x, x, y, y)
            if u is None or a <= u <= b:
                options.append((u, y))
                options.append((u, tuple(-j for j in y)))
        S.append(options)
    left = multiply(H, adjugate(R))
    right = adjugate(J)
    denominator = det(R) * det(J)

    def rec(V, t):
        i = len(V)
        if i == 5:
            C = multiply(multiply(left, V), right)
            if any(x % denominator for row in C for x in row):
                return
            C = tuple(tuple(x // denominator for x in row) for row in C)
            require(abs(det(C)) == 1, "map")
            for k in (a, b) if t is None else (t,):
                require(form(C, at(J, k)) == at(H, k), "identity")
            yield t, C
            return
        for u, y in S[i]:
            if t is not None and u is not None and t != u:
                continue
            v = t if t is not None else u
            for j, z in enumerate(V):
                r = unique_root(R[i], R[j], y, z)
                if r is not None:
                    if r < a or r > b or (v is not None and r != v):
                        break
                    v = r
            else:
                yield from rec(V + [y], v)

    return set(rec([], None))


def run():
    H = json.loads((here / "examples.json").read_bytes())["spectra"]["P"]["ambient"]
    names = ["L2", "L3", "L4", "F"]
    for name in names:
        require(abs(det(H[name])) == 512 and all(contains(name, x) for x in H[name]), name)
        tails(name)
    knots = [Rat(2) ** i for i in range(-3, 7)]
    orders = {}
    for i, j in combinations_with_replacement(names, 2):
        maps = set()
        for a, b in zip(knots, knots[1:]):
            maps.update(tests(H[i], H[j], a, b))
        joint = sum(t is None for t, _ in maps)
        require(joint == (2 if i == j else 0), "joint symmetry", i, j)
        orders[i, j] = (joint, [t for t, _ in maps if t is not None])
    E = sorted({t for _, values in orders.values() for t in values})
    out = []
    for t in E:
        counts = [2 + orders[j, j][1].count(t) for j in names]
        edges = [(i, j) for i, j in combinations(names, 2) if t in orders[i, j][1]]
        for i, j in edges:
            require(
                orders[i, j][1].count(t) == counts[names.index(i)] == counts[names.index(j)],
                "torsor",
                t,
                i,
                j,
            )
        out.append([str(t), counts, ["-".join(pair) for pair in edges]])
    triples = ["L2-L3", "L2-F", "L3-F"]
    require(
        out
        == [
            ["1/3", [2, 4, 2, 2], ["L4-F"]],
            ["1", [2, 2, 8, 2], triples],
            ["3", [2, 4, 2, 2], ["L2-L4"]],
            ["13/3", [2, 4, 2, 2], ["L2-L4"]],
            ["13", [2, 2, 8, 2], triples],
            ["39", [2, 4, 2, 2], ["L4-F"]],
        ],
        "exceptional table",
        out,
    )
    return out


if __name__ == "__main__":
    for row in run():
        print(*row)
    print("PASS")
