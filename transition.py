"""What changes between eigenvalues 54 and 71? See Section 13.

python -I -B transition.py
python -I -B transition.py --details

Input from lists.txt only. The last observed length may be tied with
an unknown number of further entries. We first impose all strictly
earlier counts and reserve space for every possible tie.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arithmetic import det, form, isometries, require, squares, vectors
from inverse import (branches, classify, excludes_halves, fixed_section,
                     intervals_cover, open_section, prefix, read_lists,
                     specialize)

CAP = 5**5  # min length sqrt(8), radius <= sqrt(29), disjoint balls
VOLUME = 3852576  # determinant of twice the frequency Gram


def table(h, ceiling):
    system = squares(h)
    require(system is not None, "positive definite endpoint", h)
    return {v: e//2 for e, v in vectors(system, 2*ceiling)}


def final_box(h, holes, target, minimum):
    """Count constant terms, bound the variable ones on the whole open box.

    Enumerate ALL words, including words already in a smaller section.
    Keep no undecided interval even if the numerical target could still fit.
    """
    limit = len(target)-1
    left = target.copy()
    addresses = [(i, j) for i, j, _, _ in holes]
    limits = [(u, v) for _, _, u, v in holes]
    ranges = {}
    for index, endpoint in enumerate(product(*limits)):
        corner = specialize(h, addresses, endpoint)
        system = squares(corner)
        require(system is not None, "unresolved corner", corner)
        for value, v in vectors(system, 2*limit):
            t = value//2
            coeff = [v[i]*v[j] for i, j in addresses]
            if not any(coeff):
                if not index:
                    if t < 1 or not left[t]:
                        return None
                    left[t] -= 1
            elif t < limit and v not in ranges:
                lo = hi = t
                for x, (a, b), c in zip(coeff, limits, endpoint):
                    lo += min(x*(a-c), x*(b-c))
                    hi += max(x*(a-c), x*(b-c))
                if hi <= 8:
                    return None
                ranges[v] = lo, hi

    # A larger lattice could fill a deficit. First rule it out, also on
    # boxes which will fail the subsequent interval assignment.
    require(excludes_halves(h, holes, minimum), "half extension", h, holes)
    if not intervals_cover(left[:-1], ranges):
        return None
    # A nonconstant form on an open box must be strictly above its minimum.
    # Ranges contains every variable word with a corner strictly below L.
    require(not ranges and not any(left[:-1]), "unsettled box", h, holes, ranges)
    if left[-1] == CAP:
        return None  # no hit at the last observed length
    require(len(holes) == 1, "unreported family", holes)
    i, j, a, b = holes[0]
    require((i, j) == (3, 4) and b == a+1, "shape of interval")
    ends = [specialize(h, addresses, [x]) for x in (a, b)]
    return sorted(ends, key=det)


def search(target):
    """Allow arbitrary extra copies of the last length."""
    limit = len(target)-1
    ceiling = target[:-1]+[CAP]
    points, segments = [], []
    sizes = Counter()

    def visit(h, holes, residual):
        rank = len(h)
        d = next(i for i, x in enumerate(residual) if x)
        require(0 < d < limit, "unforced last minimum", rank)
        for g, box in branches(h, holes, residual, d, limit):
            sizes[("boxes" if box else "points")+str(rank+1)] += 1
            if rank == 4 and box:
                pair = final_box(g, box, ceiling, d)
                if pair:
                    segments.append(pair)
                continue
            if box:
                left = open_section(g, box, residual, d, limit)
            else:
                left = fixed_section(g, residual, d, limit)
            if left is None:
                continue
            if rank < 4:
                visit(g, box, left)
                continue
            require(excludes_halves(g, box, d), "unsettled extension")
            if any(left[:-1]):
                continue
            known = prefix(g, limit)
            require(known[:-1] == target[:-1], "earlier counts")
            if known[-1]:
                points.append(g)

    visit([], [], ceiling)
    return points, segments, dict(sizes)


def determinant_values(A, B):
    """Coefficients in ascending powers of t for A+t(B-A)."""
    changes = [(i, j) for i in range(5) for j in range(5) if A[i][j] != B[i][j]]
    require(changes == [(3, 4), (4, 3)], "determinant degree")
    C = [[2*x-y for x, y in zip(r, s)] for r, s in zip(A, B)]
    a = det(A)
    c, remainder = divmod(det(B)+det(C)-2*a, 2)
    require(not remainder and c < 0, "determinant coefficient")
    return a, det(B)-a-c, c


def family(segments, classes, target):
    require(len(segments) == 6, "open presentations")
    A, B = segments[0]
    require(A[3][4] == -5 and B[3][4] == -4, "chosen pair")
    for X, Y in segments:
        require(any(form(g, Y) == B for g in isometries(A, X)), "common map")
    endpoints = []
    for H in (A, B):
        i, = [j for j, other in enumerate(classes) if isometries(H, other["H"])]
        endpoints.append(i)
    require(len(set(endpoints)) == 2, "different endpoints")
    a, b, c = determinant_values(A, B)
    require((a-VOLUME, b, c) == (-14112, 8784, -6174), "displayed polynomial")
    require(4*c*(a-VOLUME)-b*b > 0, "volume not strictly smaller")
    left, right = table(A, 28), table(B, 28)
    fixed = {x: q for x, q in left.items() if right.get(x) == q}
    require(sum(1 for q in fixed.values() if q == 28) == 1, "fixed last entry")
    require([list(fixed.values()).count(t) for t in range(29)] == target[:29],
            "segment prefix")
    for H, K, tab in [(A, B, left), (B, A, right)]:
        x, = set(tab)-set(fixed)
        require(tab[x] == 28 and table(K, 29).get(x) == 29, "changing pair")
    return dict(A=A, B=B, endpoint_indices=endpoints, determinant=[a, b, c])


def earlier_witness(target):
    """A point of the prescribed volume with a different 55th eigenvalue."""
    A = [[16, 2, 6, 1, 1], [2, 20, -4, -9, 6], [6, -4, 22, -4, -10],
         [1, -9, -4, 32, -1], [1, 6, -10, -1, 32]]
    B = specialize(A, [(3, 4)], [0])
    a, b, c = determinant_values(A, B)
    require((a-VOLUME, b, c) == (-1458, 17784, -5880), "witness polynomial")
    require(a < VOLUME < a+b+c, "volume crossing")
    left, right = table(A, 27), table(B, 27)
    require(left.items() <= right.items(), "common first pairs")
    require([list(left.values()).count(t) for t in range(28)] == target[:28],
            "first 54")
    x, = set(right)-set(left)
    require(right[x] == 27 and table(A, 28).get(x) == 28, "following length")
    return dict(A=A, B=B, determinant=[a, b, c])


def replay(details):
    target = read_lists()["P"]
    require(target[:16] == [0]*8+[1, 0, 1, 1, 0, 1, 0, 0], "first four pairs")
    require(len(target) == 30 and sum(target[:28]) == 27 and
            target[27:] == [1, 1, 6], "data P")
    result = {}
    for cutoff in (29, 28):
        points, boxes, stats = search(target[:cutoff+1])
        require(len(points) == {28: 159, 29: 37}[cutoff], "point count")
        classes = classify(points)
        hist = Counter()
        for data in classes:
            H = data["H"]
            data["det"] = det(H)
            data["at_end"] = prefix(H, cutoff)[cutoff]
            hist[data["at_end"]] += 1
        row = dict(classes=classes, histogram=hist, boxes=len(boxes),
                   bases=len(points), counts=stats)
        if cutoff == 29:
            require(hist == {2: 2, 3: 1, 4: 4, 5: 2, 6: 6, 7: 1} and not boxes,
                    "entry at 29", hist)
            tail = [prefix(v["H"], 31)[30:] for v in classes if v["at_end"] == 6]
            require(sorted(a for a, b in tail) == [1, 1, 1, 1, 2, 5]
                    and all(b for a, b in tail if a == 1), "last two thresholds")
            row["tail"] = tail
        else:
            require(hist == {1: 16, 2: 21, 3: 14, 4: 6, 5: 8, 6: 2},
                    "entry at 28", hist)
            row["segment"] = family(boxes, classes, target)
            row["earlier"] = earlier_witness(target)
            require(sum(v["det"] == VOLUME for v in classes) == 4, "volume filter")
        result[cutoff] = row
        if not details:
            print("Length", cutoff, "fixed presentations", len(points),
                  "classes", len(classes), "open boxes", len(boxes), flush=True)
    if details:
        print(json.dumps(result, sort_keys=True, indent=2))
    else:
        print("PASS")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true", help="also print the full matrices")
    replay(parser.parse_args().details)
