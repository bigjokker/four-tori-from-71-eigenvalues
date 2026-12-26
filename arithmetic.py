"""Small exact operations on symmetric integer matrices. Vectors are rows."""
from math import isqrt, lcm


def require(condition, *location):
    if not condition:
        raise ValueError(location)


def det(a):
    """Laplace expansion. Used only on matrices of order at most five."""
    if not a:
        return 1
    return sum((-1)**j * x * det([r[:j] + r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]) if x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def transpose(a):
    return [list(c) for c in zip(*a, strict=True)]


def multiply(a, b):
    t = transpose(b)
    return [[dot(u, v) for v in t] for u in a]


def form(u, h):
    """The Gram in the rows of u."""
    return multiply(multiply(u, h), transpose(u))


def scale(h, n):
    return [[n*x for x in r] for r in h]


def squares(h):
    """Return c and triangular rows (r_i, w_i) with c H[x] = sum w_i (r_i x)^2.

    Each new lower-right matrix is the Schur complement with a common
    multiplier. Divide by the preceding pivot to keep all the entries small.
    Return None for a matrix that fails positive definiteness.
    """
    a = [list(row) for row in h]
    n = len(a)
    prev = 1
    den = []
    for i in range(n):
        r = a[i]
        p = r[i]
        if p <= 0:
            return None
        den.append(prev*p)
        for j in range(i+1, n):
            b = a[j]
            for k in range(i+1, n):
                b[k], rem = divmod(p*b[k] - b[i]*r[k], prev)
                require(rem == 0, 'inexact matrix division')
        prev = p
    c = lcm(*den)
    return c, [(r[i:], c//den[i]) for i, r in enumerate(a)]


def vectors(system, bound, *, new_only=False):
    """Yield (positive value H[x], x), one x per pair of opposite vectors.

    The last nonzero entry of x is positive. Each interval includes
    both endpoints, and the radius uses an integer square root.
    Set new_only to omit all vectors with last coordinate zero.
    """
    c, terms = system
    x = [0]*len(terms)

    def visit(i, cost):
        if i < 0:
            if cost:
                require(cost % c == 0, 'inexact squared length')
                yield cost//c, tuple(x)
            return
        row, w = terms[i]
        p = row[0]
        q = sum(y*x[i+j] for j, y in enumerate(row[1:], 1))
        radius = isqrt((c*bound - cost)//w)
        lo = -((radius+q)//p)
        if not cost:
            lo = max(1 if new_only and i == len(terms)-1 else 0, lo)
        hi = (radius-q)//p
        for t in range(lo, hi+1):
            x[i] = t
            yield from visit(i-1, cost + w*(p*t+q)**2)

    yield from visit(len(x)-1, 0)


def isometries(a, b):
    """List all integral basis changes u with u b u^t = a."""
    n = len(a)
    if det(a) != det(b):
        return []
    lengths = [a[j][j] for j in range(n)]
    available = {m: [] for m in lengths}
    for m, x in vectors(squares(b), max(lengths)):
        if m in available:
            available[m].extend([x, tuple(-t for t in x)])
    result = []

    def join(rows):
        i = len(rows)
        if i == n:
            require(abs(det(rows)) == 1 and form(rows, b) == a, 'isometry')
            result.append([list(r) for r in rows])
            return
        for x in available[lengths[i]]:
            h = [dot(z, x) for z in b]
            if all(dot(r, h) == a[i][j] for j, r in enumerate(rows)):
                join(rows + [x])

    join([])
    return result
