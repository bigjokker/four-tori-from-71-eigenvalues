"""Shell equations in degrees two and four over the integers and modulo 10007."""
from itertools import combinations_with_replacement
from math import gcd, isqrt

from arithmetic import require, squares, vectors


PRIME = 10007
END = dict(P=157, S1=342, S2=305, S3=358, S4=276,
           S5=412, S6=307, S7=323, S8=275)


def rank(rows, modulus=PRIME):
    """A modular lower bound, or exact rational rank when modulus is zero."""
    pivots = {}
    for v in rows:
        v = [z % modulus for z in v] if modulus else list(v)
        for i, c in enumerate(v):
            if not c:
                continue
            if i not in pivots:
                if modulus:
                    z = pow(c, -1, modulus)
                    pivots[i] = [x*z % modulus for x in v[i:]]
                else:
                    pivots[i] = v[i:]
                break
            u = pivots[i]
            if modulus:
                v[i:] = [(x-c*y) % modulus for x, y in zip(v[i:], u)]
            else:
                w = [x*u[0]-c*y for x, y in zip(v[i:], u)]
                common = gcd(*w)
                if not common:
                    break
                v[i:] = [x//common for x in w]
    return len(pivots)


def shell_matrices(h, end):
    # For degree two use products without factor two. All columns for
    # distinct off-diagonal coefficients are therefore scaled equally.
    quadratic = list(combinations_with_replacement(range(5), 2))
    quartic = list(combinations_with_replacement(range(5), 4))
    counts = [0]*end
    q = [[0]*15 for _ in counts]
    w = [[0]*70 for _ in counts]
    for value, x in vectors(squares(h), 2*end):
        j = value//2-1
        counts[j] += 1
        for r, (a, b) in enumerate(quadratic):
            q[j][r] += x[a]*x[b]
        for r, (a, b, c, d) in enumerate(quartic):
            w[j][r] += x[a]*x[b]*x[c]*x[d]
    return counts, q, w


def joint(blocks):
    """One equation for every shell and every comparison against member 0."""
    for j in range(1, len(blocks)):
        for a, b in zip(blocks[0], blocks[j], strict=True):
            yield a + [0]*(15*(j-1)) + [-x for x in b] + [0]*(15*(len(blocks)-j-1))


def check(name, models):
    require(all(PRIME % d for d in range(2, isqrt(PRIME)+1)), 'modulus')
    order = ('L2', 'L3', 'L4', 'F') if name == 'P' else tuple('ABCD')
    end = END[name]
    counts, q, w = zip(*(shell_matrices(models[v], end) for v in order))
    require(counts.count(counts[0]) == 4, 'shell comparison')
    require(all(rank(m) == 15 for m in q), 'quadratic rank')
    family = name == 'P'
    low = rank(joint(q))
    require(low == (58 if family else 59), 'joint rank')
    if family:
        require(all(rank(m[:29]) == 15 for m in q), 'local recovery through 29')
        require(rank(joint([q[0], q[3]])) == 28, 'quadratic pair')
    else:
        require(rank(joint(q[:3])) == 41, 'triangle')

    # Each rejected pair uses an injective matrix for the first member.
    # When D has fewer than 70 columns in its image we need an upper
    # bound as well. Compute the rational rank of its shell matrix.
    last = rank(w[3])
    if name in ('S7', 'S8'):
        require(last == 68 and rank(w[3], 0) == 68, 'exact rank D')
    else:
        require(last == 70, 'last quartic rank')
    together = 70 + last - (3 if family else 1)
    for i in ((0,) if family else (0, 1)):
        require(rank(w[i]) == 70, 'first quartic rank')
        require(rank([a+b for a, b in zip(w[i], w[3])]) == together,
                'concatenated quartic rank')
    return dict(end=end, lines=sum(counts[0]), joint=low,
                first_quartic=70, last_quartic=last, together=together)
