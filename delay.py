"""The two singletons in S1. Finite tests in the proof for every real delay.

All matrices are twice Gram matrices. The only arithmetic shared with
the main inverse algorithm is in arithmetic.py. No model file is used.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arithmetic import det, form, isometries, require, scale, squares, vectors


# Order x,y,z,s, followed by r. Negate y,z in the second model of S1.
K = [[40, 0, 0, 2], [0, 54, 18, -18], [0, 18, 54, -18], [2, -18, -18, 82]]
SHIFTS = [(10, -18, 0, 4), (10, 18, 0, -5)]


def extend(h, d, b):
    return [row+[t] for row, t in zip(h, b, strict=True)] + [[*b, 2*d]]


def project_to_paper(h, sign):
    """Restore x,y,z,r,s. sign is +1 for E1 and -1 for E2."""
    perm = [0, 1, 2, 4, 3]
    u = [[int(c == j)*a for c in range(5)]
         for j, a in zip(perm, [1, sign, sign, 1, 1], strict=True)]
    return form(u, h)


def norm(h, x):
    return sum(a*(row[i]*a//2 + sum(row[j]*x[j] for j in range(i)))
               for i, (a, row) in enumerate(zip(x, h, strict=True)))


def formula(x, y, z, r, s, sign):
    """Forty times the squared length at parameter zero."""
    return (2*(20*x+5*r+s)**2 + 45*(4*(y+z)-r-2*sign*s)**2
            + 90*(2*(y-z)-r)**2 + 1215*r*r + 1458*s*s - 40*r*s)


def counts(h, limit):
    system = squares(h)
    require(system is not None, 'positive definite section')
    return Counter(t//2 for t, _ in vectors(system, 2*limit))


def choices(h, d, available, limit):
    """Try all visible products using the two signs and then the small cube."""
    n = len(h)
    options = []
    for i in range(n):
        a = h[i][i]//2
        require(a+d <= limit, 'need a visible sign', a, d, limit)
        options.append([t for t in range(-a, a+1)
                        if available[a+d-abs(t)] and
                        (a+d+abs(t) > limit or available[a+d+abs(t)])])
    tests = sorted((d+norm(h, x), x) for x in product((-1, 0, 1), repeat=n))
    for b in product(*options):
        if b < tuple(-t for t in b):
            continue
        left = available.copy()
        for value, x in tests:
            q = value + sum(u*v for u, v in zip(b, x))
            if q <= limit:
                if left[q] <= 0:
                    break
                left[q] -= 1
        else:
            yield b


def sections(target, limit, rank):
    """Finite first-deficit test when every new coordinate has a visible sign."""
    a, b = sorted(target)[:2]
    require(target[a] == 1 and target[b] == 2 and b < 4*a, 'saturation')
    current = [([], target)]
    for dim in range(1, rank+1):
        following = []
        for h, left in current:
            require(left, 'filled by smaller rank')
            d = min(left)
            for col in choices(h, d, left, limit):
                g = extend(h, d, col)
                if squares(g) is None:
                    continue
                # A fifth-dimensional superlattice could supply extra lengths.
                # Require the averaging obstruction even before testing deficits.
                if dim == 5:
                    require(sum(h[i][i] for i in range(4)) < 6*d, 'half extension')
                measured = counts(g, limit)
                if measured <= target:
                    following.append((g, target-measured))
        current = following
    return current


def continuous(models):
    pure = counts(K, 75)
    require(sum(pure.values()) == 20, 'pure count')
    results = sections(pure, 75, 4)
    # All four-dimensional sections passing the upper bounds already fill the list.
    require(len(results) == 2 and all(not rem and isometries(g, K)
                                      for g, rem in results), 'pure section')
    require({tuple(g[3][:3]) for g, _ in results} == {(2, -18, -18), (2, 18, 18)},
            'last pure column')
    one = Counter(q//2 for q, v in vectors(squares(models[0]), 170) if v[4] == 1)
    require(min(one) == 35 and one[35] == 1, 'shifted minimum')
    require([i for i in range(21) if one[55-i] and one[55+i]] == [10],
            'product with first vector')
    cols = list(choices(K, 35, one, 85))
    require(len(cols) == 4 and set(cols) == set(SHIFTS + [(a, c, b, d)
                                                          for a, b, c, d in SHIFTS]),
            'shifted section', cols)
    return dict(pure_pairs=sum(pure.values()), shifted_pairs=sum(one.values()),
                sections=len(results), shifts=cols)


def discrete(models):
    totals = Counter()
    for p in range(81):
        # Twice the squared lengths at delay p/2. The input is common
        # through 118+p/2 by the explicit matching outside the first defect.
        twins = [scale(h, 2) for h in models]
        for h in twins:
            h[4][4] += 2*p
        limit = 236+p
        target = counts(twins[0], limit)
        require(counts(twins[1], limit) == target, p, 'short lists')
        require(all(len(isometries(h, h)) == 2 for h in twins), p, 'automorphisms')
        require(not isometries(*twins), p, 'distinct classes')
        found = Counter()
        for h, rem in sections(target, limit, 5):
            if rem:
                continue
            index, = [i for i, g in enumerate(twins) if isometries(h, g)]
            found[index] += 1
        require(set(found) == {0, 1}, p, found)
        require(sum(found.values()) == (16 if p == 12 else 8), 'basis total', p, found)
        totals[sum(found.values())] += 1
    return dict(sorted(totals.items()))


def finite_checks(records=None):
    models = [extend(K, 35, row) for row in SHIFTS]
    require(det(K) == 16*472392, 'section determinant')
    layers = []
    for j, h in enumerate(models):
        sign = 1-2*j
        paper = project_to_paper(h, sign)
        if records is not None:
            require(records['E'+str(j+1)] == paper, 'S1 basis')
        require(det(h) == 32*14345667, 'determinant')
        # Equality of quadratic forms is determined on the Boolean cube.
        for x in product((0, 1), repeat=5):
            require(40*norm(paper, x) == formula(*x, sign), 'squares')
        table = Counter()
        for value, point in vectors(squares(h), 320):
            r, s = point[4], point[3]
            table[r, s, value == 320] += 1
        require(sum(table.values()) == 216-j, 'S1 table')
        require(sum(t for (r, s, on), t in table.items() if not on) == 214, 'count')
        require(table[2, 1, True] == 1-j and table[1, 1, True] == 1, 'first defect')
        layers.append(sorted((r, s, int(k), n) for (r, s, k), n in table.items()))
    return dict(layers=layers, ordinary=continuous(models), half_steps=discrete(models))


def example(tau):
    """Check both lists at an exact nonnegative rational parameter."""
    d = 160 + 4*tau
    measured = []
    volumes = []
    for row in SHIFTS:
        h = scale(extend(K, 35, row), tau.denominator)
        h[4][4] += 2*tau.numerator
        volumes.append(Fraction(det(h), (2*tau.denominator)**5))
        measured.append(counts(h, int(d*tau.denominator)))
    require(volumes[0] == volumes[1], 'different covolumes')
    last = int(d*tau.denominator)
    require(measured[0] == measured[1]+Counter({last: 1}), 'unexpected discrepancy')
    return dict(parameter=str(tau), first_different_norm=str(d),
                common_positive=2*sum(measured[1].values()),
                pairs_at_norm=(measured[0][last], measured[1][last]),
                squared_covolume=str(volumes[0]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--at', type=Fraction, help='also count a nonnegative rational delay')
    args = parser.parse_args()
    if args.at is not None and args.at < 0:
        parser.error('the parameter must be nonnegative')
    record = finite_checks()
    print('At delay zero, (r, s, at 160, pairs) by layer')
    for v in record['layers']:
        print(v)
    print('Pure and shifted lists', record['ordinary'])
    print('Half-step cases by number of accepted bases', record['half_steps'])
    print('PASS finite tests for the delayed pair')
    if args.at is not None:
        info = example(args.at)
        print('Delay', info['parameter'], 'squared covolume', info['squared_covolume'])
        print('First difference at squared length', info['first_different_norm'],
              'with pair counts', *info['pairs_at_norm'])
        print('First differing positive index', info['common_positive']+1)
