"""Second reader of the 71-eigenvalue result. No import from the primary proof.

Use the actual 34+1 antipodal pairs, then integral boxes and the two
endpoints of an open interval to test the only potentially hidden product.
"""
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path
import json


def check(test, *place):
    if not test:
        raise ArithmeticError(place)


def det(a):
    if not a:
        return 1
    return sum((-1)**i * row[0] * det([r[1:] for j, r in enumerate(a) if j != i])
               for i, row in enumerate(a) if row[0])


def norm(h, x):
    return sum(t*(r[i]*t//2 + sum(r[j]*x[j] for j in range(i)))
               for i, (r, t) in enumerate(zip(h, x)))


def complement(h, i):
    return [r[:i]+r[i+1:] for j, r in enumerate(h) if j != i]


def box(h, top, last=0):
    # Cofactor form of the coordinate Cauchy bound. last=1 selects
    # the new part of a section and fixes the antipodal sign.
    m = det(h)
    check(m > 0)
    extent = [isqrt(2*top*det(complement(h, i))//m) for i in range(len(h))]
    sets = [range(-v, v+1) for v in extent]
    if last:
        sets[-1] = range(1, extent[-1]+1)
    for x in product(*sets):
        if not last and x <= tuple(-a for a in x):
            continue
        t = norm(h, x)
        if t <= top:
            yield x, t


L = 30
heights = [8, 10, 11, 13] + [16]*3 + [17]*4 + [18, 19] + [20]*3 + [22]
heights += [23]*3 + [24] + [25]*5 + [27, 28] + [29]*6 + [30]
budget = tuple(heights.count(t) for t in range(L+1))


def grow(h, b, d):
    return tuple(r+(t,) for r, t in zip(h, b)) + (b+(2*d,),)


def missing(v):
    return next(i for i, m in enumerate(v) if m)


def parts(h, d, available):
    # Test the small box first and use the cofactor bounds for completeness.
    spaces = []
    for i, row in enumerate(h):
        a = row[i]//2
        check(d+a <= L, 'undetermined product')
        spaces.append([b for b in range(-a, a+1)
                       if available[d+a-abs(b)] and
                       (d+a+abs(b) > L or available[d+a+abs(b)])])
    tests = [(y, d+norm(h, y)) for y in product((0, -1, 1), repeat=len(h))]
    bits = [[(j, z) for j, z in enumerate(y) if z] for y, _ in tests]
    for b in product(*spaces):
        if b < tuple(-z for z in b):
            continue
        hits = [0]*(L+1)
        for w, (_, t) in zip(bits, tests):
            a = t
            for j, z in w:
                a += z*b[j]
            if a <= L:
                if a < d or hits[a] == available[a]:
                    break
                hits[a] += 1
        else:
            m = grow(h, b, d)
            if det(m) <= 0:
                continue
            pack = []
            hh = [0]*(L+1)
            for x, t in box(m, L, 1):
                if t < d or hh[t] == available[t]:
                    break
                hh[t] += 1
                pack.append(t)
            else:
                yield b, pack


def remove(a, entries):
    a = list(a)
    for t in entries:
        a[t] -= 1
        if a[t] < 0:
            return None
    return tuple(a)


def first_three(h=(), a=budget):
    if len(h) == 3:
        yield h, a
    else:
        d = missing(a)
        for b, pack in parts(h, d, a):
            yield from first_three(grow(h, b, d), remove(a, pack))


def separated(h):
    """No short word mixing the last coordinates with one of them at least two."""
    # Project to the orthogonal complement of the first three coordinates
    # by taking the Schur complement, written entirely as minors.
    take = lambda i, j: [[h[a][b] for b in (0, 1, 2, j)] for a in (0, 1, 2, i)]
    m = det([r[:3] for r in h[:3]])
    a, b, c = det(take(3, 3)), det(take(4, 4)), det(take(3, 4))
    disc = a*b-c*c
    check(disc > 0 and disc == m*det(h), 'endpoint')
    lo = isqrt(2*L*m*b//disc)
    hi = isqrt(2*L*m*a//disc)
    for u in range(1, lo+1):
        for v in range(1, hi+1):
            if max(u, v) >= 2:
                check(a*u*u+b*v*v-2*abs(c)*u*v > 2*L*m, 'higher pair', h, u, v)


def bridge(h, d, s, b, c, left):
    # All the new mixed vectors use positive last coefficient.
    m = grow(h, b, d)
    candidate = lambda t: grow(m, c+(t,), s)
    shifts = sorted((norm(h, x), x) for x in product(range(-1, 2), repeat=3))
    tested = [(q+d+s+sum(i*(j+sig*k) for i, j, k in zip(x, c, b)), sig)
              for q, x in shifts for sig in (-1, 1)]
    if d+s > L:
        # An invisible noninteger product t requires every a +/- t > L.
        lo = L-min(a for a, sig in tested if sig == 1)
        hi = min(a for a, sig in tested if sig == -1)-L
        if lo < hi:
            check(any(left), 'no lengths still needed')
            separated(candidate(lo))
            separated(candidate(hi))
    for t in range(-d, d+1):
        if (not any(b) or not any(c)) and t < 0:
            continue
        free = list(left)
        for a, sig in tested:
            z = a+sig*t
            if z <= L:
                if z < s or free[z] == 0:
                    break
                free[z] -= 1
        else:
            g = candidate(t)
            if det(g) <= 0:
                continue
            # Test the rest of the side-five box, then check all other
            # positions using the coordinate bound if it leaves a gap.
            for x in product(range(-2, 3), repeat=3):
                for i, j in product((-2, -1, 1, 2), (1, 2)):
                    if max(abs(i), j, *map(abs, x)) <= 1:
                        continue
                    z = norm(g, x+(i, j))
                    if z <= L:
                        if z < s or free[z] == 0:
                            break
                        free[z] -= 1
                else:
                    continue
                break
            else:
                if any(free):
                    # No index-two extension is possible here. Every remaining
                    # entry must come from a mixed word outside the small box.
                    if max(2*L*det(complement(g, i)) for i in range(5)) < 9*det(g):
                        continue
                # Check the complete ellipsoid even if the small box
                # has already spent every entry of the budget.
                if sorted(v for _, v in box(g, L)) != heights:
                    continue
                yield g


def equivalent(a, h):
    if det(a) != det(h):
        return False
    rows = [[] for _ in h]
    for x, t in box(h, max(r[i]//2 for i, r in enumerate(a))):
        for i, r in enumerate(a):
            if 2*t == r[i]:
                rows[i].extend([x, tuple(-v for v in x)])
    for basis in product(*rows):
        if all(norm(h, tuple(s+t for s, t in zip(u, v))) ==
               (a[i][i]+a[j][j])//2 + a[i][j]
               for i, u in enumerate(basis) for j, v in enumerate(basis[:i])):
            check(abs(det(basis)) == 1, 'change')
            return True
    return False


def certify(data):
    references = data['H']
    check(list(references) == ['L2', 'L3', 'L4', 'F'] and len(heights) == 35)
    for h in list(references.values()) + [data['rivals']['E1']]:
        check(len(h) == 5 and all(len(r) == 5 for r in h), 'size')
        check(all(type(t) is int and t == h[j][i] for i, r in enumerate(h)
                  for j, t in enumerate(r)) and all(h[i][i] % 2 == 0 for i in range(5)))
        check(all(det([r[:i] for r in h[:i]]) > 0 for i in range(1, 6)), 'positivity')
    for h in references.values():
        lengths = sorted(t for x, t in box(h, L+1))
        check(len(lengths) > len(heights) and lengths[:36] == heights + [31], 'target')
    check(sorted(t for x, t in box(data['rivals']['E1'], L)) == heights+[30], 'lower witness')
    for a, h in references.items():
        for b, g in references.items():
            if a < b:
                check(not equivalent(h, g), 'reference pair', a, b)
    seen = dict.fromkeys(references, 0)
    progress = [0, 0, 0]
    for h, allowed in first_three():
        progress[0] += 1
        d = missing(allowed)
        @lru_cache(None)
        def options(t):
            return list(parts(h, t, allowed))
        for b, bs in options(d):
            progress[1] += 1
            rest = remove(allowed, bs)
            s = missing(rest)
            check(sum(h[i][i]//2 for i in range(3)) + d < 3*s, 'half sum')
            for c, cs in options(s):
                left = remove(rest, cs)
                if left is None:
                    continue
                progress[2] += 1
                for g in bridge(h, d, s, b, c, left):
                    name, = [n for n, m in references.items() if equivalent(g, m)]
                    seen[name] += 1
        options.cache_clear()
    check(progress == [27, 751, 2081] and seen == dict(L2=2, L3=2, L4=6, F=2),
          'tallies', progress, seen)
    print('Independent boxes', *progress, seen)
    print('PASS     first 70 agree with a fifth lattice, first 71 force exactly four')


if __name__ == '__main__':
    def unique(pairs):
        check(len(dict(pairs)) == len(pairs), 'duplicate input key')
        return dict(pairs)
    source = Path(__file__).parent/'examples.json'
    certify(json.loads(source.read_bytes(), object_pairs_hook=unique)['spectra']['P'])
