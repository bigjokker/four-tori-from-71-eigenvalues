"""Inverse problem with real unknown Gram entries. See Sections 3 and 4 of the paper.

All entries of H refer to twice the Gram. An undetermined off-diagonal
entry has a zero placeholder in H and an open interval in a separate list.
Lists of squared lengths count one vector per antipodal pair, no origin.
"""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
if __name__ == '__main__':
    sys.path.insert(0, str(ROOT))
from arithmetic import require, isometries, squares, vectors


def prefix(h, limit):
    counts = [0]*(limit+1)
    for value, _ in vectors(squares(h), 2*limit):
        require(value % 2 == 0, 'nonintegral squared length')
        counts[value//2] += 1
    return counts


def evaluate(h, x):
    return sum(t*(t*h[i][i]//2 + sum(x[j]*h[i][j] for j in range(i)))
               for i, t in enumerate(x))


def specialize(h, addresses, entries):
    g = [r.copy() for r in h]
    for (i, j), value in zip(addresses, entries, strict=True):
        if value is not None:
            g[i][j] = g[j][i] = value
    return g


def branches(old, holes, residual, norm, limit):
    """Append a shortest vector outside the current span.

    Group the small test vectors by the coefficients of the unknowns.
    The support and its negative part are encoded by two bit masks.
    A group (mask, negative, constants, offset) contributes one affine
    function per constant, initially with zero offset. The offset records
    exactly the terms evaluated since this column was started.
    """
    n = len(old)
    h = [r+[0] for r in old] + [[0]*n+[2*norm]]
    addresses = [(i, j) for i, j, _, _ in holes] + [(i, n) for i in range(n)]
    intervals = [(a, b) for _, _, a, b in holes]
    # The starting bounds |u_i| <= d_i are closed. During integer trials
    # use the wider open bounds below, which admit exactly those integers.
    # The silent branch tightens them strictly to within [-d_i,d_i].
    intervals.extend((-r[i]//2-1, r[i]//2+1) for i, r in enumerate(old))
    assigned = [None]*len(addresses)
    groups = defaultdict(list)
    for y in product((-1, 0, 1), repeat=n):
        x = y+(1,)
        mask = negative = 0
        for j, (a, b) in enumerate(addresses):
            sign = x[a]*x[b]
            if sign:
                mask |= 1 << j
                if sign < 0:
                    negative |= 1 << j
        groups[mask, negative].append(evaluate(h, x))
    left = residual.copy()
    for t in groups.pop((0, 0)):
        if t <= limit:
            if t < norm or not left[t]:
                return
            left[t] -= 1
    initial = [(m, b, sorted(c), 0) for (m, b), c in groups.items()]
    initial.sort(key=lambda a: a[0].bit_count())

    def visit(bank, free, windows):
        # For each univariate group only its least constant is needed
        # to tell whether *some* member reaches the observed list.
        gates = {}
        for mask, negative, constants, offset in bank:
            if mask & (mask-1):
                continue
            j = mask.bit_length()-1
            side = int(bool(negative))
            gate = gates.setdefault(j, [None, None])
            t = constants[0]+offset
            if gate[side] is None or t < gate[side]:
                gate[side] = t

        windows = windows.copy()
        for j in free:
            if j not in gates:
                continue
            pos, neg = gates[j]
            lo, hi = windows[j]
            bottom, top = lo+1, hi-1
            if pos is not None:
                bottom = max(bottom, norm-pos)
            if neg is not None:
                top = min(top, neg-norm)
            # Sign symmetry applies to the new vector only. Its earlier
            # assigned products are all zero in this case.
            if addresses[j][1] == n and not any(assigned[len(holes):]):
                bottom = max(0, bottom)
            bit = 1 << j
            for value in range(bottom, top+1):
                a = pos+value if pos is not None else limit+1
                b = neg-value if neg is not None else limit+1
                if min(a, b) > limit:
                    continue
                if (a <= limit and not left[a]) or (b <= limit and not left[b]):
                    continue
                # Resolve j, debiting each newly constant test exactly once.
                spent = []
                further = []
                for mask, negative, constants, offset in bank:
                    if not (mask & bit):
                        further.append((mask, negative, constants, offset))
                        continue
                    new_offset = offset-value if negative & bit else offset+value
                    if mask != bit:
                        further.append((mask ^ bit, negative & ~bit, constants, new_offset))
                        continue
                    for c in constants:
                        t = c+new_offset
                        if t > limit:
                            break
                        if t < norm or not left[t]:
                            break
                        left[t] -= 1
                        spent.append(t)
                    else:
                        continue
                    if t <= limit:
                        break
                else:
                    assigned[j] = value
                    yield from visit(further, [i for i in free if i != j], windows)
                    assigned[j] = None
                for t in spent:
                    left[t] += 1

            # Subsequent cases assert that both signs at slot j missed.
            if pos is not None:
                lo = max(lo, limit-pos)
            if neg is not None:
                hi = min(hi, neg-limit)
            if lo >= hi:
                return
            windows[j] = lo, hi

        # No remaining one-variable test reaches the list.
        box = [(*addresses[i], *windows[i]) for i in free]
        yield specialize(h, addresses, assigned), box

    yield from visit(initial, list(range(len(addresses))), intervals)


def excludes_halves(h, holes, norm):
    """Witness that some signed half-sum has squared length below norm."""
    if sum(r[i] for i, r in enumerate(h)) < 8*norm:
        return True  # average over all signs
    for tail in product((-1, 1), repeat=4):
        x = (1,)+tail
        upper = evaluate(h, x)
        for i, j, lo, hi in holes:
            upper += hi if x[i] == x[j] else -lo
        if upper < 4*norm:
            return True
    return False


def fixed_section(h, residual, norm, limit):
    system = squares(h)
    if system is None:
        return None
    left = residual.copy()
    for value, _ in vectors(system, 2*limit, new_only=True):
        t = value//2
        if t < norm or not left[t]:
            return None
        left[t] -= 1
    return left


def intervals_cover(left, candidates):
    """Can distinct variable vectors supply all missing lengths?

    Work with the open intervals of possible values. Give the next
    length to an eligible vector with earliest upper endpoint. This
    relaxes the shared unknowns to independent choices for each vector.
    """
    if sum(left) > len(candidates):
        return False
    available = list(candidates.values())
    for t, count in enumerate(left):
        for _ in range(count):
            choice = min((p for p in available if p[0] < t < p[1]),
                         key=lambda p: p[1], default=None)
            if choice is None:
                return False
            available.remove(choice)
    return True


def open_section(h, holes, residual, norm, limit):
    """Enclose every possible new short vector by corner enumeration."""
    left = residual.copy()
    addresses = [(i, j) for i, j, _, _ in holes]
    ranges = [(a, b) for _, _, a, b in holes]
    candidates = {}
    for number, point in enumerate(product(*ranges)):
        corner = specialize(h, addresses, point)
        system = squares(corner)
        require(system is not None, 'nonpositive corner', corner)
        for value, x in vectors(system, 2*limit, new_only=True):
            t = value//2
            coefficients = [x[i]*x[j] for i, j in addresses]
            if not any(coefficients):
                if number == 0:
                    if t < norm or not left[t]:
                        return None
                    left[t] -= 1
                continue
            # An interior hit by a nonconstant function is strictly
            # better than the cutoff at some corner. A one-variable
            # test in the small cube was already required to miss.
            if t == limit or x in candidates:
                continue
            if max(map(abs, x)) == 1 and sum(map(abs, coefficients)) == 1:
                continue
            low = high = t
            for a, p, (u, v) in zip(coefficients, point, ranges, strict=True):
                low += min(a*(u-p), a*(v-p))
                high += max(a*(u-p), a*(v-p))
            if high <= norm:
                return None
            candidates[x] = low, high

    if len(h) == 5:
        require(excludes_halves(h, holes, norm), 'unresolved half extension')
        require(not intervals_cover(left, candidates), 'unresolved open box', h, holes)
        return None
    # Only a box with no possible additional hit is passed on. Its
    # free entries stay free. Later tests can still determine them.
    require(not any(a < t < b for a, b in candidates.values()
                    for t, count in enumerate(left) if count), 'uncertain list in a lower rank')
    return left


def read_lists():
    """Name, inclusive upper bound, sorted positive lengths, one per pair."""
    lists = {}
    for line in (ROOT/'lists.txt').read_text(encoding='ascii').splitlines():
        key, ceiling, *entries = line.split()
        h = int(ceiling)
        values = list(map(int, entries))
        require(key not in lists and values == sorted(values)
                and 0 < min(values) < max(values) <= h, 'length list', key)
        lists[key] = [values.count(t) for t in range(h+1)]
    require(list(lists) == ['P']+['S'+str(i) for i in range(1, 9)], 'names of lists')
    return lists


def reconstruct(target):
    """Greedy rank-five reconstruction without any reference matrices."""
    limit = len(target)-1
    a, b = [i for i, n in enumerate(target) if n][:2]
    require(target[a] < 4 and (target[a] >= 2 or (b < 4*a and target[b] < 4)),
            'need to rule out four equal successive minima')
    stats = Counter()
    bases = []

    def visit(h, holes, residual):
        n = len(h)
        if n == 5:
            if any(residual):
                return
            require(not holes and prefix(h, limit) == target, 'terminal list')
            bases.append(h)
            return
        stats['rank'+str(n)] += 1
        norm = next((i for i, count in enumerate(residual) if count), None)
        require(norm is not None, 'a proper section filled the entire list')
        for g, box in branches(h, holes, residual, norm, limit):
            stats[('boxes' if box else 'points')+str(n+1)] += 1
            if box:
                rest = open_section(g, box, residual, norm, limit)
            else:
                rest = fixed_section(g, residual, norm, limit)
                if n == 4 and rest is not None:
                    require(excludes_halves(g, box, norm), 'unresolved half extension', g)
            if rest is not None:
                visit(g, box, rest)

    visit([], [], target.copy())
    return dict(stats), bases


def classify(bases):
    """Retain the first representative of each isometry class."""
    classes = []
    for h in bases:
        for record in classes:
            if isometries(h, record['H']):
                record['bases'] += 1
                break
        else:
            classes.append(dict(H=h, bases=1))
    return classes


def recover(target, models, keep):
    """Compare the unlabeled calculation with the witnesses supplied in the paper."""
    stats, bases = reconstruct(target)
    labels = Counter()
    for h in bases:
        found = [(j, u[0]) for j, m in models.items() if (u := isometries(h, m))]
        require(len(found) == 1, 'unmatched or ambiguous terminal', h)
        label, change = found[0]
        labels[label] += 1
        keep.append(dict(matrix=h, model=label, change=change))
    require(set(labels) == set(models), 'missing representative')
    return dict(counts=stats, identified=dict(labels), accepted=len(bases))


def main():
    lists = read_lists()
    parser = argparse.ArgumentParser(description='Recover classes using only lists.txt')
    parser.add_argument('name', choices=[*lists, 'all'])
    parser.add_argument('--json', action='store_true', help='include representative matrices')
    args = parser.parse_args()
    names = lists if args.name == 'all' else [args.name]
    report = {}
    for name in names:
        target = lists[name]
        limit = len(target)-1
        stats, bases = reconstruct(target)
        classes = classify(bases)
        for record in classes:
            record['next_pairs'] = prefix(record['H'], limit+1)[-1]
        next_pairs = sorted(c['next_pairs'] for c in classes)
        report[name] = dict(limit=limit, pairs=sum(target), counts=stats,
                            bases=len(bases), representatives=classes)
        if not args.json:
            print(f'{name}  {len(bases)} bases  {len(classes)} classes  '
                  f'pairs at {limit+1} = {next_pairs}')
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
