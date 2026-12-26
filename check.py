"""Replay the finite parts of the paper with the Python standard library."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from arithmetic import det, isometries, require, scale, squares
from inverse import prefix, read_lists, recover
import delay
import matching
import moments


NAMES = ('P',) + tuple('S'+str(i) for i in range(1, 9))
LIMITS = dict(zip(NAMES, (29, 78, 78, 89, 63, 147, 90, 45, 38), strict=True))
INDICES = {
    'P': (71, 73, 73), 'S1': (75, 431, 431), 'S2': (73, 73),
    'S3': (73, 71, 73), 'S4': (95, 95), 'S5': (75, 75),
    'S6': (65, 67, 69, 67, 67, 69, 65), 'S7': (65, 65), 'S8': (71, 81, 81),
}
IDENTITY = [[int(i == j) for j in range(5)] for i in range(5)]


def require_integer_tree(node):
    if isinstance(node, dict):
        for value in node.values():
            require_integer_tree(value)
    elif isinstance(node, list):
        for value in node:
            require_integer_tree(value)
    else:
        require(type(node) is int, 'expected integer data', node)


def unique(entries):
    require(len(entries) == len(dict(entries)), 'duplicate object key')
    return dict(entries)


def matrix(h):
    require(len(h) == 5 and all(len(r) == 5 for r in h), 'dimension')
    require(all(type(h[i][j]) is int and h[i][j] == h[j][i]
                for i, j in product(range(5), repeat=2)), 'integer symmetry')
    require(all(h[i][i] % 2 == 0 for i in range(5)), 'even diagonal')
    require(squares(h), 'positivity')


def linear_code(u):
    """Basis in reduced row echelon form, written in the paper as words."""
    a = [[x % 3 for x in row] for row in u]
    i = 0
    for j in range(5):
        if not any(r[j] for r in a[i:]):
            continue
        t = next(t for t in range(i, 5) if a[t][j])
        a[t], a[i] = a[i], a[t]
        a[i] = [x*a[i][j] % 3 for x in a[i]]
        for k in range(5):
            if k != i:
                a[k] = [(x-a[k][j]*y) % 3 for x, y in zip(a[k], a[i])]
        i += 1
    return [''.join(map(str, r)) for r in a[:i]]


def first_difference(a, b):
    """First differing positive index, squared length, pair counts."""
    common = 0
    for i, (v, w) in enumerate(zip(a, b, strict=True)):
        if v != w:
            return 2*(common + min(v, w)) + 1, i, v, w
        common += v
    raise ValueError('longer comparison needed')


def cutoffs(name, members, rivals, limit):
    order = ['T'] + list(rivals)
    # T stands for the common spectrum. The four members have separate
    # all-length bijections, so one representative suffices here.
    each = {'T': next(iter(members.values()))} | rivals
    end = max(170, 2*limit)
    lists = {j: prefix(h, end) for j, h in each.items()}
    pairs = sum(lists['T'][:limit+1])
    diff = {}
    for j in order:
        diff[j] = {k: first_difference(lists[j], lists[k]) for k in order if j != k}
        require(all(i > 2*pairs and q > limit for i, q, _, _ in diff[j].values()),
                'common list', j)
    sharp = {j: max(t[0] for t in diff[j].values()) for j in order}
    require(tuple(sharp.values()) == INDICES[name], 'index comparison', name)
    boundary = [lists[j][limit+1] for j in order]
    require(all(t != boundary[0] for t in boundary[1:]), 'squared-length boundary')
    index = sharp['T']
    before = 4+sum(t[0] == index for t in diff['T'].values())
    positive = [i for i, n in enumerate(lists['T']) for _ in range(2*n)]
    return dict(limit=limit, pairs=pairs, boundary=boundary, sharp=sharp,
                before=before, differences=diff, final_value=positive[index-1])


def model_checks(name, data):
    require_integer_tree(data)
    extra = {'ambient'} if name == 'P' else {'weights', 'k', 'triangle', 'flag'}
    require(set(data) == {'limit', 'H', 'rivals'} | extra, 'input fields', name)
    if name != 'P':
        require(set(data['triangle']) == set('ABC'), 'first construction')
        require(set(data['flag']) == {'metric', 'height', 'covector', 'C_label', 'D_label',
                                      'C', 'D', 'map'}, 'second construction')
    models = data['H']
    order = ('L2', 'L3', 'L4', 'F') if name == 'P' else tuple('ABCD')
    limit = data['limit']
    rivals = data['rivals']
    require(limit == LIMITS[name] and tuple(models) == order, name)
    require(list(rivals) == ['E'+str(i) for i in range(1, len(INDICES[name]))],
            'rival order', name)
    all_models = models | rivals
    for h in all_models.values():
        matrix(h)
    m = models[order[0]]
    target = prefix(m, limit)
    require(gcd(*(i for i, n in enumerate(target) if n)) == 1, 'scale')
    volume_squared = Fraction(det(m), 32)
    integral = []
    for j, h in all_models.items():
        require(prefix(h, limit) == target, 'common prefix', j)
        if j in models:
            require(det(h) == det(m), j, 'determinant')
            if all(t % 2 == 0 for r in h for t in r):
                integral.append(j)
            require(sorted(isometries(h, h)) == sorted([IDENTITY, scale(IDENTITY, -1)]),
                    'automorphism group', j)
        for k, g in all_models.items():
            if j < k:
                require(not isometries(h, g), 'duplicate class', j, k)

    if name == 'P':
        require(set(data['ambient']) == set(order), 'congruence bases')
        require(integral == ['L3'], 'integral class in P')
        links = matching.family(data)
    else:
        require(integral == (['D'] if name in ('S7', 'S8') else list('ABC')),
                'integral members', name)
        links = matching.joined(data)
        links['words'] = {j: linear_code(data['triangle'][j]) for j in 'ABC'}
    return dict(prefix=target, determinant=str(volume_squared), integral=integral,
                comparison=cutoffs(name, models, rivals, limit), links=links)


def replay(spectra, names=NAMES, quick=False):
    lists = read_lists()
    comparisons = {}
    for name in names:
        data = spectra[name]
        models = data['H']
        report = model_checks(name, data)
        require(report['prefix'] == lists[name], 'transcribed list', name)
        for k, previous in comparisons.items():
            require(any(a != b for a, b in zip(report['prefix'], previous['prefix'])),
                    'families have not separated', k, name)
        if not quick:
            accepted = []
            report['inverse'] = recover(lists[name], models | data['rivals'], accepted)
            report['survivors'] = accepted
            report['ranks'] = moments.check(name, models)
            if name == 'S1':
                report['delay'] = delay.finite_checks(data['rivals'])
        comparisons[name] = report
    return comparisons


def verify_files():
    """Compare the 25 packaged files to the manifest. Extra local files are ignored."""
    known = set()
    for line in (ROOT/'SHA256SUMS').read_text(encoding='ascii').splitlines():
        pin, name = line.split('  ', 1)
        path = ROOT/name
        require(path.resolve().is_relative_to(ROOT) and name not in known, 'path', name)
        require(sha256(path.read_bytes()).hexdigest() == pin, 'changed file', name)
        known.add(name)
    require(known == set(('.gitattributes CITATION.cff LICENSE.md LICENSES/MIT.txt '
                          'LICENSES/CC-BY-4.0.txt README.md SOURCES.md VERIFY.md '
                          'arithmetic.py check.py check71.py delay.py examples.json inverse.py '
                          'all-links.tex all-links.pdf symmetry.py link_shells.py links.py '
                          'lists.txt matching.py moments.py paper.pdf paper.tex transition.py').split()),
            'incomplete manifest')
    print('PASS', len(known), 'file hashes')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--example', choices=NAMES, help='read just one spectrum')
    ap.add_argument('--quick', action='store_true',
                    help='check the input lattices and links, skipping the inverse and rank checks')
    ap.add_argument('--json', action='store_true', help='emit all results, including basis changes')
    ap.add_argument('--files', action='store_true', help='only check the distribution hashes')
    args = ap.parse_args()
    if args.files:
        if args.quick or args.json or args.example:
            ap.error('--files is a separate check')
        verify_files()
        return
    source = json.loads((ROOT/'examples.json').read_bytes(), object_pairs_hook=unique)
    require(set(source) == {'convention', 'spectra'} and source['convention'] ==
            'Rows. Each matrix H represents Q(x) = x H x^t / 2. Antipodal pairs are counted once.',
            'examples format')
    spectra = source['spectra']
    require(set(spectra) == set(NAMES), 'nine spectra')
    names = (args.example,) if args.example else NAMES
    results = replay(spectra, names, args.quick)
    if args.json:
        print(json.dumps(results, indent=2, sort_keys=True))
        return
    if args.quick:
        print('Input checks only. Inverse enumeration and moment ranks skipped.')
        print('The sample cutoffs compare only supplied models in this mode.')
    print('Row      L   Pairs   Classes   Before   First decisive index   Singletons')
    for name, info in results.items():
        v = info['comparison']
        count = len(info['inverse']['identified']) if not args.quick else '-'
        sharp = v['sharp']
        extra = ' '.join(str(sharp[j]) for j in sharp if j != 'T')
        print(f"{name:3s}{v['limit']:7d}{v['pairs']:8d}{str(count):>10s}{v['before']:9d}"
              f"{sharp['T']:23d}   {extra}")
    print('PASS input checks' if args.quick else 'PASS')


if __name__ == '__main__':
    main()
