"""Check the model bases and the finite data in the orbit matchings."""
from collections import Counter
from itertools import product

from arithmetic import det, dot, form, multiply, require, scale


def diagonal(weights):
    return [[int(i == j)*a for j in range(len(weights))]
            for i, a in enumerate(weights)]


def model_p(name, row):
    x, y, r, s, z = row
    if name == 'F':
        h = (r-s)//4
        return ((r-s) % 4 == (z-h) % 2 == (x-h+2*s+2*z) % 8
                == (y-h-2*s+2*z) % 8 == 0)
    i = int(name[1]) - 1
    total = 2*(x+row[i])-sum(row[:4])
    return (all((a-x) % 4 == 0 for a in row[:4])
            and (z-x) % 2 == 0 and (total-4*(x-z)) % 16 == 0)


def family(data):
    """Check each lattice as a subgroup of index 512 in the stated coordinates."""
    metric = diagonal([7, 21, 3, 13, 84])
    for name, rows in data['ambient'].items():
        require(abs(det(rows)) == 512 and all(model_p(name, r) for r in rows), name)
        require(form(rows, metric) == scale(data['H'][name], 8), 'scale', name)

    # Check the sign rule on all source classes modulo 16.
    for i in (1, 2, 3):
        source = 'L'+str(i+1)
        hits = 0
        for a in range(4):
            for r in product(range(a, 16, 4), repeat=4):
                for z in range(a % 2, 16, 2):
                    if not model_p(source, r+(z,)):
                        continue
                    hits += 1
                    for j in (1, 2, 3):
                        if j == i:
                            continue
                        v = list(r+(z,))
                        if a % 2 == 0:
                            v[i], v[j] = -v[i], -v[j]
                        elif (r[j]-r[i]) % 8 == 4:
                            v[4] = -z
                        require(model_p('L'+str(j+1), v), 'sign rule')
        require(hits == 16**5//512, 'residue volume')

    # Check the two branches on one complete residue box of parameters.
    for name, sign in [('L3', 1), ('L4', -1)]:
        for a, k, z, b, h in product(range(8), repeat=5):
            row = (a+3*k, a-k, b+4*h, b, z)
            test = ((k-h) % 2 == (a-b-k) % 4 == (z-b+sign*h+k) % 4 == 0)
            require(test == model_p(name, row), 'source parameters')
            if not test:
                continue
            if h % 2 == 0:
                X, Y, Z, b1 = 2*a, -2*z, -k, -b-3*h//2
            else:
                X, Y, b1 = sign*(a-3*z), sign*(a+z), b
                Z, = [v for v in (k, -k) if (2*v-h-2*b+Y) % 8 == 0]
                z0 = sign*(Y-X)//4
                a0 = sign*Y-z0
                k0, = [v for v in (Z, -Z) if (v-a0+b) % 4 == 0]
                require((a0, k0, z0) == (a, k, z), 'odd branch inverse')
            require(model_p('F', (X, Y, b1+4*h, b1, Z)), 'target')
            require(X*X+3*Y*Y+12*Z*Z == 4*a*a+12*k*k+12*z*z, 'ternary part')
            require((4*b+3*h)**2 == (4*b1+3*h)**2, 'binary part')
    return dict(index=512, sign_classes=hits)


def hexagons():
    b = [[2, 1], [1, 2]]
    # All length-two vectors in the hexagonal lattice have entries in [-1, 1].
    choices = list(product((-1, 0, 1), repeat=2))
    group = [u for u in product(choices, repeat=2) if form(u, b) == b]
    require(len(group) == 12, 'hexagon order')
    return group


def residues(rows):
    group = hexagons()
    points = {tuple(x % 3 for x in r)
              for r in multiply(list(product(range(3), repeat=5)), rows)}
    require(len(points)*abs(det(rows)) == 3**5, 'index modulo three')
    hist = Counter()
    for r in points:
        least = min(tuple(t % 3 for t in (x+y+[sign*r[4]]))
                    for u in group for x, y in [multiply([r[:2], r[2:4]], u)]
                    for sign in (1, -1))
        hist[least] += 1
    return hist


def bits(mask):
    require(1 <= mask < 16, 'binary label')
    return [(mask >> i) & 1 for i in range(4)]


def joined(data):
    a, b, c, h = data['weights']
    k = data['k']
    require(a > 0 and a*c > b*b and h > 0 and k > 0, 'metric')
    unit = [[2*a, a, 2*b, b, 0], [a, 2*a, b, 2*b, 0],
            [2*b, b, 2*c, c, 0], [b, 2*b, c, 2*c, 0], [0, 0, 0, 0, h]]
    hist = []
    for j in 'ABC':
        r = data['triangle'][j]
        require(scale(form(r, unit), 2) == scale(data['H'][j], k), 'triangle basis', j)
        hist.append(residues(r))
    require(hist.count(hist[0]) == 3, 'unequal residue orbits')

    f = data['flag']
    m = f['metric']
    require(f['height'] > 0 and len(m) == 4 and all(len(t) == 4 for t in m)
            and m == [list(v) for v in zip(*m)], 'four-space data')
    x = [r+[0] for r in m] + [[0, 0, 0, 0, f['height']]]
    phi = bits(f['covector'])
    for j in 'CD':
        label = bits(f[j+'_label'])
        basis = f[j]
        require(dot(phi, label) % 2 == 1, 'incidence')
        for r in basis:
            y = [a - r[4]*b for a, b in zip(r[:4], label, strict=True)]
            require(all(v % 2 == 0 for v in y) and dot(phi, y) % 4 == 0,
                    'congruence', j)
        require(abs(det(basis)) == 32 and form(basis, x) == scale(data['H'][j], 2),
                'line and four-space', j)
    u = f['map']
    require(abs(det(u)) == 1 and form(u, m) == m, 'four-space isometry')
    require([a % 2 for a in multiply([bits(f['C_label'])], u)[0]] == bits(f['D_label']),
            'odd transport')
    return dict(triangle_index=abs(det(data['triangle']['A'])),
                triangle_sizes=sorted(hist[0].values()), edge_index=32)
