"""Step 3. Exact checks in an oblique chart. Standard library, Python 3.10+, no -O."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt
from typing import NamedTuple

FACES = tuple(range(8))
LABELS = {f: tuple((i+1) * (-1 if f >> i & 1 else 1) for i in range(3))
          for f in FACES}
EDGES = tuple((a, b) for a, b in combinations(FACES, 2) if a ^ b in (1, 2, 4))


def words():
    """Walks encoded by the coordinate flipped at each step."""
    for n in range(1, 8):
        for flips in product((1, 2, 4), repeat=n):
            p = [0]
            for bit in flips:
                p.append(p[-1] ^ bit)
            if len(set(p)) == len(p):
                for start in FACES:
                    if start < start ^ p[-1]:
                        yield tuple(start ^ x for x in p)


def common(p):
    return frozenset.intersection(*(frozenset(LABELS[f]) for f in p))


def catalogue():
    """Independent traversal of trees. Glue actual corners on each kept edge."""
    paths = list(words())
    owners = {p: set() for p in paths}
    assert len(paths) == len(owners)
    for tree in combinations(EDGES, 7):
        g = defaultdict(list)
        corner = {(f, v): (f, v) for f in FACES for v in LABELS[f]}
        for f, h in tree:
            g[f].append(h)
            g[h].append(f)
            for v in set(LABELS[f]) & set(LABELS[h]):
                a, b = corner[f, v], corner[h, v]
                corner = {k: a if c == b else c for k, c in corner.items()}
        reached = {0}
        todo = [0]
        while todo:
            for h in g[todo.pop()]:
                if h not in reached:
                    reached.add(h)
                    todo.append(h)
        if len(reached) < len(FACES):
            continue
        assert len(set(corner.values())) == 10
        pairs = set()
        for f in FACES:
            stack = [(f,)]
            while stack:
                p = stack.pop()
                h = p[-1]
                stack.extend(p + (i,) for i in g[h] if i not in p)
                if f < h:
                    same = {v for v in set(LABELS[f]) & set(LABELS[h])
                            if corner[f, v] == corner[h, v]}
                    assert same == common(p) and (f, h) not in pairs
                    owners[p].add(tree)
                    pairs.add((f, h))
        assert pairs == set(combinations(FACES, 2))
    assert all(owners.values())
    return owners


class Q(NamedTuple):
    # Integer a + b sqrt(3). This ring suffices for the test fixtures.
    a: int
    b: int = 0

    def __add__(x, y):
        return Q(x.a+y.a, x.b+y.b)

    def __sub__(x, y):
        return Q(x.a-y.a, x.b-y.b)

    def __mul__(x, y):
        if isinstance(y, int):
            return Q(x.a*y, x.b*y)
        return Q(x.a*y.a+3*x.b*y.b, x.a*y.b+x.b*y.a)

    def sign(x):
        n = x.a if x.a*x.a > 3*x.b*x.b else x.b
        return (n > 0) - (n < 0)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def relation(t, u):
    """Locate zero in conv{a-b}. Needs two full-dimensional triangles."""
    vectors = [sub(a, b) for a in t for b in u]
    zero = (Q(0), Q(0))
    for d in vectors:
        if d == zero:
            continue
        signs = {det(d, v).sign() for v in vectors}
        if -1 in signs and 1 in signs:
            continue
        if zero in vectors:
            return 'touch'
        j = int(d[0] == Q(0))
        opposite = any(det(d, v).sign() == 0 and d[j].sign() != v[j].sign()
                       for v in vectors)
        return 'touch' if opposite else 'apart'
    return 'area'


def develop(xyz, p):
    """Both end triangles in the first face's affine basis, same positive scale."""
    a, b, c = LABELS[p[0]]
    e, w = sub(xyz[b], xyz[a]), sub(xyz[c], xyz[a])
    g, h, k = dot(e, e), dot(e, w), dot(w, w)
    assert g*k > h*h
    base = {a: (Q(0), Q(0)), b: (Q(1), Q(0)), c: (Q(0), Q(1))}
    cur, scale = base, 1
    for f, r in zip(p, p[1:]):
        a, b = sorted(set(LABELS[f]) & set(LABELS[r]))
        c, = set(LABELS[f]) - {a, b}
        d, = set(LABELS[r]) - {a, b}
        e, w, z = (sub(xyz[v], xyz[a]) for v in (b, c, d))
        l, m, n = dot(e, e), dot(e, w), dot(e, z)
        s, t = l*dot(w, w)-m*m, l*dot(z, z)-n*n
        assert l > 0 and s > 0 and t > 0
        r0 = isqrt(s*t)
        q = Q(r0) if r0*r0 == s*t else Q(0, isqrt(s*t//3))
        if q*q != Q(s*t):
            raise ValueError("area product outside fixture ring")
        # d = a + (n + m sqrt(t/s))/l (b-a) - sqrt(t/s) (c-a).
        den = l*s
        u, v = sub(cur[b], cur[a]), sub(cur[c], cur[a])
        dv = tuple(x*(Q(n*s)+q*m)-y*q*l for x, y in zip(u, v))
        assert det(u, v).sign()*det(u, dv).sign() == -1
        cur = {i: tuple(x*den for x in cur[i]) for i in (a, b)}
        cur[d] = tuple(x+y for x, y in zip(cur[a], dv))
        scale *= den
        for i, j in combinations(cur, 2):
            x, y = sub(cur[i], cur[j])
            edge = sub(xyz[i], xyz[j])
            assert x*x*g+x*y*(2*h)+y*y*k == Q(scale*scale*dot(edge, edge))
    return [tuple(x*scale for x in pt) for pt in base.values()], list(cur.values())


AXES = {1: (1, 0, 0), 2: (0, 1, 0), 3: (0, 0, 1)}


def symmetric(axes):
    return axes | {-i: tuple(-v for v in pt) for i, pt in axes.items()}


CASES = {
    'regular': symmetric(AXES),
    'one': symmetric(AXES) | {3: (0, 0, 2)},
    'shift': symmetric(AXES | {3: (3, 0, 1)}),
    'affine': symmetric(AXES | {1: (3, 2, 0), 2: (4, 3, 0)}),
}


def check_pairs():
    def tri(*points):
        return [(Q(x), Q(y)) for x, y in points]

    a = tri((0, 0), (4, 0), (0, 4))
    cases = [
        ('apart', tri((5, 0), (7, 0), (5, 2))),
        ('apart', tri((3, 3), (3, 5), (5, 3))),
        ('touch', tri((4, 0), (6, 0), (4, 1))),
        ('touch', tri((1, 0), (0, -2), (2, -2))),
        ('touch', tri((1, 0), (5, 0), (4, -1))),
        ('touch', tri((0, 0), (4, 0), (1, -2))),
        ('area', tri((1, 1), (2, 1), (1, 2))),
        ('area', tri((0, 3), (3, 0), (3, 3))),
        ('area', tri((0, 0), (4, 0), (1, 2))),
        ('area', a),
    ]
    for answer, b in cases:
        assert relation(a, b) == relation(b[::-1], a) == answer
    return len(cases)


def check_shape(xyz, owners):
    results = {}
    for p in owners:
        kind = relation(*develop(xyz, p))
        assert kind == relation(*develop(xyz, p[::-1]))
        if common(p):
            assert kind == 'touch'
        else:
            results[p] = kind
    return results


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    owners = catalogue()
    print('pairs', check_pairs(), 'trees', len(set.union(*owners.values())))
    print('faces, paths, shared edge, shared corner, disjoint in disk, occurrences')
    for n in range(2, 9):
        paths = [p for p in owners if len(p) == n]
        counts = Counter(len(common(p)) for p in paths)
        print(n, len(paths), counts[2], counts[1], counts[0], sum(len(owners[p]) for p in paths))
    for name, xyz in CASES.items():
        results = check_shape(xyz, owners)
        trees = {kind: set().union(*(owners[p] for p, v in results.items() if v == kind))
                 for kind in ('area', 'touch')}
        print(name, dict(Counter(results.values())), 'area trees', len(trees['area']),
              'touch only trees', len(trees['touch'] - trees['area']))


if __name__ == '__main__':
    main()
