"""Exact rooted unfoldings for Gemini task 01. Local implementation, Python >=3.10."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm

if not __debug__:
    raise RuntimeError("Assertions required")

FORMS = ((21, 0, 8), (7, 7, 4))  # X,Y,Z multiplied by 8 or 4, h = 1 before scaling
FACES = range(8)
AXES = range(3)


def trees():
    # Grow from face 0, merging different insertion orders after each step.
    layer = {frozenset(): frozenset({0})}
    for _ in range(7):
        following = {}
        for edges, seen in layer.items():
            for i in seen:
                for bit in (1, 2, 4):
                    j = i ^ bit
                    if j not in seen:
                        following[edges | {tuple(sorted((i, j)))}] = seen | {j}
        layer = following
    assert all(len(seen) == 8 for seen in layer.values())
    # Cube Laplacian eigenvalues: 2 times Hamming weights on binary triples.
    assert len(layer) == 2**3 * 4**3 * 6 // 8
    return sorted(layer, key=sorted)


# Each scalar is a sorted tuple of (squarefree d, integer coefficient of sqrt(d)).
ZERO = ()


def integer(n):
    return ((1, n),) if n else ZERO


@cache
def root(n):
    assert n > 0
    original, scale, p = n, 1, 2
    while p*p <= n:
        while n % (p*p) == 0:
            n //= p*p
            scale *= p
        p += 1
    assert scale*scale*n == original
    return ((n, scale),)


def combine(terms):
    sums = {}
    for d, c in terms:
        sums[d] = sums.get(d, 0) + c
    return tuple(sorted((d, c) for d, c in sums.items() if c))


def add(a, b, k=1):
    return combine(a + tuple((d, k*c) for d, c in b))


def mul(a, b):
    return combine((d//g * (e//g), c*f*g) for d, c in a for e, f in b
                   for g in (gcd(d, e),))


def divide(a, n):
    assert n > 0 and all(c % n == 0 for _, c in a)
    return tuple((d, c//n) for d, c in a)


@cache
def sign(a):
    if not a:
        return 0
    # Different squarefree radicals are Q-linearly independent.
    bits = 64
    while True:
        lo = hi = 0
        for d, c in a:
            v = isqrt(d << (2*bits))
            lo += c*v + min(0, c)
            hi += c*v + max(0, c)
        if lo > 0 or hi < 0:
            return 1 if lo > 0 else -1
        bits *= 2


@cache
def orient(a, b, c):
    x, y = (add(t, s, -1) for s, t in zip(a, b))
    u, v = (add(t, s, -1) for s, t in zip(a, c))
    return sign(add(mul(x, v), mul(y, u), -1))


def embedding(form):
    x, y, h = form
    axes = ((h, 0, 0), (0, h, 0), (x, y, h))

    @cache
    def dist2(f, i, j):
        same = ((f >> i) ^ (f >> j)) & 1 == 0
        return sum((a-b if same else a+b)**2 for a, b in zip(axes[i], axes[j]))

    # The initial XY side has length L. Eight steps divide by at most
    # eight factors 2*d, where d is a squared 3D side length.
    L = lcm(*(2*dist2(f, i, j) for f in FACES for i, j in combinations(AXES, 2)))**8

    @cache
    def third(f, i, j, k, a, b, side):
        d, u, v = dist2(f, i, j), dist2(f, i, k), dist2(f, j, k)
        t = d+u-v
        w = root(4*d*u-t*t)
        dx, dy = (divide(add(q, p, -1), 2*d) for p, q in zip(a, b))
        c = (add(add(a[0], dx, t), mul(w, dy), -side),
             add(add(a[1], dy, t), mul(w, dx), side))
        assert orient(a, b, c) == side
        for p, expected in ((a, u), (b, v)):
            m, n = (add(q, r, -1) for q, r in zip(c, p))
            assert mul(add(mul(m, m), mul(n, n)), integer(dist2(0, 0, 1))) == integer(expected*L*L)
        return c

    A, B = (ZERO, ZERO), (integer(L), ZERO)
    C = third(0, 0, 1, 2, A, B, 1)

    def unfold(tree):
        # A point is (copy ID, coordinates). Only a hinge transmits copy IDs.
        placed = {0: ((0, A), (1, B), (2, C))}
        queue = [0]
        adj = [[] for _ in FACES]
        for i, j in tree:
            adj[i].append(j)
            adj[j].append(i)
        for f in queue:
            for g in adj[f]:
                if g in placed:
                    continue
                k = (f ^ g).bit_length()-1
                i, j = (a for a in AXES if a != k)
                face = list(placed[f])
                a, b, old = (face[l][1] for l in (i, j, k))
                face[k] = (g+2, third(g, i, j, k, a, b, -orient(a, b, old)))
                placed[g] = tuple(face)
                queue.append(g)
        assert len(placed) == 8
        return placed
    return unfold


def locate(tri, other):
    # Rows correspond to directed sides, columns to vertices of the other face.
    inside = orient(*tri)
    return [[inside*orient(tri[i], tri[(i+1)%3], p) for p in other] for i in AXES]


def classify(a, b):
    common = set(a) & set(b)
    p, q = tuple(v for _, v in a), tuple(v for _, v in b)
    m, n = locate(p, q), locate(q, p)
    for i in AXES:
        for j in AXES:
            if (m[i][j]*m[i][(j+1)%3] < 0 and n[j][i]*n[j][(i+1)%3] < 0):
                return "area"  # proper crossing
    # Without a proper crossing every extreme point is an original vertex.
    # Endpoints of any collinear overlap are included by the non-strict test.
    points = {v for tri, table in ((b, m), (a, n))
              for v, column in zip(tri, zip(*table)) if min(column) >= 0}
    if any(orient(*triple) for triple in combinations({v for _, v in points}, 3)):
        return "area"
    assert common <= points
    return "clear" if points == common else "touch"


def calculate(form):
    unfold = embedding(form)
    rows = {}
    for tree in trees():
        placed = unfold(tree)
        rows[tree] = {(i, j): classify(placed[i], placed[j])
                      for i, j in combinations(FACES, 2)}
    return rows


def kind(row):
    return next((k for k in ("area", "touch") if k in row.values()), "clear")


def hinges(tree):
    return " ".join(f"{i}{j}" for i, j in sorted(tree))


def main():
    bad, area = [], []
    for form in FORMS:
        rows = calculate(form)
        print("Scaled (x,y,h):", form, "trees:", len(rows), "pairs:", sum(map(len, rows.values())))
        counts = Counter(map(kind, rows.values()))
        print("simple:", counts["clear"], "touch only:", counts["touch"],
              "area:", counts["area"], "unresolved:", len(rows)-sum(counts.values()))
        bad.append({t for t, row in rows.items() if kind(row) != "clear"})
        area.append({t for t, row in rows.items() if kind(row) == "area"})
        for t in sorted(bad[-1], key=sorted):
            pairs = [f"{i}{j}={k}" for (i, j), k in rows[t].items() if k != "clear"]
            print(hinges(t), "|", *pairs)
    for name, (a, b) in (("non-simple", bad), ("area", area)):
        print(name, "intersection:", [hinges(t) for t in sorted(a & b, key=sorted)])


if __name__ == "__main__":
    main()
