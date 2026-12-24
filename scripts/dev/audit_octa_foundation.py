"""Independent labelled seam enumeration and symmetry audit. Standard library only."""
from collections import Counter
from itertools import permutations, product
from math import comb

VERTICES = (-3, -2, -1, 1, 2, 3)


def decode(word):
    remaining = set(VERTICES)
    edges = []
    for i, v in enumerate(word):
        leaf = min(remaining.difference(word[i:]))
        remaining.remove(leaf)
        edges.append(frozenset((leaf, v)))
    return frozenset(edges + [frozenset(remaining)])


def cuts():
    trees = set()
    for word in product(VERTICES, repeat=len(VERTICES)-2):
        tree = decode(word)
        if all(sum(e) != 0 for e in tree):
            trees.add(tree)
    count = sum((-1)**k * comb(3, k) * 2**k * 6**(4-k) for k in range(4))
    if len(trees) != count:
        raise ValueError((len(trees), count))
    return trees


def vertex(g, v):
    return g[abs(v)-1] * (1 if v > 0 else -1)


def act(g, tree):
    return frozenset(frozenset(vertex(g, v) for v in e) for e in tree)


FULL = {tuple(a*b for a, b in zip(p, s)) for p in permutations((1, 2, 3))
        for s in product((-1, 1), repeat=3)}
SQUARE = {g for g in FULL if g[2] == 3}
INVERSION = (-1, -2, -3)


def central(group):
    return group | {tuple(-v for v in g) for g in group}


def report(label, group, trees):
    remaining = set(trees)
    sizes = Counter()
    while remaining:
        tree = next(iter(remaining))
        orbit = {act(g, tree) for g in group}
        if tree not in orbit or not orbit <= remaining:
            raise ValueError((label, tree))
        remaining -= orbit
        sizes[len(orbit)] += 1
    fixed = Counter(sum(act(g, t) == t for t in trees) for g in group)
    if sum(k*v for k, v in fixed.items()) != len(group)*sum(sizes.values()):
        raise ValueError(label)
    print(label, len(group), 'orbits', dict(sorted(sizes.items())),
          'fixed', dict(sorted(fixed.items())))


if __name__ == '__main__':
    trees = cuts()
    print('labelled', len(trees))
    report('full', FULL, trees)
    for name, subgroup in [('centre', SQUARE), ('axis', {(1, 2, 3), (1, -2, 3)}),
                           ('diagonal', {(1, 2, 3), (2, 1, 3)}),
                           ('generic', {(1, 2, 3)})]:
        report('apex-' + name, subgroup, trees)
        report('shear-' + name, central(subgroup), trees)
