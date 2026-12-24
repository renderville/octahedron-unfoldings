"""C4 from rooted cube trees. Standard library only. Run without -O."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions required")

AXES = (1, 2, 3)
F = tuple(frozenset(-j if i & (1 << (j-1)) else j for j in AXES)
          for i in range(8))
PAIRS = tuple(combinations(range(8), 2))
NEIGH = [sorted(k for k in range(8) if len(face & F[k]) == 2) for face in F]
CHOICES = [c for c in product(range(3), repeat=4) if max(Counter(c).values()) <= 2]


def word(p):
    return ''.join(map(str, p))


def canon(p):
    return min(p, p[::-1])


def invert(p):
    return tuple(7-i for i in p)


def trees():
    for parents in product(*NEIGH[1:]):
        up = [(0,)]
        for start in range(1, 8):
            path = [start]
            while path[-1]:
                j = parents[path[-1]-1]
                if j in path:
                    break
                path.append(j)
            if path[-1]:
                break
            up.append(tuple(path))
        else:
            edges = frozenset(canon((j, k)) for j, k in enumerate(parents, 1))
            assert len(edges) == 7
            yield edges, up


def route(up, i, j):
    a, b = up[i], up[j]
    k = next(v for v in a if v in b)
    return a[:a.index(k)+1] + b[:b.index(k)][::-1]


def assemble(root, edges):
    # Each new vertex ID has one lattice point and one signed axis.
    labels = sorted(F[root])
    xy = [(0, 0), (1, 0), (0, 1)]
    cells = {root: (0, 1, 2)}
    for i, j in edges:  # parent before child
        assert j not in cells
        a, b = [v for v in cells[i] if labels[v] in F[j]]
        c, = set(cells[i]) - {a, b}
        new, = F[j] - F[i]
        cells[j] = (a, b, len(labels))
        labels.append(new)
        xy.append(tuple(r+s-t for r, s, t in zip(xy[a], xy[b], xy[c])))
    assert len(xy) == len(set(xy))
    for i, cell in cells.items():
        assert {labels[v] for v in cell} == F[i]
        for a, b in combinations(cell, 2):
            x, y = (r-s for r, s in zip(xy[a], xy[b]))
            assert x*x+x*y+y*y == 1
    return labels, cells, xy


def incidence():
    owners = defaultdict(set)
    shared = {}
    seen = set()
    for tree, up in trees():
        assert tree not in seen
        seen.add(tree)
        order = sorted(range(1, 8), key=lambda i: len(up[i]))
        _, cells, xy = assemble(0, [(up[j][1], j) for j in order])
        for i, j in PAIRS:
            p = route(up, i, j)
            ids = set(cells[i]) & set(cells[j])
            meet = {xy[v] for v in cells[i]} & {xy[v] for v in cells[j]}
            assert meet == {xy[v] for v in ids}
            n = len(ids)
            assert n == (2 if len(p) == 2 else len(F[i].intersection(*(F[t] for t in p))))
            assert shared.setdefault(p, n) == n
            assert tree not in owners[p]
            owners[p].add(tree)
    assert sum(map(len, owners.values())) == len(PAIRS)*len(seen)
    return seen, owners, shared


def boundary(p):
    labels, cells, _ = assemble(p[0], zip(p, p[1:]))
    sides = Counter(canon(e) for cell in cells.values() for e in combinations(cell, 2))
    adj = defaultdict(set)
    for (v, w), count in sides.items():
        if count == 1:
            adj[v].add(w)
            adj[w].add(v)
        else:
            assert count == 2
    assert len(adj) == len(p)+2 and all(len(nn) == 2 for nn in adj.values())
    a, = set(cells[p[0]]) - set(cells[p[1]])
    b, = set(cells[p[-1]]) - set(cells[p[-2]])
    paths = []
    for start in sorted(adj[a]):
        seq = [a, start]
        while seq[-1] != b:
            nxt, = adj[seq[-1]] - {seq[-2]}
            assert nxt not in seq
            seq.append(nxt)
        paths.append(seq)
    x, y = map(set, paths)
    assert x & y == {a, b} and x | y == set(adj)
    return tuple(sorted(tuple((labels[v], tuple(i for i in p if v in cells[i]))
                              for v in seq) for seq in paths))


def reverse_arc(arc):
    return tuple((v, fan[::-1]) for v, fan in arc[::-1])


def inverse_arc(arc):
    return tuple((-v, invert(fan)) for v, fan in arc)


def row(i):
    return min(i, 7-i)


# Local hypotheses in steps 4k-4r. Uppercase = positive local axis,
# lowercase = negative. Faces list signs in K,U,L order.
HEAD = ('KUl', 'Kul', 'KuL', 'KUL', 'kUL')
LONG = HEAD + ('kuL', 'kul')
LOCAL = {
    '42': (HEAD, 'UKUk'),
    '43': (HEAD + ('kUl',), 'UKUl'),
    '424': (LONG + ('kUl',), 'UKUkU'),
    '422': (LONG[:6], 'UKUku'),
    '423': (LONG, 'UKUkl'),
    '2242': (('kul', 'kUl') + HEAD, 'ukUKUk'),
    '2423': (('kUl',) + LONG, 'kUKUkl'),
}


def geometry(p, arc, kind):
    faces, chain = LOCAL[kind]
    # Infer the three signed axes directly from the full fan and its exit.
    n = kind.index('4')+1
    K, fan = arc[n]
    U = arc[n+1][0]
    L, = F[fan[-1]] - {K, U}
    assert {abs(K), abs(U), abs(L)} == set(AXES)
    axes = dict(zip('KULkul', (K, U, L, -K, -U, -L)))
    assert tuple(axes[ch] for ch in chain) == tuple(v for v, _ in arc)
    assert tuple(frozenset(axes[ch] for ch in name) for name in faces) == tuple(F[i] for i in p)
    assert arc[0][1] == p[:1] and arc[-1][1] == p[-1:]
    t = 0
    for _, seg in arc[1:-1]:
        assert seg == p[t:t+len(seg)]
        t += len(seg)-1
    assert t == len(p)-1
    r = frozenset(map(row, arc[n+1][1]))
    # Equality conditions of (I), (II) in the closed sector A,B >= 0.
    if kind == '424' and abs(K) == 2 and abs(U) == 1 and r == {0, 2}:
        return 'A'
    if kind == '43':
        if abs(K) == 2 and abs(U) == 1 and r == {0, 2, 3}:
            return 'B'
        if abs(K) == 1 and abs(U) == 2 and r == {0, 1, 3}:
            return 'C'
    return 'excluded'


def assess(p, arc):
    m = len(arc)-2
    counts = Counter((row(i), abs(v)-1) for v, fan in arc[1:-1] for i in fan)
    table = tuple(tuple(counts[i,j] for j in range(3)) for i in range(4))
    assert sum(counts.values()) == len(p)+m-1 and max(counts.values()) <= 2
    assert sum(counts.values())-3*m <= 2  # regular start, units of pi/3
    bound = max(sum(table[i][j] for i, j in enumerate(c)) for c in CHOICES)-m
    raw = word(len(fan) for _, fan in arc[1:-1])
    if bound <= 1:
        return table, bound, 'O5', 'excluded'
    if raw not in LOCAL:
        raw, p, arc = raw[::-1], p[::-1], reverse_arc(arc)
    return table, bound, raw, geometry(p, arc, raw)


def covers(p, q):
    return any(canon(p[i:i+len(q)]) == q for i in range(len(p)-len(q)+1))


def catalog():
    seen, owners, shared = incidence()
    arcs = {}
    for p, n in shared.items():
        if n:
            continue
        assert {frozenset(canon(invert(e)) for e in tree) for tree in owners[p]} == owners[canon(invert(p))]
        for q in (p, p[::-1]):
            for arc in boundary(q):
                arcs[q, arc] = assess(q, arc)
    groups = Counter()
    bases = defaultdict(set)
    for (p, arc), data in arcs.items():
        assert arcs[p[::-1], reverse_arc(arc)] == arcs[invert(p), inverse_arc(arc)] == data
        assert len({p, p[::-1], invert(p), invert(p)[::-1]}) == 4
        if p == min(canon(p), canon(invert(p))):
            groups[data[1:]] += 1
        if data[-1] != 'excluded':
            bases[data[-1]].add(canon(p))
    assert len(arcs) == 4*sum(groups.values()) == 4*shared_count(shared, 0)
    members = Counter(t for paths in bases.values() for p in paths for t in owners[p])
    assert max(members.values()) == 1
    return seen, owners, shared, arcs, groups, bases


def shared_count(shared, n):
    return sum(k == n for k in shared.values())


def print_arcs(arcs):
    """One line per orbit. Retain path order even for reversed local types."""
    print('path\taxis:faces\trows_XYZ\tM\tlemma\tresult')
    for (p, arc), (table, bound, tag, result) in sorted(arcs.items()):
        if p == min(canon(p), canon(invert(p))):
            chain = ' '.join(f'{v:+}:{word(fs)}' for v, fs in arc)
            print(word(p), chain, '/'.join(map(word, table)), bound, tag, result, sep='\t')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--arcs', action='store_true', help='print the full orbit table as TSV')
    args = parser.parse_args()
    seen, owners, shared, arcs, groups, bases = catalog()
    if args.arcs:
        print_arcs(arcs)
        raise SystemExit
    print('trees', len(seen), 'pairs', sum(map(len, owners.values())))
    for k in range(3):
        print('shared', k, 'paths', shared_count(shared, k),
              'occurrences', sum(len(owners[p]) for p, n in shared.items() if n == k))
    for key, count in sorted(groups.items()):
        print(*key, count)
    for name, paths in sorted(bases.items()):
        for p in sorted(paths):
            ext = sorted(word(q) for q in owners if q != p and covers(q, p))
            print(name, word(p), 'trees', len(owners[p]), 'extensions', ext)
    print('PASS')
