"""Compare step 5 with the original programs, without changing their code."""
from collections import Counter, defaultdict
from itertools import product
import sys

import audit_shear as old
import octa_double_fans as fans
import reproduce_shear_catalog as new


def capture():
    """Observe local data discarded by the old API, including signed fans."""
    raw, cells, costs = defaultdict(list), {}, []
    full = {}

    def observe(frame, event, result):
        if event != 'return' or frame.f_globals is not vars(old):
            return
        f, d = frame.f_code, frame.f_locals
        if f is old.paths.__code__:
            full.update(d['catalog'])
        elif f is old.regular.__code__:
            cells[d['p']] = tuple(d['end'])
        elif f is old.boundary.__code__ and result is not None:
            n, a, b, step = (d[k] for k in ('n', 'a', 'b', 'step'))
            seq = tuple(d['loop'][(a+t*step) % n] for t in range((step*(b-a)) % n+1))
            raw[tuple(d['p'])].append((seq, result))
        elif f is old.bound.__code__:
            table = tuple(tuple(r[j] for j in range(3)) for r in d['costs'])
            costs.append((d['arc'], table, result, d['penalty']))

    prev = sys.getprofile()
    try:
        sys.setprofile(observe)
        reps = old.paths()
        remaining = old.catalogue()
    finally:
        sys.setprofile(prev)
    # Each yield from boundary is followed by one call to bound.
    by_arc = {}
    records = ((p, seq, reduced) for p in raw for seq, reduced in raw[p])
    for (p, seq, reduced), (interior, table, result, penalty) in zip(records, costs, strict=True):
        assert reduced[1:-1] == interior and (p, seq) not in by_arc
        by_arc[p, seq] = table, result, penalty
    return reps, full, cells, raw, by_arc, remaining


def compare_paths(owners, shared, reps, full, cells):
    assert {p: set(map(frozenset, trees)) for p, trees in full.items()} == owners
    assert set(cells) == {p for p, n in shared.items() if n == 0}
    merged = defaultdict(set)
    for p, end in cells.items():
        labels, triangles, xy = new.assemble(p[0], zip(p, p[1:]))
        # Both charts fix the first face. Relabel its three lattice corners.
        perm = [old.faces[p[0]].index(v) for v in labels[:3]]
        def change(v):
            x, y = xy[v]
            weights = (1-x-y, x, y)
            return weights[perm.index(1)], weights[perm.index(2)]
        points = {labels[v]: change(v) for v in triangles[p[-1]]}
        assert tuple(points[v] for v in old.faces[p[-1]]) == end, p
        key = new.word(min(p, new.canon(new.invert(p))))
        merged[key].update(owners[p])
    assert merged == {name: set(map(frozenset, group)) for name, group in reps.items()}
    print('path incidences', sum(map(len, owners.values())), 'lattice endpoints', 3*len(cells))


def dual(table, penalty):
    return sum(max(v-d for v, d in zip(row, penalty)) for row in table) + 2*sum(penalty)


def compare_arcs(arcs, reps, raw, costs, remaining):
    assert set(map(new.word, raw)) == set(reps)
    assert all(len(group) == 2 for group in raw.values())
    actual = Counter()
    use = Counter()
    keys = defaultdict(Counter)
    for (p, arc), (table, bound, tag, reason) in arcs.items():
        name = new.word(p)
        if name not in reps:
            continue
        reduced = tuple((abs(v)-1, tuple(map(new.row, fs))) for v, fs in arc)
        assert (arc, reduced) in raw[p], (p, arc)
        m = len(arc)-2
        weights, cut, witness = costs[p, arc]
        assert weights == table and cut == (bound <= 1), (p, arc)
        assert min(dual(table, d) for d in product(range(3), repeat=3)) == bound+m
        if cut:
            assert dual(table, witness) <= m+1 and tag == 'O5'
            use['positive' if any(witness) else 'zero'] += 1
            continue
        # The old code reverses the vertex order only. Its fan rows stay
        # in the input path order, even when walking the boundary backwards.
        if new.word(len(fs) for _, fs in arc[1:-1]) != tag:
            reduced = reduced[::-1]
        actual[name, tag, reduced] += 1
        expected = {old.A: 'A', old.B: 'B', old.C: 'C'}.get(name, 'excluded')
        if tag in ('43', '424'):
            key = (reduced[1][0], reduced[2][0], tuple(sorted(reduced[2][1])))
            keys[tag][key] += 1
            assert expected == reason, (p, arc, reason)
            if name == '157623':
                assert key == (1, 0, (0, 1, 2)) and reason == 'excluded'
        else:
            assert reason == 'excluded'
    assert actual == Counter(remaining)
    assert sum(use.values())+sum(actual.values()) == 2*len(reps)
    for name, tag, edge in remaining:
        old.verify_edge(name, tag, edge)
    # Build the full sets allowed by (I), (II), independently of the paths.
    pairs = {(k, u, tuple(sorted((new.row(i), new.row(i ^ (1 << k))))))
             for i, k, u in product(range(8), range(3), range(3)) if k != u}
    triples = {(k, u, tuple(j for j in range(4) if j != i))
               for i, k, u in product(range(4), range(3), range(3)) if k != u}
    assert keys['424'] == Counter(pairs) and keys['43'] == Counter(triples)
    print('signed arcs', 2*len(raw), 'old witnesses', use, 'remaining', len(remaining))
    print('pairs', len(pairs), 'triples', len(triples))


def compare_trees(trees, owners, bases, reps):
    assert set(bases) == set('ABC')
    double = {bit: set(fans.double_fans(bit)) for bit in (1, 2, 4)}
    for bit, family in double.items():
        assert family == {t for t in trees if sum(i ^ j == bit for i, j in t) == 1}
    hits = {}
    for label, name in zip('ABC', (old.A, old.B, old.C)):
        p = tuple(map(int, name))
        assert bases[label] == {p, new.canon(new.invert(p))}
        hits[label] = set().union(*(owners[q] for q in bases[label]))
        assert hits[label] == set(map(frozenset, reps[name]))
        # Old paths() validates the following extensions modulo inversion.
        ext = set()
        for q in owners:
            if any(new.covers(q, base) for base in bases[label]) and q not in bases[label]:
                ext.add(new.word(q))
        expected = {'A': [], 'B': [old.B+'2', old.B+'26'],
                    'C': ['1'+old.C[::-1], old.C+'15']}[label]
        assert ext == set(expected) | {new.word(new.invert(tuple(map(int, s)))[::-1]) for s in expected}
        print(label, 'trees', len(hits[label]), 'double fans X,Y,Z',
              [len(hits[label] & family) for family in double.values()])
    a, b = fans.edges(old.A), fans.edges(old.B) | fans.edges('23') | fans.edges('67')
    assert a in hits['A'] & double[2] and b in hits['B'] & double[2]
    cases = [set().union(*(hits[k] for k in s)) for s in ('A', 'AB', 'B', 'BC')]
    assert all(group & {a, b} for group in cases)
    assert not cases[0] & cases[-1]
    print('threshold cases', list(map(len, cases)), 'both fixed trees verified')


if __name__ == '__main__':
    trees, owners, shared, arcs, groups, bases = new.catalog()
    assert tuple(map(frozenset, old.faces)) == new.F
    reps, full, cells, raw, costs, remaining = capture()
    compare_paths(owners, shared, reps, full, cells)
    compare_arcs(arcs, reps, raw, costs, remaining)
    compare_trees(trees, owners, bases, reps)
    print('PASS')
