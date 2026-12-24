"""Compare the step 3 result with project encodings and geometric tests. Python -B, no -O."""
import csv
from collections import defaultdict
from pathlib import Path

from audit_octa_geometry import CASES, EDGES, LABELS, Q, catalogue, common, det, develop, relation, sub

if not __debug__:
    raise RuntimeError("Run without -O")

GEOMETRY = Path(__file__).resolve().parents[2] / 'Geometry'


def letters(p):
    return ''.join(str((a ^ b).bit_length()-1) for a, b in zip(p, p[1:]))


def compare_lists(owners, hard):
    import audit_shear
    import check_shear_height as height
    import octa_universal as affine
    import verify_apex as apex
    import verify_shear as shift

    assert tuple(audit_shear.cube) == EDGES == affine.EDGES
    by_tree = defaultdict(set)
    for p, trees in owners.items():
        assert affine.disjoint(p) == (p in hard)
        for t in trees:
            by_tree[t].add(p)
    for t, expected in by_tree.items():
        routes = list(affine.paths(t))
        assert len(routes) == len(expected) and set(routes) == expected
    assert {p: sorted(affine.label(t) for t in owners[p]) for p in hard} == {
        p: sorted(ids) for p, ids in shift.catalogue().items()}
    groups = defaultdict(set)
    for p in hard:
        q = tuple(7-i for i in reversed(p))
        groups[''.join(map(str, min(p, q)))].update(owners[p])
    assert groups == audit_shear.paths()
    print("affine incidences", sum(map(len, by_tree.values())),
          "shift incidences", sum(len(owners[p]) for p in hard), "central", len(groups))

    keys = {(p[0], letters(p), p[-1]) for p in hard}
    with (GEOMETRY/'octa_strict.csv').open(encoding='ascii', newline='') as stream:
        csv_keys = {(int(i), s, int(j)) for i, s, j, *_ in csv.reader(stream)}
    assert len(keys) == len(hard) and keys == apex.cases() == csv_keys
    routes = height.routes()
    with (GEOMETRY/'octa_shear_height.csv').open(encoding='ascii', newline='') as stream:
        assert set(routes) == {row['path'] for row in csv.DictReader(stream)}
    covered = set()
    for name, p in routes.items():
        assert name == f'{p[0]}:{letters(p)}'
        orbit = set()
        for mask in (0, 2, 5, 7):
            q = tuple(f ^ mask for f in p)
            orbit.add(min(q, q[::-1]))
        assert not orbit & covered
        covered.update(orbit)
    exceptions = {tuple(map(int, s)) for s in ('10457623', '45102376')}
    assert covered == hard - exceptions and exceptions <= hard
    print('apex keys', len(keys), 'height keys', len(routes), 'expanded', len(covered))


def compare_examples(owners, hard):
    import octa_universal as affine
    import verify_shear as shift

    mapping = {'apart': -1, 'touch': 0, 'area': 1}
    for p in owners:
        a, b = develop(CASES['affine'], p)
        assert affine.test_path(p) == mapping[relation(a, b)]
        # Map the two oblique basis vectors into the original rational chart.
        first, last = affine.develop(p)
        scale = a[1][0].a
        for i, label in enumerate(LABELS[p[-1]]):
            x, y = b[list(developed_labels(p)).index(label)]
            assert x.b == y.b == 0
            for k in (0, 1):
                assert x.a*first[1][k]+y.a*first[2][k] == scale*last[i][k]
    print('affine relations', len(owners), 'end vertices', 3*len(owners))
    for case, t in [('regular', 0), ('shift', 3)]:
        table = shift.metric(shift.Box(t*shift.S))
        for p in hard:
            answer = relation(*develop(CASES[case], p))
            assert shift.classify(p, table) == {'apart': 'apart', 'area': 'overlap'}[answer]
        print(case, 'shift relations', len(hard))


def developed_labels(p):
    a, b = sorted(set(LABELS[p[-2]]) & set(LABELS[p[-1]]))
    c, = set(LABELS[p[-1]]) - {a, b}
    return a, b, c


def apex_sign(expr):
    # At (0,0,2), t=v=0, d=1/3. The four variable radicals all equal 2.
    degree = max((k for i, j, k, mask in expr), default=0)
    value = Q(0)
    for (i, j, k, mask), coeff in expr.items():
        if not i and not j:
            root = Q(0, 1) if mask & 1 else Q(1)
            value += root * (coeff * 3**(degree-k) * 2**((mask >> 1).bit_count()))
    return value.sign()


def compare_lines(hard):
    import verify_apex as apex

    count = 0
    for path in sorted(hard):
        for p in (path, path[::-1]):
            a, b = develop(CASES['one'], p)
            labels = developed_labels(p)
            for side in range(3):
                ref = a[side]
                edge = sub(a[(side+1) % 3], ref)
                top = det(edge, sub(a[(side+2) % 3], ref))
                assert top.sign() > 0
                low, high = apex.develop(p[0], letters(p), side)
                for i, label in enumerate(LABELS[p[-1]]):
                    z = det(edge, sub(b[labels.index(label)], ref))
                    assert apex_sign(low[i]) == -z.sign(), (p, side, i)
                    assert apex_sign(high[i]) == (z-top).sign(), (p, side, i)
                    count += 2
    print("apex vertex signs", count)


if __name__ == '__main__':
    paths = catalogue()
    relevant = {p for p in paths if not common(p)}
    compare_lists(paths, relevant)
    compare_examples(paths, relevant)
    compare_lines(relevant)
