"""Compare project encodings with the independent seam list. No geometric tests."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
import re

from audit_octa_foundation import FULL, INVERSION, VERTICES, act, central, cuts, vertex

if not __debug__:
    raise SystemExit('Run without -O')

GEOMETRY = Path(__file__).resolve().parents[2] / 'Geometry'
FACES = [frozenset(-k if i & (1 << (k-1)) else k for k in (1, 2, 3))
         for i in range(8)]
SIDES = {frozenset((a, b)) for a, b in combinations(VERTICES, 2) if a != -b}
LINKS = [(a, b) for a, b in combinations(range(8), 2) if FACES[a] & FACES[b] in SIDES]
COMMON = [FACES[a] & FACES[b] for a, b in LINKS]
assert len(COMMON) == len(set(COMMON)) == 12


def code(seams):
    return ''.join(format(i, 'x') for i, side in enumerate(COMMON) if side not in seams)


def on_faces(g):
    return tuple(FACES.index({vertex(g, v) for v in face}) for face in FACES)


def canonical(p, mask=0):
    q = tuple(i ^ mask for i in p)
    return min(q, q[::-1])


def main():
    trees = cuts()
    by_name = {code(t): t for t in trees}
    assert len(by_name) == len(trees)
    # Only the comparison stage needs existing modules.
    import octa
    import audit_shear
    import octa_universal as affine
    import verify_shear
    assert LINKS == octa.edges == list(affine.EDGES) == audit_shear.cube
    assert FACES == list(map(frozenset, audit_shear.faces))
    assert Counter(name for name, _ in octa.trees) == Counter(by_name.keys())
    batches = defaultdict(list)
    with (GEOMETRY/'octa.csv').open(newline='', encoding='ascii') as stream:
        for row in csv.DictReader(stream):
            batches[row['height']].append(row['tree'])
    assert len(batches) == 15
    for batch in batches.values():
        assert Counter(batch) == Counter(by_name.keys())
    print('catalogues', len(trees), 'CSV batches', len(batches))
    print('equatorial hinges', sorted(Counter(sum(c in '2467' for c in n)
                                                for n in by_name).items()))

    perms = {g: on_faces(g) for g in FULL}
    assert len(set(perms.values())) == len(affine.GROUP) == len(FULL)
    assert set(perms.values()) == set(affine.GROUP)
    for name, tree in by_name.items():
        hinges = tuple(LINKS[int(c, 16)] for c in name)
        for g, perm in perms.items():
            assert code(act(g, tree)) == affine.label(affine.transform(hinges, perm))
    sizes = {}
    seen = set()
    for t, size, _ in affine.classes():
        name = affine.label(t)
        orbit = {code(act(g, by_name[name])) for g in FULL}
        assert min(orbit) == name and size == len(orbit) and not seen & orbit
        seen.update(orbit)
        sizes[name] = size
    assert seen == set(by_name)
    note = (GEOMETRY/'OctahedronUniversal.md').read_text(encoding='utf-8')
    rows = re.findall(r'^\| ([0-9ab]{7}) \| (\d+) \| \d+ \|', note, re.M)
    assert sorted((name, int(n)) for name, n in rows) == sorted(sizes.items())
    assert '  '.join(''.join(map(str, e)) for e in LINKS) in note
    print('actions', len(perms)*len(trees), 'orbit table', sizes)

    # Take the project's selected path set as given. Test only group reductions.
    paths = verify_shear.catalogue()
    central_axis = central({(1, 2, 3), (1, -2, 3)})
    assert {perms[g][0] for g in central_axis} == {0, 2, 5, 7}
    assert {name for names in paths.values() for name in names} == set(by_name)
    for p, names in paths.items():
        assert len(names) == len(set(names))
        for g in central_axis:
            mask = perms[g][0]
            assert perms[g] == tuple(i ^ mask for i in range(8))
            q = canonical(p, mask)
            assert set(paths[q]) == {code(act(g, by_name[n])) for n in names}
    for masks in [(0, 7), (0, 2, 5, 7)]:
        groups = Counter()
        for p in paths:
            orbit = {canonical(p, m) for m in masks}
            assert orbit <= paths.keys()
            groups[min(orbit)] += 1
        print('masks', masks, 'orbit sizes', sorted(Counter(groups.values()).items()))

    def containing(name):
        p = tuple(map(int, name))
        fixed = {FACES[a] & FACES[b] for a, b in zip(p, p[1:])}
        assert fixed <= SIDES and len(fixed) == len(p)-1
        exact = {t for t in trees if t.isdisjoint(fixed)}
        assert {code(t) for t in exact} == set(paths[canonical(p)])
        return exact | {act(INVERSION, t) for t in exact}

    a, b, c = map(containing, (audit_shear.A, audit_shear.B, audit_shear.C))
    assert {code(t) for t in a} == {'014578b', '02568ab'}
    print('negative x', sorted(code(act((-1, 2, 3), t)) for t in a))
    assert {act((1, -2, 3), t) for t in a} == a
    assert {act((2, 1, 3), t) for t in b} == c
    assert not (a & b or b & c or a & c)
    print('A', sorted(map(code, a)), 'A, A+B, B, B+C', *map(len, (a, a|b, b, b|c)))


if __name__ == '__main__':
    main()
