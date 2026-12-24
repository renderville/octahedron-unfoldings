"""Check the path and boundary proofs against the rooted-tree computation of step 5.

Pass an optional path to the Lean 4.22.0 executable.
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import reproduce_shear_catalog as ref


def check_strip(raw):
    w, ts, first, second = json.loads(raw)
    p = tuple(w)
    labels, cells, _ = ref.assemble(p[0], zip(p, p[1:]))
    # Only the three initial vertices can be numbered differently.
    ids = [next(v for v in cells[p[0]] if abs(labels[v]) == k) for k in ref.AXES]
    ids.extend(range(3, len(labels)))
    assert len(ts) == len(w) and sorted(ids) == list(range(len(w) + 2)), w
    for i, triangle in zip(w, ts):
        expected = sorted(cells[i], key=lambda v: abs(labels[v]))
        assert all(0 <= v < len(ids) for v in triangle)
        assert [ids[v] for v in triangle] == expected, (p, i, triangle)

    def decode(rows):
        arc = []
        for v, axis, neg, *fan in rows:
            assert 0 <= v < len(ids) and neg in (0, 1)
            label = -(axis + 1) if neg else axis + 1
            assert labels[ids[v]] == label, (p, v, label)
            assert fan == [i for i in p if ids[v] in cells[i]], (p, v, fan)
            arc.append((label, tuple(fan)))
        return tuple(arc)

    arcs = tuple(sorted(map(decode, (first, second))))
    assert arcs == ref.boundary(p), (p, arcs)
    return p


def compare(lines):
    _, owners, shared, _, _, bases = ref.catalog()
    expected = {p for p, n in shared.items() if n == 0 and p < ref.canon(ref.invert(p))}
    seeds = set().union(*bases.values())
    routes, reps, extensions = set(), set(), {}
    strips = set()
    for line in lines:
        tag, _, raw = line.partition(' ')
        if tag == 'route':
            w, n, edges = json.loads(raw)
            p = tuple(w)
            tree = frozenset(map(tuple, edges))
            assert p not in routes and shared[p] == n, (p, n)
            assert len(edges) == len(tree) == 7 and tree in owners[p], (p, tree)
            routes.add(p)
        elif tag == 'rep':
            p = tuple(json.loads(raw))
            assert p not in reps and p in expected, p
            reps.add(p)
        elif tag == 'extensions':
            w, tails = json.loads(raw)
            p = ref.canon(tuple(w))
            found = set(map(tuple, tails))
            assert p not in extensions and p in seeds and len(found) == len(tails), p
            assert found == {q for q in owners if q != p and ref.covers(q, p)}, p
            extensions[p] = found
        elif tag == 'strip':
            p = check_strip(raw)
            assert p not in strips, p
            strips.add(p)
        else:
            print(line)
    assert routes == shared.keys() and reps == expected and extensions.keys() == seeds
    assert strips == routes | {p[::-1] for p in routes}
    print(len(routes), 'paths, signs and tree witnesses,', len(reps), 'representatives,',
          len(extensions), 'bases,', sum(map(len, extensions.values())), 'extensions. PASS')
    print(len(strips), 'directed strips,', 2 * len(strips), 'signed arcs,',
          2 * len(reps), 'arcs on representatives. PASS')


if __name__ == '__main__':
    dev = Path(__file__).resolve().parent
    local = dev / '.mathdeps/lean-4.22.0-windows/bin/lean.exe'
    lean = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else local
    for module in ('ContactPaths', 'PathCatalog', 'Boundary', 'BoundaryCatalog', 'ExportCatalog'):
        start = time.perf_counter()
        export = module == 'ExportCatalog'
        flags = [] if export else ['-o', module + '.olean']
        result = subprocess.run(
            [lean, '-s', '65536', '-j', '1', '-E', 'warning', *flags, module + '.lean'],
            cwd=dev.parents[1] / 'Geometry/Lean', env=dict(os.environ, LEAN_PATH='.'),
            stdout=subprocess.PIPE, encoding='utf-8')
        print(f'{module}: {time.perf_counter() - start:.2f} s', flush=True)
        if result.returncode or not export:
            print(result.stdout, end='', flush=True)
        if result.returncode:
            sys.exit(result.returncode)
        if export:
            compare(result.stdout.splitlines())
