"""Numerical screen of labelled convex octahedra. No sign here is a proof."""
from itertools import combinations
from functools import cache
import numpy as np
from octa import trees


def routes():
    result = {}
    for name, paths in trees:
        for i, j in combinations(range(8), 2):
            a, b = paths[i], paths[j]
            while a and b and a[0] == b[0]:
                a, b = a[1:], b[1:]
            p = a[::-1] + b
            if len(set(p)) == 3:  # shorter alphabet means a hinge or a vertex fan
                result.setdefault((i, p, j), []).append(name)
    assert len(result) == 384
    return result


ROUTES = routes()


def scan(vertices):
    """Batch (n,6,3), vertex order X+, X-, Y+, Y-, U, D.
    Return mask of supporting-plane checks and signed gaps for valid rows only.
    """
    v = np.asarray(vertices, dtype=float).transpose(1, 0, 2)
    valid = np.ones(v.shape[1], dtype=bool)
    refs = {}
    for i in range(8):
        ids = [2*k + ((i >> k) & 1) for k in range(3)]
        a, b, c = v[ids]
        normal = np.cross(b-a, c-a)
        sides = ((v[[k ^ 1 for k in ids]] - a)*normal).sum(axis=2)
        valid &= (sides > 0).all(axis=0) | (sides < 0).all(axis=0)
        refs[i] = a, b, c, np.linalg.norm(normal, axis=1)
    refs = {i:tuple(x[valid] for x in ref) for i,ref in refs.items()}
    ratios = {}
    for i, (a, b, c, area) in refs.items():
        for k in range(3):
            u, w = b-a, c-a
            ratios[i, (k+2) % 3] = ((u*w).sum(axis=1)+1j*area)/(u*u).sum(axis=1)
            a, b, c = b, c, a

    @cache
    def develop(i, p):
        if not p:
            a, b, _, _ = refs[i]
            d = np.linalg.norm(b-a, axis=1)
            return i, [0*d, d, d*ratios[i, 2]]
        j, old = develop(i, p[:-1])
        k = p[-1]
        j ^= 1 << k
        q = ratios[j, k]
        if len(p) % 2:
            q = q.conjugate()
        t = old.copy()
        t[k] = t[k-2] + (t[k-1]-t[k-2])*q
        return j, t

    def gap(a, b):
        for k in range(3):
            u = a[k-2]-a[k]
            u = u.conjugate()/abs(u)
            z = ((a[k-1]-a[k])*u).imag
            d = [((w-a[k])*u).imag for w in b]
            yield np.minimum(z, 0)-np.maximum.reduce(d)
            yield np.minimum.reduce(d)-np.maximum(z, 0)

    gaps = []
    for i, p, j in ROUTES:
        _, a = develop(i, ())
        end, b = develop(i, p)
        assert end == j
        gaps.append(np.maximum.reduce([*gap(a, b), *gap(b, a)]))
    develop.cache_clear()
    return valid, np.array(gaps).T


def square(u, d):
    return [[1,0,0], [-1,0,0], [0,1,0], [0,-1,0], u, d]


def report(label, shapes, filter_hulls=False):
    ok, g = scan(shapes)
    assert (filter_hulls or ok.all()) and len(g)
    bad = np.where(g.min(axis=1) < -1e-8)[0]
    print(label, 'accepted', len(g), 'of', len(ok), 'overlap candidates', len(bad),
          'near zero minimum', sum(abs(g.min(axis=1)) <= 1e-8))
    if len(bad):
        n = bad[0]
        routes = [key for key, x in zip(ROUTES, g[n]) if x < -1e-8]
        print('first', np.flatnonzero(ok)[n], len(set().union(*(ROUTES[k] for k in routes))),
              'trees', routes[:2])
    return g


if __name__ == '__main__':
    rng = np.random.default_rng(384)
    h = 10**rng.uniform(-2, 2, 256)
    a, b = (1+h)*rng.uniform(-.999, .999, size=(2,len(h)))
    controls = [square([(x+y)/2,(x-y)/2,z],[0,0,-1]) for x,y,z in zip(a,b,h)]
    assert report('one apex', [square([0,0,1],[0,0,-1])] + controls).min() > 0
    report('shear', [square([x,0,1],[-x,0,-1]) for x in np.arange(1,200)/20])
    shapes = []
    for _ in range(1024):
        a,b = rng.uniform(-.99,.99,2)
        x,y = (a+b)/2,(a-b)/2
        h,z = 10**rng.uniform(-2,1,2)
        u,v = rng.normal(size=2)*3
        shapes.append(square([x+u*h,y+v*h,h],[x-u*z,y-v*z,-z]))
    report('both', shapes)
    for label, scale in [('flat', [1,1,.03]), ('long', [10,1,1]), ('mixed', [1,1,1])]:
        raw = np.array(square([0,0,1],[0,0,-1])) + rng.normal(0,.4,(1024,6,3))
        assert np.all(np.linalg.det(raw[:,1:4]-raw[:,:1]) != 0)
        report(label, raw*scale, filter_hulls=True)
