"""Numerical search and cross-check. No imports from the exact proof script."""
from itertools import combinations, permutations, product
from math import isqrt
import numpy as np
from octa_general import ROUTES, scan
from octa import trees


def candidates():
    # Keep integer bases with a rational ratio of the two face areas.
    pool = []
    for a,b,c,d,h in product(range(1,14),range(14),range(1,14),range(14),range(1,6)):
        m = (a*d-b*c)**2
        if a*d<=b*c or a*a+b*b>=c*c+d*d:
            continue
        u = m+h*h*((a-c)**2+(b-d)**2)
        v = m+h*h*((a+c)**2+(b+d)**2)
        if isqrt(u*v)**2==u*v:
            pool.append([[a,b,0],[c,d,0],[0,0,h]])
    pool.sort(key=lambda p: max(map(max,p)))
    return np.array(pool)


def evaluate(bases):
    shapes = np.repeat(bases,2,axis=1)
    shapes[:,1::2] *= -1
    ok,gaps = scan(shapes)
    assert ok.all() and np.isfinite(gaps).all()
    routes = list(ROUTES.values())
    hits = [frozenset().union(*(routes[c] for c in np.flatnonzero(row < -1e-8)))
            for row in gaps]
    return hits,gaps


def main():
    pool = candidates()
    hits,gaps = evaluate(pool)
    count = list(map(len,hits))
    print('Candidates',len(pool),'largest count',max(count))
    witness = pool[count.index(max(count))]
    print('First maximizing basis',witness.tolist())
    assert witness.tolist()==[[3,2,0],[4,3,0],[0,0,1]]
    bases = np.array([witness[list(p)]*np.array(s)[:,None]
                      for p in permutations(range(3)) for s in product((-1,1),repeat=3)])
    hits,gaps = evaluate(bases)
    print('Smallest absolute gap',abs(gaps).min())
    assert abs(gaps).min()>1e-8
    assert set((gaps<0).sum(axis=1))=={34}
    assert set(map(len,hits))=={126} and len(set(hits))==12
    six = set('012349a 0123467 012568b 0124567 012589b 012389a'.split())
    assert all(len(six & row)==1 for row in hits)
    names = {name for name,_ in trees}
    frequencies = [sum(t in row for row in hits) for t in names]
    assert min(frequencies)==8 and frequencies.count(8)==48
    for n in (8,9):
        best = max(len(set().union(*choice)) for choice in combinations(set(hits),n))
        print('Most affected trees with',n,'relabelled examples:',best)
        assert (best==384)==(n==9)
    print('PASS')


if __name__=='__main__':
    main()
