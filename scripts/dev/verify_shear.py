"""Independent proof for x-shear. Python standard library, integer bounds only."""
from itertools import combinations
from math import isqrt
from collections import Counter

S = 1 << 64


class Box:
    def __init__(self, lo, hi=None):
        self.l = lo
        self.h = lo if hi is None else hi
        assert self.l <= self.h

    def __neg__(self):
        return Box(-self.h, -self.l)

    def __add__(self, b):
        return Box(self.l+b.l, self.h+b.h)

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        values = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return Box(min(values)//S, -(-max(values)//S))

    def square(self):
        return Box(max(self.l, -self.h, 0)**2//S, -(-max(self.l**2,self.h**2)//S))

    def sqrt(self):
        return Box(isqrt(self.l*S), isqrt(self.h*S)+1)

    def inverse(self):
        assert self.l > 0
        return Box(S*S//self.h, -(-S*S//self.l))


zero, half, one, two = Box(0), Box(S//2), Box(S), Box(2*S)


def metric(t):
    # Positions scaled by sqrt(2), complex ratios indexed by new vertex.
    out = {}
    r = (two+t.square()).inverse()
    for aligned,x in ((True,t), (False,-t)):
        p = one-x
        a = (two+p.square()).sqrt()
        d = (one+p.square()).inverse()
        out[aligned] = ((p,a), (((one+x)*r,a*r), (one-p*d,a*d), (p*half,a*half)))
    return out


def short(i):
    return bool(i & 1) == bool(i & 4)


def develop(path, table):
    tri = [(zero,zero), (two,zero), table[short(path[0])][0]]
    first = tri.copy()
    for n, (i,j) in enumerate(zip(path,path[1:])):
        k = (i ^ j).bit_length()-1
        a,b = tri[k-2]
        c,d = tri[k-1]
        u,v = table[short(j)][1][k]
        if n % 2 == 0:
            v = -v
        x,y = c-a,d-b
        tri[k] = a+x*u-y*v, b+y*u+x*v
    return first, tri


def projections(A,B):
    for k in range(3):
        a,b = A[k]
        c,d = A[k-2]
        x,y = c-a,d-b
        def side(p):
            return x*(p[1]-b)-y*(p[0]-a)
        h = side(A[k-1])
        ds = list(map(side,B))
        # Bound min(B)-max(A) and min(A)-max(B) on the edge normal.
        yield (min(p.l for p in ds)-max(0,h.h), min(p.h for p in ds)-max(0,h.l))
        yield (min(0,h.l)-max(p.h for p in ds), min(0,h.h)-max(p.l for p in ds))


def classify(path, table):
    a,b = develop(path, table)
    overlap = True
    for u,v in ((a,b),(b,a)):
        for lo,hi in projections(u,v):
            if lo > 0:
                return 'apart'
            overlap &= hi < 0
    return 'overlap' if overlap else 'unknown'


def catalogue():
    links = [(i,i^b) for i in range(8) for b in (1,2,4) if i < i^b]
    paths = {}
    trees = 0
    for ids in combinations(range(12),7):
        adj = [[] for _ in range(8)]
        for k in ids:
            i,j = links[k]
            adj[i].append(j)
            adj[j].append(i)
        def walk(root):
            queue = [(root,)]
            seen = {root}
            for p in queue:
                for v in adj[p[-1]]:
                    if v not in seen:
                        queue.append(p+(v,))
                        seen.add(v)
            return queue
        if len(walk(0)) != 8:
            continue
        trees += 1
        for i in range(8):
            for path in walk(i):
                if path[-1] > i:
                    paths.setdefault(path, []).append(''.join(format(k,'x') for k in ids))
    assert trees == 384 and sum(map(len,paths.values())) == trees*28
    counts = Counter(len({a^b for a,b in zip(p,p[1:])}) for p in paths)
    assert counts == {1:12, 2:48, 3:384}
    return {p:names for p,names in paths.items() if {a^b for a,b in zip(p,p[1:])} == {1,2,4}}


def cover(paths, l, h, depth=0):
    table = metric(Box(l,h))
    pending = [p for p in paths if classify(p,table) != 'apart']
    leaves = len(paths)-len(pending)
    if not pending:
        return leaves,depth
    assert depth < 30, (pending[0], l/S, h/S)
    m = (l+h)//2
    a,d = cover(pending,l,m,depth+1)
    b,e = cover(pending,m,h,depth+1)
    return leaves+a+b,max(d,e)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    paths = catalogue()
    witness = (1,0,4,5,7,6,2,3)
    special = {witness, tuple(i^5 for i in witness)}
    for p in sorted(special):
        print(p, paths[p])
        assert len(paths[p]) == 1
    for num,den in [(0,1),(13,5),(261,100),(3,1)]:
        table = metric(Box(num*S//den,-(-num*S//den)))
        results = {p:classify(p,table) for p in paths}
        assert 'unknown' not in results.values()
        bad = {p for p,v in results.items() if v == 'overlap'}
        trees = set().union(*(paths[p] for p in bad))
        print(num,den,len(bad),'overlapping paths',len(trees),'trees',flush=True)
        if num == 3:
            assert special <= bad and len(bad) == 6 and len(trees) == 34
        else:
            assert bad == (special if num == 261 else set())
    print('PASS 382, [0, 261/100], leaves and max depth', cover(sorted(paths.keys()-special),0,-(-261*S//100)))
