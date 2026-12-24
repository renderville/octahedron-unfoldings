"""Finite checks for Geometry/OctahedronUniversal.md. Standard library only."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from fractions import Fraction as Q
import sys

if not __debug__:
    sys.exit("Checks require Python without -O")


def relabel(p, mask):
    return tuple(mask ^ sum(1 << p[k] for k in range(3) if i >> k & 1)
                 for i in range(8))


GROUP = [relabel(p,m) for p in permutations(range(3)) for m in range(8)]
EDGES = tuple((a,b) for a,b in combinations(range(8),2) if (a^b) in (1,2,4))
DIGITS = '0123456789ab'


def transform(tree, g):
    return tuple(sorted(tuple(sorted((g[i],g[j]))) for i,j in tree))


def label(tree):
    return ''.join(DIGITS[EDGES.index(e)] for e in tree)


def paths(tree):
    for a in range(7):
        queue = [(a,)]
        for p in queue:
            u = p[-1]
            for e in tree:
                if u in e:
                    v = e[0]^e[1]^u
                    if v not in p:
                        queue.append(p+(v,))
        if len({p[-1] for p in queue})!=8:
            return
        for p in queue:
            if p[-1]>a:
                yield p


def classes():
    seen = set()
    for t in combinations(EDGES,7):
        if t in seen:
            continue
        pp = list(paths(t))
        if not pp:
            continue
        orbit = {transform(t,g) for g in GROUP}
        seen.update(orbit)
        yield t,len(orbit),pp
    assert len(seen)==384


def arcs(p):
    # A vertex copy lives for a maximal consecutive run of one sign.
    loop = [(k,[p[0]]) for k in range(3)]
    for i,j in zip(p,p[1:]):
        k = (i^j).bit_length()-1
        a, = [a for a,(v,f) in enumerate(loop) if k!=v and i in f
              and k!=loop[a-1][0] and i in loop[a-1][1]]
        for b in (a-1,a):
            loop[b][1].append(j)
        loop.insert(a,(k,[j]))
    a, = [i for i,(_,f) in enumerate(loop) if f==[p[0]]]
    loop = loop[a:] + loop[:a]
    b, = [i for i,(_,f) in enumerate(loop) if f==[p[-1]]]
    return loop[1:b],loop[b+1:]


def bound(arc):
    # Angles in units of pi. Rows are opposite face pairs, columns are axes.
    n = len(arc)
    c = [Counter(k for k,fs in arc for i in fs if min(i,7-i)==r) for r in range(4)]
    for d in product(range(3),repeat=3):
        value = 2*sum(d)+sum(max(row[k]-d[k] for k in range(3)) for row in c)
        if value < n+1 or (value == n+1 and
                (any(d) or any(len({row[k] for k in range(3)})>1 for row in c))):
            return True
    return False


def disjoint(p):
    return len({a^b for a,b in zip(p,p[1:])})==3


def risks(pp, check_all=False):
    events = []
    for p in pp:
        if not disjoint(p):
            continue
        for arc in arcs(p):
            if sorted(len(f) for k,f in arc)!=[2,4]:
                if check_all:
                    assert bound(arc), (p,arc)
                continue
            assert len(p)==5
            (j,rows),(k,fan) = sorted(arc,key=lambda v:len(v[1]))
            assert k!=j and rows[0]^rows[1]==1<<k
            q = p if p[0] in fan else p[::-1]
            assert set(fan)==set(q[:4]) and set(rows)==set(q[3:])
            assert [a^b for a,b in zip(q,q[1:])]==[1<<j,1<<(3-k-j),1<<j,1<<k]
            pair = tuple(sorted(min(i,7-i) for i in rows))
            events.append((3-k-j,k,pair))
    return events


# Witness basis. Coordinates (x,y) in the plane denote (x, sqrt(3)*y)
# divided by a common change of scale. The first XY edge is set to unit length.
BASIS = ((3,2,0),(4,3,0),(0,0,1))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def third(f,k,tri):
    vertices = [tuple(-x if f>>i & 1 else x for x in v) for i,v in enumerate(BASIS)]
    a,b = (k+1)%3,(k+2)%3
    ab = sub(vertices[b],vertices[a])
    ac = sub(vertices[k],vertices[a])
    den = dot(ab,ab)
    proj = dot(ab,ac)
    area = 1 if (f&1)==((f>>1)&1) else 5
    assert den*dot(ac,ac)-proj**2==3*area**2
    if f.bit_count()%2:
        area = -area
    x,y = tri[a]
    u,v = sub(tri[b],tri[a])
    return (x+(proj*u-3*area*v)/den,y+(proj*v+area*u)/den)


def develop(p):
    tri = [(Q(0),Q(0)), (Q(1),Q(0)), None]
    tri[2] = third(p[0],2,tri)
    start = tri.copy()
    for i,j in zip(p,p[1:]):
        k = (i^j).bit_length()-1
        tri[k] = third(j,k,tri)
    return start,tri


def test_path(p):
    start,tri = develop(p)
    # Separating axes of both triangles. Return +1 for positive area,
    # zero for contact, -1 for strictly separated.
    result = 1
    for t,s in ((start,tri),(tri,start)):
        for i,a in enumerate(t):
            u,v = sub(t[i-2],a)
            def side(b):
                x,y = sub(b,a)
                return u*y-v*x
            ref = side(t[i-1])
            assert ref
            z = max(ref*side(q) for q in s)
            if z<0:
                return -1
            if z==0:
                result = 0
    return result


def analyze():
    tab = list(classes())
    assert len(set(GROUP))==48 and all(transform(EDGES,g)==EDGES for g in GROUP)
    assert len([t for t in combinations(EDGES,7) if list(paths(t))])==384
    assert len(tab)==11 and sum(n for t,n,pp in tab)==384
    family = {}
    catalog = {}
    events = defaultdict(set)
    arc_types = Counter()
    for t,n,pp in tab:
        for h in {transform(t,g) for g in GROUP}:
            routes = list(paths(h))
            assert len(routes)==28 and h not in catalog
            catalog[h] = routes
            special = label(t) in ('0123467','012346a')
            rr = risks(routes,special)
            assert len(set(rr))>=2
            if special:
                for p in routes:
                    if disjoint(p):
                        for arc in arcs(p):
                            sizes = ''.join(str(len(f)) for k,f in arc)
                            arc_types[min(sizes,sizes[::-1])] += 1
                assert len(rr)==2 and rr[0][0]==rr[1][0]
                family[h] = frozenset(rr)
                for r in rr:
                    events[r].add(h)
    assert len(events)==12 and len(family)==48
    print('Arc types in 48 trees',arc_types)
    assert all(set(risks(pp))<=events.keys() for pp in catalog.values())
    matchings = 1
    bundles = [[] for _ in range(8)]
    for l in range(3):
        vertices = sorted(r for r in events if r[0]==l)
        assert len(vertices)==4
        for r,s in combinations(vertices,2):
            assert len(set(r[2])&set(s[2]))==int(r[1]!=s[1])
        ways = 0
        pos = 0
        for v in vertices[1:]:
            x,y = set(vertices)-{vertices[0],v}
            left,right = events[vertices[0]] & events[v],events[x] & events[y]
            ways += len(left)*len(right)
            for a,b in zip(sorted(left),sorted(right),strict=True):
                bundles[pos].extend([a,b])
                pos += 1
        matchings *= ways
        for r,s in combinations(vertices,2):
            assert len(events[r]&events[s])==(4 if r[1]==s[1] else 2)
        assert all(len(events[r])==8 for r in vertices)
    assert matchings==13824 and {t for b in bundles for t in b}==family.keys()
    assert all(len(b)==6 and all(len(set(b)&v)==1 for v in events.values()) for b in bundles)
    print('Optimal sets of six',matchings,'disjoint sets',len(bundles))
    sample = {}
    for h in sorted(family):
        r,s = family[h]
        if r[1]==s[1]:
            sample.setdefault(r[:2],h)
    assert len(sample)==6 and all(len(set(sample.values())&v)==1 for v in events.values())
    print('Six trees', {key:label(t) for key,t in sorted(sample.items())})
    allpaths = {p for pp in catalog.values() for p in pp}
    short = [p for p in allpaths if disjoint(p) and len(p)<=4]
    assert len(short)==24 and all(bound(arc) for p in short for arc in arcs(p))
    test = {p:test_path(p) for p in allpaths if disjoint(p)}
    assert len(allpaths)==444 and len(test)==384
    print('Exact path signs',Counter(test.values()))
    bad = {t for t,pp in catalog.items() if any(test.get(p)==1 for p in pp)}
    assert len(bad)==126 and Counter(test.values())=={1:34,-1:350}
    print('Strict overlaps',len(bad))
    print('Five faces',sorted(p for p in test if len(p)==5 and test[p]==1))
    print('04576',develop((0,4,5,7,6)))
    print('Hinges: tree, orbit size, affected, distinct risks')
    for t,n,pp in tab:
        orbit = {transform(t,g) for g in GROUP}
        count = len(orbit & bad)
        assert 6*count>=n and (6*count==n)==(t in family)
        print(label(t),n,count,len(set(risks(pp))))
    masks = {}
    for i,g in enumerate(GROUP):
        hit = frozenset(transform(t,g) for t in bad)
        slot, = [r for r,trees in events.items() if hit & family.keys()==trees]
        masks.setdefault(hit,(i,slot))
    assert len(masks)==12 and {r for i,r in masks.values()}==set(events)
    for n in range(1,10):
        print('Max covered for witness, n =',n,max(len(set().union(*a)) for a in combinations(masks,n)))
    for cover in combinations(masks,9):
        if set().union(*cover)==catalog.keys():
            print('Cover by nine relabellings (face images, event)')
            assert all(cover[i] - set().union(*(cover[:i]+cover[i+1:])) for i in range(9))
            for hit in cover:
                i,r = masks[hit]
                print(''.join(map(str,GROUP[i])),r)
            break
    else:
        raise AssertionError('no cover')
    print('PASS')


if __name__=='__main__':
    analyze()
