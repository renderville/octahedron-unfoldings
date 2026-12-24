"""Independent audit of first contacts in the centrally sheared octahedron.

Only the standard library. Coordinates are encoded by signed axes +/-1,2,3.
"""
from collections import Counter, defaultdict
from itertools import combinations, product


def check(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


faces = [tuple(-k if i & (1 << (k-1)) else k for k in (1, 2, 3)) for i in range(8)]
cube = [(a,b) for a,b in combinations(range(8),2) if len(set(faces[a]) & set(faces[b])) == 2]
A, B, C = '10457623', '104573', '204673'


def paths():
    """Get every route from its occurrences in labelled trees."""
    catalog = defaultdict(set)
    for tree in combinations(cube, 7):
        adj = [[] for _ in faces]
        for i,j in tree:
            adj[i].append(j)
            adj[j].append(i)
        def walk(start):
            queue = [(start,)]
            seen = {start}
            for p in queue:
                for j in adj[p[-1]]:
                    if j not in seen:
                        seen.add(j)
                        queue.append(p+(j,))
            return queue
        if len(walk(0)) != 8:
            continue
        for i in range(7):
            for p in walk(i):
                if p[-1] > i:
                    catalog[p].add(tree)
    totals = Counter(tree for group in catalog.values() for tree in group)
    check(len(totals) == 384 and set(totals.values()) == {28})
    check(len(catalog) == 444 and sum(len(p)==2 for p in catalog) == 12)
    reps = {}
    checked = 0
    for p,trees in catalog.items():
        if set.intersection(*(set(faces[i]) for i in p)):
            continue
        regular(p)
        checked += 1
        name = ''.join(map(str,p))
        other = ''.join(str(7-i) for i in reversed(p))
        check(name != other)
        if name < other:
            inverse = catalog.get(tuple(map(int,other)),set())
            check(len(trees)==len(inverse) and inverse)
            reps[name] = trees | inverse
    check(checked==384 and len(reps)==192)
    check([len(reps[p]) for p in (A,B,C)] == [2,16,16])
    check(len(reps[A] | reps[B] | reps[C])==34)
    for p in (A,B,C):
        extended = {q for q in reps if q!=p and any(p in r or p[::-1] in r
                    for r in (q, ''.join(str(7-int(j)) for j in q)))}
        check(extended=={A:set(), B:{B+'2', B+'26'}, C:{'1'+C[::-1], C+'15'}}[p], p, extended)
    return reps


def boundary(name):
    """Replace a free edge of a cyclic list by the two sides of the new face."""
    p = list(map(int,name))
    loop = [(k,(p[0],)) for k in faces[p[0]]]
    for i,j in zip(p,p[1:]):
        common = set(faces[i]) & set(faces[j])
        new, = set(faces[j]) - common
        ix, = [t for t in range(len(loop)) if {loop[t-1][0],loop[t][0]}==common
               and i in loop[t-1][1] and i in loop[t][1]]
        for t in (ix-1,ix):
            k,star = loop[t]
            loop[t] = k, star+(j,)
        loop.insert(ix,(new,(j,)))
    a, = (i for i,(_,star) in enumerate(loop) if star==(p[0],))
    b, = (i for i,(_,star) in enumerate(loop) if star==(p[-1],))
    n = len(loop)
    check(n==len(p)+2 and sum(len(star)==1 for k,star in loop)==2)
    for i,(k,star) in enumerate(loop):
        check(all(k in faces[f] for f in star))
        check(len(set(star) & set(loop[i-1][1]))==1)
        if len(star)==4:
            # An uncut star along its three hinges ends at a copy of
            # exactly the same signed vertex from which it started.
            check(loop[i-1][0]==loop[(i+1)%n][0])
    for step in (-1,1):
        yield tuple((abs(k)-1,tuple(min(f,7-f) for f in fs))
                    for k,fs in (loop[(a+t*step)%n] for t in range((step*(b-a))%n+1)))


def bound(arc):
    """Integer dual witness for the row/column relaxation, in units of pi."""
    costs = [Counter(k for k,star in arc for f in star if f==i) for i in range(4)]
    for penalty in product(range(3),repeat=3):
        row = sum(max(c[k]-penalty[k] for k in range(3)) for c in costs)
        if row + 2*sum(penalty) <= len(arc)+1:
            check(sum(len(star) for k,star in arc) < 3*(len(arc)+1))
            return True
    return False


def catalogue():
    arcs = []
    for p in paths():
        for edge in boundary(p):
            if bound(edge[1:-1]):
                continue
            tag = ''.join(str(len(star)) for k,star in edge[1:-1])
            if tag[::-1] in ('42','43','422','423','2242','2423'):
                tag,edge = tag[::-1],edge[::-1]
            arcs.append((p,tag,edge))
    counts = Counter(t for p,t,e in arcs)
    check(counts == dict.fromkeys(('42','43','422','423','2242','2423'),24) | {'424':12})
    print('384 trees, 444 routes, 192 pairs, 228 dual bounds, remaining',counts,flush=True)
    return arcs


def regular(p):
    # Coordinates on two unit vectors meeting at 60 degrees.
    first = [(0,0), (1,0), (0,1)]
    end = first.copy()
    for i,j in zip(p,p[1:]):
        k, = [n for n in range(3) if faces[i][n]!=faces[j][n]]
        end[k] = tuple(a+b-c for a,b,c in zip(end[k-1],end[k-2],end[k]))
    check(set(first).isdisjoint(end), p, end)


def verify_edge(name, tag, edge):
    # Rows of faces at a node are read in strip order, not boundary order.
    axes = tuple(k for k,rows in edge)
    rows = tuple(frozenset(q) for k,q in edge)
    all4 = frozenset(range(4))
    check(all(len(q)==len(u) for (k,q),u in zip(edge,rows)),name,edge)
    check(rows[0]<=rows[1] and rows[-1]<=rows[-2],name,edge)

    # A pair at axis j across the edge to the third axis L (flip K).
    def pair(rs, k):
        a,b = rs
        check((a^b) in (1<<k,7^(1<<k)),name,rs,k)
    if tag in ('2242','2423'):
        if tag=='2242':
            axes,rows = axes[::-1],rows[::-1]
        k,j = axes[:2]
        check(k!=j and axes[:5]==(k,j,k,j,k))
        check(rows[1] | rows[3] == all4 and rows[2]==all4)
        for i in (1,3):
            pair(rows[i],k)
        if tag=='2242':
            pair(rows[4],j)
        else:
            check(axes[5]==3-k-j and rows[0] | rows[4]==all4)
        return
    j,k = axes[:2]
    check(k!=j and axes[:3]==(j,k,j) and rows[1]==all4)
    check(not rows[0] & rows[2])
    if tag=='43':
        check(axes[3]==3-k-j)
        return
    pair(rows[2],k)
    check(axes[3]==k)
    if tag=='42':
        return
    if tag=='424':
        check(axes[4]==j and rows[3]==all4 and rows[0] | rows[2] | rows[4]==all4)
        return
    check(tag in ('422','423'))
    if tag=='422':
        check(axes[4]==j)
        pair(rows[3],j)
    else:
        check(axes[4]==3-k-j and rows[0] | rows[2]==rows[3])
        # Complete the last fan across the edge K--L. The J corner
        # of the missing triangle is a copy of the middle vertex.
        last, = rows[4]
        missing, = all4-rows[3]
        pair((last,missing),j)
        pair(rows[3]-rows[4],j)
        end_faces = edge[3][1]
        check(last in (end_faces[0],end_faces[-1]))
        first = end_faces[-1] if last==end_faces[0] else end_faces[0]
        check(first in rows[2])
        pair((first,missing),3-k-j)


def audit():
    special = {}
    stars = defaultdict(set)
    for name,tag,edge in catalogue():
        verify_edge(name,tag,edge)
        if tag not in ('43','424'):
            continue
        k,j = edge[1][0],edge[2][0]
        rows = ''.join(map(str,sorted(edge[2][1])))
        key = (k,j,rows)
        check(key not in stars[tag])
        stars[tag].add(key)
        if name in (A,B,C,'157623'):
            special[name] = key
    check(special=={A:(1,0,'02'),B:(1,0,'023'),C:(0,1,'013'),'157623':(1,0,'012')})
    check(len(stars['43'])==24 and len(stars['424'])==12)
    print('Incidences and special arcs',special)
    print('PASS')


if __name__=='__main__':
    audit()
