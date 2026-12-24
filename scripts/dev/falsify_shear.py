"""Step 6. Adversarial coordinate checks. Standard library, Python 3.14, no -O."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, pairwise, permutations
from math import isqrt
import sys

if not __debug__:
    raise RuntimeError("Run without -O")

BITS = 512
U = 1 << BITS
D = range(3)


class I:
    """Closed interval in units of 1/U. Constructor takes raw endpoints."""
    __slots__ = "l", "u"

    def __init__(self, l, u=None):
        self.l, self.u = l, l if u is None else u
        assert self.l <= self.u

    def __repr__(self):
        return f"[{self.l},{self.u}]/2^{BITS}"

    def __add__(self, b):
        return I(self.l + b.l, self.u + b.u)

    def __sub__(self, b):
        return I(self.l - b.u, self.u - b.l)

    def __neg__(self):
        return I(-self.u, -self.l)

    def __mul__(self, b):
        a, c = self.l * b.l, self.l * b.u
        d, e = self.u * b.l, self.u * b.u
        return I(min(a,c,d,e) >> BITS, -(-max(a,c,d,e) >> BITS))

    def __truediv__(self, b):
        assert b.l > 0, b
        return I((self.l * U) // (b.l if self.l < 0 else b.u),
                 -((-self.u * U) // (b.u if self.u < 0 else b.l)))

    def scale(self, n):
        return I(n * self.l, n * self.u) if n >= 0 else -self.scale(-n)

    def half(self):
        return I(self.l // 2, -(-self.u // 2))

    def sqrt(self):
        assert self.l > 0, self
        return I(isqrt(self.l * U), isqrt(self.u * U - 1) + 1)

    def contains0(self):
        return self.l <= 0 <= self.u

    def pad(self, raw):
        return I(self.l - raw, self.u + raw)


O, ONE, TWO = I(0), I(U), I(2*U)


def atan_small(x):
    # tan(theta/2) six times, then alternating series through degree 63.
    for _ in range(6):
        x = x / (ONE + (ONE + x*x).sqrt())
    assert -U//32 <= x.l <= x.u <= U//32
    z = -(x*x)
    y = O
    for k in range(63, 0, -2):
        y = I(U//k, -(-U//k)) + z*y
    return (x*y).pad(U >> 325).scale(64)


PI = atan_small(ONE).scale(4)


def angle(dot, area):
    # atan2(area,dot) in (0,pi)
    assert area.l > 0
    if dot.l > area.u:
        return atan_small(area/dot)
    if dot.u < -area.u:
        return PI - atan_small(area/(-dot))
    return PI.half() - atan_small(dot/area)


def cmul(p, q):
    a,b = p
    c,d = q
    return a*c-b*d, a*d+b*c


def conj(p):
    return p[0], -p[1]


def rays(s, v, h):
    # Unnormalised complex numbers representing A/2, B.
    a,b,c,f = s-ONE, v-ONE, v+ONE, s+ONE
    k = (h*h).scale(2)
    ha,hb,hc,hf = ((k+p*p).sqrt() for p in (a,b,c,f))
    p = (ha+hb, a+b)
    delta = cmul((hf+hb, f-b), (ha+hc, c-a))
    half_a = cmul(delta, conj(p))
    return half_a, cmul(cmul(half_a, conj(p)), (hf,c))


def approx_sign(s, r, h, branch):
    # Point arithmetic for proposals only. The signs used for certification
    # are recomputed by rays() on the enclosing intervals.
    v = s*r >> BITS
    if s+v <= 2*U:
        return 1
    a,b,c,f = s-U, v-U, v+U, s+U
    k = 2*h*h
    ha,hb,hc,hf = (isqrt(k+p*p) for p in (a,b,c,f))
    p = (ha+hb, -a-b)
    z = cmul(cmul((hf+hb, f-b), (ha+hc, c-a)), p)
    return (cmul(cmul(z, p), (hf,c)) if branch else z)[1]


def estimate(h, r, branch, bits=356):
    lo, hi = 0, 16*U
    for _ in range(bits+4):
        mid = (lo+hi)//2
        if approx_sign(mid, r, h, branch) > 0:
            lo = mid
        else:
            hi = mid
    return hi


def check_sign(i, expected):
    # Zero here only checks consistency. Exact zeros come from root
    # brackets and identities, never from interval membership alone.
    assert (i.l > 0 if expected > 0 else i.u < 0 if expected < 0
            else i.contains0()), (i, expected)


def bracket(h, r, s, branch):
    assert (s*(ONE+r)).l > 2*U
    for x, sg in ((I(s.l),1), (I(s.u),-1)):
        check_sign(rays(x,x*r,h)[branch][1], sg)


def junction(h):
    # At fixed r first isolate A. Use B on that curve as the outer test.
    lo, hi = 0, U
    for _ in range(329):
        m = (lo+hi)//2
        s = estimate(h.l,m,0)
        if approx_sign(s,m,h.l,1) < 0:
            lo = m
        else:
            hi = m
    r = I(hi).pad(U >> 324)
    s = I(estimate(h.l,hi,0)).pad(U >> 288)
    assert 0 < r.l < r.u < U
    for branch in D[:2]:
        bracket(h,r,s,branch)
    for q, sg in ((r.l,-1), (r.u,1)):
        z = I(estimate(h.l,q,0)).pad(U >> 344)
        assert s.l < z.l < z.u < s.u
        bracket(h,I(q),z,0)
        check_sign(rays(z,z*I(q),h)[1][1],sg)
    return r,s


def edge(a,b):
    return tuple(sorted((a,b)))


def hinges(word):
    return frozenset(edge(a,b) for a,b in pairwise(map(int,word)))


def catalog():
    edges = [e for e in combinations(range(8),2) if e[0]^e[1] in (1,2,4)]
    index = defaultdict(set)
    trees = set()
    for t in combinations(edges,7):
        adj = [[] for _ in range(8)]
        for a,b in t:
            adj[a].append(b)
            adj[b].append(a)
        seen = {0}
        for _ in range(7):
            seen.update([b for a in seen for b in adj[a]])
        if len(seen) < 8:
            continue
        tree = frozenset(t)
        trees.add(tree)
        for a in range(8):
            stack = [(a,)]
            while stack:
                p = stack.pop()
                if p[-1] > a:
                    index[p].add(tree)
                stack.extend(p+(b,) for b in adj[p[-1]] if b not in p)
    assert len(trees)==384 and len(index)==444 and sum(map(len,index.values()))==10752
    return trees, index


TREES, INDEX = catalog()
CHOSEN = {hinges("10457623"), hinges("104573") | {(2,3),(6,7)}}
assert CHOSEN < TREES
SPECIAL = {}
for key,word in zip("ABC", ("10457623","104573","204673")):
    for invert in (0,7):
        p = tuple(int(a)^invert for a in word)
        SPECIAL[min(p,p[::-1])] = (key,p)
        assert len(INDEX[min(p,p[::-1])]) == (1 if key=="A" else 8)


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def dot(a,b):
    products = [x*y for x,y in zip(a,b)]
    return sum(products[1:], products[0])


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def triple(a,b,c):
    return det(sub(b,a),sub(c,a))


def vertices(h,s,r):
    x,y = (s+s*r).half(), (s-s*r).half()
    axes = ((ONE,O,O),(O,ONE,O),(x,y,h))
    return [tuple(tuple(-z for z in a) if f>>i&1 else a
                  for i,a in enumerate(axes)) for f in range(8)]


def metric(face,i,j,k):
    e = sub(face[j],face[i])
    w = sub(face[k],face[i])
    L, M = dot(e,e), dot(e,w)
    return L,M,(L*dot(w,w)-M*M).sqrt()


def unfold(faces):
    # Start each path with X,Y on a horizontal line. Orientation alternates.
    @cache
    def coeff(f,k):
        i,j = (k+1)%3,(k+2)%3
        L,M,N = metric(faces[f],i,j,k)
        return M/L,N/L

    @cache
    def place(p):
        f = p[-1]
        if len(p)==1:
            L,M,N = metric(faces[f],0,1,2)
            w = L.sqrt()
            zero = Jet(O) if isinstance(M,Jet) else O
            return (zero,zero), (w,zero), (M/w,N/w)
        old = list(place(p[:-1]))
        k = (f^p[-2]).bit_length()-1
        start = old[(k+1)%3]
        dx,dy = sub(old[(k+2)%3],start)
        a,b = coeff(f,k)
        if len(p)%2==0:
            b = -b
        old[k] = (start[0]+a*dx-b*dy, start[1]+a*dy+b*dx)
        return tuple(old)

    return place


def classify(p, place):
    # Half-plane SAT. Repeated copies are recognised before geometric tests.
    a,b = place(p[:1]),place(p)
    shared = {j for j in D if all((f^p[0])&(1<<j)==0 for f in p)}
    overlap = True
    for left,right,orientation in ((a,b,1),(b,a,1 if len(p)%2 else -1)):
        for k in D:
            i,j = (k+1)%3,(k+2)%3
            vals = [triple(left[i], left[j], right[l]).scale(orientation)
                    for l in D if l not in shared]
            if all(z.u < 0 for z in vals) and shared <= {i,j}:
                return "clear"
            if not any(z.l > 0 for z in vals) and k not in shared:
                overlap = False
    if len(shared)==1:
        # Collinear supporting edges (e.g. on the regular lattice).
        k, = shared
        vectors = [sub(a[j],a[k]) for j in D if j!=k]+[sub(b[k],b[j]) for j in D if j!=k]
        for v,w in combinations(vectors,2):
            n = tuple(x/dot(v,v).sqrt()+y/dot(w,w).sqrt() for x,y in zip(v,w))
            if all(dot(n,z).l>0 for z in vectors):
                return "clear"
    if overlap:
        return "area"
    return "uncertain"


class Jet:
    """Value and partial derivative with respect to s at fixed r,h."""
    __slots__ = "v","d"

    def __init__(self,v,d=O):
        self.v,self.d = v,d

    def __add__(self,b):
        return Jet(self.v+b.v,self.d+b.d)

    def __sub__(self,b):
        return Jet(self.v-b.v,self.d-b.d)

    def __neg__(self):
        return Jet(-self.v,-self.d)

    def __mul__(self,b):
        return Jet(self.v*b.v,self.d*b.v+self.v*b.d)

    def __truediv__(self,b):
        q = self.v/b.v
        return Jet(q,(self.d-q*b.d)/b.v)

    def sqrt(self):
        x = self.v.sqrt()
        return Jet(x,self.d/x.scale(2))


def moving(faces,r):
    result = []
    for f,(a,b,c) in enumerate(faces):
        slope = ((ONE+r).half(), (ONE-r).half(), O)
        if f&4:
            slope = tuple(-x for x in slope)
        result.append((tuple(map(Jet,a)),tuple(map(Jet,b)),
                       tuple(map(Jet,c,slope))))
    return unfold(result)


def witness(p,key,place,motion,swap=False):
    # Conditional on the exact chord identity of 4v at a specified zero.
    k = int(key=="C" or swap)
    a,b = place(p[:1]),place(p)
    if key=="A":
        assert all(z.contains0() for z in sub(a[k],b[k]))
    else:
        e = sub(b[2],b[k])
        assert triple(b[k],b[2],a[k]).contains0()
        assert dot(sub(a[k],b[k]),e).l>0 and dot(sub(b[2],a[k]),e).l>0
    support = False
    at = ((a,b,1),(b,a,-1))
    if motion is not None:
        aa,bb = motion(p[:1]),motion(p)
        along = ((aa,bb),(bb,aa))
    for side,(left,right,sg) in enumerate(at):
        for t in D:
            i,j = (t+1)%3,(t+2)%3
            vals = [triple(left[i],left[j],q).scale(sg) for q in right]
            incident = (k!=t if key=="A" else side==1 and t==1-k)
            if incident:
                assert vals[k].contains0()
                if all(vals[l].u<0 for l in D if l!=k):
                    support = True
            if motion is None:
                continue
            u,v = along[side]
            row = [triple(u[i],u[j],q) for q in v]
            # Each edge must admit an opposite vertex strictly inside its
            # half-plane immediately to the right and throughout the slab.
            if not any(z.v.scale(sg).l>0 for z in row):
                assert incident and row[k].d.scale(sg).l>0, (side,t,k)
            if incident and all(z.u<0 for l,z in enumerate(vals) if l!=k):
                # A strict separator to the left of this contact.
                assert row[k].d.scale(sg).l>0
                assert all(row[l].v.scale(sg).u<0 for l in D if l!=k)
    assert support


def angles(faces,s,r,h,expected):
    v = s*r
    a,b,c,f = s-ONE,v-ONE,v+ONE,s+ONE
    k = (h*h).scale(2)
    ha,hb,hc,hf = ((k+p*p).sqrt() for p in (a,b,c,f))
    P,W,V = (atan_small(t) for t in ((a+b)/(ha+hb),(f-b)/(hf+hb),(a-c)/(ha+hc)))
    E = atan_small(c/hf)
    A,B = (W-V-P).scale(2),W-V-P.scale(2)+E
    for z,sg in zip((A,B),expected):
        check_sign(z,sg)
    # Derivatives of the atan quotients.
    def deriv(n,d,dn,dd):
        return (dn*d-n*dd)/(d*d+n*n)
    dp = deriv(a+b,ha+hb,ONE+r,a/ha+r*b/hb)
    dw = deriv(f-b,hf+hb,ONE-r,f/hf-r*b/hb)
    dv = deriv(a-c,ha+hc,ONE-r,a/ha-r*c/hc)
    de = deriv(c,hf,r,f/hf)
    assert (dw-dv-dp).u<0 and (dw-dv-dp.scale(2)+de).u<0
    table = []
    for face in faces[:4]:
        row = [angle(*metric(face,i,(i+1)%3,(i+2)%3)[1:]) for i in D]
        assert (sum(row,O)-PI).contains0()
        table.append(row)
    defect = [PI-sum((row[j] for row in table),O).half() for j in D]
    assert all(d.l>0 for d in defect)
    pairs,triples = {},{}
    for K,L in permutations(D,2):
        for i in range(4):
            j = i^(1,2,3)[K]
            if i<j:
                pairs[K,L,i] = defect[K].scale(2)+PI-table[i][L]-table[j][L]
            triples[K,L,i] = defect[K]+defect[L].scale(2)+table[i][L]-PI.half()
    C = triples[0,1,2]
    assert (pairs[1,0,0]-A).contains0() and (triples[1,0,1]-B).contains0()
    diag = v.l==v.u==0
    if expected[1]>=0:
        check_sign(C,0 if diag and not expected[1] else 1)
    if min(expected)>=0:
        for key,z in pairs.items():
            check_sign(z,0 if key==(1,0,0) and not expected[0] else 1)
        for key,z in triples.items():
            zero = key==(1,0,1) or (diag and key==(0,1,2))
            check_sign(z,0 if zero and not expected[1] else 1)


def chord_check(p,key,place,s,r,h):
    k = int(key=="C")
    m = place(p[:4])[k]
    u = sub(place(p[:1])[k],m)
    d = sub(place(p)[0 if key=="A" else 2],m)
    half_a,b = rays(s, -(s*r) if k else s*r,h)
    ref = cmul(half_a,half_a) if key=="A" else b
    actual = (dot(u,d),det(u,d).scale(-1 if k else 1))
    assert det(actual,ref).contains0() and dot(actual,ref).l>0
    if key=="A":
        assert (dot(u,u)-dot(d,d)).contains0()


def describe(p):
    return ("path", "".join(map(str,p)), "faces", (p[0],p[-1]),
            "tree", sorted(min(INDEX[min(p,p[::-1])], key=sorted)))


counts = Counter()
survivors = [TREES.copy(),TREES.copy()]
thresholds = Counter()
margins = Counter()


def inspect(h,r,s,expected,label):
    before = min(expected)>0
    first = min(expected)==0
    after = min(expected)<0
    diag = r.l==r.u==0
    faces = vertices(h,s,r)
    angles(faces,s,r,h,expected)
    place = unfold(faces)
    active = {k for k,z in zip("AB",expected) if not z}
    if "B" in active and diag:
        active.add("C")
    band = place
    motion = None
    if first:
        slab = vertices(h,s.pad(U>>208),r)
        band,motion = unfold(slab),moving(slab,r)
    area,touch = set(),set()
    extra = {}
    if label=="second" and (diag or r.l==U):
        # X <-> Y on the diagonal, Y -> -Y on the axis.
        key0 = "A" if diag else "B"
        for name,q0 in SPECIAL.values():
            if name==key0:
                q = tuple((f&4)|((f&1)<<1)|((f&2)>>1) if diag else f^2 for f in q0)
                extra[min(q,q[::-1])] = q
        assert key0 in active and len(extra)==2
    for p in INDEX:
        try:
            required = False
            key = None
            if p in SPECIAL:
                key,q = SPECIAL[p]
                chord_check(q,key,place,s,r,h)
                required = ((key=="A" and expected[0]<0<=expected[1])
                            or (expected[1]<0 and (key=="B" or key=="C" and diag)))
            if p in extra:
                assert classify(p,place)=="uncertain"
                witness(extra[p],key0,place,None,diag)
                touch.add(p)
            elif key in active:
                assert classify(p,place)=="uncertain"
                witness(q,key,place,motion)
                touch.add(p)
            else:
                result = classify(p,band)
                if required:
                    assert result=="area",result
                if before or first:
                    assert result=="clear",result
                if result=="area":
                    area.add(p)
                else:
                    assert result=="clear",result
        except AssertionError:
            print("CHECK",label,h,r,s,expected,describe(p),flush=True)
            raise
    hit = set().union(*(INDEX[p] for p in touch))
    wet = set().union(*(INDEX[p] for p in area))
    if first:
        n = sum(len(INDEX[p]) for p in touch)
        assert len(hit)==n=={"A":2,"AB":18,"B":16,"BC":32}["".join(sorted(active))]
        thresholds[n] += 1
        margins[n] += n
    if label=="second":
        counts["second_"+("diag" if diag else "axis" if r.l==U else "interior")+
               "_"+str(len(hit))] += 1
        assert len(hit)==sum(len(INDEX[p]) for p in touch)
    for i,(sets,want) in enumerate(((hit|wet,not before),(wet,after))):
        assert bool(sets)==bool(sets & CHOSEN)==want
        if want:
            survivors[i].intersection_update(sets)
    counts["forms"] += 1
    counts["before" if before else "threshold" if first else "after"] += 1
    counts[label] += 1
    if label=="near-right":
        return area
    return touch


def check_ray(h,r,common=None):
    if common is None:
        roots = [I(estimate(h.l,r.l,i)).pad(U>>344) for i in (0,1)]
        for i,z in enumerate(roots):
            bracket(h,r,z,i)
        order = int(roots[1].u<roots[0].l)
        t,w = roots[order],roots[1-order]
        assert t.u<w.l and (r.l!=U or not order) and (r.l!=0 or order)
        low,middle,high = ([(0,1),(-1,1),(-1,0)] if not order else
                           [(1,0),(1,-1),(0,-1)])
    else:
        t = w = common
        low,middle = (0,0),(-1,-1)
    eps = I(U>>209)
    inspect(h,r,t-eps,(1,1),"near-left")
    hits = inspect(h,r,t,low,"first")
    assert hits==inspect(h,r,t+eps,middle,"near-right")
    if common is None:
        inspect(h,r,(t+w).half(),middle,"between")
        inspect(h,r,w,high,"second")
    inspect(h,r,w+(eps if common is None else ONE),(-1,-1),"beyond")
    inspect(h,r,I(U<<32),(-1,-1),"far")


def rational_examples():
    # No root finder, trigonometry, expected contact or threshold lemma.
    bad = []
    for s,r in [(I(21*U//8),ONE),(I(7*U//2),O)]:
        place = unfold(vertices(ONE,s,r))
        wet = set()
        words = []
        for p,trees in INDEX.items():
            result = classify(p,place)
            assert result!="uncertain",describe(p)
            if result=="area":
                wet.update(trees)
                words.append("".join(map(str,p)))
        print("rational s,r:",s.l/U,r.l/U,"wet:",len(wet),sorted(words))
        assert len(wet & CHOSEN)==1
        bad.append(wet)
    assert [len(group) for group in bad]==[2,32] and bad[0].isdisjoint(bad[1])


def run(e):
    h = I(U<<e if e>=0 else U>>(-e))
    r,s = junction(h)
    print("h=2^%d, joint r=%.15g, s=%.15g"%(e,r.l/U,s.l/U),flush=True)
    check_ray(h,r,s)
    for value in (0,U>>70,U//2,U-(U>>70),U,r.l-(U>>60),r.u+(U>>60)):
        assert 0<=value<=U
        check_ray(h,I(value))
    inspect(h,ONE,O,(1,1),"origin")
    for z,q in ((U,U),(U,0),(U,U//2),(2*U,U//2)):
        for eps in (0,U>>80,-(U>>80)):
            inspect(h,I(q),I(z+eps),(1,1),"flat-edge")


if __name__=="__main__":
    rational_examples()
    if sys.argv[1:]==["--pair"]:
        print("PASS")
        sys.exit(0)
    for e in (list(map(int,sys.argv[1:])) or [-16,-6,-1,0,1,2,16]):
        run(e)
    print("Sample:",counts)
    print("First events:",thresholds,"tree incidences:",margins)
    print("Possible single trees:",list(map(len,survivors)))
    assert not any(survivors)
    print("PASS")
