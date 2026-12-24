"""Independent integer-only verifier for Geometry/octa_shear_height.csv."""
from collections import Counter, defaultdict
import csv
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
import sys


class Poly(dict):
    """Sparse polynomials in two variables, with integer coefficients."""
    def __add__(self,b):
        a = Poly(self)
        for k,v in b.items():
            a[k] = a.get(k,0)+v
            if not a[k]:
                del a[k]
        return a

    def __neg__(self):
        return -1*self

    def __sub__(self,b):
        return self+(-b)

    def __rmul__(self,c):
        return Poly((k,c*v) for k,v in self.items()) if c else Poly()

    def __mul__(self,b):
        a = defaultdict(int)
        for (i,j),v in self.items():
            for (s,t),w in b.items():
                a[i+s,j+t] += v*w
        return Poly((k,v) for k,v in a.items() if v)

    def divide(self,b):
        a = self
        out = Poly()
        i,j = max(b)
        while a:
            s,t = max(a)
            u,r = divmod(a[s,t],b[i,j])
            assert s>=i and t>=j and not r
            term = Poly({(s-i,t-j):u})
            a = a-term*b
            out = out+term
        return out


one = Poly({(0,0):1})
x,y = Poly({(1,0):1}),Poly({(0,1):1})
G = 3*x-x*x*x-(one+x*x)*y


def routes():
    # Every simple path in the cube extends to a spanning tree.
    def walk(p):
        if len(p)>1 and p[0]<p[-1]:
            yield p
        for b in (1,2,4):
            q = p[-1]^b
            if q not in p:
                yield from walk(p+(q,))
    paths = [p for i in range(8) for p in walk((i,))]
    assert len(paths)==444
    hard = {p for p in paths if all(any((i^p[0])&b for i in p) for b in (1,2,4))}
    assert len(hard)==384
    for p in [(1,0,4,5,7,6,2,3),(4,5,1,0,2,3,7,6)]:
        hard.remove(p)
    def label(p):
        return str(p[0])+':'+''.join({1:'0',2:'1',4:'2'}[a^b] for a,b in zip(p,p[1:]))
    reps = {}
    for p in hard:
        q = min(tuple(i^mask for i in z) for mask in (0,2,5,7) for z in (p,p[::-1]))
        reps[label(q)] = q
    assert len(reps)==99
    return reps


def metric(i):
    # Squared side lengths opposite vertices X,Y,P, and unsigned double area.
    s = 1 if i in (0,2,5,7) else -1
    sides = ((one+x*x)*(one+y*y),(one+x*x)*(one+y*y)-4*s*x*y,4*x*x)
    area = 2*x*(one-s*x*y)
    a,b,c = sides
    assert 4*a*b-(a+b-c)*(a+b-c)==4*area*area
    return sides,area


def projection(i,k):
    a,h = metric(i)
    l,r = (k+1)%3,(k+2)%3
    dot = (a[k]+a[r]-a[l]).divide(2*one)
    return a[k],dot,h


@cache
def tests(path,axis):
    # Along and normal projections relative to a single root edge.
    assert 0<=axis<12
    if axis>=6:
        path = path[::-1]
    k = axis%6//2
    base,dot,top = projection(path[0],k)
    along,normal = [Poly()]*3,[Poly()]*3
    along[(k+2)%3],along[k],normal[k] = base,dot,top
    for n,(i,j) in enumerate(zip(path,path[1:]),1):
        k = {1:0,2:1,4:2}[i^j]
        l,r = (k+1)%3,(k+2)%3
        e,u,v = projection(j,k)
        assert e==metric(i)[0][k]
        v = (-1)**n*v
        dx,dy = along[r]-along[l],normal[r]-normal[l]
        along = [a*e for a in along]
        normal = [a*e for a in normal]
        along[k] = along[l]+u*dx-v*dy
        normal[k] = normal[l]+v*dx+u*dy
        top = top*e
    return [z-top if axis%2 else -z for z in normal]


def substitute(p,a,b,d):
    # Simultaneous substitution (a/d,b/d) with common multiplier d**degree.
    n = max((i+j for i,j in p),default=0)
    ap,bp = [one],[one]
    for _ in range(n):
        ap.append(ap[-1]*a)
        bp.append(bp[-1]*b)
    return sum(((c*d**(n-i-j))*(ap[i]*bp[j]) for (i,j),c in p.items()),Poly())


def auxiliary(f):
    # Unlike the generator, we keep raw denominators throughout development.
    # Remove positive factors by exact division before using the boundary identity.
    for b in (x,one+x*x,one+y*y,metric(0)[0][1],metric(1)[0][1]):
        while f:
            try:
                f = f.divide(b)
            except AssertionError:
                break
    q = substitute(f,x,one,1).divide(x*x+2*x-one)
    r = ((one-x)*f-q*G).divide(one-y)
    return q,r


@cache
def basis(n,l,d):
    # Coefficients of (l+(l+1)z)^i * (d+dz)^(n-i).
    return [[sum(comb(i,h)*l**(i-h)*(l+1)**h*comb(n-i,k-h)*d**(n-i)
                 for h in range(max(0,k+i-n),min(i,k)+1))
             for k in range(n+1)] for i in range(n+1)]


def positive(f,word,chart):
    u=v=0
    for c in word:
        a,b = divmod(int(c),2)
        u,v = 2*u+a,2*v+b
    d = 2**len(word)
    if not f:
        return False
    m,n = map(max,zip(*f))
    A,B = basis(m,u,d),basis(n,v,d)
    mid = [[0]*(n+1) for _ in range(m+1)]
    for (i,j),c in f.items():
        for k,z in enumerate(A[i]):
            mid[k][j] += z*c
    coeffs = [[sum(row[j]*B[j][l] for j in range(n+1)) for l in range(n+1)]
              for row in mid]
    if any(min(row)<0 for row in coeffs):
        return False
    # Check interior, each included edge and each included corner.
    rows,cols = [range(m+1)],[range(n+1)]
    if u>0:
        rows.append([0])
    if u+1<d or chart!='S':
        rows.append([m])
    if v>0 or chart in ('S','L'):
        cols.append([0])
    if v+1<d or chart in ('A','L'):
        cols.append([n])
    return all(any(coeffs[i][j]>0 for i,j in product(a,b)) for a,b in product(rows,cols))


def complete(words):
    # A prefix-free quadtree of total area one covers the whole square.
    assert words and all(set(w)<=set('0123') for w in words)
    assert len(set(words))==len(words)
    ordered = sorted(words)
    assert all(not b.startswith(a) for a,b in zip(ordered,ordered[1:]))
    depth = max(map(len,words))
    assert sum(4**(depth-len(w)) for w in words)==4**depth


def check(rows):
    reps = routes()
    bypath = defaultdict(lambda:defaultdict(list))
    counts = Counter()
    charts = {'A':(2*one-x,2*one-x*y),'B':(2*one-x*y,2*one-x),'L':(x,3*x*y)}
    for label,chart,word,axis,mask in rows:
        assert chart in ('S','A','B','L') and label in reps
        bypath[label][chart].append(word)
        mask = int(mask)
        assert 0<=mask<8
        if axis=='out':
            assert not mask
            fs = [3*x*y-one if chart=='L' else -G]
        else:
            assert not mask or chart=='S'
            fs = []
            for k,f in enumerate(tests(reps[label],int(axis))):
                fs.extend(auxiliary(f) if mask&(1<<k) else [f])
        if chart!='S' and not (axis=='out' and chart=='L'):
            fs = [substitute(f,*charts[chart],2) for f in fs]
        for i,f in enumerate(fs):
            assert positive(f,word,chart),(label,chart,word,axis,mask,i)
        counts['signs'] += len(fs)
        counts['leaves'] += 1
    assert bypath.keys()==reps.keys()
    for group in bypath.values():
        assert ('A' in group)==('B' in group)
        main = group['S'].copy()
        for c,words in group.items():
            if c!='S':
                complete(words)
                if c!='B':
                    main.append('0' if c=='L' else '3')
        complete(main)
    return counts


if __name__=='__main__':
    if not __debug__:
        sys.exit('Assertions required')
    path = Path(__file__).resolve().parents[2]/'Geometry'/'octa_shear_height.csv'
    with path.open(encoding='ascii',newline='') as stream:
        reader = csv.reader(stream)
        assert next(reader)==['path','chart','cell','axis','mask']
        print('PASS 382 paths, 99 classes',check(reader))
