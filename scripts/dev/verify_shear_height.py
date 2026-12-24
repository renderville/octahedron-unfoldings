"""Exact certification of edge unfoldings under shear, for all heights."""
import csv
from collections import Counter
from functools import cache
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / '.mathdeps'))
from sympy import ring, ZZ
from verify_shear import catalogue, short

P, x, y = ring("x,y", ZZ)
O, I = P.zero, P.one
F = 2*x*(1-x*x*y*y) - (y-x)*((1+x*x)*(1+y*y)-2*x*y-2*x*x)
G = 3*x-x**3-y*(1+x*x)
assert F == G*(1+y*y)


def face(i):
    s = 1 if short(i) else -1
    return ((O,O), (2*x,O), (x-s*y,I-s*x*y))


def develop(path):
    tri = list(face(path[0]))
    den = I
    for n,(i,j) in enumerate(zip(path,path[1:])):
        k = (i^j).bit_length()-1
        a,b = tri[k-2]
        c,d = tri[k-1]
        z = face(j)
        r,h = z[k-2]
        m,l = z[k-1]
        v,w = z[k]
        u = (m-r)*(v-r)+(l-h)*(w-h)
        q = (m-r)*(w-h)-(l-h)*(v-r)
        if n % 2 == 0:
            q = -q
        e = (m-r)**2+(l-h)**2
        tri = [(e*f,e*g) for f,g in tri]
        tri[k] = (a*e+(c-a)*u-(d-b)*q,b*e+(d-b)*u+(c-a)*q)
        den *= e
        common = den
        for f,g in tri:
            common = common.gcd(f).gcd(g)
        # Preserve sign even when cancelling a common factor.
        if common.evaluate(x,1).evaluate(0,0) < 0:
            common = -common
        den = den.exquo(common)
        tri = [(f.exquo(common),g.exquo(common)) for f,g in tri]
    return tri,den


def tests(path):
    for p in (path,path[::-1]):
        A = face(p[0])
        B,den = develop(p)
        for k in range(3):
            a,b = A[k-2]
            c,d = A[k-1]
            h = (c-a)*(A[k][1]-b)-(d-b)*(A[k][0]-a)
            vals = [(c-a)*(g-den*b)-(d-b)*(f-den*a) for f,g in B]
            yield [-v for v in vals]
            yield [v-h*den for v in vals]


def orbit(p):
    return {tuple(i^s for i in q) for s in (0,2,5,7) for q in (p,p[::-1])}


def name(p):
    return str(p[0])+':'+''.join(str((i^j).bit_length()-1) for i,j in zip(p,p[1:]))


@cache
def convert(n):
    return [[comb(n-i,k-i) if i<=k else 0 for i in range(n+1)] for k in range(n+1)]


def weights(f):
    if not f:
        return [[0]]
    n,m = f.degrees()
    a,b = convert(n),convert(m)
    mat = [[0]*(m+1) for _ in range(n+1)]
    for (i,j),v in f.items():
        for k in range(i,n+1):
            mat[k][j] += int(v)*a[k][i]
    return [[sum(u*v for u,v in zip(row,bb)) for bb in b] for row in mat]


def positive(mat, edges):
    if any(min(row)<0 for row in mat):
        return False
    def supports(n,lo,hi):
        return ([[0]] if lo else []) + ([[n-1]] if hi else []) or [range(n)]
    return all(any(mat[i][j]>0 for i in rows for j in cols)
               for rows in supports(len(mat),*edges[:2])
               for cols in supports(len(mat[0]),*edges[2:]))


def halve(mat):
    n = len(mat)-1
    w = convert(n)
    def half(rows):
        return [[sum(a*b for a,b in zip(col,t)) << (n-k) for col in zip(*rows)] for k,t in enumerate(w)]
    return half(mat),half(mat[::-1])[::-1]


def split(mat):
    for a in halve(mat):
        for b in halve(list(zip(*a))):
            yield list(zip(*b))


def choose(data, edges):
    if positive(data[0],edges):
        return 'out',0
    for k in range(1,37,3):
        if all(positive(m,edges) for m in data[k:k+3]):
            return str((k-1)//3),0
    if len(data)>37:
        for k in range(1,37,3):
            missing = [j for j in range(k,k+3) if not positive(data[j],edges)]
            if all(positive(data[37+2*(j-1)],edges) and positive(data[38+2*(j-1)],edges)
                   for j in missing):
                return str((k-1)//3),sum(1<<(j-k) for j in missing)
    return None


def cover(data, edges, chart, word):
    test = choose(data,edges)
    if test:
        return [(chart,word,*test)]
    if len(word) >= 8:
        raise ArithmeticError((chart,word))
    rows = []
    xl,xh,yl,yh = edges
    for digit,child in enumerate(zip(*(split(m) for m in data))):
        i,j = divmod(digit,2)
        bounds = (xl or i==1,xh or i==0,yl or j==1,yh or j==0)
        rows.extend(cover(child,bounds,chart,word+str(digit)))
    return rows


def change(f,a,b,c,d):
    # Evaluate at (a/b,c/d), clearing positive denominators.
    if not f:
        return O
    n,m = f.degrees()
    return sum((v*a**i*b**(n-i)*c**j*d**(m-j) for (i,j),v in f.items()), O)


def ridge(f):
    # (1-x)*f = q*G + (1-y)*r. The proof uses G >= 0 even at equality.
    q,rem = f.compose(y,I).div(x*x+2*x-1)
    if rem:
        return O,O
    return q,((1-x)*f-q*G).exquo(1-y)


def certify(p):
    polys = [-G]+sum(tests(p),[])
    assert len(polys)==37
    data = [weights(v) for v in polys]
    test = choose(data,(False,False,True,False))
    if test:
        return [('S','',*test)]
    rows = []
    for idx,child in enumerate(zip(*(split(m) for m in data))):
        if idx==1 and name(p) in ('1:0121012','1:02012'):
            child += tuple(weights(change(z,x,2*I,1+y,2*I)) for v in polys[1:] for z in ridge(v))
        edges = [(False,True,True,True),(False,True,True,False),
                 (True,False,True,True),(True,False,True,False)][idx]
        try:
            rows.extend(cover(child,edges,'S',str(idx)))
            continue
        except ArithmeticError:
            if idx not in (0,3):
                raise
        if idx==0:
            # In the lower left quarter, y <= 3*x. The chart includes extra points.
            sub = [weights(3*x*y-I)]+[weights(change(v,x,2*I,3*x*y,2*I)) for v in polys[1:]]
            rows.extend(cover(sub,(False,True,True,True),'L',''))
        else:
            # In the upper right quarter, assign the diagonal to A.
            for chart,a,b in [('A',2-x,2-x*y),('B',2-x*y,2-x)]:
                sub = [weights(change(v,a,2*I,b,2*I)) for v in polys]
                rows.extend(cover(sub,(False,True,False,chart=='A'),chart,''))
    return rows


def main():
    if not __debug__:
        sys.exit('Assertions required')
    paths = catalogue()
    reps = sorted({min(orbit(p)) for p in paths})
    special = (1,0,4,5,7,6,2,3)
    pair = orbit(special).intersection(paths)
    assert sorted(paths[p] for p in pair)==[['014578b'],['02568ab']]
    assert len(reps)==100 and min(orbit(special))==special
    rows = []
    sizes = Counter()
    for p in reps:
        if p==special:
            continue
        leaves = certify(p)
        rows.extend((name(p),*leaf) for leaf in leaves)
        sizes[len(leaves)] += 1
    out = Path(__file__).resolve().parents[2]/'Geometry'/'octa_shear_height.csv'
    with out.open('w',encoding='ascii',newline='') as handle:
        writer = csv.writer(handle,lineterminator='\n')
        writer.writerow(('path','chart','cell','axis','mask'))
        writer.writerows(rows)
    print('PASS',len(reps)-1,'classes,',len(paths)-len(pair),'paths,',len(rows),'leaves')
    print('leaves per class:',sorted(sizes.items()))
    print('charts:',Counter(row[1] for row in rows),'max depth:',max(len(row[2]) for row in rows))
    print('excluded:',sum(row[3]=='out' for row in rows),'ridge:',sum(row[4]!=0 for row in rows))


if __name__ == '__main__':
    main()
