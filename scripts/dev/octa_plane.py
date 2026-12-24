"""Exact check for h=1. Use x=t+v, y=t-v in the unit square."""
from octa import trees
from octa_diag import add, mul
from itertools import combinations, product, zip_longest
from math import isqrt,comb
from functools import cache,lru_cache
from pathlib import Path
import csv

# Rows in ascending powers of v, each row in ascending powers of t.
def trim(a):
    while a and not a[-1]: a.pop()
    return tuple(a)
def plus(a,b):
    return trim([add(i,j) for i,j in zip_longest(a,b,fillvalue=())])
def times(a,b):
    if not a or not b: return ()
    c=[()]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: c[i+j]=add(c[i+j],mul(x,y))
    return tuple(c)

D=(((3,),), ((3,-4,4),), ((3,4,4),), ((3,),(-4,),(4,)), ((3,),(4,),(4,)))
class E(dict):
    def __add__(a,b):
        c=E(a)
        for k,v in b.items():
            c[k]=plus(c.get(k,()),v)
            if not c[k]: del c[k]
        return c
    def __neg__(a):
        return E({k:tuple(tuple(-x for x in row) for row in v) for k,v in a.items()})
    def __sub__(a,b): return a+-b
    def __mul__(a,b):
        c=E()
        for i,x in a.items():
            for j,y in b.items():
                z=times(x,y)
                for k,d in enumerate(D):
                    if i&j&(1<<k): z=times(z,d)
                c=c+E({i^j:z})
        return c
    def key(a): return tuple(sorted(a.items()))

one=E({0:((1,),)})
two=one+one
four=two*two
def area(i):
    return E({(2,16,8,4,1,1,1,1)[i]:((1,),)})
def edge(i,k): # squared length opposite corner k
    if i>=4 or k==2: return two
    a=2 if i&(1<<(1-k)) else -2
    return E({0:((2,a,2),(a if k else -a,),(2,))})

@cache
def face(i,p):
    if not p:
        tri=((E(),E()),(four,E()),(edge(i,1)+two-edge(i,0),two*area(i)))
        w=one
    else:
        prev,w,i=face(i,p[:-1])
        k=p[-1]
        i^=1<<k
        l,m=(k+1)%3,(k+2)%3
        d=edge(i,k)
        a=d+edge(i,m)-edge(i,l)
        b=two*area(i)
        if len(p)%2: b=-b
        x,y=prev[l]
        u,v=prev[m][0]-x,prev[m][1]-y
        tri=[(two*d*r,two*d*s) for r,s in prev]
        tri[k]=(two*d*x+a*u-b*v,two*d*y+a*v+b*u)
        w=two*d*w
    scale=w*w*four*two
    for k in range(3):
        x,y=(r-s for r,s in zip(tri[k-2],tri[k-1]))
        assert x*x+y*y==scale*edge(i,k)
    (x,y),(a,b),(u,v)=tri
    assert (a-x)*(v-y)-(b-y)*(u-x)==scale*area(i)*(-one if len(p)%2 else one)
    return tuple(tri),w,i

def lines(i,p):
    tri,w,_=face(i,p)
    root=face(i,())[0]
    for k in range(3):
        x,y=root[k]
        a,b=root[k-2][0]-x,root[k-2][1]-y
        def cross(u,v): return a*(v-w*y)-b*(u-w*x)
        z=cross(*(w*q for q in root[k-1]))
        row=[cross(*q) for q in tri]
        yield tuple((-q).key() for q in row)
        yield tuple((q-z).key() for q in row)

# Unit grid cell [l/n,(l+1)/n] x [r/n,(r+1)/n].
@cache
def basis(m,l,n):
    return [[sum(comb(j,s)*l**(j-s)*(l+1)**s*comb(m-j,k-s)
                 for s in range(max(0,k-m+j),min(k,j)+1))*n**(m-j)
             for j in range(m+1)] for k in range(m+1)]
def transform(p,M,N,l,r,n):
    a=[[sum(x*y for x,y in zip(row,col)) for col in basis(M,l,n)] for row in p]
    return [sum(x*y for x,y in zip(row,col)) for col in zip(*a) for row in basis(N,r,n)]

@cache
def bounds(mask,l,r,n):
    lo=hi=1
    for k in range(5):
        if not mask&(1<<k): continue
        if k==0:
            lo*=3*n*n
            hi*=3*n*n
        else:
            z=l if k<3 else r
            a,b=[n+(-2 if k%2 else 2)*i for i in (z,z+1)]
            lo*=2*n*n+(0 if a*b<=0 else min(a*a,b*b))
            hi*=2*n*n+max(a*a,b*b)
    d=n**mask.bit_count()
    return isqrt(lo<<96)//d,isqrt(hi<<96)//d+1

def direct(key,l,r,n):
    if not key: return True
    M=max(len(row) for _,p in key for row in p)-1
    N=max(len(p) for _,p in key)-1
    low=[0]*((M+1)*(N+1))
    for mask,p in key:
        a,b=bounds(mask,l,r,n)
        for j,c in enumerate(transform(p,M,N,l,r,n)):
            low[j]+=c*(a if c>=0 else b)
    return min(low)>=0

@cache
def corner(key):
    groups={}
    for mask,p in key:
        a=(mask&11).bit_count()
        b=(mask&20).bit_count()
        k=a%2+2*(b%2)
        groups[k]=groups.get(k,0)+sum(map(sum,p))*3**(a//2)*11**(b//2)
    return not any(groups.values())

@cache
def downhill(key,axis):
    def diff(p):
        if axis:
            return trim([tuple(j*x for x in row) for j,row in enumerate(p) if j])
        return trim([tuple(j*x for j,x in enumerate(row) if j) for row in p])
    bits=[i for i in (1+2*axis,2+2*axis) if any(k&(1<<i) for k,p in key)]
    out=E()
    for k,p in key:
        a=times(((2,),),diff(p))
        for i in bits: a=times(a,D[i])
        for i in bits:
            if k&(1<<i):
                b=times(p,diff(D[i]))
                for j in bits:
                    if j!=i: b=times(b,D[j])
                a=plus(a,b)
        if a: out[k]=a
    return (-out).key()

@lru_cache(50000)
def pos(key,l,r,n,depth=0):
    if not key or direct(key,l,r,n): return True
    if not depth and n>=4 and l==r==n-1 and corner(key) and all(direct(downhill(key,h),l,r,n) for h in (0,1)):
        return True
    if not key[-1][0] or depth>=2: return False
    bit=key[-1][0].bit_length()-1
    mask=1<<bit
    a=E({k:v for k,v in key if k<mask})
    b=E({k-mask:v for k,v in key if k>=mask})
    def ok(x): return pos(x.key(),l,r,n,depth+1)
    if ok(a):
        return ok(b) or ok(a*a-b*b*E({0:D[bit]}))
    return ok(b) and ok(b*b*E({0:D[bit]})-a*a)

def cases():
    for _,ps in trees:
        for i,j in combinations(range(8),2):
            a,b=ps[i],ps[j]
            while a and b and a[0]==b[0]: a,b=a[1:],b[1:]
            p=a[::-1]+b
            assert face(i,p)[2]==j
            yield i,p,j

def prove(i,p,j):
    rows=list(lines(i,p))+list(lines(j,p[::-1]))
    def cover(l,r,n):
        for k,row in enumerate(rows):
            if all(pos(q,l,r,n) for q in row):
                yield i,''.join(map(str,p)),j,l,r,n,k
                return
        if n>=256: raise ValueError(i,p,j,l,r,n)
        for a,b in product((0,1),repeat=2):
            yield from cover(2*l+a,2*r+b,2*n)
    return list(cover(0,0,1))

if __name__=='__main__':
    paths=sorted(set(cases()))
    assert len(paths)==444
    cert=[]
    for idx,case in enumerate(paths):
        cert.extend(prove(*case))
        if idx%50==0: print(idx,len(cert),flush=True)
    print(len(cert),max(row[-2] for row in cert))
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_plane.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['start','path','end','t_index','v_index','denominator','line'])
        writer.writerows(cert)
