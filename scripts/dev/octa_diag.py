"""Exact separation along three rays, including the limiting mesh."""
from octa import trees
from itertools import combinations
from functools import cache
from math import comb
from pathlib import Path
import csv

# Dense ascending integer coefficients
def add(a,b):
    if len(a)<len(b): a,b=b,a
    c=[x+y for x,y in zip(a,b)]+list(a[len(b):])
    while c and not c[-1]: c.pop()
    return tuple(c)
def mul(a,b):
    if not a or not b: return ()
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[i+j]+=x*y
    return tuple(c)

D=((3,), (3,-4,4), (3,4,4), (3,-2,1), (3,2,1))
# Sparse in the basis of products of square roots
class E(dict):
    def __add__(a,b):
        c=E(a)
        for k,v in b.items():
            c[k]=add(c.get(k,()),v)
            if not c[k]: del c[k]
        return c
    def __neg__(a): return E({k:tuple(-x for x in v) for k,v in a.items()})
    def __sub__(a,b): return a+-b
    def __mul__(a,b):
        c=E()
        for i,x in a.items():
            for j,y in b.items():
                z=mul(x,y)
                for k,d in enumerate(D):
                    if i&j&(1<<k): z=mul(z,d)
                c=c+E({i^j:z})
        return c
    def key(a): return tuple(sorted(a.items()))

one=E({0:(1,)})
two=one+one
# Doubled 3D coordinates. The original apex is (direction*t/2,1).
direction=(2,2)
four=two*two
base=two*four
def area(i):
    slope=0 if i>=4 else sum(-u if i&(1<<k) else u for k,u in enumerate(direction))
    return E({{4:2,0:1,-4:4,2:8,-2:16}[slope]:(4,)})
def dist(i,l,m):
    if i>=4 or max(l,m)<2: return base
    k=min(l,m)
    return E({0:(8,(4 if i&(1<<k) else -4)*direction[k],sum(x*x for x in direction))})

def checked(t,w,i,path):
    for k,l in combinations(range(3),2):
        x,y=(a-b for a,b in zip(t[k],t[l]))
        assert x*x+y*y==w*w*four*base*dist(i,k,l)
    (x,y),(a,b),(u,v)=t
    cross=(a-x)*(v-y)-(b-y)*(u-x)
    assert cross==w*w*four*base*area(i)*(-one if len(path)%2 else one)
    return t,w,i

@cache
def unfold(start,path):
    if not path:
        u=dist(start,0,2)+base-dist(start,1,2)
        return checked(((E(),E()),(two*base,E()),(u,two*area(start))),one,start,path)
    t,w,i=unfold(start,path[:-1])
    k=path[-1]
    i^=1<<k
    l,m=(k+1)%3,(k+2)%3
    d=dist(i,l,m)
    u=dist(i,k,l)+d-dist(i,k,m)
    v=two*area(i)
    if len(path)%2: v=-v
    x,y=t[l]
    a,b=t[m][0]-x,t[m][1]-y
    out=[(two*d*r,two*d*s) for r,s in t]
    out[k]=(two*d*x+a*u-b*v,two*d*y+b*u+a*v)
    return checked(tuple(out),two*d*w,i,path)

def lines(i,path):
    t,w,_=unfold(i,path)
    s=unfold(i,())[0]
    for k in range(3):
        x,y=s[k]
        a,b=s[k-2][0]-x,s[k-2][1]-y
        def cross(u,v): return a*(v-w*y)-b*(u-w*x)
        z=cross(*(w*q for q in s[k-1]))
        row=[cross(*p) for p in t]
        yield tuple((-q).key() for q in row)
        yield tuple((q-z).key() for q in row)

@cache
def polypos(p,l,r,n):
    # (1+s)^degree * n^degree * p((l+r*s)/(n+n*s))
    m=len(p)-1
    if l==0 and r==n:
        return all(sum(p[j]*comb(m-j,k-j) for j in range(k+1))>=0 for k in range(m+1))
    c=(p[-1],)
    for j in range(1,m+1):
        c=add(mul(c,(l,r)),tuple(p[m-j]*n**j*comb(j,k) for k in range(j+1)))
    return all(x>=0 for x in c)

@cache
def pos(key,l,r,n):
    if not key: return True
    bit=key[-1][0].bit_length()
    if not bit: return polypos(key[0][1],l,r,n)
    mask=1<<(bit-1)
    a=E({k:v for k,v in key if k<mask})
    b=E({k-mask:v for k,v in key if k>=mask})
    def ok(x): return pos(x.key(),l,r,n)
    # a + b sqrt(D) >= 0
    if ok(a):
        return ok(b) or ok(a*a-b*b*E({0:D[bit-1]}))
    return ok(b) and ok(b*b*E({0:D[bit-1]})-a*a)

def paths():
    for _,ps in trees:
        for i,j in combinations(range(8),2):
            a,b=ps[i],ps[j]
            while a and b and a[0]==b[0]: a,b=a[1:],b[1:]
            p=a[::-1]+b
            assert unfold(i,p)[2]==j
            yield i,p,j

def prove(i,p,j):
    rows=list(lines(i,p))+list(lines(j,p[::-1]))
    def cover(l,r,n):
        for k,row in enumerate(rows):
            if all(pos(q,l,r,n) for q in row):
                yield i,''.join(map(str,p)),j,l,r,n,k
                return
        if n>=4096: raise ValueError(i,p,j,l,r,n)
        yield from cover(2*l,l+r,2*n)
        yield from cover(l+r,2*r,2*n)
    return list(cover(0,1,1))

def run(label):
    unfold.cache_clear()
    pos.cache_clear()
    polypos.cache_clear()
    cases=sorted(set(paths()))
    print(label,len(cases),flush=True)
    cert=[row for case in cases for row in prove(*case)]
    print(len(cert),max(row[-2] for row in cert))
    with (Path(__file__).resolve().parents[2]/'Geometry'/f'octa_{label}.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['start','path','end','left','right','denominator','line'])
        writer.writerows(cert)

if __name__=='__main__':
    run('diag')
    direction=(4,0)
    run('side')
    direction=(3,1)
    run('oblique')
