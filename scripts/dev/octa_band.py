"""Exact 3D separation test. Coordinates scaled by 1-d, d=(h-1)/(h+1)."""
import csv
from pathlib import Path
from functools import cache
from math import isqrt
from itertools import product
import numpy as np
from octa_plane import basis
from octa_plane_check import walk,witness
from concurrent.futures import ProcessPoolExecutor
from collections import Counter

class P(dict):
    # Exponents t,v,d
    def __add__(a,b):
        c=P(a)
        for i,x in b.items():
            c[i]=c.get(i,0)+x
            if not c[i]: del c[i]
        return c
    def __neg__(a): return P({k:-x for k,x in a.items()})
    def __sub__(a,b): return a+-b
    def __mul__(a,b):
        c=P()
        for (i,j,k),x in a.items():
            for (l,m,n),y in b.items():
                u=i+l,j+m,k+n
                c[u]=c.get(u,0)+x*y
        return P({i:x for i,x in c.items() if x})

O=P({(0,0,0):1})
t,v,d=[P({key:1}) for key in [(1,0,0),(0,1,0),(0,0,1)]]
r=O-d
H=O+d
X,Y=t+v,t-v
D=[O+O+O]+[(r-z-z)*(r-z-z)+(O+O)*H*H for z in (t,-t,v,-v)]
class E(dict):
    def __add__(a,b):
        c=E(a)
        for k,p in b.items():
            c[k]=c.get(k,P())+p
            if not c[k]: del c[k]
        return c
    def __neg__(a): return E({k:-p for k,p in a.items()})
    def __sub__(a,b): return a+-b
    def __mul__(a,b):
        c=E()
        for i,p in a.items():
            for j,q in b.items():
                z=p*q
                for k,w in enumerate(D):
                    if i&j&(1<<k): z=z*w
                c=c+E({i^j:z})
        return c

one=E({0:O})
two=one+one
base=E({0:r*r+r*r})
def edge(i,k):
    if i>=4 or k==2: return base
    z=Y if k==0 else X
    if i&(1<<(1-k)): z=-z
    return E({0:X*X+Y*Y+H*H+r*r-(r+r)*z})

def area(i):
    return E({(2,16,8,4)[i]:r}) if i<4 else E({1:r*r})

def lines(i,path):
    # Scale all planar coordinates by twice the equator edge length.
    root=[(E(),E()),(two*base,E()),(edge(i,1)+base-edge(i,0),two*area(i))]
    tri,w=root,one
    for n,s in enumerate(path):
        k=int(s)
        i^=1<<k
        l,m=(k+1)%3,(k+2)%3
        den=edge(i,k)
        a=den+edge(i,m)-edge(i,l)
        b=two*area(i)
        if not n%2: b=-b
        x,y=tri[l]
        u,z=tri[m][0]-x,tri[m][1]-y
        tri=[(two*den*f,two*den*g) for f,g in tri]
        tri[k]=(tri[l][0]+a*u-b*z,tri[l][1]+a*z+b*u)
        w=two*den*w
    for k in range(3):
        x,y=root[k]
        a,b=root[k-2][0]-x,root[k-2][1]-y
        def cross(u,z): return a*(z-w*y)-b*(u-w*x)
        top=cross(*(w*q for q in root[k-1]))
        row=[cross(*q) for q in tri]
        yield [-q for q in row]
        yield [q-top for q in row]

@cache
def matrix(m,l,n):
    return np.array(basis(m,l,n),dtype=object)

@cache
def bound(mask,l,j,n,g,b):
    # d in [g/b,(g+1)/b]
    L=n*b
    low=high=1
    for k in range(5):
        if not mask&(1<<k): continue
        if not k:
            low*=3*L*L
            high*=3*L*L
        else:
            a=l if k<3 else j
            c=2*b*(-1 if k%2 else 1)
            u=(b-g-1)*n+c*a+min(c,0)
            w=(b-g)*n+c*a+max(c,0)
            low*=2*((b+g)*n)**2+(0 if u<=0<=w else min(u*u,w*w))
            high*=2*((b+g+1)*n)**2+max(u*u,w*w)
    scale=L**mask.bit_count()
    return isqrt(low<<96)//scale,isqrt(high<<96)//scale+1

def direct(e,cell,bounds=bound,*,strict=False,chart=None):
    if not e: return not strict
    l,j,n,g,b=cell
    shape=tuple(max(a)+1 for a in zip(*(k for p in e.values() for k in p)))
    total=0
    for mask,p in e.items():
        A=np.zeros(shape,dtype=object)
        for k,x in p.items(): A[k]=x
        for m,(a,c) in zip(shape,[(l,n),(j,n),(g,b)]):
            if m!=1: A=(matrix(m-1,a,c)@A.reshape(m,-1)).reshape(A.shape)
            A=A.transpose(1,2,0)
        lo,hi=bounds(mask,*cell)
        total=total+np.minimum(A*lo,A*hi)
    floor=total.min()
    if floor or not strict: return floor>=0
    # A positive corner weight suffices at each admissible point.
    if chart:
        ends=((l==0 and not chart.startswith('F'),False),(j==0,False),(g==0,False))
    else:
        ends=((False,l+1==n),(False,j+1==n),(g==-b,g+1==b))
    # Excluding the left endpoint retains the right coefficient and vice versa.
    indices=[(-1,) if left else (0,) if right else (0,-1) for left,right in ends]
    return all(total[idx]>0 for idx in product(*indices))

def corner(e):
    out=E()
    for mask,p in e.items():
        a=(mask&11).bit_count()
        b=(mask&20).bit_count()
        for _ in range((mask&10).bit_count()): p=p*H
        if a>=2: p=p*D[0]
        if b==2: p=p*D[2]
        q=P()
        for (_,_,k),x in p.items(): q=q+P({(0,0,k):x})
        out=out+E({a%2+2*(b%2):q})
    return not out

def down(e,axis):
    def diff(p):
        a=[0,0,0]
        a[axis]=1
        return P({tuple(x-y for x,y in zip(k,a)):k[axis]*c for k,c in p.items() if k[axis]})
    affected=range(1,5) if axis==2 else (1+2*axis,2+2*axis)
    bits=[i for i in affected if any(mask&(1<<i) for mask in e)]
    out=E()
    for mask,p in e.items():
        q=(O+O)*diff(p)
        for i in bits: q=q*D[i]
        for i in bits:
            if mask&(1<<i):
                z=p*diff(D[i])
                for j in bits:
                    if i!=j: z=z*D[j]
                q=q+z
        out=out+E({mask:-q})
    return out

def positive(e,cell):
    if direct(e,cell): return True
    l,j,n,g,b=cell
    return l==j==n-1 and n>=8 and corner(e) and all(direct(down(e,k),cell) for k in range(2))

def reduce_scale(e):
    # Synthetic division by 1-d, common to every radical coefficient.
    while e:
        q=E()
        for mask,p in e.items():
            s=P()
            for (i,j,k),x in p.items():
                for a in range(k):
                    key=i,j,a
                    s[key]=s.get(key,0)-x
            s=P({k:x for k,x in s.items() if x})
            if s*r!=p: return e
            q[mask]=s
        e=q
    return e

def prove(case,b0):
    i,p,j=case
    rows=[]
    @cache
    def choices(reverse):
        return list(lines(j,p[::-1])) if reverse else list(lines(i,p))
    @cache
    def option(k):
        return [reduce_scale(e) for e in choices(k>=6)[k%6]]
    def cover(l,a,n,g,b):
        cell=l,a,n,g,b
        mid=(g+.5)/b
        def score(k):
            f,path=(i,p) if k<6 else (j,p[::-1])
            return witness(f,path,k%6,(l+.5)/n/(1-mid),(a+.5)/n/(1-mid),(1+mid)/(1-mid))
        for k in sorted(range(12),key=score,reverse=True):
            if score(k)<-1e-8: break
            if all(positive(e,cell) for e in option(k)):
                rows.append((i,p,j,*cell,k))
                return
        if b<2*n and b<512:
            for w in range(2): cover(l,a,n,g*2+w,b*2)
        elif n<256:
            for u,w in product(range(2),repeat=2): cover(2*l+u,2*a+w,n*2,g,b)
        else:
            raise ValueError(case,cell)
    for g in (-1,0): cover(0,0,1,g,b0)
    return rows

def main(b0):
    paths=sorted(p for i in range(8) for p in walk(i,i,{i},''))
    assert len(paths)==444
    rows=[]
    from concurrent.futures import as_completed
    with ProcessPoolExecutor(7) as pool:
        tasks=[pool.submit(prove,c,b0) for c in paths]
        for idx,f in enumerate(as_completed(tasks)):
            if f.exception(): print(f.exception(),flush=True)
            else: rows.extend(f.result())
            if idx%25==0: print(idx,len(rows),flush=True)
    if any(f.exception() for f in tasks): raise SystemExit('Incomplete coverage')
    print(len(rows),Counter(row[7] for row in rows))
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_band.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('start path end t_index v_index denominator d_index d_denominator line'.split())
        writer.writerows(sorted(rows))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=int,choices=[2,3],default=2)
    main(parser.parse_args().base)
