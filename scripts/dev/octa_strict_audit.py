"""Replay strict proof with a second sign kernel. Run as a script without -O."""
from functools import lru_cache
from math import isqrt
from itertools import product, combinations
from pathlib import Path
import csv
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import numpy as np
import octa_high as high
import octa_rim_check as rim
import octa_strict as main

S = 1 << 100

@lru_cache(4096)
def change(size, start, den):
    # Homogenize by u=z/(1+z). Multiply by one linear factor per step.
    cols = []
    for power in range(size):
        row = [1]
        for step in range(size-1):
            a,b = (start,start+1) if step < power else (den,den)
            row = [a*x+b*y for x,y in zip(row+[0],[0]+row)]
        cols.append(row)
    return np.array(cols,dtype=object)

@lru_cache(32768)
def intervals(cell, chart, inv):
    l,j,n,g,b = cell
    # Numerators for A_i and H, after removing chart factors.
    def sample(u,v,w):
        x,y,z = l+u,j+v,g+w
        if chart is None:
            return [((b-z)*n+2*b*q,(b+z)*n) for q in (-x,x,-y,y)]
        assert n==b
        m=n**3
        if chart=='012':
            a,c,h,p,q=x*n*n,x*y*n,x*y*z,(m,y*z*n),(m,z*n*n)
        elif chart=='021':
            a,c,h,p,q=x*n*n,x*y*z,x*y*n,(m,y*n*n),(z*n*n,m)
        elif chart=='201':
            a,c,h,p,q=x*y*n,x*y*z,x*n*n,(y*n*n,m),(y*z*n,m)
        elif chart=='F012':
            a,c,h=(n+7*x)*n*n,y*n*n,y*z*n
            p,q=(a,h),(m,z*n*n)
        else:
            assert chart=='F021'
            a,c,h=(n+7*x)*n*n,y*z*n,y*n*n
            p,q=(a,h),(z*n*n,m)
        return [p,(16*m-a,h),q,(16*m-c,h)]
    den = n*b if chart is None else 4*n**3
    r=isqrt(3*S*S)
    result=[(r,r+1)]
    for pairs in zip(*(sample(*pt) for pt in product((0,1),repeat=3))):
        aa=[(a-h if chart else a) for a,h in pairs]
        heights=[h for a,h in pairs]
        lo,hi=min(aa),max(aa)
        def length(a,h):
            return isqrt((a*a+2*h*h)*S*S)
        if inv:
            small=lo*S+length(lo,min(heights))
            large=hi*S+length(hi,max(heights))+1
            result.append(None if small<=0 else
                          (2*den*S*S//large,2*den*S*S//small+1))
        else:
            result.append((length(max(lo,-hi,0),min(heights))//den,
                           length(max(-lo,hi),max(heights))//den+1))
    return result

def sign(e,cell,bounds=None,*,strict=False,chart=None):
    if not e: return not strict
    l,j,n,g,b=cell
    inv = bounds is main.enclosure if not chart else bounds.inv
    roots=intervals(cell,chart,inv)
    shape=tuple(max(col)+1 for col in zip(*(k for p in e.values() for k in p)))
    total=np.zeros(shape,dtype=object)
    for mask,p in e.items():
        low=upper=S
        for i,pair in enumerate(roots):
            if mask & (1<<i):
                if pair is None: return False
                low=low*pair[0]//S
                upper=upper*pair[1]//S+1
        arr=np.zeros(shape,dtype=object)
        for k,c in p.items(): arr[k]=int(c)
        for axis,(start,den) in enumerate(((l,n),(j,n),(g,b))):
            arr=np.moveaxis(arr,axis,-1) @ change(shape[axis],start,den)
            arr=np.moveaxis(arr,-1,axis)
        total+=np.where(arr<0,arr*upper,arr*low)
    if total.min()<0: return False
    if not strict: return True
    for u,v,w in product((0,1),repeat=3):
        if chart:
            if not ((l+u or chart.startswith('F')) and j+v and g+w): continue
        elif l+u==n or j+v==n or abs(g+w)==b: continue
        if total[-u,-v,-w]<=0: return False
    return True

def paths():
    # Direct enumeration of connected seven-edge subsets, then unique paths.
    edges=[(i,j) for i,j in combinations(range(8),2) if (i^j).bit_count()==1]
    out=Counter()
    for subset in combinations(edges,7):
        for root in range(8):
            seen={root:''}
            stack=[root]
            while stack:
                i=stack.pop()
                for a,b in subset:
                    if i not in (a,b): continue
                    j=a^b^i
                    if j not in seen:
                        seen[j]=seen[i]+str((i^j).bit_length()-1)
                        stack.append(j)
            if len(seen)<8: break
            for j in range(root+1,8): out[root,seen[j],j]+=1
    assert sum(out.values())==384*28 and len(out)==444
    return {p for p in out if set(p[1])==set('012')}

def coverage(regions):
    # Mixed finite difference of the sum of half-open box indicators.
    # Prefix sums recover multiplicities everywhere on this dyadic grid.
    scale=1<<20
    delta=Counter()
    def box(tag,x,y,z,dx,dy,dz,mult):
        for a,b,c in product((0,1),repeat=3):
            delta[tag,x+a*dx,y+b*dy,z+c*dz]+=mult*(-1)**(a+b+c)
    for name,group in regions.items():
        for key in group:
            if name=='rim':
                tag,x,y,z,n=key
                b=n
            else:
                tag=name
                x,y,n,z,b=key
            assert n>0 and b>0 and scale%n==scale%b==0
            u,w=scale//n,scale//b
            box(tag,x*u,y*u,z*w,u,u,w,1)
    for name,width,start,end in [('core',7,-4,-3),('lower',8,-3,-2),
                                 ('band',8,-2,2),('high',8,2,4)]:
        side=width*scale//8
        box(name,0,0,start*scale//4,side,side,(end-start)*scale//4,-1)
    for tag in ('012','021','201','F012','F021'):
        box(tag,0,0,0,scale,scale,scale,-1)
    assert not any(delta.values())

def run(task):
    coverage(task[1])
    main.direct=high.direct=rim.direct=sign
    return main.check(task)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    cases=paths()
    assert len(cases)==384
    tasks={c:{} for c in sorted(cases)}
    count=0
    for name in ['band','high','core','lower','rim']:
        with (Path(__file__).resolve().parents[2]/'Geometry'/f'octa_{name}.csv').open() as f:
            reader=csv.reader(f)
            next(reader)
            for i,p,j,*row in reader:
                if len(set(p))<3: continue
                group=tasks[int(i),p,int(j)].setdefault(name,{})
                prefix=(row.pop(0),) if name=='rim' else ()
                key=prefix+tuple(map(int,row[:-1]))
                assert key not in group
                group[key]=int(row[-1])
                count+=1
    assert all(len(r)==5 for r in tasks.values())
    with ProcessPoolExecutor(7) as pool:
        stats=sum(pool.map(run,tasks.items()),Counter())
    print('PASS',len(cases),count,count+7*(stats['split']+stats['rim_split']),stats)
