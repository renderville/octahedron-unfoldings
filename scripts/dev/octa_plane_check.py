"""Independent cube path enumeration, exact cell coverage and numerical witness checks."""
import csv
from collections import defaultdict,Counter
from itertools import product
from pathlib import Path
from math import dist,sqrt

def walk(start,i,visited,path):
    if i>start: yield start,path,i
    for k in range(3):
        j=i^(1<<k)
        if j not in visited:
            yield from walk(start,j,visited|{j},path+str(k))

def witness(i,path,k,t,v,height=1):
    def xyz(i):
        return [(-1 if i&1 else 1,0,0),(0,-1 if i&2 else 1,0),
                (0,0,-1) if i&4 else (t+v,t-v,height)]
    def apex(a,b,ia,ib,ic,sign):
        u=(b-a)/abs(b-a)
        x=(dist(ia,ic)**2+abs(b-a)**2-dist(ib,ic)**2)/(2*abs(b-a))
        return a+u*complex(x,sign*sqrt(dist(ia,ic)**2-x*x))
    def side(a,b,c):
        return ((c-a)/(b-a)).imag*abs(b-a)
    p=xyz(i)
    root=[0j,sqrt(2)+0j,apex(0j,sqrt(2)+0j,*p,1)]
    tri=root.copy()
    for digit in path:
        c=int(digit)
        i^=1<<c
        p=xyz(i)
        a,b=sorted({0,1,2}-{c})
        sign=-1 if side(tri[a],tri[b],tri[c])>0 else 1
        tri[c]=apex(tri[a],tri[b],p[a],p[b],p[c],sign)
    a,b,c=root[k//2:]+root[:k//2]
    h=side(a,b,c)
    return min(side(a,b,z)-h if k%2 else -side(a,b,z) for z in tri)

if __name__=='__main__':
    paths={p for i in range(8) for p in walk(i,i,{i},'')}
    cells=defaultdict(set)
    stats=Counter()
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_plane.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    N=max(int(r['denominator']) for r in rows)
    worst=1e9
    for row in rows:
        i,j,l,r,n,k=[int(row[a]) for a in ('start','end','t_index','v_index','denominator','line')]
        path=row['path']
        key=i,path,j
        assert key in paths and 0<=l<n and 0<=r<n and N%n==0 and 0<=k<12
        scale=N//n
        for a,b in product(range(scale),repeat=2):
            cell=l*scale+a,r*scale+b
            assert cell not in cells[key]
            cells[key].add(cell)
        stats[key]+=1
        if k>=6: i,path,k=j,path[::-1],k-6
        for a,b in product((0,.5,1),repeat=2):
            margin=witness(i,path,k,(l+a)/n,(r+b)/n)
            assert margin>=-1e-10,(row,a,b,margin)
            worst=min(worst,margin)
    assert paths==set(cells) and all(len(s)==N*N for s in cells.values())
    print(len(paths),len(rows),Counter(stats.values()),9*len(rows),worst)
