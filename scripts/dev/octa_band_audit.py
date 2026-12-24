"""Compare exact side polynomials with a complex-coordinate development."""
from concurrent.futures import ProcessPoolExecutor
from octa_band import E,O,X,Y,r,lines,walk,one,reduce_scale,positive
from pathlib import Path
from collections import defaultdict
import csv

def sub(a,b):
    return a[0]-b[0],a[1]-b[1]

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def mul(a,b):
    x,y=a
    u,v=b
    return x*u-y*v,x*v+y*u

def scale(c,a):
    return c*a[0],c*a[1]

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]

def local(i,odd):
    # Multiply lengths by sqrt(2), so the equator edge is 2r.
    if i&4:
        along,alt=E({0:r}),E({1:r})
    else:
        x=-X if i&1 else X
        y=-Y if i&2 else Y
        along=E({0:r-x+y})
        alt=E({(2,16,8,4)[i]:O})
    return [(E(),E()),(E({0:r+r}),E()),(along,-alt if odd else alt)]

def reconstructed(case):
    start,path=case
    i=start
    root=tri=local(i,False)
    w=one
    for step,s in enumerate(path,1):
        k=int(s)
        i^=1<<k
        ref=local(i,step%2)
        a,b=sorted({0,1,2}-{k})
        x,y=sub(ref[b],ref[a])
        norm=x*x+y*y
        ratio=mul(sub(ref[k],ref[a]),(x,-y))
        delta=mul(sub(tri[b],tri[a]),ratio)
        tri=[scale(norm,z) for z in tri]
        tri[k]=add(tri[a],delta)
        w=w*norm
    # The main construction uses an additional factor 2r in both axes.
    factor=E({0:(r+r)*(r+r)})
    result=[]
    for index,row in enumerate(lines(start,path)):
        result.append([])
        k=index//2
        direction=sub(root[(k+1)%3],root[k])
        origin=scale(w,root[(k+2)%3] if index%2 else root[k])
        for z,actual in zip(tri,row,strict=True):
            expected=factor*cross(direction,sub(z,origin))
            if not index%2: expected=-expected
            if expected!=actual: raise ArithmeticError(case,index)
            result[-1].append(expected)
    return result

def audit(task):
    case,tests=task
    checked=0
    for index,row in enumerate(reconstructed(case)):
        if index in tests:
            for expected in row:
                reduced=reduce_scale(expected)
                for cell in tests[index]:
                    if not positive(reduced,cell): raise ArithmeticError(case,index,cell)
                    checked+=1
    return checked

if __name__=='__main__':
    cases=[case for i in range(8) for a,p,b in walk(i,i,{i},'')
           for case in ((a,p),(b,p[::-1]))]
    assert len(set(cases))==len(cases)==888
    tests={c:defaultdict(list) for c in cases}
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_band.csv').open(newline='') as f:
        rows=list(csv.reader(f))[1:]
    for i,p,j,*nums in rows:
        *cell,k=map(int,nums)
        assert 0<=k<12
        key=(int(i),p) if k<6 else (int(j),p[::-1])
        tests[key][k%6].append(tuple(cell))
    with ProcessPoolExecutor(7) as pool:
        checked=sum(pool.map(audit,tests.items()))
        assert checked==3*len(rows)
        print(len(cases),18*len(cases),checked)
