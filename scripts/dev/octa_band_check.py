"""Check exact coverage and sample every separating line from 3D edge lengths."""
from collections import defaultdict,Counter
import csv
from itertools import product,combinations
from pathlib import Path
from octa import trees
from octa_plane_check import witness,walk

def tree_paths():
    for _,ps in trees:
        for i,j in combinations(range(8),2):
            a,b=ps[i],ps[j]
            while a and b and a[0]==b[0]: a,b=a[1:],b[1:]
            yield i,''.join(map(str,a[::-1]+b)),j

def check(base):
    expected=set(tree_paths())
    assert expected=={p for i in range(8) for p in walk(i,i,{i},'')}
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_band.csv').open(newline='') as f:
        rows=list(csv.reader(f))[1:]
    N=max(int(row[5]) for row in rows)
    B=max(int(row[7]) for row in rows)
    assert B%base==0
    required=set(range(-B//base,B//base))
    full=(1<<(N*N))-1
    def complete():
        assert set(cells)==required and all(block==full for block in cells.values())
    cells=defaultdict(int)
    visited=set()
    current=None
    worst=1e10
    for start,p,end,*nums in sorted(rows):
        i,j=int(start),int(end)
        l,a,n,g,b,k=map(int,nums)
        assert 0<=l<n and 0<=a<n and 0<=k<12 and N%n==B%b==0
        assert (i,p,j) in expected
        if current!=(i,p,j):
            if current is not None: complete()
            cells.clear()
            current=i,p,j
            assert current not in visited
            visited.add(current)
        s=N//n
        block=sum(((1<<s)-1)<<((l*s+u)*N+a*s) for u in range(s))
        for q in range(g*(B//b),(g+1)*(B//b)):
            assert not cells[q]&block
            cells[q]|=block
        if k>=6: i,p,k=j,p[::-1],k-6
        for u,w,z in product((0,.5,1),repeat=3):
            d=(g+z)/b
            h=(1+d)/(1-d)
            margin=witness(i,p,k,(l+u)/n/(1-d),(a+w)/n/(1-d),h)
            assert margin>=-1e-10,(start,p,end,nums,u,w,z,margin)
            worst=min(worst,margin)
    complete()
    assert visited==expected
    print(len(expected),len(rows),N,B,len(rows)*27,worst,Counter(row[5] for row in rows))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=int,choices=[2,3],default=2)
    check(parser.parse_args().base)
