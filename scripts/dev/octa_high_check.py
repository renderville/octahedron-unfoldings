"""Replay the upper tail from tree paths and an independent planar construction."""
import csv
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from functools import cache
from octa_band_check import tree_paths,walk,witness
from octa_band_audit import reconstructed
from octa_high import certified, reduce_scale, positive

def check(item):
    case,rows=item
    i,p,j=case
    data=reconstructed((i,p))+reconstructed((j,p[::-1]))
    @cache
    def line(k):
        return [reduce_scale(e) for e in data[k]]
    def visit(l,a,n,g,b):
        if rows.pop((l,a,n,g,b),None) is not None: return
        assert n<256 or b<512
        if b<2*n:
            for z in range(2): visit(l,a,n,g*2+z,2*b)
        else:
            for x in range(2):
                for y in range(2): visit(l*2+x,a*2+y,2*n,g,b)
    stats=Counter()
    worst=1e10
    for cell,k in rows.items():
        assert 0<=k<=12
        l,a,n,g,b=cell
        d=(g+.5)/b
        def score(index):
            f,path=(i,p) if index<6 else (j,p[::-1])
            return witness(f,path,index%6,(l+.5)/n/(1-d),(a+.5)/n/(1-d),(1+d)/(1-d))
        if k==12:
            assert case==(1,'212',3)
            x,y=line(3),line(9)
            tests=[x[0],y[0],x[2],y[2],x[1]+y[1]]
            margin=max(score(3),score(9))
        else:
            tests=line(k)
            margin=score(k)
        assert margin>=-1e-8,(case,cell,k,margin)
        worst=min(worst,margin)
        for e in tests:
            if positive(e,cell): stats['band']+=1
            else:
                assert certified(e,cell),(case,cell,k)
                stats['faces']+=1
    visit(0,0,1,1,2)
    assert not rows
    return stats,worst

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    paths=list(tree_paths())
    assert len(paths)==384*28 and len(set(paths))==444
    rows=defaultdict(dict)
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_high.csv').open(newline='') as f:
        for i,p,j,*nums in list(csv.reader(f))[1:]:
            *cell,k=map(int,nums)
            group=rows[int(i),p,int(j)]
            assert tuple(cell) not in group
            group[tuple(cell)]=k
    assert set(rows)==set(paths)=={p for i in range(8) for p in walk(i,i,{i},'')}
    with ProcessPoolExecutor(7) as pool:
        stats,worst=zip(*pool.map(check,rows.items()))
    print(len(rows),sum(map(len,rows.values())),sum(stats,Counter()),min(worst))
