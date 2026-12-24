"""Replay lower-height certificates with complex development and exact coverage."""
from octa_low import *
from octa_band_audit import reconstructed
from octa_band_check import tree_paths
from collections import defaultdict

@cache
def enclosure(mask,l,a,n,g,b):
    # Monotonicity of sqrt(A²+2H²)+A in both arguments for H>=0.
    L=n*b
    unit=1<<64
    low=high=unit
    if mask&1:
        low=isqrt(3*unit**2)
        high=low+1
    for k in range(1,5):
        if not mask&(1<<k): continue
        index=l if k<=2 else a
        sign=(-1)**k
        ends=[(b-g-y)*n+sign*2*b*(index+x) for x,y in product(range(2),repeat=2)]
        u,w=min(ends),max(ends)
        small=u*unit+isqrt((u*u+2*((b+g)*n)**2)*unit**2)
        large=w*unit+isqrt((w*w+2*((b+g+1)*n)**2)*unit**2)+1
        assert small>0
        low=low*2*L*unit//large
        high=high*2*L*unit//small+1
    return low,high

def check(task):
    region,case,rows=task
    i,p,j=case
    data=reconstructed((i,p))+reconstructed((j,p[::-1]))
    @cache
    def line(k): return [reduce_scale(e) for e in data[k]]
    @cache
    def rational(k,index): return expand(line(k)[index])
    stats=Counter()
    worst=1e10
    for cell,k in rows.items():
        assert 0<=k<12
        l,a,n,g,b=cell
        d=(g+.5)/b
        f,path=(i,p) if k<6 else (j,p[::-1])
        margin=witness(f,path,k%6,(l+.5)/n/(1-d),(a+.5)/n/(1-d),(1+d)/(1-d))
        assert margin>=-1e-8,(case,cell,k,margin)
        worst=min(worst,margin)
        for index,e in enumerate(line(k)):
            if positive(e,cell): stats['ordinary']+=1
            else:
                assert direct(rational(k,index),cell,enclosure),(case,cell,k,index)
                stats['rational']+=1
    def visit(l,a,n,g,b):
        if rows.pop((l,a,n,g,b),None) is not None: return
        assert n<128 or b<256
        if b<2*n:
            for z in range(2): visit(l,a,n,g*2+z,2*b)
        else:
            for x,y in product(range(2),repeat=2): visit(l*2+x,a*2+y,2*n,g,b)
    if region=='core':
        for x,y in product(range(7),repeat=2): visit(x,y,8,-4,4)
    else: visit(0,0,1,-3,4)
    assert not rows
    return stats,worst

if __name__=='__main__':
    import sys
    if not __debug__: raise RuntimeError('Run without -O')
    paths=list(tree_paths())
    assert len(paths)==384*28 and len(set(paths))==444
    fans={c for c in paths if len(set(c[1]))<3}
    print('fans',len(fans),flush=True)
    for region in sys.argv[1:] or ['core','lower']:
        assert region in ('core','lower')
        rows=defaultdict(dict)
        with (Path(__file__).resolve().parents[2]/'Geometry'/f'octa_{region}.csv').open(newline='') as f:
            for i,p,j,*nums in list(csv.reader(f))[1:]:
                *cell,k=map(int,nums)
                group=rows[int(i),p,int(j)]
                assert tuple(cell) not in group
                group[tuple(cell)]=k
        assert set(rows)==set(paths)-fans
        assert set(paths)=={p for i in range(8) for p in walk(i,i,{i},'')}
        with ProcessPoolExecutor(7) as pool:
            stats,worst=zip(*pool.map(check,[(region,c,r) for c,r in rows.items()]))
        print(region,len(rows),sum(map(len,rows.values())),sum(stats,Counter()),min(worst),flush=True)
