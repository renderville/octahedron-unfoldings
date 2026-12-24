"""Strict separation on the five existing covers, using exact arithmetic."""
from octa_low_check import enclosure, expand
from octa_high import minimum, direct, down, corner, reduce_scale, walk, witness
from octa_rim_check import replay, reconstructed, tree_paths
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import product
from pathlib import Path
import csv

def check(task,export=False):
    leaves=[] if export else None
    case,regions=task
    i,p,j=case
    data=reconstructed((i,p))+reconstructed((j,p[::-1]))
    @cache
    def line(k): return [reduce_scale(e) for e in data[k]]
    @cache
    def rational(k,index): return expand(line(k)[index])
    stats=Counter()
    for region,rows in regions.items():
        if region=='rim':
            stats.update(replay((case,rows),strict=True,data=data,leaves=leaves))
            continue
        def visit(l,a,n,g,b):
            cell=l,a,n,g,b
            k=rows.pop(cell,None)
            if k is None:
                assert n<256 or b<512
                if b<2*n:
                    for z in range(2): visit(l,a,n,g*2+z,2*b)
                else:
                    for x,y in product(range(2),repeat=2): visit(l*2+x,a*2+y,2*n,g,b)
                return
            prove(cell,k)
        def prove(cell,k):
            l,a,n,g,b=cell
            assert 0<=k<12
            def verify(k,index):
                e=line(k)[index]
                if direct(e,cell,strict=True):
                    stats['direct']+=1
                elif l==a==n-1 and corner(e) and direct(down(e,0),cell,strict=True) and direct(down(e,1),cell):
                    stats['corner']+=1
                elif region in ('core','lower') and (g>-b or (b-g-1)*n>2*b*(max(l,a)+1)) and direct(rational(k,index),cell,enclosure,strict=True):
                    stats['inverse_low']+=1
                elif region=='high' and increasing_gap(e,cell):
                    stats['face']+=1
                else:
                    return False
                return True
            def works(q):
                methods=[]
                for index in range(3):
                    before=stats.copy()
                    if not verify(q,index): return False
                    methods.extend(stats-before)
                if export: leaves.append((*case,region,*cell,q,*methods))
                return True
            if works(k): return
            d=(g+.5)/b
            def score(q):
                f,path=(i,p) if q<6 else (j,p[::-1])
                return witness(f,path,q%6,(l+.5)/n/(1-d),(a+.5)/n/(1-d),(1+d)/(1-d))
            for q in sorted(range(12),key=score,reverse=True):
                if q!=k and score(q)>=-1e-7 and works(q):
                    stats['changed']+=1
                    return
            assert n<512,(region,case,cell,k)
            stats['split']+=1
            for u,w,z in product(range(2),repeat=3):
                prove((2*l+u,2*a+w,2*n,2*g+z,2*b),k)
        if region=='core':
            for x,y in product(range(7),repeat=2): visit(x,y,8,-4,4)
        elif region=='lower': visit(0,0,1,-3,4)
        elif region=='high': visit(0,0,1,1,2)
        else:
            assert region=='band'
            for g in (-1,0): visit(0,0,1,g,2)
        assert not rows
    return leaves if export else stats

def increasing_gap(e,cell):
    l,a,n,g,b=cell
    for k in range(3):
        if (l,a,g)[k]+1!=(n,n,b)[k]: continue
        if direct(down(e,k),cell,strict=True) and minimum(e,cell,tuple(h for h in range(3) if h!=k)):
            return True
    return False

if __name__=='__main__':
    import sys
    if not __debug__: raise RuntimeError('No -O')
    paths=list(tree_paths())
    assert len(paths)==384*28 and len(set(paths))==444
    assert set(paths)=={p for i in range(8) for p in walk(i,i,{i},'')}
    cases={p for p in paths if len(set(p[1]))==3}
    assert len(cases)==384
    tasks={c:{} for c in sorted(cases)}
    for region in ('band','high','core','lower','rim'):
        groups=defaultdict(dict)
        with (Path(__file__).resolve().parents[2]/'Geometry'/f'octa_{region}.csv').open(newline='') as f:
            for i,p,j,*nums in list(csv.reader(f))[1:]:
                case=int(i),p,int(j)
                if case not in cases: continue
                chart=(nums.pop(0),) if region=='rim' else ()
                *cell,k=map(int,nums)
                key=chart+tuple(cell)
                assert key not in groups[case]
                groups[case][key]=k
        assert set(groups)==cases
        print(region,sum(map(len,groups.values())),flush=True)
        for case in cases: tasks[case][region]=groups[case]
    if sys.argv[1:]==['--joint']:
        print('Single path diagnostic',check(((1,'012',6),{'rim':tasks[1,'012',6]['rim']})))
        sys.exit()
    if sys.argv[1:]==['--export']:
        from functools import partial
        with ProcessPoolExecutor(7) as pool:
            rows=[row for group in pool.map(partial(check,export=True),tasks.items()) for row in group]
        assert len(rows)==82879
        with (Path(__file__).resolve().parents[2]/'Geometry/octa_strict.csv').open('w',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows(rows)
        print('Exported',len(rows))
        sys.exit()
    stats=Counter()
    with ProcessPoolExecutor(7) as pool:
        jobs=[pool.submit(check,item) for item in tasks.items()]
        for job in jobs:
            if job.exception(): print(repr(job.exception()),flush=True)
            else: stats.update(job.result())
        for job in jobs: job.result()
    print('PASS',len(tasks),stats)
