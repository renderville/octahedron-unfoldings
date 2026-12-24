"""Exact replay of rim cells. Independent substitution and radical bounds."""
from octa_rim import *
from octa_band_audit import reconstructed
from octa_band_check import tree_paths
from collections import defaultdict
from fractions import Fraction as Q

@cache
def variables(s):
    return {'012':(t,t*v,t*v*d),'021':(t,t*v*d,t*v),'201':(t*v,t*v*d,t),
            'F012':(O+t*P({(0,0,0):7}),v,v*d),'F021':(O+t*P({(0,0,0):7}),v*d,v)}[s]

@lru_cache(10000)
def term(s,i,j,k):
    A,C,U=variables(s)
    if i: return term(s,i-1,j,k)*(P({(0,0,0):8})-A)
    if j: return term(s,i,j-1,k)*(P({(0,0,0):8})-C)
    if k: return term(s,i,j,k-1)*(U-P({(0,0,0):4}))
    return O

def subst(e,s,inv=False):
    if not e: return E()
    m=max(3*i+3*j+2*k for p in e.values() for i,j,k in p)
    out=E()
    for mask,p in e.items():
        q=P()
        for (i,j,k),w in p.items():
            factor=w<<(m-3*i-3*j-2*k)
            for key,c in term(s,i,j,k).items(): q[key]=q.get(key,0)+factor*c
        sign=-1 if inv else 1
        dx=0 if s.startswith('F') else sign*(mask&10).bit_count()
        dy=sign if mask&8 and s!='201' else 0
        out[mask]=P({(i+dx,j+dy,k):w for (i,j,k),w in q.items() if w})
    a,b,c=map(min,zip(*(key for p in out.values() for key in p)))
    return E({mask:P({(i-a,j-b,k-c):w for (i,j,k),w in p.items()}) for mask,p in out.items()})

@cache
def limits(s,cell,inv):
    X,Y,n,Z,_=cell
    def pairs(b):
        x,y,z=[Q(w+b,n) for w in (X,Y,Z)]
        a,c,u=[sum(h*x**i*y**j*z**k for (i,j,k),h in p.items()) for p in variables(s)]
        first,third={'012':((1,y*z),(1,z)),'021':((1,y),(z,1)),
                     '201':((y,1),(y*z,1)),'F012':((a,u),(1,z)),
                     'F021':((a,u),(z,1))}[s]
        return first,(16-a,u),third,(16-c,u)
    unit=1<<64
    out=[(isqrt(3*unit**2),isqrt(3*unit**2)+1)]
    def root(q): return isqrt(int(q*unit**2))
    for (i,h),(j,k) in zip(pairs(0),pairs(1)):
        a=min(i,j)-k
        b=max(i,j)-h
        if inv:
            lo=root(a*a+2*h*h)+a*unit
            hi=root(b*b+2*k*k)+1+b*unit
            if lo<=0: return None
            out.append((8*unit**2//hi,8*unit**2//lo+1))
        else:
            out.append((root(max(0,a,-b)**2+2*h*h)//4,root(max(a*a,b*b)+2*k*k)//4+1))
    return out

def replay(task,strict=False,data=None,leaves=None):
    case,rows=task
    i,p,j=case
    if data is None: data=reconstructed((i,p))+reconstructed((j,p[::-1]))
    @cache
    def expr(k,a): return reduce_scale(data[k][a])
    @cache
    def form(s,k,a,inv):
        e=expr(k,a)
        return subst(expand(e) if inv else e,s,inv)
    @cache
    def squares(s,k,a):
        e=expr(k,a)
        if len(e)!=2: return []
        result=[]
        for m,n in permutations(e):
            u,w=E({m:e[m]}),E({n:e[n]})
            result.append((subst(E({0:e[m]}),s),subst(u*u-w*w,s)))
        return result
    @cache
    def derivative(s,k,a,h): return subst(down(expr(k,a),h),s)
    counts=Counter()
    def visit(s,x,y,z,n):
        if (s,x,y,z,n) not in rows:
            assert n<16
            for a,b,c in product(range(2),repeat=3): visit(s,2*x+a,2*y+b,2*z+c,2*n)
            return
        prove(s,x,y,z,n,rows.pop((s,x,y,z,n)))
    def prove(s,x,y,z,n,k):
        cell=x,y,n,z,n
        def ok(e,inv=False,required=strict):
            bounds=limits(s,cell,inv)
            if not bounds: return False
            def get(mask,*args):
                low=high=1<<64
                for bit,(u,w) in enumerate(bounds):
                    if mask>>bit&1:
                        low=low*u//(1<<64)
                        high=high*w//(1<<64)+1
                return low,high
            get.inv=inv  # expose the radical convention to the audit kernel
            return direct(e,cell,get,strict=required,chart=s)
        def verify(k,a):
            for inv in (False,True):
                if ok(form(s,k,a,inv),inv):
                    counts['inverse' if inv else 'plain']+=1
                    return True
            if any(ok(u,required=False) and ok(w) for u,w in squares(s,k,a)):
                counts['square']+=1
                return True
            if not (s=='201' and y==0 and corner(expr(k,a))): return False
            if not all(ok(derivative(s,k,a,h),required=strict and h==0) for h in (0,1)): return False
            counts['radial']+=1
            return True
        def test(q,joint=False):
            methods=[]
            for line in ((2,6) if joint else (q,)):
                for a in ((0,2) if joint else range(3)):
                    before=counts.copy()
                    if not verify(line,a): return False
                    methods.extend(counts-before)
            if leaves is not None and not joint: leaves.append((*case,s,*cell,q,*methods))
            return methods
        if k==62:
            methods=test(k,True)
            if (methods and
                any(ok(u,required=False) and ok(q,required=False) and ok(w*E({0:P({(0,0,0):256})})+h)
                    for u,w in squares(s,6,1) for q,h in squares(s,2,1))):
                counts['joint']+=1
                if leaves is not None: leaves.append((*case,s,*cell,k,*methods,'joint'))
                return
            assert strict and n<128,(case,s,cell,k)
            for q in range(12):
                if test(q):
                    counts['rim_changed']+=1
                    return
            counts['rim_split']+=1
            for a,b,c in product(range(2),repeat=3):
                prove(s,2*x+a,2*y+b,2*z+c,2*n,k)
        else:
            assert 0<=k<12
            if test(k): return
            assert strict,(case,s,cell,k)
            A,C,U=coords(s,[(q+.5)/n for q in (x,y,z)])
            r=2-U/4
            def score(q):
                f,path=(i,p) if q<6 else (j,p[::-1])
                return witness(f,path,q%6,(1-A/8)/r,(1-C/8)/r,U/4/r)
            for q in sorted(range(12),key=score,reverse=True):
                if q!=k and score(q)>=-1e-7 and test(q):
                    counts['rim_changed']+=1
                    return
            assert n<128,(case,s,cell,k)
            counts['rim_split']+=1
            for a,b,c in product(range(2),repeat=3):
                prove(s,2*x+a,2*y+b,2*z+c,2*n,k)
    for s in ('012','021','201','F012','F021'): visit(s,0,0,0,1)
    assert not rows
    return counts

if __name__=='__main__':
    if not __debug__: raise RuntimeError('No -O')
    paths=list(tree_paths())
    assert len(paths)==384*28 and len(set(paths))==444
    cases={p for p in paths if len(set(p[1]))==3}
    assert len(cases)==384
    rows=defaultdict(dict)
    with (Path(__file__).resolve().parents[2]/'Geometry/octa_rim.csv').open() as f:
        for i,p,j,s,*nums in list(csv.reader(f))[1:]:
            *cell,k=map(int,nums)
            group=rows[int(i),p,int(j)]
            key=(s,*cell)
            assert key not in group
            group[key]=k
    assert set(rows)==cases
    with ProcessPoolExecutor(8) as pool:
        print(len(rows),sum(map(len,rows.values())),sum(pool.map(replay,rows.items()),Counter()))
