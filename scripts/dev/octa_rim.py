"""Ordered distances to the sides and height. Exact Bernstein certificate."""
from octa_low import *
from itertools import permutations
from math import comb
from functools import lru_cache

# a=2(1-t), c=2(1-v), H. Largest first. F marks largest in [1/4,2].
charts=['012','021','201','F012','F021']
def powers(s):
    order=s[-3:]
    return [tuple(int(j<=order.index(str(i)) and (j>0 or len(s)==3)) for j in range(3)) for i in range(3)]

@cache
def shift(i,j,k):
    return [((x,y,z),(-1)**(x+y+k-z)*comb(i,x)*comb(j,y)*comb(k,z)*8**(i+j-x-y)*4**(k-z))
            for x,y,z in product(range(i+1),range(j+1),range(k+1))]
def shifted(e):
    # t=1-A/8, v=1-C/8, d=U/4-1; A=4a, C=4c, U=4H
    m=max((3*i+3*j+2*k for p in e.values() for i,j,k in p),default=0)
    out=E()
    for mask,p in e.items():
        q=P()
        for (i,j,k),x in p.items():
            w=x<<(m-3*i-3*j-2*k)
            for key,h in shift(i,j,k): q[key]=q.get(key,0)+w*h
        out[mask]=P({k:x for k,x in q.items() if x})
    return out

def mapped(e,s,inv):
    ps=powers(s)
    out=E()
    for mask,p in e.items():
        add=[0]*3
        for i in range(2):
            if mask&(2<<(2*i)):
                for j in range(3): add[j]+=min(ps[i][j],ps[2][j])*(-1 if inv else 1)
        q=P()
        for key,x in p.items():
            a,b,c=[add[j]+sum(key[i]*ps[i][j] for i in range(3)) for j in range(3)]
            if len(s)==4:
                a+=key[int(s[1])]
                for z in range(a+1):
                    h=z,b,c
                    q[h]=q.get(h,0)+x*comb(a,z)*7**z
            else: q[a,b,c]=x
        out[mask]=P({k:x for k,x in q.items() if x})
    if not out: return out
    cut=list(map(min,zip(*(k for p in out.values() for k in p))))
    return E({m:P({tuple(a-b for a,b in zip(k,cut)):x for k,x in p.items()}) for m,p in out.items()})

def coords(s,x,scale=1):
    y=list(x)
    if len(s)==4: y[0]=scale+7*y[0]
    else: y[1]*=y[0]
    y[2]*=y[1]
    return [y[s[-3:].index(i)] for i in '012']

@lru_cache(50000)
def ranges(s,l,j,n,g,b,inv):
    assert n==b
    N=n**3
    low=coords(s,[l,j,g],n)
    high=coords(s,[l+1,j+1,g+1],n)
    order=s[-3:]
    def val(x,i):
        pos=order.index(str(i))
        return x[i]*n**(2-pos+int(len(s)==4 and pos>0))
    unit=1<<48
    rt=isqrt(3*unit**2)
    res=[(rt,rt+1)]
    for i in range(2):
        for neg in (False,True):
            def pair(x):
                if neg: return 16*N-val(x,i),val(x,2)
                z=min(order.index(str(i)),order.index('2'))
                raw=[l,j,g] if x is low else [l+1,j+1,g+1]
                def part(k):
                    pos=order.index(str(k))
                    if len(s)==4 and pos==0: return val(x,k)
                    w=N
                    for h in range(z+1,pos+1): w=w*raw[h]//n
                    return w
                return part(i),part(2)
            u,h=pair(low)
            w,H0=pair(high)
            if neg: u,w=w,u
            a,c=u-H0,w-h
            def norm(x,y): return isqrt((x*x+2*y*y)*unit**2)
            if inv:
                small=norm(a,h)+a*unit
                large=norm(c,H0)+c*unit+1
                if small<=0: return None
                res.append((8*N*unit**2//large,8*N*unit**2//small+1))
            else:
                res.append((norm(max(a,-c,0),h)//(4*N),norm(max(abs(a),abs(c)),H0)//(4*N)+1))
    return res

def test(e,s,cell,inv):
    if not e: return True
    bounds=ranges(s,*cell,inv)
    if bounds is None: return False
    def get(mask,*args):
        a=b=1<<48
        for i,(x,y) in enumerate(bounds):
            if mask&(1<<i): a,b=a*x>>48,(b*y>>48)+1
        return a,b
    return direct(e,cell,get)

def solve_rim(case):
    i,p,j=case
    @cache
    def choices(reverse):
        return list(lines(j,p[::-1])) if reverse else list(lines(i,p))
    @cache
    def option(k): return [reduce_scale(e) for e in choices(k>=6)[k%6]]
    @cache
    def expr(k,a,inv):
        e=option(k)[a]
        return shifted(expand(e) if inv else e)
    @cache
    def form(k,a,s,inv): return mapped(expr(k,a,inv),s,inv)
    @cache
    def deriv(k,a,s,axis):
        return mapped(shifted(down(option(k)[a],axis)),s,False)
    @cache
    def zero(k,a): return corner(option(k)[a])
    @cache
    def squared(k,a,s):
        e=option(k)[a]
        if len(e)!=2: return []
        return [(mapped(shifted(E({0:u})),s,False),mapped(shifted(E({m:u})*E({m:u})-E({n:v})*E({n:v})),s,False))
                for (m,u),(n,v) in permutations(e.items())]
    rows=[]
    def cover(s,x,y,z,n):
        A,C,U=coords(s,[(q+.5)/n for q in (x,y,z)])
        r=2-U/4
        def score(k):
            f,path=(i,p) if k<6 else (j,p[::-1])
            return witness(f,path,k%6,(1-A/8)/r,(1-C/8)/r,U/4/r)
        cell=x,y,n,z,n
        for k in sorted(range(12),key=score,reverse=True):
            if score(k)<-1e-7: break
            def valid(a):
                if any(test(form(k,a,s,inv),s,cell,inv) for inv in (False,True)): return True
                if any(test(u,s,cell,False) and test(w,s,cell,False) for u,w in squared(k,a,s)): return True
                return (s=='201' and y==0 and zero(k,a) and
                        all(test(deriv(k,a,s,h),s,cell,False) for h in range(2)))
            if all(valid(a) for a in range(3)):
                rows.append((*case,s,x,y,z,n,k))
                return True
        if case==(1,'012',6) and s in ('021','F021'):
            if all(any(test(form(k,a,s,inv),s,cell,inv) for inv in (False,True))
                   for k in (6,2) for a in (0,2)):
                for u,w in squared(6,1,s):
                    for q,h in squared(2,1,s):
                        if test(u,s,cell,False) and test(q,s,cell,False) and direct(E({0:P({key:256*z for key,z in w[0].items()})+h[0]}),cell):
                            rows.append((*case,s,x,y,z,n,62))
                            return True
        if n>=16 or len(rows)>700:
            print('failed',case,s,cell,flush=True)
            return False
        return all(cover(s,2*x+a,2*y+b,2*z+c,n*2) for a,b,c in product(range(2),repeat=3))
    if all(cover(s,0,0,0,1) for s in charts): return rows
    return []

if __name__=='__main__':
    paths=sorted(p for i in range(8) for p in walk(i,i,{i},'') if len(set(p[1]))==3)
    target=Path(__file__).resolve().parents[2]/'Geometry/octa_rim.csv'
    with ProcessPoolExecutor(8) as pool:
        rows=[]
        failures=0
        from concurrent.futures import as_completed
        for index,job in enumerate(as_completed([pool.submit(solve_rim,p) for p in paths])):
            result=job.result()
            rows.extend(result)
            failures+=not result
            if index%32==31: print(index+1,len(rows),failures,flush=True)
    print(len(rows),failures,flush=True)
    if failures: raise RuntimeError('Incomplete coverage')
    rows.sort()
    with (Path(__file__).resolve().parents[2]/'Geometry/octa_rim.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('start path end chart x y z n line'.split())
        writer.writerows(rows)
