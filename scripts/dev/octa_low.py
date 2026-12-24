"""Lower heights. A core reaching h=0 and a full horizontal slab."""
from octa_band import *

def expand(e):
    # Bit i>0 now represents 2/(sqrt(D_i)+A_i).
    out=E()
    for mask,p in e.items():
        row=E({mask&1:p})
        for i,z in enumerate((t,-t,v,-v),1):
            if mask&(1<<i): row=row*E({0:r-z-z,1<<i:H*H})
        out=out+row
    while out:
        div=E()
        for mask,p in out.items():
            q=P()
            for (a,b,k),x in p.items():
                for j in range(k):
                    key=a,b,j
                    q[key]=q.get(key,0)+(-1)**(k-1-j)*x
            q=P({k:x for k,x in q.items() if x})
            if q*H!=p: return out
            div[mask]=q
        out=div
    return out

@cache
def reciprocal(mask,l,j,n,g,b):
    scale=1<<48
    lo,hi=bound(mask&1,l,j,n,g,b)
    for k in range(1,5):
        if not mask&(1<<k): continue
        c=2*b*(-1 if k%2 else 1)
        a=l if k<3 else j
        u=(b-g-1)*n+c*a+min(c,0)
        w=(b-g)*n+c*a+max(c,0)
        low,high=bound(1<<k,l,j,n,g,b)
        low=max(low,isqrt((u*u+2*((b+g)*n)**2)<<96)//(n*b))
        assert low*n*b+u*scale>0
        num=2*scale*n*b
        lo=lo*num//(high*n*b+w*scale)
        hi=hi*num//(low*n*b+u*scale)+1
    return lo,hi

def roots(region):
    if region=='core':
        for l,a in product(range(7),repeat=2): yield l,a,8,-4,4
    else:
        yield 0,0,1,-3,4

def solve(task):
    region,case=task
    i,p,j=case
    if len(set(p))<3: return []
    @cache
    def choices(reverse):
        return list(lines(j,p[::-1])) if reverse else list(lines(i,p))
    @cache
    def option(k):
        return [reduce_scale(e) for e in choices(k>=6)[k%6]]
    @cache
    def expanded(k,index):
        return expand(option(k)[index])
    rows=[]
    def cover(l,a,n,g,b):
        cell=l,a,n,g,b
        mid=(g+.5)/b
        def score(k):
            f,path=(i,p) if k<6 else (j,p[::-1])
            return witness(f,path,k%6,(l+.5)/n/(1-mid),(a+.5)/n/(1-mid),(1+mid)/(1-mid))
        for k in sorted(range(12),key=score,reverse=True):
            if score(k)<-1e-7: break
            regular=g>-b or (b-g-1)*n>2*b*(max(l,a)+1)
            if all(positive(e,cell) or (regular and direct(expanded(k,index),cell,reciprocal))
                   for index,e in enumerate(option(k))):
                rows.append((i,p,j,*cell,k))
                return
        if b<2*n:
            for w in (0,1): cover(l,a,n,g*2+w,b*2)
        elif n<128:
            for u,w in product((1,0),repeat=2): cover(2*l+u,2*a+w,n*2,g,b)
        else: raise ValueError(case,cell)
    try:
        for cell in roots(region): cover(*cell)
    except ValueError as ex: return str(ex)
    return rows

if __name__=='__main__':
    import sys
    paths=sorted(p for i in range(8) for p in walk(i,i,{i},''))
    with ProcessPoolExecutor(7) as pool:
        for region in sys.argv[1:] or ['core','lower']:
            assert region in ('core','lower')
            rows=[]
            failures=[]
            from concurrent.futures import as_completed
            for job in as_completed([pool.submit(solve,(region,p)) for p in paths]):
                result=job.result()
                if isinstance(result,str) or len(result)>500: print(result if isinstance(result,str) else (result[0][:3],len(result)),flush=True)
                if isinstance(result,str): failures.append(result)
                else: rows.extend(result)
            print(region,len(rows),len(failures),failures[:10],Counter(r[5] for r in rows),flush=True)
            if failures: raise SystemExit('Incomplete coverage')
            with (Path(__file__).resolve().parents[2]/'Geometry'/f'octa_{region}.csv').open('w',newline='') as f:
                writer=csv.writer(f)
                writer.writerow('start path end t_index v_index denominator d_index d_denominator line'.split())
                writer.writerows(sorted(rows))
