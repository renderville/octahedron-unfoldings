"""Compactified upper tail, 1/2 <= d <= 1."""
from octa_band import *

def certified(e,cell):
    if positive(e,cell): return True
    l,a,n,g,b=cell
    if g!=b-1 or n<16: return False
    return minimum(e,cell,(0,1,2))

def restrict(e,axes):
    out=E()
    for mask,p in e.items():
        if 2 not in axes:
            for i in (1,3):
                if mask&(2<<i):
                    mask^=2<<i
                    if mask&(1<<i): p=p*D[i]
                    mask^=1<<i
        for axis in (0,1):
            if axis in axes: continue
            for i in (1+2*axis,2+2*axis):
                if not mask&(1<<i): continue
                mask^=1<<i
                if i%2:
                    p=p*H
                    if mask&1: p=p*D[0]
                    mask^=1
                else:
                    target=2 if 0 not in axes else i
                    if mask&(1<<target): p=p*D[target]
                    mask^=1<<target
        q=P()
        for key,c in p.items():
            ix=tuple(x if i in axes else 0 for i,x in enumerate(key))
            q[ix]=q.get(ix,0)+c
        out=out+E({mask:P({k:x for k,x in q.items() if x})})
    return out

def minimum(e,cell,axes):
    # Restrict to upper faces after checking the derivative on the whole cell.
    if direct(restrict(e,axes),cell): return True
    if axes:
        for k in axes:
            l,a,n,g,b=cell
            if (l,a,g)[k]+1!=(n,n,b)[k]: continue
            q=restrict(down(e,k),axes)
            if not direct(q,cell):
                if len(axes)!=1 or restrict(q,()) or not direct(restrict(down(q,k),axes),cell): continue
            if minimum(e,cell,tuple(i for i in axes if i!=k)): return True
        return False
    # All five roots are sqrt(3) or twice that at (1,1,1).
    value=[0,0]
    for mask,p in e.items():
        count=mask.bit_count()
        value[count%2]+=sum(p.values())*3**(count//2)*2**(mask>>1).bit_count()
    return min(value)>=0

def solve(case):
    i,p,j=case
    @cache
    def choices(reverse):
        return list(lines(j,p[::-1])) if reverse else list(lines(i,p))
    @cache
    def option(k):
        return [reduce_scale(e) for e in choices(k>=6)[k%6]]
    rows=[]
    def cover(l,a,n,g,b):
        cell=l,a,n,g,b
        mid=(g+.5)/b
        def score(k):
            f,path=(i,p) if k<6 else (j,p[::-1])
            return witness(f,path,k%6,(l+.5)/n/(1-mid),(a+.5)/n/(1-mid),(1+mid)/(1-mid))
        for k in sorted(range(12),key=score,reverse=True):
            if score(k)<-1e-7: break
            if all(certified(e,cell) for e in option(k)):
                rows.append((i,p,j,*cell,k))
                return
        if n>=16 and case==(1,'212',3):
            x,y=option(3),option(9)
            if all(certified(z,cell) for z in [x[0],x[2],y[0],y[2],x[1]+y[1]]):
                rows.append((i,p,j,*cell,12))
                return
        if b<2*n:
            for w in (1,0): cover(l,a,n,g*2+w,b*2)
        elif n<256:
            for u,w in product((1,0),repeat=2): cover(2*l+u,2*a+w,n*2,g,b)
        else: raise ValueError(case,cell)
    try: cover(0,0,1,1,2)
    except ValueError as ex: return str(ex)
    return rows

if __name__=='__main__':
    paths=sorted(p for i in range(8) for p in walk(i,i,{i},''))
    rows=[]
    with ProcessPoolExecutor(7) as pool:
        for result in pool.map(solve,paths):
            if isinstance(result,str): print(result,flush=True)
            else: rows.extend(result)
    print(len(rows),len(set(r[:3] for r in rows)))
    if len(set(r[:3] for r in rows))!=444: raise SystemExit('Incomplete')
    print(Counter(r[5] for r in rows),Counter(r[-1] for r in rows))
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_high.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('start path end t_index v_index denominator d_index d_denominator line'.split())
        writer.writerows(sorted(rows))
