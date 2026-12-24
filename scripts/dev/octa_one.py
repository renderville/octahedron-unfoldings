"""One movable apex. Run with Python -B and SymPy 1.14."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).with_name('.mathdeps')))
from sympy import Poly, intervals, symbols, Rational
from octa import trees
from itertools import combinations
from functools import cache
import csv

r = symbols('r')
one = Poly(1,r)
R = Poly(r,r)
@cache
def develop(top,path):
    if not path:
        return ((-one,0*one),(one,0*one),(0*one,R if top else one)),one,top
    t,w,upper = develop(top,path[:-1])
    k = path[-1]
    if k==2:
        (x,y),(u,v),_ = t
        h = (one if upper else R)*(-1 if len(path)%2 else 1)
        return (tuple(2*z for z in t[0]),tuple(2*z for z in t[1]),
                (x+u-3*h*(v-y),y+v+h*(u-x))),2*w,not upper
    d = 3*R*R if upper else 3*one
    m = d+1
    out = [tuple(m*z for z in p) for p in t]
    out[k] = tuple(4*c+2*(d-1)*b-m*a for a,b,c in zip(t[k],t[1-k],t[2]))
    return tuple(out),m*w,upper

polys = {}
def lines(top,path):
    t,w,end = develop(top,path)
    h = R if top else one
    for row in zip(*[(-y,h*x+y-h*w,y-h*x-h*w,y-h*w,-h*x-y-h*w,h*x-y-h*w) for x,y in t]):
        yield tuple(polys.setdefault(p.primitive()[1],len(polys)) for p in row)

def pairs(paths):
    for i,j in combinations(range(8),2):
        a,b = paths[i],paths[j]
        while a and b and a[0]==b[0]:
            a,b = a[1:],b[1:]
        p = a[::-1]+b
        yield (i,j),min((i<4,p),(j<4,p[::-1]))

cases = {name:dict(pairs(paths)) for name,paths in trees}
rules = {}
for items in cases.values():
    for top,p in items.values():
        if (top,p) not in rules:
            end = top ^ (p.count(2)%2)
            rules[top,p] = list(lines(top,p))+list(lines(end,p[::-1]))
bound = polys.setdefault(3*R*R-1,len(polys))
P = list(polys)
roots = intervals([p.as_expr() if not p.is_zero else 1 for p in P],inf=0,eps=Rational(1,10**12))
start = next(i for i,(_,ids) in enumerate(roots) if bound in ids)
print(len(rules),len(P),len(roots)-start)
def state(x,zeros=()):
    signs = [i in zeros or p.eval(x)>=0 for i,p in enumerate(P)]
    bad = {key for key,rows in rules.items() if not any(all(signs[i] for i in row) for row in rows)}
    return {name:' '.join(f'{i}-{j}' for (i,j),key in items.items() if key in bad)
            for name,items in cases.items() if any(k in bad for k in items.values())}

def certificate():
    from math import comb
    @cache
    def positive(i,a,b,c,d):
        p = P[i]
        if p.is_zero:
            return True
        while p.rem(P[bound]).is_zero:
            p = p.exquo(P[bound])
        n = p.degree()
        coeff = [0]*(n+1)
        for j,v in enumerate(reversed(p.all_coeffs())):
            if not v:
                continue
            for k in range(j+1):
                for l in range(n-j+1):
                    coeff[k+l] += int(v)*comb(j,k)*a**(j-k)*c**k*comb(n-j,l)*b**(n-j-l)*d**l
        return min(coeff)>=0
    def cover(key,a=4,b=7,c=1,d=0,depth=0):
        for idx,row in enumerate(rules[key]):
            if all(positive(i,a,b,c,d) for i in row):
                yield (int(key[0]),''.join(map(str,key[1])),f'{a}/{b}',f'{c}/{d}',idx)
                return
        assert depth<30,(key,a,b,c,d)
        yield from cover(key,a,b,a+c,b+d,depth+1)
        yield from cover(key,a+c,b+d,c,d,depth+1)
    rows = [row for key in sorted(rules) for row in cover(key)]
    print('certificate',len(rows))
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa_one.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['start_top','path','r_left','r_right','line'])
        writer.writerows(rows)

def report():
    assert not state(1)
    for i in range(start,len(roots)):
        (a,b),ids = roots[i]
        assert i==0 or roots[i-1][0][1]<a
        if i>start:
            assert not state((a+b)/2,ids)
        x = (b+roots[i+1][0][0])/2 if i+1<len(roots) else b+1
        assert not state(x)
    print('All 384 trees valid throughout h > 0')
if __name__=='__main__':
    report()
    certificate()
