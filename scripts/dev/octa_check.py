"""Check separating lines for every simple dual path, x=h^2>0."""
from octa import trees
from math import factorial, comb

def develop(path,x):
    # Homogeneous coordinates, common positive denominator (1+x)^n.
    t = [(-1,0),(1,0),(0,1)]
    w = 1
    for k in path:
        if k==2:
            p = tuple((1+x)*(a+b-c) for a,b,c in zip(*t))
        else:
            p = tuple(2*(a+x*b)-(1+x)*c for a,b,c in zip(t[2],t[1-k],t[k]))
        t = [tuple((1+x)*a for a in v) for v in t]
        t[k] = p
        w *= 1+x
    return [z for a,b in t for z in (-b,a+b-w,b-a-w,b-w,-a-b-w,a-b-w)]

def coefficients(values):
    # Newton interpolation in the falling factorial basis, scaled by n!
    n = len(values)-1
    out = [0]*(n+1)
    basis = [1]
    for i in range(n+1):
        for j,v in enumerate(basis):
            out[j] += v*values[0]*(factorial(n)//factorial(i))
        values = [b-a for a,b in zip(values,values[1:])]
        basis = [a-i*b for a,b in zip([0]+basis,basis+[0])]
    return out

def separators(path):
    for p in (path,path[::-1]):
        polys = list(map(coefficients,zip(*(develop(p,i) for i in range(len(p)+1)))))
        for k in range(6):
            yield polys[k::6]

intervals = set()
def check(lines,a=0,b=1,c=1,d=0,depth=0):
    # x=(a+c*t)/(b+d*t), t>0. Multiply by (b+d*t)^n.
    n = len(lines[0][0])-1
    def positive(poly):
        result = [0]*(n+1)
        for i,v in enumerate(poly):
            for j in range(i+1):
                for k in range(n-i+1):
                    result[j+k] += v*comb(i,j)*a**(i-j)*c**j*comb(n-i,k)*b**(n-i-k)*d**k
        return min(result)>=0
    if any(all(positive(poly) for poly in line) for line in lines):
        intervals.add((a,b,c,d))
        return True
    if depth==64:
        print('unresolved',a,b,c,d)
        return False
    return (check(lines,a,b,a+c,b+d,depth+1) and
            check(lines,a+c,b+d,c,d,depth+1))

paths = {p for _,ps in trees for p in ps if p}
def walk(i,seen,path):
    for k in range(3):
        j = i^(1<<k)
        if j not in seen:
            yield path+(k,)
            yield from walk(j,seen|{j},path+(k,))

assert paths==set(walk(0,{0},()))
for path in paths:
    for poly,value in zip(map(coefficients,zip(*(develop(path,i) for i in range(len(path)+1)))),develop(path,23)):
        assert sum(v*23**i for i,v in enumerate(poly))==factorial(len(path))*value
bad = [p for p in sorted(paths) if not check(list(separators(p)))]
print('paths',len(paths),'unresolved',len(bad),'intervals',sorted(intervals))
assert len(paths)==111 and not bad
