"""Standalone checker for Geometry/octa_strict.csv. Python 3.10+, NumPy."""
import csv
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache, lru_cache
from itertools import combinations, product
from math import comb, isqrt, prod
from pathlib import Path
import numpy as np

# Monomial (t power, v power, d power, square-free radical mask).
class Sum(dict):
    def __add__(self, other):
        out = Sum(self)
        for key, val in other.items():
            out[key] = out.get(key, 0) + val
            if not out[key]:
                del out[key]
        return out

    def __neg__(self):
        return Sum((k, -v) for k, v in self.items())

    def __sub__(self, other):
        return self + (-other)

    def __rmul__(self, n):
        return Sum((k, n*v) for k,v in self.items()) if n else Sum()

    def __mul__(self, other):
        groups = defaultdict(lambda: defaultdict(int))
        for (i,j,k,m), a in self.items():
            for (x,y,z,n), b in other.items():
                groups[m & n][i+x,j+y,k+z,m ^ n] += a*b
        answer = Sum()
        for repeated, terms in groups.items():
            part = Sum((k,v) for k,v in terms.items() if v)
            while repeated:
                index = repeated.bit_length()-1
                part = part * squares[index]
                repeated ^= 1 << index
            answer += part
        return answer

def num(n):
    return Sum({(0,0,0,0):n}) if n else Sum()

one = num(1)
t,v,d = [Sum({tuple(int(i==j) for j in range(4)):1}) for i in range(3)]
r,H = one-d, one+d
args = [r-2*t, r+2*t, r-2*v, r+2*v]
squares = [num(3)] + [a*a + 2*H*H for a in args]
roots = [Sum({(0,0,0,1<<i):1}) for i in range(5)]

def dot(a,b):
    return sum((x*y for x,y in zip(a,b)), Sum())

@cache
def face(f):
    # Coordinates multiplied by 2/(1+h).
    zero = Sum()
    sx, sy = (-1 if f&1 else 1), (-1 if f&2 else 1)
    pts = [(sx*r,zero,zero), (zero,sy*r,zero),
           (zero,zero,-r) if f&4 else (t+v,t-v,H)]
    edges = [tuple(y-x for x,y in zip(pts[i],pts[(i+1)%3])) for i in range(3)]
    lengths = [dot(e,e) for e in edges]
    area2 = lengths[0]*lengths[1] - dot(edges[0],edges[1])*dot(edges[0],edges[1])
    area = r*r*roots[0] if f&4 else r*roots[(1,4,3,2)[f]]
    assert area*area == area2
    return edges, lengths, area

def strip(e, sign):
    # Divide exactly by as many factors 1+sign*d as possible.
    while e:
        rem = defaultdict(int)
        quotient = Sum()
        for (i,j,k,m),val in e.items():
            rem[i,j,m] += val*(-sign)**k
            for z in range(k):
                key = i,j,z,m
                quotient[key] = quotient.get(key,0)+val*sign*(-sign)**(k-z-1)
        if any(rem.values()):
            break
        e = Sum((k,x) for k,x in quotient.items() if x)
    return e

def develop(f, path, side):
    # Propagate dot and determinant against one fixed directed root edge.
    edges, _, area = face(f)
    a,b,c = side,(side+1)%3,(side+2)%3
    along, across = [Sum()]*3, [Sum()]*3
    along[b], along[c] = dot(edges[a],edges[a]), -dot(edges[a],edges[c])
    across[c] = area
    top = area
    for step, letter in enumerate(path,1):
        k = int(letter)
        i,j = (k+1)%3,(k+2)%3
        old = face(f)[1][i]
        f ^= 1<<k
        edges, lengths, area = face(f)
        assert lengths[i] == old
        scale = 2*old
        u = -2*dot(edges[i],edges[k])
        w = (2*(-1)**step)*area
        dx,dy = along[j]-along[i], across[j]-across[i]
        along = [scale*x for x in along]
        across = [scale*x for x in across]
        along[k] = along[i] + u*dx - w*dy
        across[k] = across[i] + u*dy + w*dx
        top = top*scale
    return [[strip(-x,-1) for x in across], [strip(x-top,-1) for x in across]]

def inverse(e):
    out = Sum()
    for (i,j,k,m), val in e.items():
        term = Sum({(i,j,k,m&1):val})
        for bit,a in enumerate(args,1):
            if m & (1<<bit):
                term = term*(a + H*H*roots[bit])
        out += term
    return strip(out,1)

def diff(e,axis):
    out = Sum()
    for key,val in e.items():
        if key[axis]:
            ix = list(key)
            ix[axis] -= 1
            out[tuple(ix)] = val*key[axis]
    return out

def descent(e,axis):
    result = -2*diff(e,axis)
    multiplier = one
    for bit,sq in enumerate(squares):
        ds = diff(sq,axis)
        active = Sum((k,x) for k,x in e.items() if k[3] & (1<<bit))
        if active and ds:
            result = result*sq - multiplier*active*ds
            multiplier = multiplier*sq
    return result

def on_face(e,fixed):
    # Identify coincident positive roots via polynomial identities.
    def trace(p):
        out = Sum()
        for key,val in p.items():
            out += Sum({tuple(0 if i in fixed else x for i,x in enumerate(key)):val})
        return out
    reps = []
    for i,sq in enumerate(squares):
        candidates = [roots[0], H*roots[0], 2*roots[0]] + roots[1:i+1]
        reps.append(next(q for q in candidates if trace(q*q)==trace(sq)))
    out = Sum()
    for (i,j,k,m),val in e.items():
        part = Sum({(i,j,k,0):val})
        for bit,q in enumerate(reps):
            if m & (1<<bit):
                part = part*q
        out += part
    return trace(out)

charts = ('012','021','201','F012','F021')

@cache
def chart(s):
    xyz = [None]*3
    value = one
    for index,axis in zip(s[-3:],(t,v,d)):
        value = one+7*t if s.startswith('F') and axis==t else (
            v if s.startswith('F') and axis==v else value*axis)
        xyz[int(index)] = value
    A,C,U = xyz
    substitutions = (num(8)-A,num(8)-C,U-num(4))
    factors = [(0,0,0)]
    pairs = []
    for L in (A,num(16)-A,C,num(16)-C):
        shift = tuple(min(col) for col in list(zip(*list(L),*list(U)))[:3])
        factors.append(shift)
        def cancel(p):
            return Sum((tuple(x-y for x,y in zip(key,shift))+(0,),val) for key,val in p.items())
        pairs.append((cancel(L-U),cancel(U)))
    return substitutions,factors,pairs

@lru_cache(16384)
def power(s,i,j,k):
    if i+j+k == 0:
        return one
    a,b,c = chart(s)[0]
    if k: return c*power(s,i,j,k-1)
    if j: return b*power(s,i,j-1,k)
    return a*power(s,i-1,j,k)

def transform(e,s,inv=False):
    if s is None or not e:
        return e
    factors = chart(s)[1]
    scale = max(3*i+3*j+2*k for i,j,k,m in e)
    terms = defaultdict(int)
    for (i,j,k,m),val in e.items():
        mul = val << (scale-3*i-3*j-2*k)
        dx,dy,dz = [(1-2*inv)*sum(x for bit,x in enumerate(col) if m>>bit&1)
                    for col in zip(*factors)]
        for (x,y,z,_),w in power(s,i,j,k).items():
            terms[x+dx,y+dy,z+dz,m] += mul*w
    kept = [(key,w) for key,w in terms.items() if w]
    if not kept: return Sum()
    a,b,c,_ = map(min,zip(*(key for key,w in kept)))
    return Sum(((i-a,j-b,k-c,m),w) for (i,j,k,m),w in kept)

unit = 1<<104
corners = list(product(range(2),repeat=3))

@lru_cache(16384)
def bounds(s,cell,inv):
    x,y,n,z,b = cell
    pairs = chart(s)[2] if s else [(a,H) for a in args]
    den = 4*n*n*b if s else n*n*b
    def span(p):
        assert all(max(i,j,k)<=1 and not m for i,j,k,m in p)
        vals = [sum(w*(x+u if i else n)*(y+v if j else n)*(z+r if k else b)
                    for (i,j,k,m),w in p.items()) for u,v,r in corners]
        return min(vals),max(vals)
    base = isqrt(3*unit**2)
    result = [(base,base+1)]
    for a,h in pairs:
        l,r = span(a)
        u,w = span(h)
        assert u>=0
        def root(x,y):
            return isqrt((x*x+2*y*y)*unit**2)
        if inv:
            small = root(l,u)+l*unit
            large = root(r,w)+r*unit+1
            result.append(None if small<=0 else (2*den*unit**2//large,2*den*unit**2//small+1))
        else:
            result.append((root(max(0,l,-r),u)//den,root(max(-l,r),w)//den+1))
    return result

@lru_cache(4096)
def matrix(m,l,n):
    # Coefficients of (l+(l+1)z)^j n^(m-j) (1+z)^(m-j).
    return np.array([[n**(m-j)*sum(comb(j,h)*comb(m-j,k-h)*l**(j-h)*(l+1)**h
                       for h in range(max(0,k+j-m),min(j,k)+1))
                       for j in range(m+1)] for k in range(m+1)],dtype=object)

def prepare(e):
    if not e: return {}
    shape = tuple(max(col)+1 for col in list(zip(*e))[:3])
    arrays = {}
    for (i,j,k,m),val in e.items():
        if m not in arrays: arrays[m] = np.zeros(shape,dtype=object)
        arrays[m][i,j,k] = val
    return arrays

def positive(arrays,s,cell,inv=False,strict=True):
    if not arrays: return not strict
    x,y,n,z,b = cell
    limits = bounds(s,cell,inv)
    total = 0
    for mask,arr in arrays.items():
        lo = hi = unit
        for i,pair in enumerate(limits):
            if mask>>i&1:
                if pair is None: return False
                lo = lo*pair[0]//unit
                hi = (hi*pair[1]+unit-1)//unit
        for l,q in ((x,n),(y,n),(z,b)):
            size = arr.shape[0]
            if size>1:
                arr = (matrix(size-1,l,q) @ arr.reshape(size,-1)).reshape(arr.shape)
            arr = arr.transpose(1,2,0)
        total += np.where(arr>=0,arr*lo,arr*hi)
    floor = total.min()
    if floor or not strict: return floor>=0
    for i,j,k in corners:
        if s:
            if not (x+i and y+j and z+k): continue
        elif x+i==n or y+j==n or abs(z+k)==b: continue
        if total[-i,-j,-k]<=0: return False
    return True

def check(item):
    (start,path,end),rows = item
    @cache
    def sides(direction,side):
        return develop(end,path[::-1],side) if direction else develop(start,path,side)
    def expr(line,index):
        return sides(line//6,(line%6)//2)[line%2][index]
    @cache
    def form(line,index,s,method):
        e = expr(line,index)
        if method in ('corner','radial'):
            assert not on_face(e,(0,1))
            return [prepare(transform(descent(e,i),s)) for i in (0,1)]
        if method in ('inverse','inverse_low'):
            return prepare(transform(inverse(e),s,True))
        if method=='square':
            masks = sorted(set(key[3] for key in e))
            assert len(masks)==2
            out = []
            for m in masks:
                p = Sum((k,w) for k,w in e.items() if k[3]==m)
                q = e-p
                coeff = Sum(((i,j,k,0),w) for (i,j,k,_),w in p.items())
                out.append((prepare(transform(coeff,s)),transform(p*p-q*q,s)))
            return out
        return prepare(transform(e,s))

    def minimum(e,fixed,strict):
        if not strict and positive(prepare(on_face(e,fixed)),None,cell,strict=False):
            return True
        x,y,n,z,b = cell
        for i,(a,den) in enumerate(((x,n),(y,n),(z,b))):
            if i in fixed or a+1!=den: continue
            q = on_face(descent(e,i),fixed)
            if not positive(prepare(q),None,cell,strict=strict):
                if strict or len(fixed)!=2 or on_face(q,(0,1,2)): continue
                if not positive(prepare(on_face(descent(q,i),fixed)),None,cell,strict=False): continue
            if minimum(e,fixed+(i,),False): return True
        return False

    def verify(line,index,method):
        assert method in (('plain','inverse','square','radial') if s else
                          ('direct','inverse_low','corner','face'))
        if method=='face': return minimum(expr(line,index),(),True)
        data = form(line,index,s,method)
        if method in ('corner','radial'):
            x,y,n,z,b = cell
            assert (s=='201' and y==0) if s else (x==y==n-1)
            return positive(data[0],s,cell) and positive(data[1],s,cell,strict=False)
        if method=='square':
            return any(positive(p,s,cell,strict=False) and positive(prepare(w),s,cell)
                       for p,w in data)
        return positive(data,s,cell,method in ('inverse','inverse_low'))

    for row in rows:
        region,cell,line,methods = row
        s = region if region in charts else None
        if line==62:
            assert s and len(methods)==5 and methods[-1]=='joint'
            for (q,i),how in zip(((2,0),(2,2),(6,0),(6,2)),methods):
                assert verify(q,i,how), (item[0],row,q,i)
            assert any(positive(p,s,cell,strict=False) and positive(q,s,cell,strict=False)
                       and positive(prepare(256*w+h),s,cell)
                       for p,w in form(6,1,s,'square') for q,h in form(2,1,s,'square')), row
        else:
            assert 0<=line<12 and len(methods)==3
            for i,how in enumerate(methods):
                assert verify(line,i,how), (item[0],row,i)
    sides.cache_clear()
    form.cache_clear()
    return len(rows)

def cases():
    # Every simple path extends to a spanning tree in a connected graph.
    def extend(seq,word):
        f = seq[-1]
        if f>seq[0]:
            yield seq[0],word,f
        for i in range(3):
            g = f ^ (1<<i)
            if g not in seq: yield from extend(seq+[g],word+str(i))
    paths = [p for f in range(8) for p in extend([f],'')]
    assert Counter(len(set(p[1])) for p in paths)=={1:12,2:48,3:384}
    edges = [(i,j) for i,j in combinations(range(8),2) if (i^j).bit_count()==1]
    trees = 0
    for subset in combinations(edges,7):
        colors = list(range(8))
        for i,j in subset:
            if colors[i]==colors[j]: break
            colors = [colors[i] if c==colors[j] else c for c in colors]
        else: trees += 1
    assert trees==384
    return {p for p in paths if len(set(p[1]))==3}

L = 4096
domains = dict(band=(L,-L//2,L//2),high=(L,L//2,L),
               lower=(L,-3*L//4,-L//2),core=(7*L//8,-L,-3*L//4))
domains.update({s:(L,0,L) for s in charts})

def cover(rows):
    groups = defaultdict(list)
    for region,(x,y,n,z,b),_,_ in rows:
        assert n>0 and b>0 and L%n==L%b==0
        limit,low,high = domains[region]
        u,w = L//n,L//b
        assert 0<=x*u<(x+1)*u<=limit and 0<=y*u<(y+1)*u<=limit
        assert low<=z*w<(z+1)*w<=high
        groups[region].append((x*u,(x+1)*u,y*u,(y+1)*u,z*w,(z+1)*w))
    for region,(limit,low,high) in domains.items():
        boxes = sorted(groups[region])
        assert sum((b-a)*(d-c)*(f-e) for a,b,c,d,e,f in boxes)==limit**2*(high-low)
        active = []
        for a,b,c,d,e,f in boxes:
            active = [box for box in active if box[0]>a]
            assert all(d<=y or c>=Y or f<=z or e>=Z for _,y,Y,z,Z in active)
            active.append((b,c,d,e,f))

def main(file):
    if not __debug__: raise RuntimeError('Assertions required')
    tasks = defaultdict(list)
    counts = Counter()
    with file.open(newline='',encoding='ascii') as stream:
        for i,path,j,region,x,y,n,z,b,line,*methods in csv.reader(stream):
            key = int(i),path,int(j)
            tasks[key].append((region,tuple(map(int,(x,y,n,z,b))),int(line),methods))
            counts.update(methods)
    assert set(tasks)==cases()
    for rows in tasks.values(): cover(rows)
    print('Coverage verified',len(tasks),sum(map(len,tasks.values())),counts,flush=True)
    ordered = sorted(tasks.items(),key=lambda pair: (-sum(r[3].count('joint')+r[3].count('face')
                      +r[3].count('square') for r in pair[1]),-len(pair[1])))
    with ProcessPoolExecutor(7) as pool:
        checked = 0
        for i,result in enumerate(pool.map(check,ordered),1):
            checked += result
            if i%48==0: print(i,checked,flush=True)
    print('PASS',checked)

if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]/'Geometry/octa_strict.csv')

