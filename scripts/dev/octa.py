"""Exact labelled edge nets of the axial octahedron, with boundary contacts allowed."""
import csv
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from functools import cache

edges = [(i,i^b) for i in range(8) for b in (1,2,4) if i < i^b]
trees = []
for ids in combinations(range(12),7):
    paths = {0: ()}
    queue = [0]
    for i in queue:
        for k in ids:
            a,b = edges[k]
            if i in (a,b) and (j:=a^b^i) not in paths:
                paths[j] = paths[i]+((a^b).bit_length()-1,)
                queue.append(j)
    if len(queue)==8:
        trees.append((''.join('0123456789ab'[k] for k in ids),tuple(map(paths.get,range(8)))))
# Cube Laplacian eigenvalues 0,2,2,2,4,4,4,6
assert len(trees)==2**3*4**3*6//8==384

def sample(h):
    d = 1+2*h*h
    @cache
    def face(path):
        if not path:
            return ((Q(-1),Q(0)),(Q(1),Q(0)),(Q(0),Q(1)))
        t = list(face(path[:-1]))
        k = path[-1]
        (x,y),(a,b),(u,v) = t[k:]+t[:k]
        u,v = u-a,v-b
        r = ((x-a)*u+d*(y-b)*v)/(u*u+d*v*v)
        t[k] = (2*(a+r*u)-x,2*(b+r*v)-y)
        for i,j in combinations(range(3),2):
            assert (t[i][0]-t[j][0])**2+d*(t[i][1]-t[j][1])**2 == (4 if j==1 else 1+d)
        return tuple(t)
    def separated(t,s):
        for k in range(3):
            (x,y),(a,b),(u,v) = t[k:]+t[:k]
            def side(p,q):
                return (u-a)*(q-b)-(v-b)*(p-a)
            sign = side(x,y)
            if all(sign*side(*p)<=0 for p in s):
                return True
        return False
    @cache
    def overlap(p,q):
        t,s = face(p),face(q)
        return not (separated(t,s) or separated(s,t))
    answer = {}
    for name,paths in trees:
        pairs = [f'{i}-{j}' for i,j in combinations(range(8),2) if overlap(paths[i],paths[j])]
        answer[name] = ' '.join(pairs)
    face.cache_clear()
    overlap.cache_clear()
    return answer

if __name__=='__main__':
    heights = list(map(Q,'1/32 1/8 1/4 1/2 3/4 1 5/4 3/2 2 3 4 6 8 16 32'.split()))
    results = []
    for h in heights:
        data = sample(h)
        valid = {k for k,v in data.items() if not v}
        assert h!=1 or len(valid)==384
        print(h,len(valid),len(valid-results[-1]) if results else '-',len(results[-1]-valid) if results else '-')
        results.append(valid)
        if h==heights[0]:
            rows = []
        rows.extend((str(h),k,int(not v),v) for k,v in data.items())
    for i in range(1,len(results)-1):
        recovered = set.union(*results[:i]) & set.union(*results[i+1:]) - results[i]
        if recovered:
            print('gap',heights[i],len(recovered),min(recovered))
    with (Path(__file__).resolve().parents[2]/'Geometry'/'octa.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('height','tree','valid','overlapping_faces'))
        writer.writerows(rows)
