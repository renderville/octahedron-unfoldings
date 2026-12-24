"""Numerical screen for a lateral displacement at several heights."""
from octa import trees
from functools import cache
from itertools import combinations
from math import sqrt

def scan(x,h=1,y=0):
    assert abs(x)+abs(y)<1+h
    def length2(i,k,l):
        if max(k,l)<2:
            return 2
        if i&4:
            return 2
        axis = min(k,l)
        return 1+h*h+x*x+y*y-(-2 if i&(1<<axis) else 2)*(x,y)[axis]
    @cache
    def face(path):
        if not path:
            return 0, (0j,sqrt(2)+0j,(1-x+y+1j*sqrt(2*h*h+(1-x-y)**2))/sqrt(2))
        i,t = face(path[:-1])
        k = path[-1]
        i ^= 1<<k
        l,m = (k+1)%3,(k+2)%3
        a,b = t[l],t[m]
        d = length2(i,l,m)
        u = (length2(i,k,l)+d-length2(i,k,m))/(2*d)
        v = sqrt(length2(i,k,l)/d-u*u)
        out = list(t)
        out[k] = a+(b-a)*(u+(-1 if len(path)%2 else 1)*1j*v)
        for j,s in combinations(range(3),2):
            assert abs(abs(out[j]-out[s])**2-length2(i,j,s))<1e-10
        return i,tuple(out)
    def margin(a,b):
        for p,q in zip(a,a[1:]+a[:1]):
            vals = [((z-p)/(q-p)).imag*abs(q-p) for z in a+b]
            yield min(max(vals[:3])-min(vals[3:]),max(vals[3:])-min(vals[:3]))
    @cache
    def depth(p,q):
        a,b = face(p)[1],face(q)[1]
        return min(*margin(a,b),*margin(b,a))
    bad = {}
    for name,ps in trees:
        for i,j in combinations(range(8),2):
            d = depth(ps[i],ps[j])
            if d>1e-9:
                bad[name] = (i,j,d)
                break
    print(h,x,y,384-len(bad),next(iter(bad.items()),None))
    return bad

if __name__=='__main__':
    assert not scan(0)
    for k in range(1,20):
        scan(k/10)
    scan(1.99)
    for h in (.01,.1,.25,.5,2,4,10):
        for f in (.25,.5,.75,.9,.99):
            scan(f*(1+h),h)
    for h in (.01,.1,.25,.5,1,2,4,10):
        for f in (.5,.9,.99):
            for t in (.5,.75,.95):
                scan(t*f*(1+h),h,(1-t)*f*(1+h))
