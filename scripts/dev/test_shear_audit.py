"""Numerical regression only. Unfold from 3-D vertices and check the angular proof."""
from math import atan, cos, dist, hypot, pi, sin, sqrt
from collections import Counter
from random import Random


def det(a,b):
    return (a.conjugate()*b).imag


def unfold(x,y,h,path):
    points = [(1,0,0),(0,1,0),(x,y,h)]
    def face(i):
        return [tuple((-z if i & (1<<j) else z) for z in p) for j,p in enumerate(points)]
    d = {}
    for n,i in enumerate(map(int,path)):
        xyz = face(i)
        if n:
            k, = [j for j in range(3) if old[j]!=xyz[j]]
            t = t.copy()
        else:
            k,t = 2,[0j,dist(*xyz[:2])+0j,None]
        p,q,r = xyz[k-2],xyz[k-1],xyz[k]
        u,v = [tuple(a-b for a,b in zip(end,p)) for end in (q,r)]
        dot = sum(a*b for a,b in zip(u,v))
        cross = hypot(*(u[j-2]*v[j-1]-v[j-2]*u[j-1] for j in range(3)))
        t[k] = t[k-2]+(t[k-1]-t[k-2])*complex(dot,(-1)**n*cross)/sum(a*a for a in u)
        old = xyz
        d[i] = t
    return d


def angles(s,v,h):
    def H(u):
        return hypot(u,sqrt(2)*h)
    def J(u,w):
        return atan((u+w)/(H(u)+H(w)))
    a,b,f,c = s-1,v-1,s+1,v+1
    p = J(a,b)
    delta = J(f,-b)-J(a,-c)
    return 2*(delta-p),delta-2*p+atan(c/H(f)),delta,p,H(f)


def root(h,ratio,i):
    lo,hi = 0.,12.
    for _ in range(54):
        s = (lo+hi)/2
        if angles(s,ratio*s,h)[i]>0:
            lo = s
        else:
            hi = s
    return (lo+hi)/2


def bary(point,tri):
    o,p,q = tri
    d = det(p-o,q-o)
    return det(point-o,q-o)/d,det(p-o,point-o)/d


def demand(ok,*details):
    if not ok:
        raise ArithmeticError(details)


def test():
    rng = Random(10457326)
    stats = Counter()
    worst = 0
    for h in (.0001,.01,.1,.75,1,1.15,1.26,2.5,8,64):
        for ratio in [0,1]+[rng.random() for _ in range(128)]:
            sa,sb = (root(h,ratio,i) for i in (0,1))
            x,y = sa*(1+ratio)/2,sa*(1-ratio)/2
            fan = unfold(x,y,h,'10457623')
            demand(abs(fan[1][0]-fan[3][0])<1e-9,h,ratio)
            stats['A zero']+=1
            if sa < sb-1e-8:
                u = (sa+sb)/2
                fan = unfold(u*(1+ratio)/2,u*(1-ratio)/2,h,'10457623')
                l,r = bary(fan[1][0],fan[3])
                demand(min(l,r,1-l-r)>0,h,ratio,l,r)
                stats['A inside']+=1
            for factor in (1,1.01,1.5,5):
                s = factor*sb
                v = ratio*s
                x,y = (s+v)/2,(s-v)/2
                a,b,d,p,hf = angles(s,v,h)
                c = angles(s,-v,h)[1]
                demand(c>0 if s<=2 else (c>b if v else c==b), s,v,h,b,c)
                net = unfold(x,y,h,'10457326')
                l,r = bary(net[1][0],net[3])
                alpha = pi/2+d-2*p
                total = 2*sin(d)*(cos(alpha)+(1-v)*sin(alpha)/hf)
                worst = max(worst,abs(l+r-total))
                demand(abs(l+r-total)<1e-9 and 0<r and l+r<1,s,v,h,l,r,total)
                if factor==1:
                    demand(abs(l)<1e-9,s,v,h,l)
                    demand(all(bary(q,net[3])[0]<0 for q in net[1][1:]),s,v,h)
                    demand(all(bary(q,net[3])[0]>0 for q in net[6]),s,v,h)
                    stats['B zero + extensions']+=1
                else:
                    demand(l>0,s,v,h,l)
                    stats['B inside v<1' if v<1 else 'B inside v>=1']+=1
    net = unfold(2,2,1,'104573')
    l,r = bary(net[1][0],net[3])
    print('x=y=2 h=1',l,r,l+r,'old expression',(l+r)/sqrt(2))
    print('PASS',stats,'max error',worst)


if __name__=='__main__':
    test()
