"""Interval continuation of B = B_phi = 0 through zero height."""
from collections import Counter
from functools import lru_cache
from check_middle_angles import I,S,Q,box,ONE,TWO,HALF,PI,RIGHT,atan,mid,misses
from check_middle_extrema import Jet,ZERO

O,D = Jet(ONE),Jet(TWO)
ROOT = Q(5).sqrt()
W0 = HALF.sqrt()
stats = Counter()


def angle(a):
    r = (ONE+a.v.sq()).inv()
    return Jet(atan(a.v),r*a.d,r*a.e,r*(a.dd-TWO*a.v*r*a.d*a.e))


def system(s,w,h):
    # R(b)=sqrt(b^2+2h^2) is replaced by h*r. Differentiate in phi
    # at fixed t,h BEFORE changing coordinates to w=(v-1)/h.
    r = (D+w*w).sqrt()
    b = h*w
    v = O+b
    a,c,f = s-O,v+O,s+O
    k = D*h*h
    def H(p):
        return (k+p*p).sqrt()
    ha,hb,hc,hf = H(a),h*r,H(c),H(f)
    def pair(p,q,dp,dq):
        z = p/q
        return angle(z),(dp-z*dq)/(q+p*z)
    W,dW = pair(f-b,hf+hb,v+s,f*v/hf-w*s/r)
    V,dV = pair(a-c,ha+hc,v+s,a*v/ha-c*s/hc)
    P,dP = pair(a+b,ha+hb,v-s,a*v/ha-w*s/r)
    E,dE = pair(c,hf,Jet(ZERO)-s,f*v/hf)
    return W-V-D*P+E,dW-dV-D*dP+dE,W-V,P,E


def matrix(s,w,h):
    p,q,delta,pole,e = system(Jet(s,ONE),Jet(w,ZERO,ONE),Jet(h))
    return p,q,delta.v,pole.v,e.v


def inverse(p,q):
    det = p.d*q.e-p.e*q.d
    if det.l<=0:
        return None
    k = det.inv()
    def solve(a,b):
        return (p.e*b-q.e*a)*k,(q.d*a-p.d*b)*k
    return solve


@lru_cache(None)
def center(index):
    h = I(index)
    s,w = ROOT+h, W0-Q('1.3')*h
    for _ in range(8):
        p,q,*_ = matrix(s,w,h)
        ds,dw = inverse(p,q)(p.v,q.v)
        s,w = mid(s+ds),mid(w+dw)
    return s,w


def enclose(h):
    m = mid(h)
    s,w = center(m.l)
    width = max(2*(h.h-h.l),S//10**15)
    d = I(-width,width)
    x,y = s+d,w+d
    p,q,*_ = matrix(x,y,h)
    solve = inverse(p,q)
    if not solve:
        return
    a,b,*_ = matrix(s,w,m)
    f,g,*_ = system(Jet(s),Jet(w),Jet(h,ONE))
    ds,dw = solve(a.v+f.d*(h-m),b.v+g.d*(h-m))
    if min(ds.l,dw.l)<=-width or max(ds.h,dw.h)>=width:
        return
    return s+ds,w+dw,x,y


def rate(s,w,h):
    p,q,d,pole,e = matrix(s,w,h)
    solve = inverse(p,q)
    if not solve:
        return
    f,g,*_ = system(Jet(s),Jet(w),Jet(h,ONE))
    ds,dw = solve(f.d,g.d)
    v = ONE+w*h
    dv = w+h*dw
    turn = v*ds-s*dv
    return turn,ds,dw,dv,solve,p,q,d,pole,e


def acceleration(s,w,h,ds,dw,dv,solve):
    f,g,*_ = system(Jet(s,ds,ds),Jet(w,dw,dw),Jet(h,ONE,ONE))
    dds,ddw = solve(f.dd,g.dd)
    return (ONE+h*w)*dds-s*(TWO*dw+h*ddw)


def point(h):
    s,w,*_ = enclose(h)
    return s,w,rate(s,w,h)[0]


def locate(leaves):
    h = box(0,1)
    for _ in range(43):
        l,r = h.split()
        z = point(I(l.h))[2]
        assert misses(z)
        h = l if z.l>0 else r
    assert point(I(h.l))[2].h<0<point(I(h.h))[2].l
    s,w,_ = point(h)
    parent, = [j for j in leaves if j.l<=h.l and h.h<=j.h]
    x,y = enclose(parent)[2:]
    for test in (h,I(h.l),I(h.h)):
        assert inside(*enclose(test)[:2],x,y)
    v = ONE+w*h
    phi = Q(45)-atan(v*s.inv())*Q(180)*PI.inv()
    t = ((s.sq()+v.sq())*HALF).sqrt()
    for name,z in zip(('h','angle','radius','s','w'),(h,phi,t,s,w)):
        print(name,z.l*10**11//S,-(-z.h*10**11//S),'/ 1e11')
    return h


def valid(s,w,h,info):
    turn,ds,dw,dv,solve,p,q,d,pole,e = info
    v = ONE+h*w
    # B_s < 0 and B_phi = 0 imply B_t < 0; det>0 then B_phiphi > 0.
    # V+ interior to HU3, and B reaches zero before A locally.
    length2 = ONE+h.sq()+HALF*(s.sq()+v.sq())+s+v
    sin_bound = d*(ONE-d.sq()*Q('1/6')+d.sq().sq()*Q('1/120'))
    if min(v.l,(s-v).l,-p.d.h,(d-pole).l,d.l,(RIGHT-d).l,e.l,
           (RIGHT-e).l,(s*ds+v*dv).l)<=0 or length2.l<=(Q(8)*sin_bound.sq()).h:
        return False
    if not misses(turn):
        if acceleration(s,w,h,ds,dw,dv,solve).l<=0:
            return False
        stats['accel']+=1
    return True


def inside(s,w,x,y):
    return x.l<s.l<=s.h<x.h and y.l<w.l<=w.h<y.h


def certify(h,depth=0):
    if depth>=6:
        data = enclose(h)
        if data:
            s,w,x,y = data
            info = rate(s,w,h)
            if info and valid(s,w,h,info):
                # Match both endpoints to independently isolated tiny boxes.
                for k in (h.l,h.h):
                    assert inside(*endpoint(k),x,y)
                stats['leaf']+=1
                stats['depth']=max(depth,stats['depth'])
                yield h,s,w,info
                return
    assert depth<34,(h,data,info)
    for half in h.split():
        yield from certify(half,depth+1)


@lru_cache(None)
def endpoint(k):
    s,w,*_ = enclose(I(k))
    return s,w


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    print('initial',rate(ROOT,W0,ZERO)[:4],point(ZERO),point(ONE))
    leaves = [h for h,*_ in certify(box(0,1))]
    assert inside(ROOT,W0,*enclose(leaves[0])[2:])
    assert point(ZERO)[2].h<0<point(ONE)[2].l
    s,w = endpoint(S)
    k = (ONE+w)*s.inv()
    t = ((s.sq()+(ONE+w).sq())*HALF).sqrt()
    assert 0<k.l<=k.h<Q('.36').l and 74*S//32<t.l<=t.h<86*S//32
    locate(leaves)
    print('PASS',stats)
