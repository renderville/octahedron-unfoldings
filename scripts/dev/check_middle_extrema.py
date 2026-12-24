"""Regularized stationary-point test and comparisons with the diagonal."""
from check_middle_angles import (I,S,Q,box,ONE,TWO,HALF,values,axis,centered,
                                 misses,prove,stats,BANDS)

ZERO = Q(0)
FOUR = Q(4)


class Jet:
    """Value, q derivative, directional derivative and mixed derivative."""
    __slots__ = ('v','d','e','dd')

    def __init__(self,v,d=ZERO,e=ZERO,dd=ZERO):
        self.v,self.d,self.e,self.dd = v,d,e,dd

    def __add__(a,b):
        return Jet(a.v+b.v,a.d+b.d,a.e+b.e,a.dd+b.dd)

    def __sub__(a,b):
        return Jet(a.v-b.v,a.d-b.d,a.e-b.e,a.dd-b.dd)

    def __mul__(a,b):
        return Jet(a.v*b.v,a.d*b.v+a.v*b.d,a.e*b.v+a.v*b.e,
                   a.dd*b.v+a.d*b.e+a.e*b.d+a.v*b.dd)

    def __truediv__(a,b):
        r = b.v.inv()
        v = a.v*r
        d = (a.d-v*b.d)*r
        e = (a.e-v*b.e)*r
        return Jet(v,d,e,(a.dd-v*b.dd-d*b.e-e*b.d)*r)

    def sqrt(a):
        v = a.v.sqrt()
        r = HALF*v.inv()
        d = a.d*r
        e = a.e*r
        return Jet(v,d,e,(a.dd-TWO*d*e)*r)


def regular(h,t,u,dq=ONE,dh=ZERO,dt=ZERO):
    # Straight line (q,h,t) + epsilon*(dq,dh,dt).
    q = Jet(HALF*t.sq()*(ONE+u).sq()*(ONE+u.sq()).inv(),ONE,dq)
    t2 = Jet(t.sq(),ZERO,TWO*t*dt)
    h2 = Jet(h.sq(),ZERO,TWO*h*dh)
    x = (t2-q).sqrt()
    m,r = x+Jet(ONE),x-Jet(ONE)
    common = Jet(TWO)*h2+t2+Jet(ONE)
    def mean(p,l):
        rad = l*l-Jet(FOUR)*p*p*q
        if rad.v.l<=0:
            return None
        return ((l+rad.sqrt())*Jet(HALF)).sqrt()
    M,R = mean(m,common+Jet(TWO)*x),mean(r,common-Jet(TWO)*x)
    if M is None or R is None:
        return None
    D,K = M+R,m/M-r/R
    return Jet(FOUR)*R*(D-q*K)-r*(D*D-q*K*K-Jet(FOUR)*(Jet(ONE)-q))


def stationary(h,t,u):
    a,b,*_ = values(h,t,u)
    if misses(a[0]):
        return True
    centered(h,t,u,a,b)
    if misses(a[0]) or b[0].h<0 or misses(a[2]) or a[3].l>0:
        return True
    g = regular(h,t,u)
    return g is not None and (misses(g.d) or g.dd.l>0)


def motion(h,t,u):
    a,b,*_ = values(h,t,u)
    if misses(a[0]) or misses(a[2]):
        return True
    centered(h,t,u,a,b)
    if misses(a[0]) or b[0].h<0:
        return True
    if a[1].h>=0 or a[4].l<=0:
        return False
    dt = a[4]*(-a[1]).inv()
    g = regular(h,t,u,ZERO,ONE,dt)
    return g is not None and (misses(g.d) or g.dd.l>0)


def small(h,t,u):
    a,b,*_ = values(h,t,u)
    centered(h,t,u,a,b)
    return a[0].l>0


def compare(h,t,u):
    # t is a dummy coordinate. Compare at an oblique test ray and the diagonal.
    if h.h<=Q('1.27').h:
        return max(values(h,Q('2.55'),v)[1][0].h for v in (Q('-.2'),ZERO))<0
    t0 = axis(h)
    if values(h,t0,Q('-.12'))[1][0].h>=0:
        return False
    if values(h,t0,ZERO)[1][0].h<0:
        return True
    if h.l<2*S:
        return False
    t1 = Q('2.82')
    return values(h,t1,ZERO)[1][0].h<0 and min(
        f[0].l for f in values(h,t1,Q('-.45'))[:2])>0


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    prove(small,box(1,'1.27'),Q('2.55'),box(-1,'-.36'))
    for h in (box(1,'1.27'),box('1.27','2.375')):
        prove(compare,h,ZERO,ZERO)
    print(stats,flush=True)
    for band in BANDS:
        l,r,p,q = [v*S//32 for v in band]
        prove(stationary,I(l,r),I(p,q),box(-1,'-.36'))
        if l<Q('1.27').h:
            prove(motion,I(max(l,Q('1.15').l),min(r,Q('1.27').h)),I(p,q),box(-1,'-.36'))
        print(band,stats,flush=True)
