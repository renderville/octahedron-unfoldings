"""Integer interval proofs for the angular functions of a sheared octahedron."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import isqrt
import sys

S = 1 << 72


class I:
    __slots__ = ('l','h')

    def __init__(x,l,h=None):
        x.l,x.h = l,l if h is None else h
        assert x.l<=x.h

    def __repr__(x):
        return f'[{x.l/S:.14g}, {x.h/S:.14g}]'

    def __neg__(x):
        return I(-x.h,-x.l)

    def __add__(x,y):
        return I(x.l+y.l,x.h+y.h)

    def __sub__(x,y):
        return I(x.l-y.h,x.h-y.l)

    def __mul__(x,y):
        a,b,c,d = x.l*y.l,x.h*y.l,x.l*y.h,x.h*y.h
        return I(min(a,b,c,d)//S,-(-max(a,b,c,d)//S))

    def inv(x):
        assert x.l>0
        return I(S*S//x.h,-(-S*S//x.l))

    def sqrt(x):
        assert x.l>=0
        return I(isqrt(x.l*S),isqrt(x.h*S)+1)

    def sq(x):
        return I(max(0,x.l,-x.h)**2//S,-(-max(x.l*x.l,x.h*x.h)//S))

    def split(x):
        assert x.h-x.l>1
        m = (x.h+x.l)//2
        return I(x.l,m),I(m,x.h)


def Q(q):
    x = Fraction(q)*S
    return I(x//1,-(-x//1))


def box(a,b):
    return I(Q(a).l,Q(b).h)


ONE,TWO,HALF = Q(1),Q(2),Q('1/2')
ODD = [Q(Fraction((-1)**i,2*i+1)) for i in range(11)]


@lru_cache(maxsize=32768)
def atan_point(k):
    if k<0:
        return -atan_point(-k)
    x = I(k)
    for _ in range(4):
        x = x*(ONE+(ONE+x.sq()).sqrt()).inv()
    assert x.h<S//8
    s = x.sq()
    v = ODD[-1]
    for c in reversed(ODD[:-1]):
        v = c+v*s
    # Alternating series. First omitted magnitude < (1/8)^23 / 23 < 1/S.
    y = x*v
    return I(16*(y.l-1),16*y.h)


def atan(x):
    return I(atan_point(x.l).l,atan_point(x.h).h)


PI = Q(4)*atan(ONE)
RIGHT = PI*HALF


class Jet:
    """Value, partials w.r.t. t and u, and the second partial w.r.t. u."""
    __slots__ = ('v','t','u','uu')

    def __init__(x,v,t,u,uu):
        x.v,x.t,x.u,x.uu = v,t,u,uu

    def __add__(x,y):
        return Jet(x.v+y.v,x.t+y.t,x.u+y.u,x.uu+y.uu)

    def __neg__(x):
        return Jet(-x.v,-x.t,-x.u,-x.uu)

    def __sub__(x,y):
        return x+(-y)

    def half(x):
        return Jet(x.v*HALF,x.t*HALF,x.u*HALF,x.uu*HALF)


def angle(p,q):
    # atan2(sqrt(2+q^2),p), with positive first argument
    h2 = TWO+q.v.sq()
    h = h2.sqrt()
    inv = h.inv()
    d = (h2+p.v.sq()).inv()
    hu = q.v*inv*q.u
    huu = inv*(q.v*q.uu+TWO*h2.inv()*q.u.sq())
    fu = (p.v*hu-h*p.u)*d
    return Jet(RIGHT-atan(p.v*inv),(p.v*q.v*inv*q.t-h*p.t)*d,fu,
               (p.v*huu-h*p.uu-TWO*fu*(p.v*p.u+q.v*q.u))*d)


def values(t,u):
    k = (ONE+u.sq()).inv()
    c = (TWO*k).sqrt()
    s = t*c
    a = Jet(s,c,-s*u*k,s*(TWO*u.sq()-ONE)*k*k)
    b = Jet(s*u,c*u,s*k,-Q(3)*s*u*k*k)
    one = Jet(ONE,Q(0),Q(0),Q(0))
    pi = Jet(PI,Q(0),Q(0),Q(0))
    lo,hi,m,n = one-a,one+a,one+b,one-b
    d = angle(lo,m)+angle(m,lo)
    e = angle(n,hi)
    g = angle(hi,n)
    z = (angle(lo,n)+angle(n,lo)+angle(m,hi)+angle(hi,m)-pi).half()
    fa = pi+pi-z-z-d
    fb = fa+z-e
    return fa,fb,e-z,z.v,e.v,g.v


def basic(t,u):
    a,b,_,z,e,g = values(t,u)
    return min(-a.t.h,-b.t.h,z.l,(RIGHT-z).l,(PI-z-g).l,(PI-z-e).l,
               (PI-z-a.v).l,(z+e-a.v).l,(PI-z-b.v).l,(z+g-b.v).l,
               (z+e-RIGHT).l if u.l<0 else S)>0


def compare(t,u):
    a,b,f,*_ = values(t,u)
    # On the two zero curves, and in the transition strip.
    if u.h<=Q('-.74').h:
        return a.v.l>0 or a.v.h<0 or f.v.h<0
    if u.l>=Q('-.65').l:
        return b.v.l>0 or b.v.h<0 or f.v.l>0
    return (f.u*a.t-f.t*a.u).h<0


def critical(t,u):
    a,b,*_ = values(t,u)
    if a.v.l<=0<=a.v.h or b.v.l<=0<=b.v.h:
        # Mean-value enclosure can rule out a zero away from the root curve.
        mt,mu = I((t.l+t.h)//2),I((u.l+u.h)//2)
        for f,mid in zip((a,b),values(mt,mu)):
            f.v = mid.v+f.t*(t-mt)+f.u*(u-mu)
    if a.v.l<=0<=a.v.h and u.l<=Q('-.65').h:
        if u.h<=Q('-.94').h:
            if a.uu.h>=0:
                return False
        elif a.u.h>=0:
            return False
    if b.v.l<=0<=b.v.h and u.h>=Q('-.74').l:
        if u.h<=Q('-.30').h:
            return b.u.h<0
        if u.l>=Q('-.15').l:
            return b.u.l>0
        return b.uu.l>0
    return True


def mirror(t,u):
    b = values(t,u)[1]
    c = values(t,-u)[1]
    if u.l>=Q('-.1').l:
        return (b.u+c.u).l>0
    return (c.v-b.v).l>0


def certify(test,t,u,depth=0):
    if test(t,u):
        stats[test.__name__]+=1
        return
    assert depth<32,(test.__name__,t,u,values(t,u)[:2][0].v)
    if t.h-t.l>u.h-u.l:
        for v in t.split():
            certify(test,v,u,depth+1)
    else:
        for v in u.split():
            certify(test,t,v,depth+1)


def lower(t,u):
    a,b,*_ = values(t,u)
    return min(a.v.l,b.v.l)>0


def upper_a(t,u):
    return values(t,u)[0].v.h<0


def upper_b(t,u):
    return values(t,u)[1].v.h<0


stats = Counter()


def sweep():
    t = box('2.3','2.625')
    u = box(-1,'.4')
    certify(basic,t,u)
    certify(lower,Q('2.3'),u)
    certify(upper_a,Q('2.625'),box(-1,'-.65'))
    certify(upper_b,Q('2.625'),box('-.65',0))
    certify(mirror,t,box('-.4','-.1'))
    certify(mirror,t,box('-.1',0))
    print(stats,flush=True)
    for l,h in [(-1,'-.74'),('-.74','-.65'),('-.65',0)]:
        certify(compare,t,box(l,h))
    print(stats,flush=True)
    for l,h in [(-1,'-.94'),('-.94','-.65'),('-.65','-.30'),('-.30','-.15'),('-.15',0)]:
        certify(critical,t,box(l,h))
    print(stats,flush=True)


def inside_a(t,u):
    a,b,_,z,e,g = values(t,u)
    d = RIGHT-z
    return min(-a.t.h,(d+a.v*HALF).l,(e-d).l,
               (ONE+TWO*TWO.sqrt()*d*I(min(0,a.v.l),0)).l)>0


def inside_b(t,u):
    a,b,_,z,e,g = values(t,u)
    if t.h<=3*S and b.t.h>=0:
        return False
    if t.l>=3*S and b.v.h>=0:
        return False
    s = t*(TWO*(ONE+u.sq()).inv()).sqrt()
    length = (TWO+t.sq()+s*(ONE-u)).sqrt()
    area = (TWO+(ONE+s).sq()).sqrt()
    sin_b = I(0,min(S,max(0,-b.v.l)))
    sin_a = I(0,min(S,max(0,(a.v+z).h)))
    bound = TWO*(RIGHT-z)*(length*sin_b+TWO.sqrt()*sin_a)
    return (a.v+z).l>0 and bound.h<area.l


def persistent():
    certify(inside_a,box('2.3',3),box(-1,'-.65'))
    certify(inside_b,box('2.3',3),box(-1,0))
    certify(inside_b,box(3,10),box(-1,0))
    print(stats,flush=True)


def root(k,u):
    l,h = Q('2.3').l,Q('2.625').h
    # The endpoints are certified on the full direction intervals below.
    for _ in range(53):
        m = (l+h)//2
        f = values(I(m),u)[k].v
        if f.l>0:
            l=m
        elif f.h<0:
            h=m
        else:
            break
    return I(l,h)


def enclose(x):
    n = 10**10
    l,h = x.l*n//S,-(-x.h*n//S)
    assert h-l<=2,(l,h)
    return f'[{l},{h}]/10^10'


def locate(k,u):
    for _ in range(40):
        l,h = u.split()
        v = I(l.h)
        a,b,f,*_ = values(root(k,v),v)
        test = b.u if k else f.v
        if test.h<0:
            u=h
        else:
            assert test.l>0
            u=l
    # Recheck endpoint signs, then enclose the root uniformly over this tiny box.
    for sign,p in [(-1,u.l),(1,u.h)]:
        v = I(p)
        a,b,f,*_ = values(root(k,v),v)
        assert (Q(sign)*(b.u if k else f.v)).l>0
    # Add an outward margin and verify the two signs on the full interval.
    t0 = root(k,I((u.l+u.h)//2))
    t = I(t0.l-S//10**11,t0.h+S//10**11)
    assert values(I(t.l),u)[k].v.l>0 and values(I(t.h),u)[k].v.h<0
    phi = Q(45)+atan(u)*Q(180)*PI.inv()
    print(('switch','minimum')[k], 'u',enclose(u),'degrees',enclose(phi),'t',enclose(t))


def landmarks():
    locate(0,box('-.74','-.65'))
    locate(1,box('-.30','-.15'))
    for k,u in [(0,Q(-1)),(1,Q(0))]:
        print('endpoint',k,enclose(root(k,u)))


if __name__=='__main__':
    if not __debug__:
        sys.exit('Assertions required')
    landmarks()
    if '--points' not in sys.argv:
        sweep()
        persistent()
        print('PASS',sum(stats.values()),'interval cells')
