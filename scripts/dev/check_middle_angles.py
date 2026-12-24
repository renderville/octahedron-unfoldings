"""First contacts and B extrema. All interval endpoints are integers / 2**72."""
from collections import Counter
from functools import lru_cache
import sys
from check_family_angles import (I,S,Q,box,ONE,TWO,HALF,PI,RIGHT,values,
                                 inside_a,axis,atan)
from check_middle_paths import BANDS


def mid(x):
    return I((x.l+x.h)//2)


def misses(x):
    return x.h<0 or x.l>0


def narrow(x,y):
    return I(max(x.l,y.l),min(x.h,y.h))


@lru_cache(16384)
def point(h,t,u):
    return values(I(h),I(t),I(u))[:2]


def centered(h,t,u,a,b):
    m,n,p = mid(h),mid(t),mid(u)
    du = (u-p)*(ONE+u.sq()).inv()
    for f,g in zip((a,b),point(m.l,n.l,p.l)):
        f[0] = narrow(f[0],g[0]+f[4]*(h-m)+f[1]*(t-n)+f[2]*du)


stats = Counter()


def prove(test,h,t,u,depth=0):
    if test(h,t,u):
        stats[test.__name__]+=1
        return
    assert depth<48,(test.__name__,h,t,u,values(h,t,u)[:2])
    args = [h,t,u]
    i = max(range(3),key=lambda j: (args[j].h-args[j].l)*(1,1,3)[j])
    for v in args[i].split():
        args[i] = v
        prove(test,*args,depth+1)


def basic(h,t,u):
    a,b,d,e,g = values(h,t,u)
    z = RIGHT-d
    return min(-a[1].h,-b[1].h,z.l,d.l,(PI-z-g).l,(PI-z-e).l,
               (PI-z-a[0]).l,(z+e-a[0]).l,(PI-z-b[0]).l,(z+g-b[0]).l)>0


def mirror(h,t,u):
    a,b,*_ = values(h,t,u)
    if b[0].h<0:
        return True
    centered(h,t,u,a,b)
    if b[0].h<0:
        return True
    ac,c,*_ = values(h,t,-u)
    centered(h,t,-u,ac,c)
    if c[0].l>0:
        return True
    # Integrate B_phi on the whole symmetric interval.
    return values(h,t,I(u.l,-u.l))[1][2].l>0


def lower(h,t,u):
    a,b,*_ = values(h,t,u)
    centered(h,t,u,a,b)
    return min(a[0].l,b[0].l)>0


def upper(h,t,u):
    a,b,*_ = values(h,t,u)
    centered(h,t,u,a,b)
    return min(a[0].h,b[0].h)<0


def switch(h,t,u):
    a,b,*_ = values(h,t,u)
    centered(h,t,u,a,b)
    if misses(a[0]) or misses(b[0]):
        return True
    return (u.l>Q('-.73').h and u.h<Q('-.36').l and
            (a[1]*b[2]-a[2]*b[1]).l>0)


def end(h,t,u):
    a,b,*_ = values(h,t,u)
    centered(h,t,u,a,b)
    if u.h==0:
        a,b = b,a
    return (misses(a[0]) or b[0].l>0) and (misses(b[0]) or a[0].h<0)


def critical(h,t,u):
    a,b,*_ = values(h,t,u)
    if misses(b[0]):
        return True
    centered(h,t,u,a,b)
    if misses(b[0]):
        return True
    if u.h<=Q('-.36').h:
        return b[2].h<0
    if u.l==0:
        return b[2].l>0
    return misses(b[2]) or b[3].l>0


def inside_b(h,t,u):
    a,b,d,e,g = values(h,t,u)
    if t.h<=cut.l and b[1].h>=0:
        return False
    if t.l>=cut.h and b[0].h>=0:
        centered(h,t,u,a,b)
        if b[0].h>=0:
            return False
    if (TWO*TWO.sqrt()*d).h<S:
        return True
    s = t*(TWO*(ONE+u.sq()).inv()).sqrt()
    length = (ONE+h.sq()+t.sq()+s*(ONE-u)).sqrt()
    area = (TWO*h.sq()+(ONE+s).sq()).sqrt()
    alpha = a[0]+RIGHT-d
    bound = TWO*d*(length*I(0,min(S,max(0,-b[0].l)))+TWO.sqrt()*I(0,min(S,max(0,alpha.h))))
    return bound.h<area.l


def sweep(band,mode):
    global cut
    l,r,p,q = [v*S//32 for v in band]
    h,t,u = I(l,r),I(p,q),box(-1,0)
    if mode=='core':
        prove(basic,h,t,box(-1,'.4'))
        prove(lower,h,I(p),u)
        prove(upper,h,I(q),u)
        for v in (Q(-1),Q(0)):
            prove(end,h,t,v)
        prove(switch,h,t,u)
        prove(critical,h,t,box('-.73','-.36'))
        prove(critical,h,t,box('-.36',0))
        prove(critical,h,t,Q(0))
    if mode=='mirror':
        prove(mirror,h,t,box('-.4',0))
    if mode=='tail':
        cut = Q('3.25') if l<3*S//2 else Q(4)
        prove(inside_a,h,I(p,cut.h),box(-1,'-.36'))
        prove(inside_b,h,I(p,cut.h),u)
        prove(inside_b,h,I(cut.l,20*S),u)
    print(band,stats,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    for mode in sys.argv[1:] or ['core','mirror','tail']:
        assert mode in ('core','mirror','tail')
        for band in BANDS:
            sweep(band,mode)
