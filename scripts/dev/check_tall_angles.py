"""Interval proof of the angular classification for 0 <= m <= 2/25."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import sys
from check_direction_angles import I,S,box,Q,ONE,TWO,HALF,RIGHT,PI,atan
from check_tall_paths import OUTER

ZERO,L,U = Q(0),Q('2.75'),box(-1,0)
M = Q('2/25')
ROOT2 = TWO.sqrt()


def angle(r,m):
    # atan(sqrt(m)*r)/sqrt(m), increasing in r, decreasing in m for r>0.
    def endpoint(x,j):
        if not j or not x:
            return I(x)
        w = I(j).sqrt()
        return atan(w*I(x))*w.inv()
    return I(endpoint(r.l,m.h if r.l>0 else m.l).l,
             endpoint(r.h,m.l if r.h>0 else m.h).h)


def values(m,t,u):
    # Normalized by sqrt(m). Derivatives w.r.t. t, phi, phi twice.
    scale = (TWO*(ONE+u.sq()).inv()).sqrt()
    s,v = t*scale,-t*scale*u
    def arg(p,pt,dp,ddp):
        hp = (ONE+m*p.sq()).sqrt()
        return p,pt,dp,ddp,hp,hp.inv()
    a = arg(s-ONE,scale,v,-s)
    b = arg(v-ONE,-scale*u,-s,-v)
    c = arg(v+ONE,-scale*u,-s,-v)
    f = arg(s+ONE,scale,v,-s)
    def neg(p):
        x,r,d,w,h,i = p
        return -x,-r,-d,-w,h,i
    def pair(j,k):
        p,pt,dp,ddp,hp,ip = j
        q,qt,dq,ddq,hq,iq = k
        r = (p+q)*(hp+hq).inv()
        g = (ONE+m*r.sq()).inv()
        cos = (ONE-m*r.sq())*g
        d = dp*ip+dq*iq
        dd = ip*(ddp-m*p*(ip*dp).sq())+iq*(ddq-m*q*(iq*dq).sq())
        return (angle(r,m),HALF*cos*(pt*ip+qt*iq),HALF*cos*d,
                HALF*cos*(dd-TWO*m*r*g*d.sq()))
    def single(j,k):
        p,pt,dp,ddp,hp,ip = j
        q,qt,dq,ddq,hq,iq = k
        inv = (ONE+m*(p.sq()+q.sq())).inv()
        d = (hq*dp-m*p*q*iq*dq)*inv
        ddh = m*iq*(q*ddq+(iq*dq).sq())
        return (angle(p*iq,m),(hq*pt-m*p*q*iq*qt)*inv,d,
                (hq*ddp-p*ddh-TWO*m*d*(p*dp+q*dq))*inv)
    P,W,V,E = pair(a,b),pair(f,neg(b)),pair(a,neg(c)),single(c,f)
    delta = [w-v for w,v in zip(W,V)]
    A = [TWO*(d-p) for d,p in zip(delta,P)]
    B = [d-TWO*p+e for d,p,e in zip(delta,P,E)]
    w = m.sqrt()
    return A,B,delta[0],RIGHT-w*E[0],RIGHT-atan(w*f[0]*c[5])


@lru_cache(16384)
def center(l,h,t,u):
    return values(I(l,h),I(t),I(u))[:2]


def bounds(m,t,u,a,b):
    n,p = I((t.l+t.h)//2),I((u.l+u.h)//2)
    du = (u-p)*(ONE+u.sq()).inv()
    for f,g in zip((a,b),center(m.l,m.h,n.l,p.l)):
        z = g[0]+f[1]*(t-n)+f[2]*du
        f[0] = I(max(f[0].l,z.l),min(f[0].h,z.h))


def prove(test,m,t,u,depth=0):
    if test(m,t,u):
        stats[test.__name__]+=1
        return
    assert depth<54,(test.__name__,m,t,u,values(m,t,u))
    args = [m,t,u]
    i = max(range(3),key=lambda j:(args[j].h-args[j].l)*(20,1,3)[j])
    for v in args[i].split():
        args[i] = v
        prove(test,*args,depth+1)


def basic(m,t,u):
    a,b,d,e,g = values(m,t,u)
    w = m.sqrt()
    z = RIGHT-w*d
    return min(-a[1].h,-b[1].h,z.l,d.l,
               (PI-z-w*a[0]).l,(z+e-w*a[0]).l,(PI-z-w*b[0]).l,
               (z+g-w*b[0]).l,a[3].l,b[3].l)>0


def mirror(m,t,u):
    a,b,d,e,g = values(m,t,u)
    w = m.sqrt()
    z = RIGHT-w*d
    return min(z.l,d.l,(PI-z-w*b[0]).l,(z+g-w*b[0]).l)>0


def upper(m,t,u):
    a,b,*_ = values(m,t,u)
    bounds(m,t,u,a,b)
    return min(a[0].h,b[0].h)<0


def switch(m,t,u):
    a,b,*_ = values(m,t,u)
    if b[2].h<0:
        return True
    bounds(m,t,u,a,b)
    return any(f[0].l>0 or f[0].h<0 for f in (a,b))


def axis(m):
    # w=(T0-1)^2 satisfies 2m w^2+(1-4m)w-4=0.
    def at(j):
        r = ONE-Q(4)*j
        return ONE+(Q(8)*(r+(r.sq()+Q(32)*j).sqrt()).inv()).sqrt()
    return I(at(I(m.h)).l,at(I(m.l)).h)


def minimum(m,t,u):
    t = axis(m)
    a,b,*_ = values(m,t,u)
    if b[0].l>0:
        return True
    bounds(m,t,u,a,b)
    return b[0].l>0


def diagonal(m,t,u):
    # At a zero of B on the diagonal, A>0 there and both >0 at a probe angle.
    a,b,*_ = values(m,t,u)
    if b[0].l>0 or b[0].h<0:
        return True
    bounds(m,t,u,a,b)
    if b[0].l>0 or b[0].h<0:
        return True
    if a[0].l<=0:
        return False
    v = -Q('.17')-TWO*m
    c,d,*_ = values(m,t,v)
    bounds(m,t,v,c,d)
    return min(c[0].l,d[0].l)>0


def end(m,t,u):
    return values(m,t,u)[0][0].l>0


def overlap(m,t,u):
    a,b,d,e,g = values(m,t,u)
    w = m.sqrt()
    bounds(m,t,u,a,b)
    # For t <= R at least one function is negative beyond the first zero.
    # For t >= R prove a negative value at every point of the box.
    def via_a():
        beta = d+HALF*a[0]
        chord = TWO*ROOT2*m*d*I(0,max(0,-a[0].l))
        if beta.l>0 and (e-w*beta).l>0 and chord.h<S:
            return True
        # Intersect two rays strictly inside the triangles, near their bases.
        beta = w*beta
        height = (HALF+m*(ONE+t.sq())).sqrt().inv()
        return (beta.l>-S//2 and beta.h<S//2 and
                chord.h<(Q('1.7')*I(min(S,height.l))).l)
    def via_b():
        if (TWO*ROOT2*w*d).h<S:
            return True
        s = t*(TWO*(ONE+u.sq()).inv()).sqrt()
        length = (HALF+m*(ONE+t.sq()+s*(ONE-u))).sqrt()
        area = (ONE+m*(ONE+s).sq()).sqrt()
        alpha = RIGHT+w*(a[0]-d)
        bound = TWO*w*d*(length*I(0,max(0,min(S,-(w*b[0]).l)))+
                          ROOT2*w*I(0,max(0,min(S,alpha.h))))
        return bound.h<area.l
    if b[0].h<0 and via_b():
        return True
    if a[0].h<0 and via_a():
        return True
    return t.h<=outer and (a[0].l>=0 or via_a()) and (b[0].l>=0 or via_b())


def run(job):
    global stats,outer
    i,mode = job
    stats = Counter()
    m = I(i*S//128,min((i+1)*S//128,M.h))
    r = I(OUTER[i]*S//64)
    t = I(L.l,r.h)
    assert L.h<axis(m).l and axis(m).h<r.l
    if mode=='core':
        prove(upper,m,r,U)
        prove(end,m,r,ZERO)
        prove(basic,m,t,U)
        prove(mirror,m,t,-U)
        prove(switch,m,t,U)
    elif mode=='compare':
        prove(minimum,m,ZERO,U)
        prove(diagonal,m,t,ZERO)
    elif mode=='tail':
        outer = r.h
        prove(overlap,m,t,U)
        prove(overlap,m,I(r.l,8*S),U)
    else:
        raise ValueError(mode)
    print(i,mode,stats,flush=True)
    return stats


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    modes = sys.argv[1:] or ['core','compare','tail']
    with ProcessPoolExecutor(max_workers=6) as pool:
        rows = list(pool.map(run,[(i,mode) for mode in modes for i in range(11)]))
    print('PASS',sum(rows,Counter()))
