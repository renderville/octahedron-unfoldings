"""Integer interval proof across the exchange of two global minima."""
from collections import Counter
from check_direction_angles import I, S, box, Q, ONE, TWO, HALF, RIGHT, PI, atan

H = box('2.375','2.5')
L,R = Q('2.75'),Q('2.9375')
T = I(L.l,R.h)
U = box(-1,0)
M = box('-.15','-.05')


def values(h,t,u):
    # Tuples hold value, t derivative, phi derivative, phi second derivative,
    # and h derivative. Here u=tan(phi-pi/4), not the differentiation variable.
    k = TWO*h.sq()
    ih = h.inv()
    scale = (TWO*(ONE+u.sq()).inv()).sqrt()
    s = t*scale
    v = -s*u
    def arg(p,pt,dp,ddp):
        hp = (k+p.sq()).sqrt()
        return p,pt,dp,ddp,hp,hp.inv()
    a = arg(s-ONE,scale,v,-s)
    b = arg(v-ONE,-scale*u,-s,-v)
    c = arg(v+ONE,-scale*u,-s,-v)
    f = arg(s+ONE,scale,v,-s)
    def neg(p):
        x,r,d,w,h,i = p
        return -x,-r,-d,-w,h,i
    def pair(m,n):
        p,pt,dp,ddp,hp,ip = m
        q,qt,dq,ddq,hq,iq = n
        r = (p+q)*(hp+hq).inv()
        g = (ONE+r.sq()).inv()
        cos = (ONE-r.sq())*g
        sin = TWO*r*g
        d = dp*ip+dq*iq
        dd = ip*(ddp-p*(ip*dp).sq())+iq*(ddq-q*(iq*dq).sq())
        return (atan(r),HALF*cos*(pt*ip+qt*iq),HALF*cos*d,
                HALF*cos*(dd-sin*d.sq()),-HALF*cos*ih*(p*ip+q*iq))
    def single(m,n):
        p,pt,dp,ddp,hp,ip = m
        q,qt,dq,ddq,hq,iq = n
        inv = (k+p.sq()+q.sq()).inv()
        d = (hq*dp-p*q*iq*dq)*inv
        ddh = iq*(q*ddq+k*(iq*dq).sq())
        return (atan(p*iq),(hq*pt-p*q*iq*qt)*inv,d,
                (hq*ddp-p*ddh-TWO*d*(p*dp+q*dq))*inv,-p*TWO*h*iq*inv)
    P,W,V,E = pair(a,b),pair(f,neg(b)),pair(a,neg(c)),single(c,f)
    delta = [w-v for w,v in zip(W,V)]
    A = [TWO*(d-p) for d,p in zip(delta,P)]
    B = [d-TWO*p+e for d,p,e in zip(delta,P,E)]
    return A,B,delta[0],RIGHT-E[0],atan(c[4]*f[0].inv())


def basic(h,t,u):
    a,b,d,e,g = values(h,t,u)
    z = RIGHT-d
    return min(-a[1].h,-b[1].h,z.l,d.l,(PI-z-g).l,(PI-z-e).l,
               (PI-z-a[0]).l,(z+e-a[0]).l,(PI-z-b[0]).l,(z+g-b[0]).l,
               a[3].l,b[3].l)>0


def mirror(h,t,u):
    return (values(h,t,u)[1][2]+values(h,t,-u)[1][2]).l>0


def axis(h):
    r = TWO-h.sq()
    return ONE+((r+(r.sq()+Q(16)*h.sq()).sqrt())*HALF).sqrt()


def growth(h,t,u):
    x = axis(h)-ONE
    # h^2 = w(w-2)/(4-w), w=x^2
    w = x.sq()
    dt = h*(Q(4)-w)*((TWO*w-TWO+h.sq())*x).inv()
    b = values(h,axis(h),u)[1]
    return (b[4]+b[1]*dt).l>0


stats = Counter()


def prove(test,h,t,u,depth=0):
    if test(h,t,u):
        stats[test.__name__]+=1
        return
    assert depth<38,(test.__name__,h,t,u)
    args = [h,t,u]
    i = max(range(3),key=lambda j: (args[j].h-args[j].l)*(1,1,3)[j])
    for v in args[i].split():
        args[i] = v
        prove(test,*args,depth+1)


def boundary(h,t,u):
    a,b,*_ = values(h,t,u)
    if t.l==L.l:
        return min(a[0].l,b[0].l)>0
    if u.h<-S//2:
        return b[0].l>0
    if u.l> -S//4:
        return a[0].l>0 and b[0].h<0
    return max(a[0].h,b[0].h)<0


def slope(h,t,u):
    d = values(h,t,u)[1][2]
    return d.h<0 if u.h<-S//10 else d.l>0


def sweep():
    prove(basic,H,T,box(-1,'.25'))
    print(stats,flush=True)
    prove(mirror,H,T,box('-.25',0))
    prove(boundary,H,L,U)
    for x in (-1,'-.37','-.2',0):
        prove(boundary,H,R,Q(x))
    for x in ('-.15','-.05'):
        prove(slope,H,T,Q(x))
    prove(growth,H,L,M)
    print(stats,flush=True)


def inside_a(h,t,u):
    a,b,d,e,g = values(h,t,u)
    alpha = d+HALF*a[0]
    length = TWO*TWO.sqrt()*d*I(min(0,a[0].l),0)
    return min(-a[1].h,alpha.l,(e-alpha).l,(ONE+length).l)>0


def inside_b(h,t,u):
    a,b,d,e,g = values(h,t,u)
    if t.h<=4*S and b[1].h>=0:
        return False
    if t.l>=4*S and b[0].h>=0:
        return False
    s = t*(TWO*(ONE+u.sq()).inv()).sqrt()
    length = (ONE+h.sq()+t.sq()+s*(ONE-u)).sqrt()
    area = (TWO*h.sq()+(ONE+s).sq()).sqrt()
    alpha = a[0]+RIGHT-d
    bound = TWO*d*(length*I(0,min(S,max(0,-b[0].l)))+TWO.sqrt()*I(0,min(S,max(0,alpha.h))))
    return alpha.l>0 and bound.h<area.l


def persistent():
    prove(inside_a,H,box('2.75',4),box(-1,'-.2'))
    prove(inside_b,H,box('2.75',4),U)
    prove(inside_b,H,box(4,20),U)
    print(stats,flush=True)


def bisect_sign(fn,x,n):
    for _ in range(n):
        left,right = x.split()
        sign = fn(I(left.h))
        if sign.l>0:
            x = left
        elif sign.h<0:
            x = right
        else:
            break
    return x


def exchange():
    # Convexity gives a uniform lower bound via a tangent at a point.
    def compare(h):
        t = axis(h)
        j = bisect_sign(lambda u: values(h,t,u)[1][2],M,48)
        u = I((j.l+j.h)//2)
        b = values(h,t,u)[1]
        bound = b[0]+b[2]*I(-S//8,S//8)
        return I(bound.l,b[0].h)
    h = bisect_sign(compare,H,38)
    assert compare(I(h.l)).h<0 and compare(I(h.h)).l>0
    assert h.h-h.l<S//10**12
    t = axis(h)
    j = bisect_sign(lambda u: values(h,t,u)[1][2],M,42)
    assert values(h,t,I(j.l))[1][2].h<0<values(h,t,I(j.h))[1][2].l
    assert j.h-j.l<S//10**10
    print('exchange',h,t,j,Q(45)+atan(j)*Q(180)*PI.inv())
    for v in (h,t,j,Q(45)+atan(j)*Q(180)*PI.inv()):
        print(v.l*10**9//S,-(-v.h*10**9//S),'scaled by 1e9')
    return h


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    exchange()
    sweep()
    persistent()
