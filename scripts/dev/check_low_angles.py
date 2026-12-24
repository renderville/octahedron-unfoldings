"""Directional thresholds on 0 < h <= 1. Integer interval arithmetic."""
from collections import Counter
from check_small_turn import (I,S,Q,box,ONE,TWO,HALF,atan,Jet,
                              angle,misses,ZERO)
from check_middle_extrema import regular
from check_family_angles import axis
from check_low_arcs import limits

stats = Counter()
O,D = Jet(ONE),Jet(TWO)


def derivatives(s,v,h,z,mirror=False):
    # d,e are both phi, or both v for the mirror comparison.
    # For H(b) omit the singular term of the second derivative.
    x,y = Jet(s,v,v,-s),Jet(v,-s,-s,-v)
    if mirror:
        x,y = Jet(s),Jet(v,ONE,ONE)
    a,b,c,f = x-O,y-O,y+O,x+O
    k = TWO*h.sq()
    def H(p):
        r = (p.v.sq()+k).sqrt()
        i = r.inv()
        d = p.v*i*p.d
        return Jet(r,d,d,i*(p.v*p.dd+k*(i*p.d).sq()))
    ha,hc,hf = map(H,(a,c,f))
    r = (k+b.v.sq()).sqrt()
    hb = Jet(r,z*b.d,z*b.d,z*b.dd)
    W = angle((f-b)/(hf+hb))
    V = angle((a-c)/(ha+hc))
    P = angle((a+b)/(ha+hb))
    E = angle(c/hf)
    def factor(p,q):
        return p*(p.sq()+q.sq()).inv()
    coef = TWO*factor((a+b).v,ha.v+r)-factor((f-b).v,hf.v+r)
    return D*(W-V-P),W-V-D*P+E,r,coef


def slope(v,h):
    b = v-ONE
    r = (b.sq()+TWO*h.sq()).sqrt()
    if r.l==0:
        return I(-S if b.l<0 else 0,S if b.h>0 else 0)
    z = b*r.inv()
    return I(max(-S,z.l),min(S,z.h))


def mirror(s,v,h):
    if limits(s,-v,h)[1].l>0:
        return True
    if v.h>=S:
        return False
    w = I(-v.h,v.h)
    return derivatives(s,w,h,slope(w,h),True)[1].d.h<0


def critical(s,v,h,z,level=0):
    _,b,r,coef = derivatives(s,v,h,z)
    if misses(b.d):
        return 'slope'
    if (r*b.dd+coef*s.sq()*(ONE-z.sq())).l>0:
        return 'curvature'
    if level<4 and z.h-z.l>S//16 and r.h<S//4:
        if all(critical(s,v,h,u,level+1) for u in z.split()):
            return 'split'


def active(s,v,h,b):
    # On A=0, B>=0, prove the sign using q=y^2.
    t = (HALF*(s.sq()+v.sq())).sqrt()
    u = -v*s.inv()
    g = regular(h,t,u)
    if g is None or g.d.h>=0:
        return False
    if b.l>0:
        return True
    if v.l<=S:
        return False
    a1,b1,*_ = derivatives(s,v,h,slope(v,h))
    # t*d/dt using the same first derivative formulas.
    k = TWO*h.sq()
    a,c,f = s-ONE,v+ONE,s+ONE
    p = v-ONE
    ha,hb,hc,hf = [(k+j.sq()).sqrt() for j in (a,p,c,f)]
    def rate(x,y,dx,dy):
        return (y*dx-x*dy)*(x.sq()+y.sq()).inv()
    db = p*v*hb.inv()
    da,dc,df = a*s*ha.inv(),c*v*hc.inv(),f*s*hf.inv()
    dp = rate(a+p,ha+hb,s+v,da+db)
    dd = rate(f-p,hf+hb,s-v,df+db)-rate(a-c,ha+hc,s-v,da+dc)
    de = rate(c,hf,v,df)
    return (TWO*(dd-dp)*b1.d-a1.d*(dd-TWO*dp+de)).l>0


def test(s,v,h):
    if v.l>s.h or s.h**2+v.h**2<6*S*S:
        return 'outside'
    a,b = limits(s,v,h)
    if b.h<0:
        return 'past'
    if a.l<=0:
        # A <= 0 <= B, alpha = Delta + A/2.
        p,q = s-ONE,v-ONE
        k = TWO*h.sq()
        P = atan((p+q)*((p.sq()+k).sqrt()+(q.sq()+k).sqrt()).inv())
        if (P+a).l<=0:
            return
        if a.h<0:
            return 'inside'
        if v.l==0 or not active(s,v,h,b):
            return
        stats['A']+=1
        if b.l<=0:
            stats['junction']+=1
    if not mirror(s,v,h):
        return
    if b.l>0:
        return 'clear'
    return critical(s,v,h,slope(v,h))


def cover(s,v,h,depth=0):
    tag = test(s,v,h)
    if tag:
        stats[tag]+=1
        stats['depth']=max(stats['depth'],depth)
        return
    assert depth<48,(s,v,h,limits(s,v,h),stats)
    args = [s,v,h]
    i = max(range(3),key=lambda j:args[j].h-args[j].l)
    for u in args[i].split():
        args[i] = u
        cover(*args,depth+1)


def ends(v,h,depth=0):
    if limits(Q(4),v,h)[1].h<0:
        stats['upper']+=1
        return
    assert depth<32,(v,h)
    if v.h-v.l>h.h-h.l:
        for w in v.split():
            ends(w,h,depth+1)
    else:
        for k in h.split():
            ends(v,k,depth+1)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    ends(box(0,4),box(0,1))
    for j in range(64):
        h = I(j*S//64,(j+1)*S//64)
        s = TWO.sqrt()*axis(h)
        assert s.h<4*S and limits(s,ZERO,h)[1].h<0
    print('ends',stats,flush=True)
    for j in range(4):
        cover(box('1.5',4),box(0,4),I(j*S//4,(j+1)*S//4))
        print(j,stats,flush=True)
    print('PASS')
