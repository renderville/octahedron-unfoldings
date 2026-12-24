"""Strict minimum of B on the outer arc of the 45 degree sector, 0 < h <= 1."""
from collections import Counter
from check_small_turn import (I,S,ONE,TWO,HALF,Jet,box,atan,system,
                              certify,enclose,inside,ROOT,W0)

stats = Counter()


def outer(s,v,h,slope):
    # B and B_phi on the circle. slope encloses b/H(b) at b=h*w.
    a,b,c,f = s-ONE,v-ONE,v+ONE,s+ONE
    k = TWO*h.sq()
    def H(p):
        return (k+p.sq()).sqrt()
    ha,hb,hc,hf = map(H,(a,b,c,f))
    def pair(p,q,dp,dq):
        z = p*q.inv()
        return atan(z),(dp-z*dq)*(q+p*z).inv()
    W,dW = pair(f-b,hf+hb,v+s,f*v*hf.inv()-s*slope)
    V,dV = pair(a-c,ha+hc,v+s,a*v*ha.inv()-c*s*hc.inv())
    P,dP = pair(a+b,ha+hb,v-s,a*v*ha.inv()-s*slope)
    E,dE = pair(c,hf,-s,f*v*hf.inv())
    return W-V-TWO*P+E,dW-dV-TWO*dP+dE


def accepted(h,sm,wm,side,x):
    # side=0 uses w-wm as parameter. Otherwise v-vm = side*(h+x).
    vm = ONE+h*wm
    if side:
        v = vm+(h+x if side>0 else -h-x)
    else:
        w = wm+x
        v = ONE+h*w
    t2 = HALF*(sm.sq()+vm.sq())
    if v.h<0 or v.l>t2.sqrt().h:
        return 'outside'
    v = I(max(0,v.l),min(v.h,t2.sqrt().h))
    s2 = TWO*t2-v.sq()
    s = I(max(t2.l,s2.l),s2.h).sqrt()
    if s.l<=S:
        return
    if not side:
        # d B_phi / dw along the circle. Strict decrease covers
        # the central point and any part of the interval straddling it.
        G = system(Jet(s,-h*v*s.inv()),Jet(w,ONE),Jet(h))[1]
        if G.d.h<0:
            return 'slope'
        if x.l>=0 and G.v.h<0 or x.h<=0 and G.v.l>0:
            return 'sign'
    else:
        def ratio(u):
            return u*(TWO+u.sq()).sqrt().inv()
        if side>0:
            slope = I(ratio(I(wm.l)+ONE).l,S)
        else:
            slope = I(-S,ratio(I(wm.h)-ONE).h)
        b = v-ONE
        d = (TWO*h.sq()+b.sq()).sqrt()
        if d.l>0:
            exact = b*d.inv()
            slope = I(max(slope.l,exact.l),min(slope.h,exact.h))
        B,G = outer(s,v,h,slope)
        if B.l>0:
            return 'positive'
        if side>0 and G.h<0 or side<0 and G.l>0:
            return 'sign'


def cover(h,sm,wm,parent,side,x,depth=0):
    result = accepted(h,sm,wm,side,x)
    if result:
        stats[result]+=1
        stats['depth']=max(stats['depth'],depth)
        return
    assert depth<36,(h,sm,wm,side,x)
    if x.h-x.l>=4*(h.h-h.l):
        for u in x.split():
            cover(h,sm,wm,parent,side,u,depth+1)
    else:
        for u in h.split():
            a,b,*_ = enclose(u)
            assert inside(a,b,*parent)
            cover(u,a,b,parent,side,x,depth+1)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    for h,s,w,info in certify(box(0,1)):
        parent = enclose(h)[2:]
        if h.l==0:
            assert inside(ROOT,W0,*parent)
        # The center is interior and the two outer strips reach both ends.
        vm = ONE+h*w
        t = (HALF*(s.sq()+vm.sq())).sqrt()
        assert 0<vm.l<=vm.h<t.l<=t.h<4*S
        for side in (-1,0,1):
            cover(h,s,w,parent,side,box(0,4) if side else box(-1,1))
        stats['bands']+=1
        if stats['bands']%25==1:
            print(h,stats,flush=True)
    print('PASS',stats)
