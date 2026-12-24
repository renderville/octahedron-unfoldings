"""Explicit bounds on tan(pi/4-phi_min)/m, including arbitrarily small m."""
from check_tall_angles import I,S,Q,box,ONE,TWO,HALF,M,L,U,OUTER,values,bounds


def ratio(m,t,u):
    # Bbar_phi = -v + m*s*ratio. Remove the zeroth order analytically.
    s = t*(TWO*(ONE+u.sq()).inv()).sqrt()
    v = -s*u
    a,b,c,f = s-ONE,v-ONE,v+ONE,s+ONE
    def remainder(p,q,dp,dq):
        hp,hq = (ONE+m*p.sq()).sqrt(),(ONE+m*q.sq()).sqrt()
        z = ((p+q)*(hp+hq).inv()).sq()
        w = TWO*z*(ONE+m*z).inv()
        def loss(x,h):
            return (x.sq()*(h+ONE).inv()+w)*h.inv()
        return -HALF*(dp*loss(p,hp)+dq*loss(q,hq))
    hf = (ONE+m*f.sq()).sqrt()
    e = (c.sq()+f.sq()*hf*(hf+ONE).inv()+u*c*f*hf.inv())*(ONE+m*(f.sq()+c.sq())).inv()
    return remainder(f,-b,-u,ONE)-remainder(a,-c,-u,ONE)-TWO*remainder(a,b,-u,-ONE)+e


def check(m,t,u,lo,hi,depth=0):
    a,b,*_ = values(m,t,u)
    if b[2].l>0 or b[2].h<0:
        return 1
    bounds(m,t,u,a,b)
    if b[0].l>0 or b[0].h<0:
        return 1
    q = ratio(m,t,u)
    err = u+m*q
    if err.l>0 or err.h<0 or (lo.h<q.l and q.h<hi.l):
        return 1
    if m.l>0 and (lo*m+u).h<0 and (hi*m+u).l>0:
        return 1
    assert depth<66,(m,t,u,q)
    args = [m,t,u]
    i = max(range(3),key=lambda j:(args[j].h-args[j].l)*(50,1,4)[j])
    n = 0
    for v in args[i].split():
        args[i] = v
        n += check(*args,lo,hi,depth+1)
    return n


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    for h,lo,hi in [('2.5','1','4.5'),('10','3.3','4.1'),('100','3.98','4.02')]:
        upper = (TWO*Q(h).sq()).inv().h
        total = 0
        for i,r in enumerate(OUTER):
            if i*S//128>upper:
                break
            m = I(i*S//128,min(upper,(i+1)*S//128,M.h))
            total += check(m,I(L.l,r*S//64),U,Q(lo),Q(hi))
        print('PASS h >=',h,'bounds',lo,hi,'leaves',total,flush=True)
