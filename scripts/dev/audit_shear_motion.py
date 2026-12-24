"""Direction of the oblique B minimum, from zero height to infinity."""
from collections import Counter
from audit_shear_angles import I, S, Z, U, D, F, num, half, Tangent


class Second:
    """Value and first two derivatives along a line."""
    __slots__ = ('val','dot','dd')

    def __init__(self,val,dot=Z,dd=Z):
        self.val,self.dot,self.dd = val,dot,dd

    def __add__(a,b):
        return Second(a.val+b.val,a.dot+b.dot,a.dd+b.dd)

    def __sub__(a,b):
        return Second(a.val-b.val,a.dot-b.dot,a.dd-b.dd)

    def __mul__(a,b):
        return Second(a.val*b.val,a.dot*b.val+a.val*b.dot,
                      a.dd*b.val+D*a.dot*b.dot+a.val*b.dd)

    def __truediv__(a,b):
        v = a.val/b.val
        l = (a.dot-v*b.dot)/b.val
        return Second(v,l,(a.dd-v*b.dd-D*l*b.dot)/b.val)

    def sqrt(a):
        v = a.val.sqrt()
        l = a.dot/(D*v)
        return Second(v,l,(a.dd-D*l.sq())/(D*v))


def system(s,z,r,small):
    # small: r=h, z=(v-1)/h. Otherwise r=d, z=v.
    C = type(s)
    one,two,four = C(U),C(D),C(F)
    if small:
        v = one+r*z
        d = two/(two+r*r)
        m = (d*(two+z*z)).sqrt()
        hb = r*m
        zb = d*z/m
    else:
        d,v = r,z
    a,b,c,f = s-one,v-one,v+one,s+one
    def norm(t):
        return (four+d*(t*t-four)).sqrt()
    if not small:
        hb = norm(b)
        zb = d*b/hb
    ha,hc,hf = norm(a),norm(c),norm(f)
    # Do the rotation at fixed h and t, before changing coordinates.
    da,db,dc,df = d*a*v/ha, C(Z)-zb*s,C(Z)-d*c*s/hc,d*f*v/hf

    def term(p,q,dp,dq):
        t = p/q
        return t,(dp-t*dq)/(q+d*t*p)

    w,dw = term(f-b,hf+hb,v+s,df+db)
    n,dn = term(c-a,hc+ha,C(Z)-s-v,dc+da)
    p,dp = term(a+b,ha+hb,v-s,da+db)
    e,de = term(c,hf,C(Z)-s,df)
    # Imaginary part of (1+iw)(1+in)(1+ie)(1-ip)^2 with i^2=-d.
    real = one-d*w*n-d*(w+n)*e
    imag = w+n+(one-d*w*n)*e
    return imag*(one-d*p*p)-two*p*real, dw+dn+de-two*dp, e-p, v


def line(s,z,r,small,ds=Z,dz=Z,dr=Z,kind=Tangent):
    return system(kind(s,ds),kind(z,dz),kind(r,dr),small)


def inverse(s,z,r,small):
    a,b,*_ = line(s,z,r,small,ds=U)
    c,e,*_ = line(s,z,r,small,dz=U)
    det = a.dot*e.dot-c.dot*b.dot
    if det.l <= 0:
        return None
    def solve(f,g):
        return (c.dot*g-e.dot*f)/det,(b.dot*f-a.dot*g)/det
    return solve


def guess(r,small):
    if small:
        s,z = num(5).sqrt()+r,half.sqrt()-r
    else:
        s,z = num(5)-D*r,r
    for _ in range(9):
        a,b,*_ = line(s,z,r,small)
        solve = inverse(s,z,r,small)
        if not solve:
            return
        ds,dz = solve(a.val,b.val)
        s,z = (s+ds).mid(),(z+dz).mid()
        if max(abs(ds.l),abs(ds.r),abs(dz.l),abs(dz.r)) < S//10**24:
            break
    return s,z


def certify(r,small):
    mid = r.mid()
    center = guess(mid,small)
    if center is None:
        return
    s,z = center
    w = max((r.r-r.l)*(2 if small else 7),S//10**22)
    pad = I(-w,w)
    if not small and r.l == 0:
        if (s+pad-num(5)).out() or (z+pad).out():
            return
    solve = inverse(s+pad,z+pad,r,small)
    if not solve:
        return
    a,b,*_ = line(s,z,mid,small)
    c,e,*_ = line(s,z,r,small,dr=U)
    u,v = solve(a.val+c.dot*(r-mid),b.val+e.dot*(r-mid))
    if min(u.l,v.l) <= -w or max(u.r,v.r) >= w:
        return
    x,y = s+u,z+v
    solve = inverse(x,y,r,small)
    if not solve:
        return
    a,b,g,p = line(x,y,r,small,dr=U)
    if (x-p.val).l <= 0 or (x+p.val).l <= 2*S or g.val.r >= 0:
        return
    ds,dz = solve(a.dot,b.dot)
    dv = y+r*dz if small else dz
    if p.val.l <= 0 and (small or r.l != 0 or dv.l <= 0):
        return
    sign = p.val*ds-x*dv
    if sign.out():
        return sign,False
    if not small:
        return
    f,g,*_ = line(x,y,r,small,ds,dz,U,Second)
    dds,ddz = solve(f.dd,g.dd)
    if (p.val*dds-x*(D*dz+r*ddz)).l > 0:
        return sign,True


def check(r,small,stats,depth=0):
    if depth >= 5:
        answer = certify(r,small)
        if answer:
            sign,turn = answer
            if small or sign.r < 0:
                stats['turn' if turn else 'sign'] += 1
                stats['depth'] = max(stats['depth'],depth)
                return
    assert depth < 36,(r,small,stats)
    for p in r.split():
        check(p,small,stats,depth+1)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    for small,end in ((True,half),(False,num(8,9))):
        stats = Counter()
        check(I(0,end.r),small,stats)
        print('h' if small else 'd',dict(stats),flush=True)
    for n,sign in ((3571924250,-U),(3571924251,U)):
        assert (certify(num(n,10**11),True)[0]*sign).l > 0
    print('PASS')
