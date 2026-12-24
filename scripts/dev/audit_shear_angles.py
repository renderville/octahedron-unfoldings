"""Independent sign certificates for the shear threshold. Python integers only."""
from collections import Counter
from math import isqrt
import sys

S = 1 << 112


class I:
    """Closed interval [l/S, r/S]. Arguments to the constructor are scaled."""
    __slots__ = ('l', 'r')

    def __init__(self, l, r=None):
        self.l, self.r = l, l if r is None else r
        assert self.l <= self.r

    def __repr__(self):
        return f'[{self.l/S:.13g}, {self.r/S:.13g}]'

    def __neg__(a):
        return I(-a.r, -a.l)

    def __add__(a, b):
        return I(a.l + b.l, a.r + b.r)

    def __sub__(a, b):
        return I(a.l - b.r, a.r - b.l)

    def __mul__(a, b):
        p, q, r, t = a.l*b.l, a.l*b.r, a.r*b.l, a.r*b.r
        return I(min(p,q,r,t)//S, -(-max(p,q,r,t)//S))

    def sq(a):
        p, q = a.l*a.l, a.r*a.r
        return I(min(p,q)//S if a.out() else 0, -(-max(p,q)//S))

    def sqrt(a):
        assert a.l >= 0
        return I(isqrt(a.l*S), isqrt(a.r*S-1)+1 if a.r else 0)

    def __truediv__(a, b):
        assert b.l > 0
        return I(a.l*S//(b.r if a.l >= 0 else b.l),
                 -((-a.r*S)//(b.l if a.r >= 0 else b.r)))

    def out(a):
        return a.l > 0 or a.r < 0

    def mid(a):
        return I((a.l+a.r)//2)

    def split(a):
        c = a.mid().l
        assert a.l < c < a.r
        return I(a.l,c), I(c,a.r)


def num(n, d=1):
    assert d > 0
    return I(n*S//d, -(-n*S//d))


Z, U, D, F = map(num, (0,1,2,4))
half = num(1,2)
stats = Counter()


def cover(test, args, weights, depth=0):
    result = test(*args)
    if result:
        stats[result] += 1
        stats['depth'] = max(stats['depth'], depth)
        return
    assert depth < 90, (test.__name__, args, stats)
    i = max(range(len(args)), key=lambda j: weights[j]*(args[j].r-args[j].l))
    for part in args[i].split():
        cover(test, args[:i]+(part,)+args[i+1:], weights, depth+1)


def rad(p2, d):
    # 4(1-d) + d*p^2, monotone in p^2
    a,b = p2.l-4*S, p2.r-4*S
    return I(4*S+min(a*d.l,a*d.r)//S, 4*S-(-max(b*d.l,b*d.r)//S))


class State:
    """d=2/(2+h^2). w,n,p,e are tangents of W,-V,P,E divided by sqrt(d)."""
    def __init__(self, s, v, d):
        self.s, self.v, self.d = s,v,d
        self.a, self.b, self.c, self.f = a,b,c,f = s-U,v-U,v+U,s+U
        self.ha, self.hb, self.hc, self.hf = ha,hb,hc,hf = [
            rad(j.sq(), d).sqrt() for j in (a,b,c,f)]
        self.w, self.n = w,n = (f-b)/(hf+hb), (c-a)/(hc+ha)
        self.p, self.e = p,e = (a+b)/(ha+hb), c/hf
        # Positive factors suppressed in sin(Delta-P), sin(B) and sin(E-P).
        self.A = w+n-p*(U-d*w*n)
        self.G = e-p
        self.B = self.A*(U+d*p*e)+(U-d*w*n+d*p*(w+n))*self.G

    def first(self):
        # Partial derivatives in s,v at fixed d. Divide all angles by sqrt(d).
        s,v,d = self.s,self.v,self.d
        ha,hb,hc,hf = self.ha,self.hb,self.hc,self.hf
        w,n,p,e = self.w,self.n,self.p,self.e
        self.za, self.zc, self.zf = za,zc,zf = d*self.a/ha,d*self.c/hc,d*self.f/hf
        z = d.sqrt().r
        b = self.b
        r = d*b/hb if hb.l else I(-z,z)
        self.zb = zb = I(max(r.l,-z if b.l<0 else 0),min(r.r,z if b.r>0 else 0))
        self.iw, self.inn, self.ip, self.ie = iw,inn,ip,ie = [
            U/(j*(U+d*t.sq())) for j,t in ((hf+hb,w),(hc+ha,n),(ha+hb,p),(hf,e))]
        ws, wv = (U-w*zf)*iw, (-U-w*zb)*iw
        ns, nv = (-U-n*za)*inn, (U-n*zc)*inn
        ps, pv = (U-p*za)*ip, (U-p*zb)*ip
        es, ev = -e*zf*ie, ie
        self.As, self.Av = ws+ns-ps,wv+nv-pv
        self.Gs, self.Gv = es-ps,ev-pv
        self.Bs, self.Bv = self.As+self.Gs,self.Av+self.Gv
        self.Ap = self.As*v-self.Av*s
        self.Bp = self.Bs*v-self.Bv*s
        self.parts = (ws*v-wv*s, ns*v-nv*s, ps*v-pv*s, es*v-ev*s)

    def curvature(self, zb):
        # hb times B_{phi phi}/sqrt(d); zb is a possible part of d*b/hb.
        s,v,d = self.s,self.v,self.d
        ha,hb,hc,hf = self.ha,self.hb,self.hc,self.hf
        w,n,p,e = self.w,self.n,self.p,self.e
        za,zc,zf = self.za,self.zc,self.zf
        iw,inn,ip,ie = self.iw,self.inn,self.ip,self.ie
        wa,na,pa,ea = self.parts
        da,db,dc,df = za*v,-zb*s,-zc*s,zf*v
        if zb is not self.zb:
            wa = (v+s-w*(df+db))*iw
            pa = (v-s-p*(da+db))*ip
            if (wa+na-D*pa+ea).out():
                return True
        aa = -s*za+(d-za.sq())*v.sq()/ha
        bb = -v*zb
        cc = -v*zc+(d-zc.sq())*s.sq()/hc
        ff = -s*zf+(d-zf.sq())*v.sq()/hf

        def second(z,i,g,r,r2,l,l2):
            return (r2-z*l2-D*g*(l+d*z*r))*i

        ww = second(w,iw,wa,v+s,v-s,df+db,ff+bb)
        nn = second(n,inn,na,-s-v,s-v,dc+da,cc+aa)
        pp = second(p,ip,pa,v-s,-s-v,da+db,aa+bb)
        ee = second(e,ie,ea,-s,-v,df,ff)
        extra = (D*p*ip-w*iw)*s.sq()*(d-zb.sq())
        return (hb*(ww+nn-D*pp+ee)+extra).l > 0

    def rates(self, mode='junction'):
        # At the indicated zero, d derivatives of the normalized angles.
        # In mode B above d=1/8 the returned derivative is multiplied by hb.
        d = self.d
        ha,hb,hc,hf = self.ha,self.hb,self.hc,self.hf
        w,n,p,e = self.w,self.n,self.p,self.e
        if hb.l == 0 and (mode != 'B' or d.l < S//8):
            return None
        if d.l >= S//8:
            def term(z,r,t):
                return D*z/(d*r*t*(U+d*z.sq()))
            if mode == 'B':
                return (term(w,hf,U)-D*term(p,ha,U)
                        +hb*(term(n,hc,ha)+term(e,hf,hf)))
            pw = term(w,hf,hb)
            pn = term(n,hc,ha)
            pp = term(p,ha,hb)
            pe = term(e,hf,hf)
            return pw+pn-pp,pe-pp
        def dh(j,t):
            return (j.sq()-F)/(D*t)
        a,b,c,f = dh(self.a,ha),dh(self.b,hb),dh(self.c,hc),dh(self.f,hf)
        # At W-V=P the residual from changing sqrt(d) is add(w,n).
        def add(x,y):
            return x*y*(x+y)/((U+d*x.sq())*(U+d*y.sq()))
        aw,an = -w*(f+b)*self.iw,-n*(a+c)*self.inn
        ap,ae = -p*(a+b)*self.ip,-e*f*self.ie
        if mode == 'B':
            if (U-d*w*n).l <= 0:
                return None
            delta = (w+n)/(U-d*w*n)
            return aw+an-D*ap+ae+add(w,n)+add(delta,e)-add(p,p)
        return aw+an-ap+add(w,n),ae-ap


def ends(v,d):
    if v.l <= 3*S//2:
        l = State(num(3,2),I(v.l,min(3*S//2,v.r)),d)
        if l.A.l <= 0 or l.B.l <= 0:
            return
    if State(num(6),v,d).B.r < 0:
        return 'ends'


def critical_b(s,v,d,monotone=False):
    if s.r < v.l or s.r+v.r <= 2*S:
        return 'outside'
    st = State(s,v,d)
    if st.B.out() or st.A.r < 0 or st.G.l > 0:
        return 'excluded'
    st.first()
    if monotone:
        bd = st.rates('B')
        if bd and bd.r < 0:
            return 'growing'
        return
    if st.Bp.out():
        return 'slope'
    if st.curvature(st.zb):
        return 'curvature'
    if st.hb.r < S//3 and st.zb.r-st.zb.l > S//32:
        stack = [st.zb]
        while stack:
            z = stack.pop()
            if not st.curvature(z):
                if z.r-z.l <= S//32:
                    return
                stack.extend(z.split())
        return 'split'


def junction(s,v,d):
    if s.r < v.l or s.r+v.r <= 2*S:
        return 'outside'
    st = State(s,v,d)
    if st.A.out() or st.G.out() or st.B.out():
        return 'excluded'
    st.first()
    det = st.As*st.Gv-st.Av*st.Gs
    if det.r >= 0 or st.Bp.r >= 0:
        return
    rates = st.rates()
    if not rates:
        return
    ad,gd = rates
    ds,dv = st.Av*gd-st.Gv*ad,st.Gs*ad-st.As*gd
    if (v*ds-s*dv).l > 0 and (s*ds+v*dv).l > 0:
        return 'oriented'


class Tangent:
    """A value and its derivative along a single specified direction."""
    __slots__ = ('val', 'dot')

    def __init__(self, val, dot=Z):
        self.val, self.dot = val, dot

    def __add__(a,b):
        if isinstance(b,I):
            return Tangent(a.val+b,a.dot)
        return Tangent(a.val+b.val,a.dot+b.dot)

    def __sub__(a,b):
        if isinstance(b,I):
            return Tangent(a.val-b,a.dot)
        return Tangent(a.val-b.val,a.dot-b.dot)

    def __mul__(a,b):
        if isinstance(b,I):
            return Tangent(a.val*b,a.dot*b)
        return Tangent(a.val*b.val,a.dot*b.val+a.val*b.dot)

    def __truediv__(a,b):
        v = a.val/b.val
        return Tangent(v,(a.dot-v*b.dot)/b.val)

    def sq(a):
        return Tangent(a.val.sq(),D*a.val*a.dot)

    def sqrt(a):
        v = a.val.sqrt()
        return Tangent(v,a.dot/(D*v))


def regular(x,q,d):
    """F and F_x at fixed t^2=x^2+q and d. Also usable with Tangents."""
    def mean(sign):
        p = x+sign
        k = (d*(-U)+U)*F
        l = k+d*(p.sq()+q)
        # Discriminant of N^2; l_x = 2*sign*d.
        j = k.sq()+k*d*D*(p.sq()+q)+d.sq()*(p.sq()-q).sq()
        if isinstance(j,I) and j.l <= 0:
            return None
        j = j.sqrt()
        N = ((l+j)*half).sqrt()
        if isinstance(N,I) and N.l <= 0:
            return None
        jx = (k*d*D*sign+d.sq()*(p.sq()-q)*(p+x)*D)/j
        nx = (d*D*sign+jx)/(N*F)
        u = p/N
        ux = (nx*u*(-U)+U)/N
        return N,nx,u,ux
    a,b = mean(U),mean(-U)
    if a is None or b is None:
        return None
    m,mx,w,wx = a
    _,_,u,ux = b
    l = (x-U)*m+d*q*w
    lx = m+(x-U)*mx+d*(q*wx-x*D*w)
    return x*F-(w+u)*l, (wx+ux)*l*(-U)+F-(w+u)*lx


def critical_a(s,v,d):
    if s.r < v.l or s.r+v.r <= 2*S:
        return 'outside'
    st = State(s,v,d)
    if st.A.out() or st.G.r < 0 or st.B.r < 0:
        return 'excluded'
    x,q = (s+v)*half,((s-v)*half).sq()
    first = regular(x,q,d)
    if not first:
        return
    f,fx = first
    if f.out():
        return 'excluded'
    st.first()
    rates = st.rates()
    if rates is None or rates[0].r >= 0:
        return
    if fx.out():
        return 'growing and nonstationary'
    if not (d.l > S//2 and d.r < 2*S//3):
        return
    _,g = regular(Tangent(x,U),Tangent(q,-D*x),Tangent(d))
    if g.dot.l <= 0:
        return
    # At F_x=0, t^2 differentiates to -F_d/F_{t^2}.
    fd,_ = regular(Tangent(x),Tangent(q),Tangent(d,U))
    ft,_ = regular(Tangent(x),Tangent(q,U),Tangent(d))
    if ft.dot.r >= 0 or fd.dot.r >= 0:
        return
    dt2 = fd.dot/(-ft.dot)
    # At fixed phi, x'=x*(t^2)'/(2t^2); show F_x increases with d
    # along that direction. Then x/sqrt(t^2) decreases at the minimum.
    dx = x*dt2/(D*(x.sq()+q))
    _,flow = regular(Tangent(x,dx),Tangent(q,dt2-D*x*dx),Tangent(d,U))
    if flow.dot.l > 0:
        return 'minimum and motion'


def axis(d):
    # d r^4 + (2-4d) r^2 -8(1-d) = 0,
    # r^2 = 2 + 4(1-d)/(1+sqrt(1+4d(1-d))).
    def value(z):
        return U+(D+F*(U-z)/(U+(U+F*z*(U-z)).sqrt())).sqrt()
    t = I(value(I(d.r)).l,value(I(d.l)).r)
    r = t-U
    dt = -(r.sq().sq()-F*r.sq()+num(8))/(F*r*(d*(r.sq()-D)+U))
    return t,dt


def mixed(u,d):
    t,dt = axis(d)
    x,q = u*t,(U-u.sq())*t.sq()
    _,fx = regular(Tangent(x,u*dt),Tangent(q,D*(U-u.sq())*t*dt),Tangent(d,U))
    if (dt*fx.val+t*fx.dot).l > 0:
        return 'mixed'


def above_diagonal(s,v,d):
    if s.r < v.l or s.r+v.r <= 2*S:
        return 'outside'
    st = State(s,v,d)
    if st.A.out() or st.G.r < 0 or st.B.r < 0:
        return 'excluded'
    if d.r < S//2 and st.G.l > 0:
        return 'inactive comparison'
    if State((s.sq()+v.sq()).sqrt(),Z,d).B.r < 0:
        return 'higher'


def crossing(v,d,diagonal=False):
    # At an equal radius, sign of B along the axis radius at fixed angle.
    t,dt = axis(d)
    if v.l > t.r:
        return 'outside'
    v = I(v.l,min(v.r,t.r))
    ss = D*t.sq()-v.sq()
    if ss.l <= 0:
        return
    s = ss.sqrt()
    st = State(s,v,d)
    if st.B.out() or st.A.r < 0:
        return 'excluded'
    st.first()
    if not diagonal and st.Bp.out():
        return 'slope'
    bd = st.rates('B')
    if bd is None:
        return
    if d.l >= S//8:
        bd = bd/st.hb
    if (bd+(s*st.Bs+v*st.Bv)*dt/t).r < 0:
        return 'simple zero'


def on_b(r,d):
    # r=v/s. Use only in the interior of the height range.
    s = I(3*S//2,6*S)
    for _ in range(96):
        z = s.mid()
        b = State(z,z*r,d).B
        if not b.out():
            break
        s = s.split()[int(b.l>0)]
    return State(s,s*r,d)


def isolate(d,minimum=False):
    # Bracket r via the sign of A on B, then (optionally) B_phi.
    r = I(0,S)
    for _ in range(72):
        st = on_b(r.mid(),d)
        if st.A.r < 0:
            right = False
        elif st.A.l > 0:
            right = True
            if minimum:
                st.first()
                assert st.Bp.out()
                right = st.Bp.l > 0
        else:
            raise AssertionError((d,r,minimum))
        r = r.split()[int(right)]
    st = on_b(r,d)
    x,q = (st.s+st.v)*half, ((st.s-st.v)*half).sq()
    return x,q,(x.sq()+q).sqrt()


def compact(h):
    return D/(D+h.sq())


def diagonal_gap(h):
    d = compact(h)
    return State(D.sqrt()*axis(d)[0],Z,d).B


def landmarks():
    x,_,t = isolate(num(17,32))
    assert (x/t).l > 15*S//16
    for label,a,b,k in [('h1',11506844786,11506844787,10),
                        ('h2',12011151255,12011151256,10),
                        ('h0',1260541827613,1260541827614,12),
                        ('h*',2465635541,2465635542,9)]:
        for n,sign in ((a,-U),(b,U)):
            d = compact(num(n,10**k))
            t0 = axis(d)[0]
            if label != 'h*':
                assert 17*S//32 < d.l < d.r < 5*S//8
            if label == 'h0':
                gap = -regular(t0,Z,d)[1]
            else:
                x,q,t = isolate(d,label=='h*')
                gap = -regular(x,q,d)[1] if label == 'h1' else t-t0
            assert (gap*sign).l > 0, (label,d,gap)
        print(label, a,b,'/ 10^',k,flush=True)
    a,b = 2*10**12,24*10**11
    while b-a>1:
        n = (a+b)//2
        z = diagonal_gap(num(n,10**12))
        assert z.out()
        if z.l>0:
            b = n
        else:
            a = n
    assert diagonal_gap(num(a,10**12)).r < 0 < diagonal_gap(num(b,10**12)).l
    h = I(num(a,10**12).l,num(b,10**12).r)
    t = axis(compact(h))[0]
    print('hd',a,b,'/ 10^12, t',t.l*10**11//S,-(-t.r*10**11//S),'/ 10^11')



def example():
    d,t,r = compact(num(3)),num(293,100),num(1,12)
    s = t*(D/(U+r.sq())).sqrt()
    assert axis(d)[0].r < t.l
    assert State(s,s*r,d).B.r < 0
    assert State(t*D.sqrt(),Z,d).B.l > 0
    print('h=3, t=293/100: axis excluded, v/s=1/12 excluded, diagonal allowed')


def run(label):
    stats.clear()
    if label == 'ends':
        cover(ends,(I(0,6*S),I(0,S)),(1,4))
    elif label == 'events':
        landmarks()
        return
    elif label == 'example':
        example()
        return
    elif label == 'mixed':
        cover(mixed,(I(15*S//16,S),I(17*S//32,5*S//8)),(1,1))
    elif label == 'compare':
        cover(above_diagonal,(I(3*S//2,6*S),I(0,6*S),I(0,S)),(1,1,5))
    elif label == 'cross':
        cover(crossing,(I(0,3*S),I(0,5*S//8)),(1,5))
        print('cross minimum',dict(stats),flush=True)
        stats.clear()
        label = 'cross diagonal'
        cover(lambda d: crossing(Z,d,True),(I(0,5*S//8),),(1,))
    elif label in ('junction','B','growB','A'):
        test = {'junction':junction, 'B':critical_b, 'A':critical_a,
                'growB':lambda *args: critical_b(*args,monotone=True)}[label]
        cover(test,(I(3*S//2,6*S),I(0,6*S),I(0,S)),(1,1,5))
    else:
        raise ValueError(label)
    print(label, dict(stats), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    for label in sys.argv[1:] or ('ends','junction','B','growB','A',
                                 'mixed','compare','cross','events','example'):
        run(label)
    print('PASS')
