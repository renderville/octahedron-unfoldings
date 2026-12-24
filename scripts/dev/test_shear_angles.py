"""High-precision regression, not used by the interval certificates."""
from pathlib import Path
import sys
from audit_shear_angles import S, I, U, D, Z, Tangent, State, isolate, regular

sys.path.insert(0,str(Path(__file__).with_name('.mathdeps')))
from mpmath import mp

mp.dps = 75
heights = ('0.0001','0.01','0.0357192425','0.1','0.5','1','1.15068447865',
           '1.20111512555','1.2605418276135','2.3617729088625','2.4656355415',
           '2.5','4','20','100')
checks = 0


def box(z):
    k = int(mp.floor(S*z))
    return I(k,k+1)


def center(interval):
    return mp.mpf(interval.l+interval.r)/(2*S)


def check(z,interval):
    global checks
    assert interval.l <= S*z <= interval.r,(z,interval)
    checks += 1


def raw(s,v,d):
    # Original unscaled half-sums of face angles.
    k = 4*(1-d)/d
    def h(x):
        return mp.sqrt(k+x*x)
    def j(a,b):
        return (mp.atan(a/h(b))+mp.atan(b/h(a)))/2
    delta = j(s+1,1-v)-j(s-1,-v-1)
    p = j(s-1,v-1)
    e = mp.atan((v+1)/h(s+1))
    return delta,p,e


def angle(s,v,d,i):
    z,p,e = raw(s,v,d)
    return (z-p,e-p,z-2*p+e)[i]/mp.sqrt(d)


def rotate(s,v,d,i,n=1):
    def fun(w):
        co,si = mp.cos(w),mp.sin(w)
        return angle(s*co+v*si,v*co-s*si,d,i)
    return mp.diff(fun,0,n)


def original(x,t2,d):
    y = mp.sqrt(t2-x*x)
    z,p,_ = raw(x+y,x-y,d)
    def mean(a):
        k = 4*(1-d)/d
        return mp.sqrt(d)*(mp.sqrt(k+(a+y)**2)+mp.sqrt(k+(a-y)**2))/2
    m,r = mean(x+1),mean(x-1)
    return ((mp.tan(z)-mp.tan(p))/mp.sqrt(d)
            *((x+1)/m+(x-1)/r)*(m*r+d*y*y))


def trial(h,minimum):
    d = 2/(2+h*h)
    db = box(d)
    xb,qb,tb = isolate(db,minimum)
    a,b = center(xb),mp.sqrt(center(qb))
    def equations(s,v):
        if minimum:
            return angle(s,v,d,2),rotate(s,v,d,2)
        return angle(s,v,d,0),angle(s,v,d,1)
    s,v = mp.findroot(equations,(a+b,a-b),tol=mp.mpf('1e-60'))
    x,y = (s+v)/2,(s-v)/2
    t2 = x*x+y*y
    check(x,xb)
    check(y*y,qb)
    check(mp.sqrt(t2),tb)
    st = State(box(s),box(v),db)
    st.first()
    for i,(ds,dv) in enumerate(((st.As,st.Av),(st.Gs,st.Gv),(st.Bs,st.Bv))):
        check(mp.diff(lambda w: angle(w,v,d,i),s),ds)
        check(mp.diff(lambda w: angle(s,w,d,i),v),dv)
    if minimum:
        bd = st.rates('B')
        if db.l >= S//8:
            bd = bd/st.hb
        check(mp.diff(lambda w: angle(s,v,w,2),d),bd)
        assert rotate(s,v,d,2,2)>0 and st.curvature(st.zb)
    else:
        for i,rate in enumerate(st.rates()):
            check(mp.diff(lambda w: angle(s,v,w,i),d),rate)
        for offset in ('0','0.01'):
            u = x-mp.mpf(offset)
            r = box(u)
            f,g = regular(Tangent(r,U),Tangent(box(t2-u*u),-D*r),Tangent(db,Z))
            def fun(w):
                return original(w,t2,d)
            check(fun(u),f.val)
            check(mp.diff(fun,u),g.val)
            check(mp.diff(fun,u,2),g.dot)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    for height in heights:
        trial(mp.mpf(height),False)
        trial(mp.mpf(height),True)
    print('PASS',len(heights),'heights,',checks,'interval comparisons at',mp.dps,'digits')
