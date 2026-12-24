"""Numerical regression for the low-height theorem. Requires NumPy."""
import numpy as np
from octa_general import ROUTES, scan, square
from shear_direction import key
from shear_family import contacts, landmarks, thresholds
from check_low_angles import Q, S, derivatives, slope, limits

A,B,C = '1:0201020','1:02012','2:12102'
KEYS = np.array([key(*route) for route in ROUTES])


def cross_check(rng):
    # Compare the regularized derivatives against independent differences
    # from the angle functions, including b near zero on either side.
    for _ in range(256):
        h = rng.uniform(.03,1)
        t = rng.uniform(1.8,2.7)
        phi = rng.uniform(0,np.pi/4)
        s,v = (Q(float(t*(np.cos(phi)+j*np.sin(phi)))) for j in (1,-1))
        height = Q(float(h))
        z = slope(v,height)
        a,b,r,d = derivatives(s,v,height,z)
        def mid(i):
            return (i.l+i.h)/(2*S)
        step = .00002
        f = np.array(contacts(h,phi+np.arange(-2,3)*step,t))
        first = f@np.array([1,-8,0,8,-1])/(12*step)
        second = f[1]@np.array([-1,16,-30,16,-1])/(12*step**2)
        assert np.max(abs(first-[mid(a.d),mid(b.d)]))<1.e-9
        assert abs(second-mid(b.dd+d*s.sq()*(Q(1)-z.sq())*r.inv()))<3.e-5
        assert abs(mid(limits(s,-v,height)[1])-contacts(h,np.pi/2-phi,t)[1])<1.e-12


def check(h,sw,m,rng):
    p = np.sort(np.r_[0,sw*np.array([.01,.5,.99,1,1.01,1.5]),m,
                      np.pi/4-np.array([0,1.e-5,.001]),rng.uniform(0,np.pi/4,100)])
    t = thresholds(h,p)[0]
    j = np.searchsorted(p,m)
    assert np.all(np.diff(t[j:])>0) and np.all(np.diff(t[:j+1])<1.e-12)
    assert t[0]>t[-1]
    # Include points in the narrow interval after A and before B.
    lo,hi = t.copy(),t+2
    for _ in range(48):
        u = (lo+hi)*.5
        pos = contacts(h,p,u)[1]>0
        lo,hi = np.where(pos,u,lo),np.where(pos,hi,u)
    radii = np.stack([t*rng.random(t.shape),t-1.e-6,t,t+1.e-6,t*1.01,2*t,32+0*t])
    x,y = radii*np.cos(p),radii*np.sin(p)
    left = np.searchsorted(p,sw*np.array([0,.01,.5,.99]))
    mid = (t[left]+hi[left])*.5
    xx,yy = np.r_[x.ravel(),mid*np.cos(p[left])],np.r_[y.ravel(),mid*np.sin(p[left])]
    valid,g = scan([square([a,b,h],[-a,-b,-h]) for a,b in zip(xx,yy)])
    eps = 1.e-10
    assert valid.all() and g[-4:,KEYS==A].max()<-eps
    data = g[:-4].reshape(*radii.shape,len(ROUTES))
    assert data[:2].min()>eps and data[3:].min(axis=2).max()<-eps
    assert data[2].min()>-eps
    for angle,row in zip(p,data[2]):
        expected = {A} if angle<sw else {A,B} if angle==sw else {B}
        if angle==np.pi/4:
            expected.add(C)
        actual = KEYS[row<eps]
        assert set(actual)==expected and len(actual)==2*len(expected),(h,angle,actual,expected)
    print(f'{h:.8g} {np.degrees(sw):.9f} {np.degrees(m):.9f}',
          *(f'{u:.10f}' for u in t[[0,np.searchsorted(p,sw),j,-1]]),flush=True)
    return len(g)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    rng = np.random.default_rng(10457623)
    cross_check(rng)
    heights = np.r_[.001,.002,.005,.01,.035719242503,.1,.25,.5,.75,1,
                    10**rng.uniform(-3,0,24)]
    print('h switch_deg min_deg axis switch minimum diagonal')
    total = sum(check(*row,rng) for row in zip(heights,*landmarks(heights)))
    print('PASS',total,'shapes,',len(ROUTES),'paths each')
