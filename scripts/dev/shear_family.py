"""Numerical exploration of the height and direction of a central shear."""
import numpy as np
from shear_direction import key
from octa_general import ROUTES, scan, square


def contacts(h, phi, t):
    x, y = t*np.cos(phi), t*np.sin(phi)
    a, b, c, f = x+y-1, x-y-1, x-y+1, x+y+1
    ha, hb, hc, hf = (np.sqrt(2*h*h+p*p) for p in (a,b,c,f))
    p = np.arctan((a+b)/(ha+hb))
    delta = np.arctan((f-b)/(hf+hb))-np.arctan((a-c)/(ha+hc))
    return 2*(delta-p), delta-2*p+np.arctan(c/hf)


def thresholds(h, phi):
    lo = np.zeros_like(phi)
    hi = lo+6.
    for _ in range(48):
        t = (lo+hi)/2
        a,b = contacts(h,phi,t)
        ok = np.minimum(a,b)>0
        lo,hi = np.where(ok,t,lo),np.where(ok,hi,t)
    return t,a,b


def b_slope(h,phi,t):
    s = t*(np.cos(phi)+np.sin(phi))
    v = t*(np.cos(phi)-np.sin(phi))
    a,b,c,f = s-1,v-1,v+1,s+1
    def H(p):
        return np.hypot(p,np.sqrt(2)*h)
    def first(p,q,dp,dq):
        r = (p+q)/(H(p)+H(q))
        return .5*(1-r*r)/(1+r*r)*(dp/H(p)+dq/H(q))
    e = (-s*H(f)-c*f*v/H(f))/(c*c+H(f)**2)
    return first(f,-b,v,s)-first(a,-c,v,s)-2*first(a,b,v,-s)+e


def landmarks(h):
    left,right = np.zeros_like(h),np.full_like(h,np.pi/4)
    for _ in range(46):
        phi = (left+right)/2
        t,a,b = thresholds(h,phi)
        left,right = np.where(a<b,phi,left),np.where(a<b,right,phi)
    switch = (left+right)/2
    left,right = switch,np.full_like(h,np.pi/4)
    for _ in range(46):
        p = (left+right)/2
        ok = b_slope(h,p,thresholds(h,p)[0])<0
        left,right = np.where(ok,p,left),np.where(ok,right,p)
    return switch,(left+right)/2


def validate(h,switch,minimum):
    phi = np.r_[np.linspace(0,np.pi/4,181),switch,minimum]
    t,a,b = thresholds(h,phi)
    radii = np.stack([0*t,.25*t,.5*t,.75*t,.95*t,t-1e-6,t,t+1e-6,1.05*t,1.5*t,3*t,10*t])
    shapes = [square([x,y,h],[-x,-y,-h]) for x,y in
              zip((radii*np.cos(phi)).flat,(radii*np.sin(phi)).flat)]
    valid,gaps = scan(shapes)
    assert valid.all()
    data = gaps.reshape(*radii.shape,len(ROUTES))
    assert data[:6].min()>1e-10 and data[7:].min(axis=2).max()<-1e-10
    assert np.abs(data[6].min(axis=1)).max()<1e-10
    for i,row in enumerate(data[6]):
        expected = {'1:0201020' if a[i]<b[i] else '1:02012'}
        if i==181:
            expected = {'1:0201020','1:02012'}
        if i==180:
            expected.add('2:12102')
        hits = [key(*p) for p,g in zip(ROUTES,row) if g<1e-10]
        assert set(hits)==expected and len(hits)==2*len(expected),(h,i,hits,expected)
    print(f'{h:.10g} {np.degrees(switch):.7f} {np.degrees(minimum):.7f}',
          *(f'{v:.9f}' for v in t[[0,181,182,180]]),flush=True)
    return len(shapes)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    heights = np.array([.01,.05,.1,.25,.5,.75,1,1.2,1.260541827614,1.5,2,2.375,
                        2.4,2.45,2.465635541014,2.5,3,5,10,20,100])
    print('height switch_deg B_min_deg T_axis T_switch T_B_min T_diag')
    count = sum(validate(*row) for row in zip(heights,*landmarks(heights)))
    print('PASS',count,'shapes,',len(ROUTES),'paths per shape')
