"""Floating point cross-check of intermediate extrema from the original faces."""
import numpy as np
from shear_family import landmarks, thresholds, validate
from shear_direction import key
from octa_general import ROUTES, scan, square


def slope(h,p,t):
    s,v = t*(np.cos(p)+np.sin(p)),t*(np.cos(p)-np.sin(p))
    a,b,c,f = s-1,v-1,v+1,s+1
    def term(x,y,dx,dy):
        l,r = np.hypot(x,np.sqrt(2)*h),np.hypot(y,np.sqrt(2)*h)
        z = (x+y)/(l+r)
        return (1-z*z)/(1+z*z)*(dx/l+dy/r)
    return term(f,-b,v,s)-term(a,-c,v,s)-term(a,b,v,-s)


def profile(h):
    sw,m = landmarks(h)
    ts = thresholds(h,sw)[0]
    t0 = thresholds(h,0*h)[0]
    low,high = 0*h,sw.copy()
    for _ in range(44):
        p = (low+high)/2
        neg = slope(h,p,thresholds(h,p)[0])<0
        low,high = np.where(neg,p,low),np.where(neg,high,p)
    print('h u_switch phi_switch t_switch t_axis phi_min_or_end t_min_or_end t_Bmin t_diag slope_switch')
    for row in zip(h,np.tan(sw-np.pi/4),np.degrees(sw),ts,t0,np.degrees(p),
                   thresholds(h,p)[0],thresholds(h,m)[0],thresholds(h,0*h+np.pi/4)[0],slope(h,sw,ts)):
        print(' '.join(f'{v:.9f}' for v in row))
    return sw,m,p


def check_minima(h,p):
    t = thresholds(h,p)[0]
    assert np.max(np.abs(slope(h,p,t)))<1e-12
    assert all((thresholds(h,p+delta)[0]>t).all() for delta in (-.001,.001))
    shapes = []
    for z,a,r in zip(h,p,t):
        for v in (r-1.e-6,r,r+1.e-6):
            x,y = v*np.cos(a),v*np.sin(a)
            shapes.append(square([x,y,z],[-x,-y,-z]))
    ok,gaps = scan(shapes)
    assert ok.all()
    for before,at,after in gaps.reshape(-1,3,len(ROUTES)):
        assert before.min()>1e-10 and abs(at.min())<1e-10
        for row,eps in [(at,1e-10),(after,-1e-10)]:
            hits = [key(*r) for r,gap in zip(ROUTES,row) if gap<eps]
            assert hits==['1:0201020']*2
    return len(shapes)


if __name__=='__main__':
    import sys
    if not __debug__:
        raise SystemExit('Assertions required')
    h = np.array([1.,1.05,1.10,1.12,1.14,1.15,1.15068447865,1.16,1.18,1.2,
                  1.20111512555,1.21,1.24,1.25,1.26,1.2605418276135,
                  1.27,1.3,1.375,1.5,1.625,1.75,1.875,2,2.125,2.25,2.375])
    sw,m,p = profile(h)
    if '--scan' in sys.argv:
        sel = (h>=1.16)&(h<=1.26)
        extra = check_minima(h[sel],p[sel])
        print('PASS',sum(validate(*row) for row in zip(h,sw,m))+extra,'shapes')
