"""Floating-point cross-check from 3D coordinates. No interval code imported."""
import numpy as np
from shear_family import landmarks, thresholds, validate
from shear_direction import key
from octa_general import ROUTES, scan, square

TURN = .035719242503


def plot_data():
    h = np.sort(np.r_[np.arange(1,41)/500,TURN,1/64])
    _,phi = landmarks(h)
    t = thresholds(h,phi)[0]
    assert abs(np.degrees(phi.min())-20.86491930805)<1.e-9
    for z,p,r in zip(h,phi,t):
        print(f'[{z:.12g},{np.degrees(p):.9f},{r:.9f}],')


def limits():
    h = np.array([.01,.003,.001,.0003,.0001])
    sw,phi = landmarks(h)
    t = thresholds(h,phi)[0]
    r = np.sqrt(5.)
    p0 = np.pi/4-np.arctan(1/r)
    slopes = np.array([sw/h**2,(phi-p0)/h,(t-np.sqrt(3))/h])
    expected = np.array([1-1/np.sqrt(2),(r-3)/(6*np.sqrt(10)),(3+r)/(2*np.sqrt(6))])
    assert np.max(abs(slopes[:,-1]-expected))<1.e-4
    print('asymptotic coefficients',slopes.T,expected)
    # Independent projection gaps on the two approaching loci.
    for p,near,order in ((sw,29,2),(phi,28,1)):
        radii = thresholds(h,p)[0]
        shapes = [square([x,y,z],[-x,-y,-z]) for x,y,z in
                  zip(radii*np.cos(p),radii*np.sin(p),h)]
        ok,gaps = scan(shapes)
        assert ok.all()
        sorted_gaps = np.sort(gaps,axis=1)
        k = 4 if order==2 else 2
        assert abs(sorted_gaps[:,:k]).max()<1.e-10
        assert sorted_gaps[:,k].min()>1.e-10
        assert sorted_gaps[-1,2*near-1]<.001<sorted_gaps[-1,2*near]
        print('nearest other gap scaled by h^',order,sorted_gaps[:,k]/h**order)
    return 2*len(h)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    plot_data()
    count = limits()
    h = np.array([.001,.002,.004,.008,.01,1/64,.02,.025,.03,.035,TURN,.036,.04,
                  .045,.05,.06,.07,.08,.1,.125,.15,.2,.25,.3,.4,.5,.6,.7,.8,.9,1.])
    count += sum(validate(*row) for row in zip(h,*landmarks(h)))
    print('PASS',count,'shapes,',len(ROUTES),'paths each')
