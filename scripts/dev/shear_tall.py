"""Numerical cross-checks only. The proofs are in check_tall_*.py."""
from math import sqrt
import numpy as np
from shear_family import validate,landmarks,thresholds
from octa_general import square
from check_tall_paths import F,S,geometry,tests,groups


def direct(path,x,y,h):
    vertices = np.array(square([x,y,h],[-x,-y,-h]),dtype=float)
    def ratio(i,k):
        a,b,c = vertices[[2*j+((i>>j)&1) for j in ((k+1)%3,(k+2)%3,k)]]
        u,w = b-a,c-a
        return (u@w+1j*np.linalg.norm(np.cross(u,w)))/(u@u)
    pole = ratio(path[0],2)
    tri = [0j,1+0j,pole]
    for n,(i,j) in enumerate(zip(path,path[1:])):
        k = (i^j).bit_length()-1
        z = ratio(j,k)
        if n%2==0:
            z = z.conjugate()
        tri[k] = tri[k-2]+(tri[k-1]-tri[k-2])*z
    w = np.array(tri)
    return np.array([-w.imag,w.imag-pole.imag,(w/pole).imag,
                     -((w-1)/(pole-1)).imag])


def audit():
    paths = groups()
    count = 0
    for x,y,j in [(0,0,4),(2.75,0,5),(2.25,2.25,7),(3,1.875,10),(2.375,1.75,14)]:
        data = geometry(F(int(x*S)),F(int(y*S)),F(S>>j))
        for p in paths:
            for q in (p,p[::-1]):
                ref = direct(q,x,y,sqrt(2**(j-1)))
                got = np.array([[v.a/S for v in row] for row in tests(q,data)])
                mask = abs(ref)>1e-10
                assert (np.sign(ref[mask])==np.sign(got[mask])).all(),(q,ref,got)
                count += int(mask.sum())
    print('Projection signs checked',count,flush=True)


def scan_heights():
    heights = np.unique(np.r_[np.sqrt(64/np.arange(1,11)),2.5,2.55,2.7,3,4,5,6,8,10,15,20,30,50,75,100])
    print('height switch_deg B_min_deg T_axis T_switch T_B_min T_diag')
    count = sum(validate(*row) for row in zip(heights,*landmarks(heights)))
    print('PASS',len(heights),'heights',count,'shapes')
    h = np.array([10.,20.,50.,100.])
    sw,minimum = landmarks(h)
    t = thresholds(h,sw)[0]
    low = thresholds(h,minimum)[0]
    diag = thresholds(h,np.full_like(h,np.pi/4))[0]
    print('h, scaled angle, scaled depth, scaled switch angle, scaled maximum')
    for row in zip(h,h**2*(np.pi/4-minimum),h**4*(diag-low),
                   h**2*(np.arctan(2/3)-sw),h**2*(np.sqrt(13)-t)):
        print(*(f'{x:.9g}' for x in row))
    print('limits',2,5*sqrt(2),22/13,58/sqrt(13))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    audit()
    scan_heights()
