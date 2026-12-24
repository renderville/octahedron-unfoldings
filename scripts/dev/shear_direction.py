"""Numerical screen only. Compare first overlap candidates along rays."""
from math import atan2,hypot,pi,sqrt
import numpy as np
from octa_general import ROUTES, scan, square


def key(i,p,j):
    return min(str(a^mask)+':'+''.join(map(str,q))
               for a,q in ((i,p),(j,p[::-1])) for mask in (0,7))


def screen(h, angles, t):
    for angle in angles:
        c,s = np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
        ok, gaps = scan([square([r*c,r*s,h],[-r*c,-r*s,-h]) for r in t])
        assert ok.all()
        hits = {}
        for route,row in zip(ROUTES,gaps.T):
            bad = row < -1.e-10
            if bad.any():
                name = key(*route)
                start = t[bad.argmax()]
                if name not in hits:
                    hits[name] = start
                assert hits[name] == start
        print(h, angle, ' '.join(f'{k} {v:.5f}' for k,v in sorted(hits.items(),key=lambda x:x[1])[:5]))


A = (1,0,4,5,7,6,2,3)
B = (1,0,4,5,7,3)
C = (2,0,4,6,7,3)


def sides(p,x,y):
    v = np.array(square([x,y,1],[-x,-y,-1]))
    def ratio(i,k):
        a,b,c = v[[2*j+((i>>j)&1) for j in ((k+1)%3,(k+2)%3,k)]]
        u,w = b-a,c-a
        return (u@w+1j*np.linalg.norm(np.cross(u,w)))/(u@u)
    tri = [0,1,ratio(p[0],2)]
    start = tri.copy()
    for n,(i,j) in enumerate(zip(p,p[1:])):
        k = (i^j).bit_length()-1
        r = ratio(j,k)
        if not n%2:
            r = r.conjugate()
        tri[k] = tri[k-2]+(tri[k-1]-tri[k-2])*r
    for u,w in [(start,tri),(tri,start)]:
        for k in range(3):
            a = u[k-2]
            d = u[k-1]-a
            h = ((u[k]-a)/d).imag
            z = np.array([((q-a)/d).imag/h for q in w])
            yield -z
            yield z-1


def inspect(p,m):
    def vals(t):
        x = t/hypot(1,m)
        return np.array(list(sides(p,x,x*m)))
    l,r = 2.,3.
    if vals(r).min(axis=1).max()>0:
        return
    for _ in range(40):
        t = (l+r)/2
        if vals(t).min(axis=1).max()>0:
            l=t
        else:
            r=t
    signs = vals(l)
    print('ABC'[(A,B,C).index(p)],m,round(l,10),[(k,np.round(s,5).tolist()) for k,s in enumerate(signs) if s.min()>-1e-7])


def angles(t,u):
    s = t*sqrt(2/(1+u*u))
    w = u*s
    def angle(p,q):
        return atan2(sqrt(2+q*q),p)
    def at(v):
        a,b,c,d = 1-s,1+v,1-v,1+s
        return angle(a,b),angle(b,a),angle(c,d),angle(d,c)
    l,r,e,g = at(w)
    z = (sum(at(-w))-pi)/2
    fa = 2*pi-2*z-l-r
    fb = fa+z-e
    return np.array([fa,fb,z,g,e,z+e-fa,z+g-fb,e+z-pi/2,pi-z-g,pi-z-e])


def validate():
    switch = 9.87643837515
    angles_deg = [*np.linspace(0,45,451),switch,31.66883584385]
    samples = []
    expected = []
    for deg in angles_deg:
        phi = np.deg2rad(deg)
        u = np.tan(phi-pi/4)
        k = int(deg>switch)
        low,high = 2.3,2.625
        for _ in range(45):
            t = (low+high)/2
            if angles(t,u)[k]>0:
                low=t
            else:
                high=t
        names = set()
        if deg<=switch:
            names.add('1:0201020')
        if deg>=switch:
            names.add('1:02012')
        if deg==45:
            names.add('2:12102')
        expected.append(names)
        for r in [t-1e-6,t,t+1e-6,3,5,10,100]:
            x,y = r*np.cos(phi),r*np.sin(phi)
            samples.append(square([x,y,1],[-x,-y,-1]))
    ok,gaps = scan(samples)
    assert ok.all()
    for names,rows in zip(expected,gaps.reshape(len(expected),7,-1)):
        assert rows[0].min()>1.e-9 and abs(rows[1].min())<1.e-9
        for row,cut in zip(rows[1:3],[1.e-9,-1.e-9]):
            hit = [p for p,gap in zip(ROUTES,row) if gap<cut]
            assert len(hit)==2*len(names) and {key(*p) for p in hit}==names
        assert (rows[3:].min(axis=1)<-1.e-9).all()
    print('PASS',len(expected),'directions,',len(samples),'shapes,',len(ROUTES),'paths per shape')


if __name__ == '__main__':
    import sys
    validate()
    if '--scan' in sys.argv:
        for p in [A,B,C]:
            for m in [0,.16,.18,.4,.8,1]:
                inspect(p,m)
        for route,names in ROUTES.items():
            if key(*route) in ('1:0201020','1:02012','2:12102'):
                print(route,names)
        screen(1,[0,1,3,5,10,15,20,25,30,35,40,43,44,45],np.linspace(0,8,4001))
