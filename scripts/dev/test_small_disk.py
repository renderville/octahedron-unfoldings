"""Cross-check the strip topology, 3D face angles and radial predictions."""
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np
from check_chain_turns import sides,angles
from check_small_turn import Q,S
from shear_family import contacts,landmarks,thresholds
from octa_general import ROUTES,scan,square


def boundary(p):
    # Every new triangle supplies a new vertex. Cancel internal edges.
    ids = [0,1,2]
    edges = Counter()
    at = defaultdict(list)
    for i,f in enumerate(p):
        if i:
            bit = (p[i-1]^f).bit_length()-1
            ids[bit] = i+2
        for k,v in enumerate(ids):
            at[v].append((k,f))
        edges.update(combinations(sorted(ids),2))
    tips = [i for i,v in at.items() if len(v)==1]
    assert len(tips)==2
    adj = defaultdict(list)
    for (i,j),n in edges.items():
        if n==1:
            adj[i].append(j)
            adj[j].append(i)
    assert all(len(row)==2 for row in adj.values())
    for nxt in adj[tips[0]]:
        here = tips[0]
        arc = []
        while nxt!=tips[1]:
            arc.append((at[nxt][0][0],tuple(i for k,i in at[nxt])))
            here,nxt = nxt,next(v for v in adj[nxt] if v!=here)
        yield arc


def topology():
    for i,steps,end in ROUTES:
        p = [i]
        for k in steps:
            p.append(p[-1]^(1<<k))
        assert p[-1]==end
        assert sorted(boundary(p))==sorted(sides(tuple(p)))
    print('boundary walks',2*len(ROUTES),flush=True)


def check_angles():
    rng = np.random.default_rng(10264573)
    h,t,phi = 10**rng.uniform(-3,2,512),rng.uniform(0,9,512),rng.uniform(0,np.pi/4,512)
    x,y = t*np.cos(phi),t*np.sin(phi)
    xyz = np.array([square([a,b,c],[-a,-b,-c]) for a,b,c in zip(x,y,h)])
    rows = []
    for i in range(4):
        tri = xyz[:,[i&1,2+((i>>1)&1),4]]
        a,b = np.roll(tri,1,axis=1)-tri,np.roll(tri,-1,axis=1)-tri
        rows.append(np.arctan2(np.linalg.norm(np.cross(a,b),axis=2),(a*b).sum(axis=2)))
    ref = np.stack(rows,axis=1)
    table = []
    for a,b,c in zip(x,y,h):
        tab = angles(Q(float(a+b)),Q(float(a-b)),Q(float(c)))
        table.append([[(u.l+u.h)/(2*S) for u in row] for row in tab])
    assert np.max(np.abs(np.array(table)-ref))<1.e-12
    X,Y = ref[:,:,0],ref[:,:,1]
    z = (X.sum(axis=1)-np.pi)/2
    D = Y.sum(axis=1)-2*np.pi+2*z
    w = X[:,[0,2,3]].sum(axis=1)-np.pi
    A,B = contacts(h,phi,t)
    assert np.max(abs(np.pi-D/2-w-(B+np.pi/2-z)))<1.e-12
    print('3D angles and identity',len(h),'shapes',flush=True)


def disk():
    heights = np.array([.0001,.0003,.001,.002,.004,.008,1/64,.025,.035719242503,
                        .05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1])
    _,rays = landmarks(heights)
    minima = thresholds(heights,rays)[0]
    bpath = [j for j,(i,p,k) in enumerate(ROUTES) if p==(0,2,0,1,2) and i==1
             or p==(2,1,0,2,0) and i==4]
    assert len(bpath)==2
    n = 0
    for h,phi,m in zip(heights,rays,minima):
        assert abs(contacts(h,phi,m)[1])<1.e-11
        u = np.linspace(0,np.pi/4,129)
        d = np.cos(u)+np.sin(u)
        e = np.cos(u)-np.sin(u)
        t = np.stack([0*u+.5,1/d,0*u+1,np.minimum(1/(e+1.e-14),.99*m),
                      0*u+.9*m,0*u+m-1.e-6])
        # Extra shapes approaching both singular planes at once.
        a,b = np.meshgrid(np.arange(-4,5),np.arange(-4,5))
        s,v = 1+h*a,1+h*b
        keep = (s>=v)&(v>=0)&(s*s+v*v<2*(m-1.e-6)**2)
        xx,yy = (s[keep]+v[keep])/2,(s[keep]-v[keep])/2
        tail = np.array([m-1.e-6,m,m+1.e-6,1.05*m,1.5*m,2*m,8.,32.])
        x = np.r_[(t*np.cos(u)).ravel(),xx,tail*np.cos(phi)]
        y = np.r_[(t*np.sin(u)).ravel(),yy,tail*np.sin(phi)]
        valid,g = scan([square([a,b,h],[-a,-b,-h]) for a,b in zip(x,y)])
        assert valid.all()
        eps = 1.e-10
        assert g[:-7].min()>eps,(h,g[:-7].min())
        assert np.flatnonzero(abs(g[-7])<=eps).tolist()==bpath
        assert g[-7].min()>-eps
        assert g[-6:,bpath].max()<-eps
        n+=len(g)
        print(f'{h:.11g} {np.degrees(phi):.9f} {m:.10f}',len(g),flush=True)
    print('PASS',n,'disk and ray samples,',len(ROUTES),'paths each')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    topology()
    check_angles()
    disk()
