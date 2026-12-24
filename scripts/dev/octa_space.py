"""Find intersecting end faces by testing all separating axes."""
from octa_plane_check import walk, witness

paths=sorted(p for i in range(8) for p in walk(i,i,{i},''))

def failures(x,y,h):
    for i,path,j in paths:
        margin=max(witness(a,p,k,(x+y)/2,(x-y)/2,h)
                   for a,p in [(i,path),(j,path[::-1])] for k in range(6))
        if margin < -1e-7:
            yield margin,i,path,j

def scan(x,y,h):
    import numpy as np
    s=np.sqrt(2.)
    def visit(start,i,used,path,root,tri):
        X,Y=x*(-1 if i&1 else 1),y*(-1 if i&2 else 1)
        apex=(1-X+Y+1j*np.sqrt((1-X-Y)**2+2*h*h))/s if i<4 else (1+1j*np.sqrt(3))/s
        ref=[0,s,apex if len(path)%2==0 else apex.conjugate()]
        if not path: root=tri=ref
        else:
            k=int(path[-1])
            a,b=(k+1)%3,(k+2)%3
            tri=tri.copy()
            tri[k]=tri[a]+(tri[b]-tri[a])*((ref[k]-ref[a])/(ref[b]-ref[a]))
        if i>start:
            mask=np.ones(len(x),bool)
            for A,B in [(root,tri),(tri,root)]:
                for l in range(3):
                    u=(A[l-2]-A[l]).conjugate()
                    z=((A[l-1]-A[l])*u).imag
                    d=[np.broadcast_to(((w-A[l])*u).imag,x.shape) for w in B]
                    mask &= (np.maximum.reduce(d)>np.minimum(z,0)+1e-8)&(np.minimum.reduce(d)<np.maximum(z,0)-1e-8)
                    if not mask.any(): break
                if not mask.any(): break
            if mask.any():
                n=np.flatnonzero(mask)[0]
                print(start,path,i,x[n],y[n],h[n],sorted(failures(x[n],y[n],h[n]))[:2])
                return True
        for k in range(3):
            j=i^(1<<k)
            if j not in used and visit(start,j,used|{j},path+str(k),root,tri): return True
    return any(visit(i,i,{i},'',None,None) for i in range(8))

if __name__=='__main__':
    import numpy as np
    rng=np.random.default_rng(384)
    for r in range(10):
        h=10**rng.uniform(-4,3,10000)
        a,b=rng.random((2,len(h)))**(1+r%5)
        t,v=(1+h)*(1-np.maximum(a,1e-12)),(1+h)*(1-np.maximum(b,1e-12))
        x,y=(t+v)/2,(t-v)/2
        assert np.all(abs(x)+abs(y)<1+h)
        if scan(x,y,h): raise SystemExit('Candidate overlap')
        print((r+1)*len(h),flush=True)
