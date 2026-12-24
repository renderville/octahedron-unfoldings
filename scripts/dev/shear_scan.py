"""Exploratory comparison of shear thresholds. Floating point, no proof."""
import numpy as np
from octa_general import square, scan, ROUTES


def fan(h):
    if h > 2:
        return 1 + np.sqrt(8 / (1 + np.hypot(1-2/h**2,4/h) - 2/h**2))
    return 1 + np.sqrt((2-h*h+np.hypot(h*h-2,4*h))/2)


def compare(h):
    T = fan(h)
    t = np.linspace(0,3,3001)
    ok, gaps = scan([square([x,0,h],[-x,0,-h]) for x in t])
    assert ok.all()
    bad = gaps < -1e-10
    groups = {}
    for (i,p,j), row in zip(ROUTES, bad.T):
        if row.any():
            key = min((k, ''.join(map(str,q))) for f,q in [(i,p),(j,p[::-1])] for k in [f ^ mask for mask in (0,2,5,7)])
            groups.setdefault(key, []).append(t[row.argmax()])
    print(f'{h:g}  {T:.8f}', ' '.join(f'{k}:{p} {min(v):.6f} ({len(v)})' for (k,p),v in sorted(groups.items(),key=lambda g:min(g[1]))))


if __name__ == '__main__':
    for h in (.0001,.001,.01,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1,1.5,2,3,4,5,10,20,50,100,1000):
        compare(h)
