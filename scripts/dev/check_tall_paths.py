"""Scaled development of cube paths on 0 <= m = 1/(2h^2) <= 2/25."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import sys
from check_family_paths import F,S,A,B,C,groups

zero,one,two,half = F(0),F(S),F(2*S),F(S//2)
OUTER = (232,221,214,209,204,200,197,194,192,190,188)


def geometry(x,y,m):
    faces,turn = {},{}
    for i in range(4):
        a,b = (-x if i&1 else x),(-y if i&2 else y)
        t = one-a-b
        h = (one+m*t*t).root()
        faces[i] = faces[7-i] = (one-a+b,h,t*t)
    for i in range(4):
        for bit in (1,2):
            j = i^bit
            if j<i:
                continue
            r,h,t = faces[i]
            w,g,z = faces[j]
            if bit==1:
                r,w = r-two,w-two
            den = (one+m*(t+r*r)).inv()
            e = (t-z)*(h+g).inv()
            p = half*((r+w)*(r+w)+m*e*e)*den
            q = (r*g+w*h)*den
            turn[i,j] = turn[j,i] = turn[7-i,7-j] = turn[7-j,7-i] = p,q
    return faces,turn,m


def tests(path,data):
    faces,turn,m = data
    # Equatorial abscissae are x0 + m*x1, ordinates sqrt(m)*y.
    x0,x1,y = 0,zero,zero
    sign,c,d = 1,zero,zero
    parity = 1
    for i,j in zip(path,path[1:]):
        if i^j!=4:
            p,q = turn[i,j]
            if parity<0:
                q = -q
            a = F(sign*S)+m*c
            old_c,old_d = c,d
            c,d = a*p-c-d*q,a*q-d+m*d*p
            if i^j==1:
                x0,x1,y = x0+2*sign,x1+old_c-c,y+old_d-d
            sign = -sign
        parity = -parity
    r,h,_ = faces[path[-1]]
    a = F(sign*S)+m*c
    b = F(x0*S)+m*x1
    g = h*half if parity==1 else -h*half
    px,py = b+a*r*half-d*g,m*(y+d*r*half)+a*g
    r,h,_ = faces[path[0]]
    yield -y,-(y+d),-py
    yield m*y-h*half,m*(y+d)-h*half,py-h*half
    for k in (0,1):
        f = r if k==0 else r-two
        sides = []
        for l,z,w in ((x0-k,x1,y),(x0+sign-k,x1+c,y+d)):
            v = h*z-f*w
            sides.append(v if l==0 else F(l*S)*h+m*v)
        sides.append(h*(px-F(k*S))-f*py)
        if k==0:
            yield tuple(-v for v in sides)
        else:
            yield sides


def apart(p,data):
    return any(all(v.pos() for v in row) for q in (p,p[::-1]) for row in tests(q,data))


def cover(job):
    paths,i = job
    # Upper endpoints in units of 1/64, validated by check_tall_angles.
    outer = OUTER[i]*S//64
    stats = Counter()
    def visit(pending,l,b,w,z,r,d):
        if l*l+b*b>outer**2 or b>l+w or 25*(z-r)>2*S:
            stats['out']+=1
            return
        s = w//2
        assert 2*s==w and s and r and d<15,(l/S,b/S,(z-r)/S,(z+r)/S,pending)
        angular = l*l+b*b>=(11*S//4)**2
        try:
            data = geometry(F(l+s,s),F(b+s,0,s),F(z,0,0,r)) if d>=3 else None
        except AssertionError:
            data = None
        rest = []
        for p in pending:
            if angular and p in (A,B,C):
                stats['angular']+=1
            elif data and apart(p,data):
                stats['apart']+=1
            else:
                rest.append(p)
        if not rest:
            stats['leaf']+=1
            stats['depth']=max(stats['depth'],d)
        elif r*48>=s:
            assert r%2==0
            visit(rest,l,b,w,z-r//2,r//2,d)
            visit(rest,l,b,w,z+r//2,r//2,d)
        else:
            for a in (l,l+s):
                for j in (b,b+s):
                    visit(rest,a,j,s,z,r,d+1)
    visit(paths,0,0,4*S,(2*i+1)*S//256,S//256,0)
    print(i,stats,flush=True)
    return stats


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    paths = groups()
    assert len(paths)==192
    ids = [int(i) for i in sys.argv[1:]] or list(range(11))
    with ProcessPoolExecutor(max_workers=6) as pool:
        rows = list(pool.map(cover,[(paths,i) for i in ids]))
    totals = sum(rows,Counter())
    totals['depth'] = max(row['depth'] for row in rows)
    print('PASS',totals)
