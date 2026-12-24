"""Three-variable exclusion certificate for the height transition."""
from collections import Counter
from math import isqrt
from check_direction_paths import S, A, B, C, apart, groups


class F:
    """(a + b*X + c*Y + d*Z +/- e)/S, |X|,|Y|,|Z| <= 1."""
    __slots__ = ('a','b','c','d','e','r')

    def __init__(self,a,b=0,c=0,d=0,e=0):
        self.a,self.b,self.c,self.d,self.e = a,b,c,d,e
        self.r = abs(b)+abs(c)+abs(d)+e

    def __neg__(x):
        return F(-x.a,-x.b,-x.c,-x.d,x.e)

    def __add__(x,y):
        return F(x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d,x.e+y.e)

    def __sub__(x,y):
        return F(x.a-y.a,x.b-y.b,x.c-y.c,x.d-y.d,x.e+y.e)

    def __mul__(x,y):
        err = abs(x.a)*y.e+abs(y.a)*x.e+x.r*y.r
        return F(x.a*y.a//S,(x.a*y.b+x.b*y.a)//S,(x.a*y.c+x.c*y.a)//S,
                 (x.a*y.d+x.d*y.a)//S,err//S+5)

    def inv(x):
        a = x.a
        assert a>x.r
        f = S*S
        return F(f//a,-f*x.b//(a*a),-f*x.c//(a*a),-f*x.d//(a*a),
                 (f*x.e+f*x.r*x.r//(a-x.r))//(a*a)+5)

    def root(x):
        h = isqrt(S*x.a)
        assert h>0
        d = S*x.a-h*h
        r = d+S*x.r
        return F(h,S*x.b//(2*h),S*x.c//(2*h),S*x.d//(2*h),
                 (d+S*x.e+r*r//(h*h))//(2*h)+5)

    def pos(x):
        return x.a>x.r


def geometry(x,y,z):
    zero,one,half = F(0),F(S),F(S//2)
    zz = z*z
    out = {}
    for i in range(4):
        a,b = (-x if i&1 else x),(-y if i&2 else y)
        t = one-a-b
        h = (zz+zz+t*t).root()
        p = (one-a+b)*half, h*half
        f,g = one-a,one-b
        u = (zz+g*g+a*a).inv()
        v = (zz+f*f+b*b).inv()
        ratios = (((one+a-b)*u,h*u),(one-(one-a+b)*v,h*v),p)
        out[i] = out[7-i] = ([(zero,zero),(one,zero),p],ratios)
    return out


def check(paths,low,high,inner,outer):
    stats = Counter()
    def visit(pending,l,b,w,z,r,d):
        if l*l+b*b>outer**2 or b>l+w:
            stats['outside']+=1
            return
        s = w//2
        assert s and r and d<24,(l/S,b/S,z/S,pending)
        data = geometry(F(l+s,s),F(b+s,0,s),F(z,0,0,r)) if d>=4 else None
        rest = []
        for p in pending:
            if l*l+b*b>=inner**2 and (
                    (p==A and 3*(b+w)<=2*l) or p==B or (p==C and 3*(l+w)<=5*b)):
                stats['angular']+=1
            elif data and apart(p,data):
                stats['apart']+=1
            else:
                rest.append(p)
        if not rest:
            stats['leaf']+=1
            stats['maxdepth']=max(stats['maxdepth'],d)
            return
        if r>=s:
            assert r%2==0
            visit(rest,l,b,w,z-r//2,r//2,d)
            visit(rest,l,b,w,z+r//2,r//2,d)
        else:
            for i in (l,l+s):
                for j in (b,b+s):
                    visit(rest,i,j,s,z,r,d+1)
    visit(paths,0,0,3*S,(low+high)//2,(high-low)//2,0)
    print(stats,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    check(groups(),19*S//8,5*S//2,11*S//4,47*S//16)
