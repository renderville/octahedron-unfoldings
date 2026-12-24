"""Exact exclusion of unrelated cube paths for radial shear at height one."""
from collections import Counter
from math import isqrt
import sys
from verify_shear import catalogue

S = 1 << 56
A = (1,0,4,5,7,6,2,3)
B = (1,0,4,5,7,3)
C = (2,0,4,6,7,3)


class Form:
    """(a + b*u + c*v +/- e)/S for two shared variables in [-1,1]."""
    __slots__ = ('a','b','c','e','r')

    def __init__(self,a,b=0,c=0,e=0):
        self.a,self.b,self.c,self.e = a,b,c,e
        self.r = abs(b)+abs(c)+e

    def __neg__(x):
        return Form(-x.a,-x.b,-x.c,x.e)

    def __add__(x,y):
        return Form(x.a+y.a,x.b+y.b,x.c+y.c,x.e+y.e)

    def __sub__(x,y):
        return Form(x.a-y.a,x.b-y.b,x.c-y.c,x.e+y.e)

    def __mul__(x,y):
        err = abs(x.a)*y.e+abs(y.a)*x.e+x.r*y.r
        return Form(x.a*y.a//S,(x.a*y.b+x.b*y.a)//S,
                    (x.a*y.c+x.c*y.a)//S,err//S+4)

    def inv(x):
        a = x.a
        assert a>x.r
        # 1/(a+d) = 1/a - d/a^2 + d^2/(a^2*(a+d)).
        f = S*S
        return Form(f//a,-f*x.b//(a*a),-f*x.c//(a*a),
                    (f*x.e+f*x.r*x.r//(a-x.r))//(a*a)+4)

    def root(x):
        h = isqrt(S*x.a)
        assert h>0
        # sqrt(X)-h = (X-h^2)/(2*h) - (sqrt(X)-h)^2/(2*h).
        d = S*x.a-h*h
        r = d+S*x.r
        return Form(h,S*x.b//(2*h),S*x.c//(2*h),
                    (d+S*x.e+r*r//(h*h))//(2*h)+4)

    def pos(x):
        return x.a>x.r


zero,one,two = Form(0),Form(S),Form(2*S)


def geometry(x,y):
    out = {}
    for i in range(4):
        a,b = (-x if i&1 else x),(-y if i&2 else y)
        t = one-a-b
        h = (two+t*t).root()
        # Coordinates in units of equatorial edge. Each face starts CCW.
        p = (one-a+b)*Form(S//2), h*Form(S//2)
        f,g = one-a,one-b
        u = (one+g*g+a*a).inv()
        v = (one+f*f+b*b).inv()
        ratios = (((one+a-b)*u,h*u),(one-(one-a+b)*v,h*v),p)
        out[i] = out[7-i] = ([(zero,zero),(one,zero),p],ratios)
    return out


def apart(path,data):
    for p in (path,path[::-1]):
        first = data[p[0]][0]
        tri = first.copy()
        for n,(i,j) in enumerate(zip(p,p[1:])):
            k = (i^j).bit_length()-1
            u,v = data[j][1][k]
            if n%2==0:
                v = -v
            a,b = tri[k-2]
            c,d = tri[k-1]
            x,y = c-a,d-b
            tri[k] = a+x*u-y*v,b+x*v+y*u
        for k in (2,0,1):
            a,b = first[k-2]
            c,d = first[k-1]
            signs = [y if k==2 else (c-a)*(y-b)-(d-b)*(x-a) for x,y in tri]
            if all(z.a < -z.r for z in signs) or all((z-first[2][1]).pos() for z in signs):
                return True
    return False


def special(p,l,r,b,t):
    if 100*(l*l+b*b)<529*S*S:
        return False
    return ((p==A and 11*t<=9*l) or (p==B and 3*t<=7*l) or (p==C and 3*r<=7*b))


def canon(p):
    return min(tuple(i^m for i in q) for q in (p,p[::-1]) for m in (0,7))


def groups():
    paths = catalogue()
    reps = sorted({canon(p) for p in paths})
    for p in (A,B,C):
        assert p in reps
    trees = [{t for q in paths if canon(q)==p for t in paths[q]} for p in (A,B,C)]
    assert list(map(len,trees))==[2,16,16] and len(set.union(*trees))==34
    print(len(reps),'classes, multiplicities',Counter(Counter(map(canon,paths)).values()))
    return reps


def check(paths):
    stats = Counter()
    def visit(pending,l,b,w,d):
        if l*l+b*b>(21*S//8)**2 or b>l+w:
            stats['outside']+=1
            return
        r,t = l+w,b+w
        s = w//2
        assert s and d<24,(l/S,b/S,pending)
        data = geometry(Form(l+s,s),Form(b+s,0,s)) if d>=4 else None
        rest = []
        for p in pending:
            if special(p,l,r,b,t):
                stats['angular']+=1
            elif data and apart(p,data):
                stats['apart']+=1
            else:
                rest.append(p)
        if not rest:
            stats['leaf']+=1
            stats['maxdepth']=max(stats['maxdepth'],d)
            return
        for i in (l,l+s):
            for j in (b,b+s):
                visit(rest,i,j,s,d+1)
    visit(paths,0,0,3*S,0)
    print(stats)


if __name__=='__main__':
    if not __debug__:
        sys.exit('Assertions required')
    check(groups())
