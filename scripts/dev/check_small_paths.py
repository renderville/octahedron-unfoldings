"""Exclusion on the stationary branch and first variations at two flat limits."""
from fractions import Fraction
from check_small_turn import (I,S,Q,ONE,TWO,HALF,ZERO,ROOT,W0,Jet,box,mid,rate,
                              certify,endpoint,stats,enclose,inside)
from check_family_paths import F,S as U,apart,groups,A,B


class Field:
    """a+b sqrt(D), with D fixed for a single limiting shape."""
    def __init__(self,a,b=0):
        self.a,self.b = Fraction(a),Fraction(b)

    def __add__(x,y):
        return Field(x.a+y.a,x.b+y.b)

    def __neg__(x):
        return Field(-x.a,-x.b)

    def __sub__(x,y):
        return x+(-y)

    def __mul__(x,y):
        return Field(x.a*y.a+x.D*x.b*y.b,x.b*y.a+x.a*y.b)

    def inv(x):
        n = x.a*x.a-x.D*x.b*x.b
        return Field(x.a/n,-x.b/n)

    def sign(x):
        if not x.b:
            return (x.a>0)-(x.a<0)
        if x.b<0:
            return -(-x).sign()
        return 1 if x.a>=0 or x.D*x.b*x.b>x.a*x.a else -1


def geometry(zero,one,half,x,y,zz,H):
    out = {}
    for i in range(4):
        a,b = (zero-x if i&1 else x),(zero-y if i&2 else y)
        h = H(i,one-a-b)
        p = (one-a+b)*half,h*half
        f,g = one-a,one-b
        def inv(k):
            return one/k if isinstance(k,Jet) else k.inv()
        u = inv(zz+g*g+a*a)
        v = inv(zz+f*f+b*b)
        ratios = (((one+a-b)*u,h*u),(one-(one-a+b)*v,h*v),p)
        out[i] = out[7-i] = ([(zero,zero),(one,zero),p],ratios)
    return out


def flat(axis):
    Field.D = 2 if axis else 5
    z,o,m,r = Field(0),Field(1),Field(Fraction(1,2)),Field(0,1)
    x,y = (o+r,z) if axis else ((r+o)*m,(r-o)*m)
    return geometry(z,o,m,x,y,z,lambda i,t: t if t.sign()>=0 else -t)


def projections(path,data,zero):
    for p in (path,path[::-1]):
        first = data[p[0]][0]
        tri = first.copy()
        for n,(i,j) in enumerate(zip(p,p[1:])):
            k = (i^j).bit_length()-1
            u,v = data[j][1][k]
            if n%2==0:
                v = zero-v
            a,b = tri[k-2]
            c,d = tri[k-1]
            x,y = c-a,d-b
            tri[k] = a+x*u-y*v,b+x*v+y*u
        for k in (2,0,1):
            a,b = first[k-2]
            c,d = first[k-1]
            signs = [(c-a)*(y-b)-(d-b)*(x-a) for x,y in tri]
            yield [zero-z for z in signs]
            yield [z-first[2][1] for z in signs]


def signs(paths,axis):
    data = flat(axis)
    return {p:[[z.sign() for z in row] for row in projections(p,data,Field(0))] for p in paths}


def variation(h,s,w,ds,dw):
    z,o,m = Jet(ZERO),Jet(ONE),Jet(HALF)
    a,b,c = Jet(h,ONE),Jet(s,ds),Jet(w,dw)
    v = o+a*c
    zz = a*a
    def H(i,t):
        return a*(Jet(TWO)+c*c).sqrt() if i==2 else (zz+zz+t*t).sqrt()
    return geometry(z,o,m,(b+v)*m,(b-v)*m,zz,H)


def axis_variation(lam):
    z,o,m = Jet(ZERO),Jet(ONE),Jet(HALF)
    x,y,zz = Jet(ONE+TWO.sqrt(),HALF*W0),Jet(ZERO,lam),Jet(ZERO,ONE)
    return geometry(z,o,m,x,y,zz,lambda i,t:(zz+zz+t*t).sqrt())


def apart_at_zero(p,tab,data):
    for row,jet in zip(tab[p],projections(p,data,Jet(ZERO))):
        if all(z.v.l>0 or (k>=0 and z.d.l>0) for z,k in zip(jet,row)):
            return True
    return False


def limit(paths,axis):
    tab = signs(paths,axis)
    near = [p for p in paths if max(map(min,tab[p]))<=0]
    # A vertex lies inside the other closed triangle if all three
    # signed edge distances are nonnegative and the latter has area.
    flat_data = flat(axis)
    for p in near:
        assert any(flat_data[end][0][2][1].sign()>0 and
                   all(tab[p][start+2*i][j]<=0 for i in range(3))
                   for end,start in ((p[0],0),(p[-1],6)) for j in range(3)),p
    assert len(near)==(29 if axis else 28)
    print('axis' if axis else 'corner',len(near),[''.join(map(str,p)) for p in near],flush=True)
    pending = [p for p in near if p!=B and (not axis or p!=A)]
    if axis:
        def visit(lam,left,depth=0):
            data = [axis_variation(I(i)) for i in (lam.l,lam.h)]
            def both(p):
                for row,a,b in zip(tab[p],*(projections(p,d,Jet(ZERO)) for d in data)):
                    if all(k>0 or (k==0 and min(u.d.l,v.d.l)>0)
                           for k,u,v in zip(row,a,b)):
                        return True
                return False
            rest = [p for p in left if not both(p)]
            if not rest:
                return 1
            assert depth<16,(lam,rest)
            return sum(visit(u,rest,depth+1) for u in lam.split())
        print('axis intervals',visit(box(0,'.708'),pending))
    else:
        data = variation(ZERO,ROOT,W0,*rate(ROOT,W0,ZERO)[1:3])
        assert all(apart_at_zero(p,tab,data) for p in pending)
    return tab


def affine(h,ds,dw,x,y):
    t = mid(h)
    s,w = endpoint(t.l)
    assert inside(s,w,x,y)
    radius = I(h.h-t.l)
    scale = S//U
    def form(x,dx):
        d = radius*dx
        a,b = mid(x).l//scale,mid(d).l//scale
        err = max(x.h-a*scale,a*scale-x.l)+max(d.h-b*scale,b*scale-d.l)
        return F(a,b,e=-(-err//scale))
    z,o,m = F(0),F(U),F(U//2)
    a,b,c = form(t,ONE),form(s,ds),form(w,dw)
    v = o+a*c
    zz = a*a
    def H(i,t):
        return a*(o+o+c*c).root() if i==2 else (zz+zz+t*t).root()
    return geometry(z,o,m,(b+v)*m,(b-v)*m,zz,H)


def check(pending,tab,h,s,w,info,depth=0,parent=None):
    if parent is None or h.l==0:
        s,w,x,y = enclose(h)
        if parent:
            assert inside(s,w,*parent)
            info = rate(s,w,h)
    else:
        x,y = parent
    ds,dw = info[1:3]
    data = affine(h,ds,dw,x,y)
    rest = [p for p in pending if not apart(p,data)]
    stats['affine']+=len(pending)-len(rest)
    if rest and h.l==0:
        jet = variation(h,s,w,ds,dw)
        new = [p for p in rest if not apart_at_zero(p,tab,jet)]
        stats['derivative']+=len(rest)-len(new)
        rest = new
    if not rest:
        stats['paths_leaf']+=1
        stats['extra_depth']=max(depth,stats['extra_depth'])
        return
    assert depth<22,(h,rest)
    for half in h.split():
        check(rest,tab,half,s,w,info,depth+1,(x,y))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    paths = groups()
    limit(paths,True)
    tab = limit(paths,False)
    for args in certify(box(0,1)):
        check([p for p in paths if p!=B],tab,*args)
    print('PASS',stats)
