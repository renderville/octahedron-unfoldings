"""Closed boxes for all cube paths, 1 <= height <= 19/8."""
from collections import Counter
from check_family_paths import F, S, A, B, C, apart, geometry, groups
from check_family_angles import I, S as SCALE, values

# h endpoints, lower and upper radii in units of 1/32.
BANDS = [(32, 40, 74, 86), (40, 48, 77, 88), (48, 56, 80, 90),
         (56, 64, 82, 91), (64, 72, 84, 93), (72, 76, 86, 94)]


def cover(paths, band):
    lo,hi,inner,outer = (v*S//32 for v in band)
    stats = Counter()

    def visit(pending,l,b,w,z,r,d):
        if l*l+b*b>outer**2 or b>l+w:
            stats['outside']+=1
            return
        s = w//2
        assert 2*s==w and s and r and d<22,(l/S,b/S,z/S,pending)
        angular = l*l+b*b>=inner**2
        if d>=5 and angular:
            def interval(a,b):
                return I(a*(SCALE//S),b*(SCALE//S))
            x,y = interval(l,l+w),interval(b,b+w)
            u = (y-x)*(x+y).inv()
            a,beta,*_ = values(interval(z-r,z+r),(x.sq()+y.sq()).sqrt(),u)
            if min(a[0].h,beta[0].h)<0:
                stats['beyond']+=1
                return
        data = geometry(F(l+s,s),F(b+s,0,s),F(z,0,0,r)) if d>=4 else None
        rest = []
        for p in pending:
            if angular and (p in (A,B) or (p==C and 3*(l+w)<=7*b)):
                stats['angular']+=1
            elif data and apart(p,data):
                stats['apart']+=1
            else:
                rest.append(p)
        if not rest:
            stats['leaf']+=1
            stats['depth']=max(stats['depth'],d)
        elif r>=s:
            assert r%2==0
            visit(rest,l,b,w,z-r//2,r//2,d)
            visit(rest,l,b,w,z+r//2,r//2,d)
        else:
            for i in (l,l+s):
                for j in (b,b+s):
                    visit(rest,i,j,s,z,r,d+1)
    visit(paths,0,0,3*S,(lo+hi)//2,(hi-lo)//2,0)
    print(band,stats,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    reps = groups()
    assert len(reps)==192
    for band in BANDS:
        cover(reps,band)
