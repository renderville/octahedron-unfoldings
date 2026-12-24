"""All earlier radii in a box around the turning point."""
from collections import Counter
from check_family_paths import F,S as U,geometry,groups,apart,B
from check_small_turn import I,Q,S,box,ONE,TWO,HALF,RIGHT,mid,certify,endpoint,enclose,inside
from check_family_angles import values

stats = Counter()


def branch(h,s,w,info):
    n = mid(h)
    a,b = endpoint(n.l)
    assert inside(a,b,*enclose(h)[2:])
    k = (ONE+n*b)*a.inv()-info[0]*s.sq().inv()*(h-n)
    return k+box('-.000001','.000001')


def radial(s,k):
    return s*((ONE+k.sq())*HALF).sqrt()


def angles(h,s,k,depth=0):
    t = radial(s,k)
    a,b,d,e,g = values(h,t,-k)
    z = RIGHT-d
    if min(-b[1].h,z.l,d.l,(z+g-b[0]).l,(TWO*RIGHT-z-b[0]).l,
           (TWO*RIGHT-z-g).l)>0:
        stats['angular']+=1
        return
    assert depth<25,(h,s,k,b)
    args = [h,s,k]
    i = max(range(3),key=lambda i:args[i].h-args[i].l)
    for half in args[i].split():
        args[i] = half
        angles(*args,depth+1)


def form(v,i):
    unit = S//U
    a,b = v.l//unit,-(-v.h//unit)
    d = [0,0,0]
    d[i] = (b-a+1)//2
    return F((a+b)//2,*d)


def cover(paths,h,s,k,depth=0):
    if depth>=5 or s.h-s.l<=S//8:
        one,m = F(U),F(U//2)
        a,b,c = form(s,0),form(k,1),form(h,2)
        data = geometry(a*(one+b)*m,a*(one-b)*m,c)
        pending = [p for p in paths if not apart(p,data)]
        stats['separations']+=len(paths)-len(pending)
        if not pending:
            stats['leaf']+=1
            stats['maxdepth']=max(depth,stats['maxdepth'])
            return
        paths = pending
    assert depth<40,(h,s,k,paths)
    args = [h,s,k]
    i = max(range(3),key=lambda j:(args[j].h-args[j].l)*(1,1,2)[j])
    for half in args[i].split():
        args[i] = half
        cover(paths,*args,depth+1)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    paths = groups()
    for h,s,w,info in certify(box(0,1)):
        if h.h<=S//64:
            continue
        assert h.l>=S//64
        k = branch(h,s,w,info)
        band = s+box('-.015','.001')
        angles(h,band,k)
        cover(paths,h,I(0,band.l),k)
        cover([p for p in paths if p!=B],h,band,k)
        stats['bands']+=1
        if stats['bands']%10==1:
            print(h,stats,flush=True)
    print('PASS',stats)
