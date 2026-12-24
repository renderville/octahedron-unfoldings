"""Exact exclusion by turning on the two boundary arcs of each strip."""
from collections import Counter
from functools import lru_cache
from itertools import product
from check_direction_paths import groups, B, apart
from check_family_paths import F, S as U, geometry
from check_small_turn import (I, S, ONE, TWO, HALF, PI, RIGHT, box, atan,
                              endpoint, certify, inside, enclose)


def sides(p):
    steps = [(i^j).bit_length()-1 for i,j in zip(p,p[1:])]
    for first in range(3):
        if first==steps[0]:
            continue
        k = first
        start = 0
        arc = []
        for t in range(1,len(p)):
            if t==len(steps) or k==steps[t]:
                arc.append((k,p[start:t+1]))
                start = t
                k = steps[t-1]
        yield arc


def pattern(arc):
    return ''.join(str(len(q)) for k,q in arc)


def extremes():
    # Four face sums pi. The three sums at antipodal vertex pairs
    # are each less than 2 pi.
    return [v for v in product(range(3),repeat=4) if max(Counter(v).values())<=2]


def turns(arc,v):
    return sum(v[min(i,7-i)]==k for k,q in arc for i in q)-len(arc)


def candidates():
    vertices = extremes()
    todo = []
    count = Counter()
    for p in groups():
        for arc in sides(p):
            # The uniform point is strictly below pi (in units of thirds of pi).
            assert sum(len(q) for k,q in arc)-3*len(arc)<3
            if max(turns(arc,v) for v in vertices)<=1:
                count['linear'] += 1
                continue
            if len(arc[0][1])!=4 and len(arc[-1][1])==4:
                arc = [(k,q[::-1]) for k,q in arc[::-1]]
            if pattern(arc) in ('3242','2422'):
                arc = [(k,q[::-1]) for k,q in arc[::-1]]
            tag = pattern(arc)
            assert tag in ('42','43','422','423','424','2242','2423')
            if tag=='2423':
                k,q = arc[0]
                j,t = arc[1]
                assert (q[0]^q[1])==1<<j and [a for a,b in arc]==[k,j,k,j]
                assert (t[0]^t[1])==1<<k and (t[-1]^t[-2])==1<<k
            if tag[0]=='4':
                k,q = arc[0]
                j,t = arc[1]
                assert (q[0]^q[1])==1<<j and face(q[0]) not in map(face,t)
                if tag in ('423','424'):
                    u,n = arc[2]
                    assert u==k and (n[0]^n[1])==1<<j
                    assert ((n[-1]^n[-2])==1<<j)==(tag=='424')
                    if tag=='423':
                        assert face(n[-1]^(1<<j)) not in map(face,n)
            if tag=='43' and p==B:
                assert arc==[(1,(1,0,4,5)),(0,(5,7,3))]
                count['B']+=1
                continue
            count[tag]+=1
            todo.append((p,arc,tag))
    assert count['B']==1 and sum(count.values())==384
    print('arcs',count,flush=True)
    return todo


def face(i):
    return min(i,7-i)


def extra(q,ang):
    bit = (q[0]^q[1]).bit_length()-1
    return PI.l-ang[face(q[0])][bit].h


def long_arc(arc,ang):
    # H, J, H, -J with H,J equatorial. Both outside edges of
    # the H,J,H detour have length 1 in equatorial edge units.
    if [k for k,q in arc] not in ([0,1,0,1],[1,0,1,0]):
        return False
    def turn(k,q):
        a = -PI
        for i in q:
            a = a+ang[face(i)][k]
        return a
    a,b,c,w = (turn(*row) for row in arc)
    z = b*HALF
    D = a+b+c
    j = min(extra(arc[0][1],ang),extra(arc[-1][1][::-1],ang))
    if (D+w).h-j>=PI.l or min(D.l,w.l,z.l)<0 or D.h>=PI.l:
        return False
    # In a frame rotated by D/2, the real part is at least cos(D/2).
    # The chord contributes at worst -2 cos(z) sin(diff) to the imaginary part.
    d = D*HALF
    diff = (c-a)*HALF
    if max(-diff.l,diff.h)>=RIGHT.l:
        return False
    if diff.h<=0:
        # For 10264573, pi-(d+w)=B+pi/2-z_X exactly.
        if arc==[(1,(1,0)),(0,(0,2,6,4)),(1,(4,5)),(0,(5,7,3))]:
            return True
        return (d+w).h<PI.l
    den = ONE-HALF*d.sq()
    if den.l<=0:
        return False
    return (d+w+TWO*(RIGHT-z)*diff*den.inv()).h<PI.l


def safe(arc,tag,ang):
    # Upper bounds on clockwise turns, in integer units of 2^-72 radians.
    r = [sum(ang[face(i)][k].h for i in q)-PI.l for k,q in arc]
    if sum(r)<PI.l:
        return True
    if tag=='2423':
        return long_arc(arc,ang)
    if tag[0]!='4':
        return False
    z = max(0,min(RIGHT.h,(r[0]+1)//2))
    v = r[1]
    k,q = arc[0]
    l = extra(q,ang)
    if len(arc)==2:
        # If the extra edge is used on the 4 side, the sum of the
        # two vertex angle sums is strictly less than 4 pi.
        return z+v<PI.l
    u,t = arc[-1]
    j = extra(t[::-1],ang)
    if tag=='424':
        return v+max(2*z,3*z-min(l,j))<PI.l
    w = r[2]
    if max(z+v,max(z,2*z-l)+v+w)<PI.l:
        return True
    if tag=='423':
        assert u==k
        missing, = set(range(4))-{face(i) for i in t}
        beta = ang[missing][arc[1][0]]
        # The missing fourth triangle puts the last ray inside
        # the chord angle. An extra edge is tested separately.
        if beta.h+z<PI.l and 2*z+v<PI.l and 2*z+v+w-min(l,j)<PI.l:
            return True
    return False


@lru_cache(65536)
def polar(y,x):
    # atan2(y,x), y>=0, with the origin treated in angle_bounds.
    if x<0:
        return PI-polar(y,-x)
    if y>x:
        return RIGHT-atan(I(x)*I(y).inv())
    return atan(I(y)*I(x).inv())


def angle_bounds(y,x):
    if y.l==0 and x.l<=0<=x.h:
        return I(0,PI.h)
    a = polar(y.l if x.h>=0 else y.h,x.h)
    b = polar(y.h if x.l>=0 else y.l,x.l)
    return I(max(0,a.l),min(PI.h,b.h))


def angles(s,v,h):
    k = TWO*h.sq()
    a,b,c,f = s-ONE,v-ONE,v+ONE,s+ONE
    result = []
    for t,p,q in ((a,-b,c),(c,f,-a),(b,-a,f),(f,c,-b)):
        y = (t.sq()+k).sqrt()
        x1,x2 = angle_bounds(y,p),angle_bounds(y,q)
        result.append((x1,x2,PI-x1-x2))
    return result


stats = Counter()
direct = Counter()


def exceptional(todo,ang,a,b,depth=0):
    # At the collapsed X edge, use 0 <= X0 <= X2 <= pi and
    # pi/2 <= X0+X2 <= 3pi/2. All other bounds remain in force.
    if a.l>b.h or a.h+b.h<RIGHT.l or a.l+b.l>PI.h+RIGHT.h:
        return True
    for i,x in ((0,a),(2,b)):
        y = ang[i][1]
        ang[i] = x,y,PI-x-y
    rest = [row for row in todo if not safe(*row[1:],ang)]
    if not rest:
        stats['angular_split']+=1
        return True
    if depth>=14:
        return False
    if a.h-a.l>=b.h-b.l:
        return all(exceptional(rest,ang,u,b,depth+1) for u in a.split())
    return all(exceptional(rest,ang,a,u,depth+1) for u in b.split())


def form(x,i):
    scale = S//U
    a,b = x.l//scale,-(-x.h//scale)
    c = [0,0,0]
    c[i] = (b-a+1)//2
    return F((a+b)//2,*c)


def separate(todo,s,v,h):
    a,b,c = form(s,0),form(v,1),form(h,2)
    x,y = (a+b)*F(U//2),(a-b)*F(U//2)
    # Require the four squared lengths to be bounded away from 0.
    for p in (x,y):
        for q in (F(U)-p,F(U)+p):
            r = y if p is x else x
            if not (c*c+q*q+r*r).pos():
                return todo
    data = geometry(x,y,c)
    rest = []
    for row in todo:
        if apart(row[0],data):
            direct[''.join(map(str,row[0]))]+=1
        else:
            rest.append(row)
    return rest


def cover(todo,s,v,h,depth=0):
    if v.l>s.h or s.l**2+v.l**2>limit(h.h):
        stats['outside']+=1
        return
    ang = angles(s,v,h)
    rest = [row for row in todo if not safe(*row[1:],ang)]
    stats['turn']+=len(todo)-len(rest)
    if rest and depth>=12:
        if max(abs(s.l-S),abs(s.h-S),abs(v.l-S),abs(v.h-S),h.h)<=S//16:
            if exceptional(rest,ang,ang[0][0],ang[2][0]):
                stats['corner']+=1
                return
        rest = separate(rest,s,v,h)
    if not rest:
        stats['leaf']+=1
        stats['depth']=max(depth,stats['depth'])
        return
    assert depth<42,(s,v,h,rest,ang,stats,direct)
    args = [s,v,h]
    i = max(range(3),key=lambda j:args[j].h-args[j].l)
    for u in args[i].split():
        args[i] = u
        cover(rest,*args,depth+1)


@lru_cache(None)
def limit(k):
    # Monotonicity from check_small_turn. Round h up to a band endpoint.
    u = (k+S//128-1)//(S//128)*(S//128)
    s,w = endpoint(u)
    return s.h**2+(ONE+I(u)*w).h**2


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    leaves = list(certify(box(0,1)))
    # Every rounding node belongs to the same continuation box.
    for k in range(0,S+1,S//128):
        h = next(h for h,*_ in leaves if h.l<=k<=h.h)
        x,y = enclose(h)[2:]
        assert inside(*endpoint(k),x,y)
    assert limit(S)<(4*S)**2 and limit(S)<2*(3*S)**2
    todo = candidates()
    for j in range(4):
        cover(todo,box(0,4),box(0,4),I(j*S//4,(j+1)*S//4))
        print(j,stats,direct,flush=True)
    print('PASS')
