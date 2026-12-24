"""Exclude competing contacts outside the small-height disk."""
from collections import Counter
from check_chain_turns import (I,S,ONE,TWO,HALF,PI,box,angles,safe,extra,
                               candidates,separate,direct,atan)
from check_direction_paths import A,B,C


def limits(s,v,h):
    a,b,c,f = s-ONE,v-ONE,v+ONE,s+ONE
    k = TWO*h.sq()
    ha,hb,hc,hf = [(k+p.sq()).sqrt() for p in (a,b,c,f)]
    p = atan((a+b)*(ha+hb).inv())
    d = atan((f-b)*(hf+hb).inv())-atan((a-c)*(ha+hc).inv())
    return TWO*(d-p), d-TWO*p+atan(c*hf.inv())


stats = Counter()


def extra_test(p,arc,tag,ang):
    # The y-reflection of B has a strictly positive remaining angle.
    if p==(1,5,7,6,2,3) and tag=='43':
        assert arc==[(1,(3,2,6,7)),(0,(7,5,1))]
        return True
    if tag=='2423' and arc in ([(1,(1,0)),(0,(0,2,6,4)),(1,(4,5)),(0,(5,7,3))],
                       [(1,(3,2)),(0,(2,0,4,6)),(1,(6,7)),(0,(7,5,1))]):
        # Both 2423 arcs have the positive half-defect at X to spare.
        a,b,c,w = [sum(ang[min(i,7-i)][k].h for i in q)-PI.l for k,q in arc]
        d = a+b+c
        low = [sum(ang[min(i,7-i)][k].l for i in q)-PI.h for k,q in arc]
        j = min(extra(arc[0][1],ang),extra(arc[-1][1][::-1],ang))
        return (d+w-j<PI.l and d<PI.l and sum(low[:3])>=0 and low[1]>=0
                and low[3]>=0 and a-low[2]<PI.l and c-low[0]<PI.l
                and max(0,c-low[0])<(ONE-HALF*(I(d)*HALF).sq()).l)
    return False


def cover(todo,s,v,h,depth=0):
    if v.l>s.h or s.h**2+v.h**2<6*S*S:
        stats['outside']+=1
        return
    if depth>=5 and min(x.h for x in limits(s,v,h))<0:
        stats['past']+=1
        return
    ang = angles(s,v,h)
    rest = [row for row in todo if not safe(*row[1:],ang) and not extra_test(*row,ang)]
    stats['turn']+=len(todo)-len(rest)
    if rest and depth>=12:
        rest = separate(rest,s,v,h)
    if not rest:
        stats['leaf']+=1
        stats['depth']=max(depth,stats['depth'])
        return
    assert depth<36,(s,v,h,rest,ang,stats,direct)
    args = [s,v,h]
    i = max(range(3),key=lambda j:args[j].h-args[j].l)
    for u in args[i].split():
        args[i] = u
        cover(rest,*args,depth+1)


def extensions(path):
    for k in (1,2,4):
        nxt = path[-1]^k
        if nxt not in path:
            yield path+(nxt,)
            yield from extensions(path+(nxt,))


def longer(todo,s,v,h,depth=0):
    # Even in a tree already touching, exclude a second pair on a
    # longer subpath containing the whole minimal contact path.
    if v.l>s.h or s.h**2+v.h**2<6*S*S:
        return
    a,b = limits(s,v,h)
    if a.h<0 or b.h<0 or b.l>0:
        return
    if depth>=9:
        todo = separate(todo,s,v,h)
        if not todo:
            stats['longer']+=1
            return
    assert depth<42,(s,v,h,todo)
    args = [s,v,h]
    i = max(range(3),key=lambda j:args[j].h-args[j].l)
    for u in args[i].split():
        args[i] = u
        longer(todo,*args,depth+1)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    todo = []
    special = []
    for row in candidates():
        (special if row[0] in (A,C) else todo).append(row)
    assert special==[
        (A,[(1,(1,0,4,5)),(0,(5,7)),(1,(7,6,2,3))],'424'),
        (C,[(0,(2,0,4,6)),(1,(6,7,3))],'43')]
    assert not list(extensions(B[::-1])) and not list(extensions(C[::-1]))
    assert list(extensions(C))==[C+(1,),C+(1,5)]
    paths = list(extensions(B))
    assert paths==[B+(2,),B+(2,6)]
    longer([(p,) for p in paths],box('1.5',4),box(0,4),box(0,1))
    print('extensions',stats,direct,flush=True)
    direct.clear()
    cover(todo,box('1.5',4),box(0,4),box(0,1))
    print('PASS',stats,direct)
