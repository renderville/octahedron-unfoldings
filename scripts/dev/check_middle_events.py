"""Validated enclosures of the switch A=B=0 and the two distinct events."""
from collections import Counter
from check_middle_angles import I,S,Q,box,ONE,TWO,HALF,PI,atan,mid,values,axis,misses

DOMAIN = box(1,'1.27')
counts = Counter()


def solve(a,b,f,g):
    # Inverse Jacobian in t and phi applied to -(f,g).
    det = a[1]*b[2]-a[2]*b[1]
    if det.l<=0:
        return None
    r = det.inv()
    return (a[2]*g-b[2]*f)*r,(b[1]*f-a[1]*g)*r


def enclosed(h):
    """The floating width of a printed decimal plays no role in the test."""
    c = mid(h)
    t,u = Q('2.63'),Q('-.66')
    for _ in range(6):
        a,b,*_ = values(c,t,u)
        dt,dp = solve(a,b,a[0],b[0])
        t,u = mid(t+dt),mid(u+dp*(ONE+u.sq()))
    w = max(h.h-h.l,S//10**16)
    d = I(-w,w)
    T,U = t+d,u+d
    if T.l<=77*S//32 or T.h>=86*S//32 or U.l<=-S or U.h>=0:
        return None
    a,b,*_ = values(h,T,U)
    p,q,*_ = values(c,t,u)
    step = solve(a,b,p[0]+a[4]*(h-c),q[0]+b[4]*(h-c))
    if step is None:
        return None
    dt,dp = step
    du = dp*(ONE+U.sq())
    if min(dt.l,du.l)<=-w or max(dt.h,du.h)>=w:
        return None
    return t+dt,u+du


def slope_rate(h,t,u,dt,dp):
    """Total h derivative of A_phi on the switch."""
    k = TWO*h.sq()
    scale = (TWO*(ONE+u.sq()).inv()).sqrt()
    s,v = t*scale,-t*scale*u
    ds,dv = scale*dt+v*dp,-scale*u*dt-s*dp
    def term(p,q,y,z,py,qz,dy,dz):
        hp,hq = (k+p.sq()).sqrt(),(k+q.sq()).sqrt()
        ip,iq = hp.inv(),hq.inv()
        r = (p+q)*(hp+hq).inv()
        g = (ONE+r.sq()).inv()
        cos,sin = (ONE-r.sq())*g,TWO*r*g
        dl = (py-p*h.inv())*ip+(qz-q*h.inv())*iq
        d = y*ip+z*iq
        dd = (dy-y*(TWO*h+p*py)*ip.sq())*ip+(dz-z*(TWO*h+q*qz)*iq.sq())*iq
        return cos*(dd-sin*dl*d)
    return (term(s+ONE,ONE-v,v,s,ds,-dv,dv,ds)
            -term(s-ONE,-v-ONE,v,s,ds,-dv,dv,ds)
            -term(s-ONE,v-ONE,v,-s,ds,dv,dv,-ds))


def certify(h,depth=0):
    pair = enclosed(h)
    if pair:
        t,u = pair
        a,b,*_ = values(h,t,u)
        dt,dp = solve(a,b,a[4],b[4])
        x = axis(h)-ONE
        w = x.sq()
        da = h*(Q(4)-w)*((TWO*w-TWO+h.sq())*x).inv()
        ok1 = misses(a[2]) or slope_rate(h,t,u,dt,dp).l>0
        ok2 = misses(t-axis(h)) or (dt-da).l>0
        if ok1 and ok2:
            counts['boxes']+=1
            counts['slope_rate']+=int(not misses(a[2]))
            counts['gap_rate']+=int(not misses(t-axis(h)))
            return
    assert depth<32,(h,pair)
    for v in h.split():
        certify(v,depth+1)


def sign(h,index):
    t,u = enclosed(h)
    return (values(h,t,u)[0][2],t-axis(h))[index]


def locate(index):
    h = DOMAIN
    for _ in range(44):
        l,r = h.split()
        x = sign(I(l.h),index)
        assert misses(x)
        h = l if x.l>0 else r
    assert sign(I(h.l),index).h<0<sign(I(h.h),index).l
    t,u = enclosed(h)
    phi = Q(45)+atan(u)*Q(180)*PI.inv()
    a,b,*_ = values(h,t,u)
    dt,dp = solve(a,b,a[4],b[4])
    data = [('height',h),('degrees',phi),('radius',t),('axis',axis(h))]
    if index==0:
        rate = slope_rate(h,t,u,dt,dp)
        scale = rate*a[3].inv()
        data.extend([('angle_rate_deg',scale*Q(180)*PI.inv()),
                     ('depth_factor',scale*rate*(-TWO*a[1]).inv())])
    else:
        r = axis(h)-ONE
        da = h*(Q(4)-r.sq())*((TWO*r.sq()-TWO+h.sq())*r).inv()
        data.append(('gap_rate',dt-da))
    for name,x in data:
        if name in ('angle_rate_deg','depth_factor','gap_rate'):
            lo,hi = x.l*10**6//S,-(-x.h*10**6//S)
            assert 0<lo<hi<=lo+2
            print(index,name,lo,hi,'/ 1e6')
            continue
        lo,hi = x.l*10**10//S,-(-x.h*10**10//S)
        assert hi-lo<=2
        print(index,name,lo,hi,'/ 1e10')
    return h


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    assert locate(0).h<locate(1).l
    certify(DOMAIN)
    print('PASS',counts)
