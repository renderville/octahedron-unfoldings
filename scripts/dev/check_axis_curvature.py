"""Exact angular derivatives of the eight-face contact on the axis."""
import sys
from pathlib import Path

sys.path.insert(0,str(Path(__file__).with_name('.mathdeps')))
import sympy as sp

r = sp.symbols('r',positive=True)
t = 1+r
d = 4-r**2
k = 2*r**2*(r**2-2)/d
m = r+2
j = 4+2*r-r**2


def derivatives(x,b):
    # Derivatives of asinh((x+t*(cos(phi)+sin(phi)-1))/sqrt(k))
    # divided by sqrt(d), using H_x=b/sqrt(d).
    assert sp.cancel((x**2+k)*d-b**2)==0
    f1 = 1/b
    f2 = -x*d/b**3
    f3 = (2*x**2-k)*d**2/b**5
    f4 = 3*x*(3*k-2*x**2)*d**3/b**7
    return (t*f1,t**2*f2-t*f1,t**3*f3-3*t**2*f2-t*f1,
            t**4*f4-6*t**3*f3-t**2*f2+t*f1)


def even(L,c,s):
    # c=cos(2J), s=sin(2J)/sqrt(d). Divide J'' and J'''' by sqrt(d).
    a,b,e,f = L
    return (c*(b-d*s*a**2)/2,
            c*(f-d*s*(4*a*e+3*b**2)+6*d*(d*s**2-c**2)*a**2*b
               +d**2*s*(5*c**2-d*s**2)*a**4)/2)


def compute():
    left = derivatives(r,r**2)
    right = derivatives(m,j)
    w = even([y-(-1)**i*x for i,(x,y) in enumerate(zip(left,right),1)],r/2,sp.Rational(1,2))
    p = even([0,2*left[1],0,2*left[3]],(r**2-2)/2,r/2)
    for i,(a,b) in enumerate(zip(w,p),1):
        scale = 2*r**(6*i-1)*j**(4*i-1)/t
        poly = sp.Poly(sp.cancel(scale*(2*a-b)),r,domain=sp.ZZ)
        lo,hi = (sp.Rational(7,5),2) if i==1 else (sp.Rational(165,100),sp.Rational(166,100))
        transformed = sp.Poly(sum(c*(lo+hi*r)**n[0]*(1+r)**(poly.degree()-n[0])
                                  for n,c in poly.terms()),r)
        signs = [int(sp.sign(c)) for c in reversed(transformed.all_coeffs())]
        print('order',2*i,'degree',poly.degree(),'ascending signs',signs)
        if i==1:
            print(poly)
            assert signs[0]==-1 and signs[-1]==1 and signs==sorted(signs)
            a,b = lo,hi
            for _ in range(60):
                mid = (a+b)/2
                if poly.eval(mid)<0:
                    a = mid
                else:
                    b = mid
            assert poly.eval(a)<0<poly.eval(b)
            assert sp.Rational(165,100)<a<b<sp.Rational(166,100)
            for name,expr in [('r',r),('h',sp.sqrt(k/2))]:
                print(name,sp.floor(expr.subs(r,a)*10**12),sp.ceiling(expr.subs(r,b)*10**12),'scaled by 1e12')
        else:
            assert min(signs)>0


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    compute()
