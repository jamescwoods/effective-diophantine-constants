"""Whole-path rational Sturm certificates, the two physical paths and a coefficient circle."""

from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sympy as sp

U = sp.symbols("u", real=True)


def rat(x):
    return F(int(sp.numer(x)),int(sp.denom(x)))


def log_interval(x):
    """Atanh series, rounded only on explicitly rational grids."""
    assert x > 0
    i=x.numerator.bit_length()-x.denominator.bit_length()
    a=x/F(2)**i
    if a<1:
        a*=2; i-=1
    assert 1<=a<2
    scale=1<<90
    ai=a*scale
    lo,hi=F(ai.__floor__(),scale),F(ai.__ceil__(),scale)
    def series(z):
        b=(z-1)/(z+1); v=b; total=F(0)
        for j in range(30):
            total+=2*v/(2*j+1); v*=b*b
        return total,total+2*v/(61*(1-b*b))
    @lru_cache(maxsize=1)
    def log2(): return series(F(2))
    l2,h2=log2()
    return min(i*l2,i*h2)+series(lo)[0],max(i*l2,i*h2)+series(hi)[1]


def loggrid(x):
    l,h=log_interval(x); q=10**17
    return F((l*q).__floor__(),q), F((h*q).__ceil__(),q)


def boxeval(poly,l,h):
    lo=hi=F(0)
    for c in poly.all_coeffs():
        a=rat(c); prod=(l*lo,l*hi,h*lo,h*hi)
        lo,hi=a+min(prod),a+max(prod)
    return lo,hi


def extremal_rate(polys, weights, domain, places=16):
    # Identity for (2 log |G|)' on the positive locus.
    value=0
    for k,p in enumerate(polys):
        rest=sp.prod(poly for j,poly in enumerate(polys) if j!=k)
        value+=int(weights[k])*p.diff()*rest
    v=value.sqf_part()
    # At common zero of a numerator modulus the log tends to minus infinity.
    for p in polys:
        h=sp.gcd(v,p); v=v.exquo(h)
    dl,dr=map(sp.Rational,domain)
    v=v.clear_denoms(convert=True)[1].primitive()[1]
    if v.eval(dl)==0: v=v.exquo(sp.Poly(U-dl,U))
    if v.eval(dr)==0: v=v.exquo(sp.Poly(U-dr,U))
    seq=v.sturm()
    def variation(z):
        vals=[sp.sign(pol.eval(z)) for pol in seq if pol.eval(z)!=0]
        return sum(a!=b for a,b in zip(vals,vals[1:]))
    count=variation(dl)-variation(dr)
    # The independent Sturm count checks all isolators in the closed domain.
    roots=v.intervals(eps=sp.Rational(1,10**26),inf=dl,sup=dr)
    assert count==len(roots)
    boxes=[(rat(l),rat(h)) for (l,h),multiplicity in roots]
    boxes += [tuple(F(int(s)) for _ in range(2)) for s in [dl,dr]]
    upper=[]
    for l,h in boxes:
        sides=[boxeval(p,l,h) for p in polys]
        if any(w>0 and v1==0 for w,(_,v1) in zip(weights,sides)):continue
        assert all(x>0 for x,y in sides)
        z=sum(w*(loggrid(y)[1] if w>0 else loggrid(x)[0])
              for w,(x,y) in zip(weights,sides))
        upper.append(z/(2*abs(weights[-1])))
    assert upper
    return F((max(upper)*10**places).__ceil__(),10**places),count


def straight(st,en):
    p,q=st; u,v=en
    x=p+(u-p)*U;y=q+(v-q)*U
    re=x*x-y*y; im=2*x*y
    def norm(r,i):return sp.Poly(r*r+i*i,U,domain=sp.QQ)
    return [norm(re,im),norm(re*re-im*im+6*re+25,(2*re+6)*im),norm(25-re,-im)]


def circle(r):
    # U=cos(theta). The squared norm of real polynomials in z=e^{i theta}
    # follows by pairing powers with their conjugates.
    u=sp.symbols('z'); t=5+r*u
    def sq(p):
        cs=sp.Poly(p,u).all_coeffs(); cs=list(map(sp.Rational,cs[::-1]))
        val=sum(v*v for v in cs)
        for d in range(1,len(cs)):
            val+=2*sp.chebyshevt(d,U)*sum(a*b for a,b in zip(cs,cs[d:]))
        return sp.Poly(val,U,domain=sp.QQ)
    return [sq(t*t),sq(t**4+6*t*t+25),sq(25-t*t)]


CASES={
    'ZZ':((1,2,-3),('-0.354009096294','1.430060559057'),'3.144906477340',
          '-1.17492430798','3.33067786900'),
    'Bai':((1857,3714,-5570),('-0.354032364455','1.430058385615'),'3.143771692563',
           '-1.174543941310020','3.33194398617831'),
}


def fmt(x): return str(Decimal(x.numerator)/x.denominator)


def audit():
    for tag,(weights,vertex,rho,iph,ico) in CASES.items():
        mid=tuple(map(sp.Rational,vertex)); end=(sp.Integer(-1),sp.Integer(2))
        line1=extremal_rate(straight((0,0),mid),weights,(0,1))
        line2=extremal_rate(straight(mid,end),weights,(0,1))
        boundary=extremal_rate(circle(sp.Rational(rho)),weights,(-1,1))
        assert max(line1[0],line2[0])<F(iph) and boundary[0]<F(ico)
        print(tag,'upper log rates and interior stationary counts',
              ' '.join(f'{fmt(z)} ({k})' for z,k in (line1,line2,boundary)))
    # e^3.54 < 2^6 (via 3.54 < 6 log2); 640 * 2^6 would exceed 2^15:
    # use e^3.54 < 40 instead, which gives 25,600 < 32768.
    assert F(354,100)<log_interval(F(40))[0]
    assert 8*25*80**3*40 < 2**15*20**4
    print('Bai rounded family multiplicative constants: physical 2^15 * 5^j; coefficient 81^j.')


if __name__=='__main__': audit()
