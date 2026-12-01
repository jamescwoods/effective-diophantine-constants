"""Round 12C. All numerical inequalities for the theorem use rational interval arithmetic.
mpmath is used only for independent quadrature. SymPy supplies exact rational Sturm and polys."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import factorial, lcm, prod
import sympy as sp

class I:
    def __init__(self,a,b=None): self.lo=F(a); self.hi=F(a if b is None else b)
    def __add__(self,o):
        o=as_i(o);return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,o):return self+-as_i(o)
    def __rsub__(self,o):return as_i(o)+-self
    def __mul__(self,o):
        o=as_i(o);v=[z*w for z in (self.lo,self.hi) for w in (o.lo,o.hi)]
        return I(min(v),max(v))
    __rmul__=__mul__
def as_i(x):return x if isinstance(x,I) else I(x)
GRID=10**46
def short(x):
    return I(F(x.lo*GRID//1,GRID),F(-(-x.hi*GRID//1),GRID))
def atanh2(r):
    # 2 atanh(r), 0<=r<=1/3
    assert 0<=r<=F(1,3)
    z=r; v=0
    for j in range(56):
        v+=z/F(2*j+1);z*=r*r
    return short(I(2*v,2*(v+z/(113*(1-r*r)))))
LN2=atanh2(F(1,3))
@lru_cache(None)
def ln(x):
    x=F(x);k=0
    while x<1:x*=2;k-=1
    while x>=2:x/=2;k+=1
    return atanh2((x-1)/(x+1))+k*LN2
def atsmall(r):
    assert -F(1,2)<=r<=F(1,2)
    t=r;v=0
    for j in range(85):
        v+=t/F(2*j+1);t*=-r*r
    return short(I(v-abs(t)/171,v+abs(t)/171))
PI=16*atsmall(F(1,5))-4*atsmall(F(1,239))
def atan(r):
    if r<0:return -atan(-r)
    if r>1:return F(1,2)*PI-atan(1/r)
    if r>F(1,2):return F(1,4)*PI+atsmall((r-1)/(r+1))
    return atsmall(r)
R=F('1.866165164702872');Y=F('1.294140012477937')
intervals=[(3,0),(4,1),(5,2)]
def global_bounds():
    def primitive(s):
        return s*F(1,2)*ln(s*s+Y*Y)-s+Y*atan(s/Y)
    def der(y):
        return sum(atan((R+b)/y)+atan((a-R)/y) for a,b in intervals)-2*PI
    v=sum(primitive(R+b)-primitive(R-a)-(a+b)*(ln(a+b)-1)
          for a,b in intervals)-R*LN2-2*Y*PI
    slope=der(Y)
    assert der(16).hi<-1
    assert (v+16*max(abs(slope.lo),abs(slope.hi))).hi<-F('9.6168819473')
    # dPhi/dy=0 means sum of six positive angles=2*pi. Sturm includes pi as well.
    u=sp.Symbol('u',real=True); pol=sp.Poly(1,u,extension=sp.I)
    mag=[Fraction for a,b in intervals for Fraction in (R+b,a-R)]
    symrat=lambda x:sp.Rational(x.numerator,x.denominator)
    for t in mag:pol*=sp.Poly(u+sp.I*symrat(t),u,extension=sp.I)
    S=sp.Poly(sp.im(pol.as_expr()).expand()/u,u)
    assert S.count_roots(0,sp.oo)==2
    assert S.count_roots(symrat(Y-F(1,10**10)),symrat(Y+F(1,10**10)))==1
    assert S.count_roots(3,10)==1
    U=F('23.2676696705943')
    ts=[F(a+b,U-a) for a,b in intervals]
    assert prod(1+t for t in ts)<2
    co=sum(b*ln(1+t)-(a+b)*ln(t) for (a,b),t in zip(intervals,ts))
    assert co.hi<F('20.070258138')
    assert prod(F(100+b,100-a) for a,b in intervals)<F(3,2)
    print('Continuous Mellin profile < −9.6168819473; positive coefficient rate <20.070258138.')
    print('Sturm: two positive trigonometric roots, only the root near 1.29414001248 has angle sum 2π.')
    return co.hi,float(v.hi)

MASK=((F(1,6),F(3,7)),(F(1,2),F(5,7)),(F(3,4),F(6,7)))
def deletion():
    # Integer floors exact at all endpoints as well as their intervening open cells.
    cuts=sorted(set(F(i,d) for d in range(3,8) for i in range(d+1)))
    for x in cuts[:-1]+[(a+b)/2 for a,b in zip(cuts,cuts[1:])]:
        v0=sum(int(l*x) for l in (3,5,7))
        v=max(sum(int((a+b)*x) for a,b in zip((3,4,5),p)) for p in permutations((0,1,2)))-v0
        assert v==int(any(a<=x<b for a,b in MASK))
    # |ψ(x)/x-1|<2.453e-12 throughout x>=exp(100) (BKLNW Table 8).
    # |θ/x-1|<4e-12 for x>=2^150 via the elementary prime-power tail.
    eps=F(4,10**12);T=2**36;J=2**17;den=10**22; iw=0
    for l,u in MASK:
        a,b=l.numerator,l.denominator;c,d=u.numerator,u.denominator
        for j in range(J):
            # 1/(j+l)−1/(j+u); round every term DOWN on its own.
            iw+=(c*b-a*d)*den//((b*j+a)*(d*j+c))
        tail=(u-l)*(1/(J+u)-1/(T+u))
        iw+=int(tail*den)
    # Sum of all boundary reciprocals (up to T), including endpoint j=0.
    edges=sum(1/a+1/b for a,b in MASK)+6*(1+36*LN2.hi)
    mass=F(iw,den)-eps*edges
    assert mass>F('4.9951023347')
    # n>=2^190, x>=n/(T+1)>2^150; p>sqrt(7n). psi(7n) upper with table.
    assert 150*LN2.lo>100 and (2**190)//(T+1)>2**150
    assert 2**190>7*(T+1)**2 and F(150*(1+2),2**75)<F(1,10**12)
    lc=7*(1+F(2453,10**15))-mass-LN2.lo
    loss=F(1,10**10)
    assert (32*LN2.hi+21*194*LN2.hi)<loss*2**190
    C0=F('9.6168819473')-lc-loss
    C1=F('20.070258138')+lc+loss
    assert C1/C0 <F('2.574553903')
    assert (C1*(2**190+1)/LN2.lo+1+C1/C0)<2**195 and C0>8
    print('Finite prime interval mass/n >',format(float(mass),'.12f'))
    print('Large-n coefficient growth E,C; form exponent upper',*(format(float(t),'.12f') for t in (C0,C1,C1/C0)))
    return C0,C1

def polynomials(n):
    # integer representation of factorial product, with rational coefficients.
    x=sp.Symbol('x'); z=sp.Poly(1,x,domain=sp.QQ)
    for a,b in intervals:
        for i in range(1-a*n,b*n+1):z*=sp.Poly(x+i,x)
    vals=[(i,F(z.eval(i)),F(z.diff().eval(i))) for i in range(15*n+3)]
    scale=prod(factorial((a+b)*n) for a,b in intervals)
    return z,scale,[(i,v/scale,u/scale) for i,v,u in vals]
def half_value(vals):
    # Euler transform: sum_{r>=0} f(r)/2^r =2 sum_j Δ^j f(0).
    total=0
    while vals:
        total+=vals[0]
        vals=[b-a for a,b in zip(vals,vals[1:])]
    return 2*total

def checks():
    import mpmath as mp
    mp.mp.dps=135
    for n in range(1,11):
        z,scale,tab=polynomials(n)
        pr=prod(p for p in sp.primerange(2,7*n+1)
                if p*p>7*n and any(a<=F(n,p)%1<b for a,b in MASK))
        D=F(lcm(*range(1,7*n+1)),int(pr)*2**n)
        rows=[]
        for j in range(3):
            A=half_value([r**j*v for r,v,u in tab])
            B=half_value([r**j*u+(j*r**(j-1)*v if j else 0) for r,v,u in tab])
            assert (D*A).denominator==(D*B).denominator==1
            rows.append((A,B))
        assert any(A*rows[0][1]!=B*rows[0][0] for A,B in rows[1:])
        if n in (1,3,5):print('n',n,'deletion',pr,'leading cleared pair',int(rows[0][0]*D),int(rows[0][1]*D))
        if n==1:
            # Independent quadrature of the complex line integral against exact real rational pair.
            def integrand(t):
                v=mp.mpf('1.5')+mp.j*t
                cv=mp.fprod(v+l for a,b in intervals for l in range(1-a,b+1))/scale
                return mp.re(cv*mp.power(2,-v)*mp.pi/mp.sin(mp.pi*v)**2)
            num=mp.quad(integrand,[0,mp.mpf('.125'),mp.mpf('.5'),1,2,5,12,28,64,mp.inf])
            A,B=rows[0]
            exact=mp.mpf(A.numerator)/A.denominator*mp.log(2)-mp.mpf(B.numerator)/B.denominator
            assert abs(num/exact-1)<mp.mpf('1e-105')
    print('All n=1,…,10 arithmetic and separated jets pass. Mellin quadrature relative error < 10^-105.')
if __name__=='__main__':
    global_bounds();deletion();checks()
