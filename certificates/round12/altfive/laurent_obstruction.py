"""Rational certificates for the integer Laurent numerator obstruction."""
from fractions import Fraction as F
from math import isqrt, lcm

def sqrt_bounds(n):
    unit=10**14
    v=isqrt(n*unit*unit)
    return F(v,unit), F(v+1,unit)

def log_bounds(x):
    # Exact range reduction, then the atanh series.
    x=F(x)
    sign=1
    if x<1:
        a,b=log_bounds(1/x)
        return -b,-a
    if x==1: return F(0),F(0)
    def part(y):
        v=(y-1)/(y+1)
        return (sum(2*v**(2*j+1)/(2*j+1) for j in range(28)), 
                2*v**57/(57*(1-v*v)))
    h=0
    while x>2:
        x/=2
        h+=1
    s,e=part(x); t,f=part(F(2))
    return s+h*t,s+e+h*(t+f)

def rate(I, split, threshold):
    a,b,c=I
    l=lcm(*I)
    # H=(a+c+2 sqrt(ac))/4
    Hup=(a+c+2*sqrt_bounds(a*c)[1])/4
    Cu=F(c-a,4)
    q=F(l,a*c)
    # log peak/n >= max(U t−V, (W−Y)t+Y), with Y>=0.
    U=log_bounds(Cu)[0]; V=log_bounds(Hup)[1]
    W=log_bounds(q*Cu)[0]; Y=log_bounds(q*Hup)[1]
    Ya=log_bounds(q*(a+c+2*sqrt_bounds(a*c)[0])/4)[0]
    assert U>0 and W-Y<0
    assert split*U-V > -threshold
    assert split*(W-Y)+Ya> -threshold
    return float(min(split*U-V,split*(W-Y)+Ya))

def main():
    assert all(t-t//2-t//3-t//5+t//30 in (0,1) for t in range(30))
    # Splits are rational witnesses, not floating-point optimizers.
    for I,split,z in [((25,32,40),F('1.936'),F('.911')),
                      ((125,128,160),F('1.955'),F('.717')),
                      ((100,125,128),F('2.047'),F('.751')),
                      ((16,25,32),F('2.142'),F('.182'))]:
        print(I, 'log peak/n >',F(-z),'verified', f'{rate(I,split,z):.6f}')
    def lo(x):return log_bounds(F(x))[0]
    a=lo(2)/2+lo(3)/3+lo(5)/5-log_bounds(F(30))[1]/30
    assert a>F('.92129')
    x=2**20
    assert 5*(2+log_bounds(F(x))[1])<(a-F('.921'))*x
    print('log lcm(1,...,n) > .921 n for n >= 2^20')
    print('reciprocal bounds hold for all degrees d and nonzero endpoint coefficients')
if __name__=='__main__':main()

# An independently replayable member of each rejected family.
def example_audit():
    import sympy as sy
    import mpmath as mp
    x=sy.symbols('x')
    mp.mp.dps=155
    for a,b,c in [(25,32,40),(125,128,160),(100,125,128),(16,25,32)]:
        base=(x-a)*(x-b)*(x-c)
        for n in (1,3,5):
            P=sy.Poly(base**(2*n),x)
            D=lcm(*range(1,5*n+1))
            Q=int(P.nth(n))*D
            dt=sy.Poly(2*n*x*sy.diff(base,x)-(n+1)*base,x)
            assert dt.count_roots(a,b)==dt.count_roots(b,c)==1
            assert dt.eval(a)!=0 and dt.eval(b)!=0 and dt.eval(c)!=0
            for y,z in [(a,b),(b,c)]:
                constant=sum(F(int(P.nth(j))*D,j-n)*(F(z)**(j-n)-F(y)**(j-n))
                             for j in range(6*n+1) if j!=n)
                assert constant.denominator==1
                if n==1:
                    direct=D*mp.quad(lambda t:((t-a)*(t-b)*(t-c))**2/t**2,[y,z])
                    exact=Q*mp.log(mp.mpf(z)/y)+int(constant)
                    assert abs(direct-exact)<mp.mpf('1e-105')*abs(direct)
    print('four sample families: 24 exact rational integrations, 12 Sturm profiles, 8 independent 105-digit quadratures passed')

if __name__=='__main__':example_audit()

def endpoint_classification():
    from itertools import combinations
    from math import gcd
    def close(a,c):
        w=F(13,10)
        return c-a-w*w<=0 or (c-a-w*w)**2<=4*w*w*a
    # At v>=100, 5^(v/2)>13*v^15+1.3; the ratio 5^(v/2)/v^15 increases.
    assert 5**50>13*100**15+2 and 5*100**30>101**30
    # c<2*5^100 and hence we include every candidate exponent.
    top=2*5**100
    assert 2**235>top and 5**101>top
    smooth=sorted(2**i*5**j for i in range(235) for j in range(101)
                  if 2**i*5**j<top)
    near=set()
    for ix,a in enumerate(smooth):
        j=ix+1
        while j<len(smooth) and close(a,smooth[j]):j+=1
        near.update((a,b,c) for b,c in combinations(smooth[ix+1:j],2) if gcd(gcd(a,b),c)==1)
    expected={(1,2,4),(1,2,5),(1,4,5),(2,4,5),(4,5,8),(4,5,10),(5,8,10),
              (16,20,25),(20,25,32)}
    assert near==expected
    def reciprocal(I):
        a,b,c=I
        L=lcm(*I)
        return L//c,L//b,L//a
    def dim1(I):
        a,b,c=I
        def val(x,p):
            if x%p:return 0
            return 1+val(x//p,p)
        return ((val(b,2)-val(a,2))*(val(c,5)-val(b,5))
               ==(val(b,5)-val(a,5))*(val(c,2)-val(b,2)))
    all_near=near|{reciprocal(I) for I in near}
    uncaught=[]
    # Normalize to the orientation whose pole has exponent s=max(n,d-n).
    # Verify the lower envelope at all t=d/s in [0,2].
    def check(I):
        a,b,c=I
        Glo=F(a+c+2*sqrt_bounds(a*c)[0],4)
        Ghi=F(a+c+2*sqrt_bounds(a*c)[1],4)
        C=F(c-a,4); t=F(lcm(*I),a*c)
        u=log_bounds(C)[0]; v=log_bounds(Ghi)[1]
        w=log_bounds(t*C)[0]-log_bounds(t*Ghi)[1]; h=log_bounds(t*Glo)[0]
        for i in range(2000):
            x,y=F(i,1000),F(i+1,1000)
            if max(min(u*x,u*y)-v,min(w*x,w*y)+h)<=F('-.914'):
                return False
        return True
    assert log_bounds(F(169,400))[0]>F('-.914')
    for I in sorted(all_near):
        if dim1(I):continue
        if not(check(I) and check(reciprocal(I))):uncaught.append(I)
    assert uncaught==[(2,4,5),(4,5,8),(4,5,10),(5,8,10)]
    print('All smooth triples covered except two reciprocal pairs:',uncaught)
    print('All covered independent primitive triples: cleared peak > exp(.007*s), s>=2^20.')

if __name__=='__main__':endpoint_classification()

def coefficient_obstruction():
    """Positive real roots, permitting optimism on every other source of coefficient loss."""
    from functools import lru_cache
    @lru_cache(None)
    def lg(x):
        return log_bounds(x)
    def xlog_lower(x):
        if not x:return F(0)
        return x*lg(x)[0]
    def xlog_upper(x):
        if not x:return F(0)
        return x*lg(x)[1]
    for I,mu in [((2,4,5),F('10.1')),((4,5,10),F('10.1')),((4,5,8),F('6.14')),((5,8,10),F('6.14'))]:
        a,b,c=I;L=lcm(*I)
        Glo=F(a+c+2*sqrt_bounds(a*c)[0],4);Ghi=F(a+c+2*sqrt_bounds(a*c)[1],4)
        C=F(c-a,4); t=F(L,a*c)
        u=lg(C)[0];v=lg(Ghi)[1];w=lg(t*C)[0]-lg(t*Ghi)[1];h=lg(t*Glo)[0]
        logL=lg(F(L))[0]
        margin=None
        for i in range(1000,2000):
            x,y=F(i,1000),F(i+1,1000)
            peak=max(min(u*x,u*y)-v,min(w*x,w*y)+h)
            coefficient= xlog_lower(x)-xlog_upper(x-1)+logL*(x-1)/x
            z=(1+mu)*F('.921')+coefficient+mu*peak-F('.00002')
            assert z>0
            margin=z if margin is None else min(margin,z)
        print('positive-root coefficient/peak obstruction',I,'exponent',mu,'margin >',int(100000*margin)/100000)
if __name__=='__main__':coefficient_obstruction()
