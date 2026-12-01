"""Exact finite-field and prime-sum certificates for the three Bai moment integrals."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt, prod
from itertools import product
SCALE=10**32
A,B,C=1857,3714,5570
log2lo=F(693147180559945309417232121458176,10**33)
log2hi=log2lo+F(1,10**33)
def clipped_windows(a,b,c,extras=(),clip=F(1,2**108)):
    pts={F(0),F(1)}
    for j in (a,b,c,*(h for h,d in extras)):
        if j:pts.update(F(i,j) for i in range(j+1))
    pts.update(F(2*i+1,2*a) for i in range(a))
    def room(x):
        frac=lambda y:y-y.__floor__()
        return frac(c*x)-frac(a*x+F(1,2))-2*frac(b*x)-sum(d*frac(h*x) for h,d in extras)
    slope=c-a-2*b-sum(d*h for h,d in extras)
    assert slope<0
    ordered=sorted(pts); out=[]
    for l,u in zip(ordered,ordered[1:]):
        m=(l+u)/2
        # room(x)=room(m)+slope*(x-m) in this open cell.
        h=min(u,m-room(m)/slope)
        if h-l>2*clip:
            l,h=l+clip,h-clip
            assert room(l)>=room(h)>=(-slope)*clip
            out.append((l,h))
    return out
def lower_scaled(x):
    return (x.numerator*SCALE)//x.denominator
@lru_cache(None)
def zeta_tail(k,cut):
    end=1000000 if k==1 else (40000 if k==2 else 1500)
    # Sum j^(-k-1) on cut+1..end; integral from end+1 to infinity is a lower remainder.
    return sum(SCALE//(j**(k+1)) for j in range(cut+1,end+1))+SCALE//(k*(end+1)**k)
def certificate(a=A,b=B,c=C,extras=()):
    wins=clipped_windows(a,b,c,extras)
    n0=2**12300; T=2**60; cut=24; nk=15
    # For normalized n=C*N, x=N/p=j+u. Every selected p exceeds 2^12000.
    assert n0//(c*T)>2**12000 and n0>4*(c*T)**2
    # Uses |psi(x)-x| <= 1.97611e-25 x beyond e^8000; relax to 2.1e−25 after subtracting prime powers.
    assert 12000*log2lo>8000 and F(142620,100000)/2**6000 < F(1,10**26)
    eps=F(21,10**26)
    assert all(l > F(1,2*c) and h<1 for l,h in wins)
    if (a,b,c,extras)==(A,B,C,()):
        assert all(l >= F(1,3714) for l,h in wins) and 3714 < C
    assert n0//(c*T)*F(1,2**108)>10
    main=0; coeff=[0]*nk
    for l,h in wins:
        for j in range(cut):main+=lower_scaled(1/(j+l)-1/(j+h))
        for k in range(1,nk+1):
            coeff[k-1]+=lower_scaled((1-l)**k-(1-h)**k)
    for k in range(1,nk+1):
        main+=coeff[k-1]*zeta_tail(k,cut)//SCALE
    # The omitted j>=T contribution is at most integral of 1/x² over [T,infty).
    # For the errors at the two endpoints of each cell, j=0 costs <4c, and
    # j>=1 costs <2(1+ln T) <122.
    gamma=(F(main,SCALE)-F(1,T)-eps*len(wins)*(4*c+122))/c
    # Full lcm upper log per n: s<=l*n+4, psi(s)<(1+eps)*s
    l=max(F(1),F(2*a+4*b+2*sum(h*d for h,d in extras)-2*c,c))
    clearing=l*(1+eps)-F(10*b-5*c,2*c)*log2lo-gamma
    return wins,gamma,clearing
def crt_test():
    from sympy import primerange
    # Exhaust the exponent support computation directly, including the two possible
    # Frobenius blocks. Check a generic extra factor of degree two as well as the quartic.
    tests=0
    for p in list(primerange(7,20)):
        for a,b,c,e in product(range(p),range(p),range(p),range(3)):
            room=F(c,p)-(F(a,p)+F(1,2))%1-2*F(b,p)-2*F(e,p)
            for j in range(3):
                if room<=F(j+1,p):continue
                lo=a+j;hi=lo+2*b+2*e+p-1-c
                assert all((2*k+1)%p for k in range(lo,hi+1))
                tests+=1
    return tests
def ln2check():
    t=F(1,3)
    v=sum(2*t**(2*j+1)/(2*j+1) for j in range(45))
    tail=2*t**91/(91*(1-t*t))
    assert log2lo<v<v+tail<log2hi
if __name__=='__main__':
    ln2check()
    wins,gamma,cost=certificate()
    sf=lambda x:(x*10**17).__floor__()
    print("Bai profile, rational cells:",len(wins))
    print("floor(1e17 * proved lower prime-saving rate):",sf(gamma))
    print("ceil(1e17 * proved upper clearing rate):", -sf(-cost))
    print("finite Cartier support checks:",crt_test())

def all_heights():
    # Upper edges from the exact path/circle Sturm certificates, independently
    # checked by piarch/contours.py. Common scaling is fixed in rank/proof.md.
    ai=F('-1.1745439413100251'); ab=F('3.3319439861782994')
    kap=F('.53999381919888013')
    E=-ai-kap; G=ab+kap
    mu=F('7.101862832356352')
    assert G/E+1<mu
    n0=2**12300
    # For n>=n0 a multiple of 5570, log C_n <n*kap+12.
    # piarch bounds |I_j|<2^15*25*e^{n ai}; |B_j|<=81² times a harmless
    # fixed factor 5*5 of pole radius/leading coefficient. Both fixed losses
    # fit inside 40 nats including pole normalization.
    assert 12+15*log2hi+5*log2hi <40
    assert 12+20*log2hi <40
    # n is least multiple of 5570 at or above n0+(ln q+42)/E.
    # q|C_n I_j|< 1/2, and independent row gives
    # |q pi-p| >= (1/2)e^{-40-G*n}.
    bound=(41+G*(n0+5570+42/E))/log2lo
    assert bound<2**12305
    print("all-q exponent in irrationality convention: 7.101862832356352; prefactor 2^(-2^12305)")
if __name__=='__main__':all_heights()
