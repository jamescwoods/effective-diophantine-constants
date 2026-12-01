"""Real-pole reciprocal scalar integral; exact dual and Frobenius test."""
from math import factorial, gcd, isqrt, lcm, prod
from fractions import Fraction as F
from profile_barrier import logq,Q
from collections import defaultdict
from sympy import primerange
M=F(6915,1000); den=10**16
def sqrtlo(x):
    return F(isqrt((x*den*den).__floor__()),den)
def lnlo(x):
    return F(logq(x.numerator,x.denominator)-2,Q)
def lnhi(x):
    return F(logq(x.numerator,x.denominator)+2,Q)
def dual():
    A0=4-(sqrtlo(F(12))+F(1,den));A1=4-sqrtlo(F(12));B0=4+sqrtlo(F(12))
    l,h,v=F(61,1000),F(535,1000),F(7205,1000)
    assert 0<l<h<A0<A1<v<B0
    def mean(out):
        z=(sqrtlo(abs(out-l))+sqrtlo(abs(out-h)))**2/4
        return lnlo(z)
    rates=[(1+M)*(1-lnhi(A1))+M*lnlo((h-l)/4)+lnlo(v-A1),
           (1+M)+M*mean(F(0))+lnlo(v),
           (M*(mean(A0)+mean(B0))+lnlo((v-A1)*(B0-v)))/2]
    assert min(rates)>F(13,10000)
    # finite D>=2^150: admissible deletion and coefficient localization cost
    # log(400*pi*D) /D < 1e-6 using monotonicity of this ratio.
    assert (1+M)*F(1,10**5)+F(1,10**6)<F(1,1000)
    assert (1+lnhi(F(1600))+150*lnhi(F(2)))<F(2**150,10**6)
    print('reciprocal scalar linear floor > 6.915; 3 dual budgets in nats times 1e8, rounded down:',*[int(v*10**8) for v in rates])
def mul(x,y):
    out=defaultdict(int)
    for i,u in x.items():
        for j,v in y.items():out[i+j]+=u*v
    return out
def powp(x,n):
    ans={0:1}
    for _ in range(n):ans=mul(ans,x)
    return ans
def audit():
    import mpmath as mp
    mp.mp.dps=155
    primechecks=0
    for n in range(1,9):
        e=2*n;k=6*n;D=e+k
        Z=mul(powp({1:1,-1:-3},e),powp({0:4,1:-1,-1:-3},k))
        assert all(Z[-j]==3**j*Z[j] for j in range(1,D+1))
        A=Z[0];B=sum(2*F(Z[j]*(3**j-1),j) for j in range(1,D+1))
        good=[p for p in primerange(2,D+1) if p*p>D and p>3 and e//p%2 and e%p+k%p<p]
        for p in good:
            assert all(Z[j]%p==0 for j in range(-D,D+1,p)) if D%p==0 else all(Z[p*t]%p==0 for t in range(-(D//p),D//p+1))
            primechecks+=1
        C=lcm(*range(1,D+1))//prod(good)
        assert (B*C).denominator==1
        if n in (1,2):
            auto=mp.quad(lambda x: (x-3/x)**e*(4-x-3/x)**k/x,[1,mp.sqrt(3),2,3])
            exact=A*mp.log(3)+mp.mpf(B.numerator)/B.denominator
            assert abs(auto/exact-1)<mp.mpf('1e-115')
    print('reciprocal rows n=1..8, actual deletion prime instances',primechecks,'and n=1,2 direct quadrature <1e-115 relative.')
if __name__=='__main__':dual();audit()
