"""Direct scalar obstruction on [1,3]. No asymptotic prime theorem is used."""
from math import comb,lcm
from fractions import Fraction as F
from interval_dual import SCALE,lg
import sympy as sy
import mpmath as mp

def logb(x):
    x=F(x)
    return tuple(F(y,SCALE) for y in lg(x.numerator,x.denominator))

def main():
    D=2**46;eps=F(1,10**6)
    assert logb(F(D,2))[0]>30 and F(287549,10**12)<eps
    # Complexity rates and all finite loss:
    # psi(M) >= (1-eps)M, psi(2D+1) <=(1+eps)(2D+1).
    # Integral lower yields log sup f >= -[2D log 2 + psi(2D+1)]/4
    # (squared norm P >= 1/(2^{2D}*lcm), and P<=f^2).
    for mu in [F('4.235'),F('4.110037083'),F('4.097')]:
        costs=[]
        for alpha,H in [(0,0),(F(1,2),logb(2)[0]),(1,0)]:
            cost=(1+mu)*(1-eps)*max(alpha,1-alpha)+H+alpha*(1-alpha)*logb(3)[0]-mu*(logb(2)[1]+1+eps)/2
            # log(D+1)/D decreases on D>=2^46. Include 1/(4D) slack on psi(2D+1).
            cost-=logb(D+1)[1]/D+mu*(1+eps)/(4*D)
            costs.append(cost)
        margin=min(costs);assert margin>F(5,100000)
        print('linear exponent',float(mu),'budget nats per degree >',margin*10**8//1,'x 1e-8; compulsory deletion / degree >',margin*10**8//(1+mu),'x 1e-8')
    x=sy.Symbol('x');z=sy.Symbol('z')
    mp.mp.dps=160
    for n in range(1,9):
        # This single test choice covers all D/n between 1 and 4 at varying degree.
        for D0 in range(n,4*n+1):
            # Choose termwise multiplier from the exact coefficients.
            from math import gcd
            N=sy.Poly((x-1)**(D0//3)*(x-2)**(D0//3)*(x-3)**(D0-2*(D0//3)),x)
            c=[int(a) for a in N.all_coeffs()[::-1]]
            C=lcm(*(3**(n-j)//gcd(c[j],3**(n-j)) for j in range(n)))
            c=[C*a for a in c];a=F();ell=max(n,D0-n)
            for j,cj in enumerate(c):
                k=j-n
                if k:a+=cj*(F(3)**k-1)/k
            L=lcm(*range(1,ell+1))
            assert (a*L).denominator==1
            # Ordered product Laurent coefficients for f(x)f(3/x).
            b=[sum(F(c[j])*c[j-k]*F(3)**(j-k-n) for j in range(k,D0+1)) for k in range(D0+1)]
            assert all(v.denominator==1 for v in b)
            cc=[2,4-z]
            for k in range(2,D0+1):cc.append(sy.expand((4-z)*cc[-1]-3*cc[-2]))
            P=sy.Poly(b[0]+sum(b[k]*cc[k] for k in range(1,D0+1)),z)
            assert P.degree()==D0 and all(t.q==1 for t in P.all_coeffs())
            for r in [F(1),F(3,2),F(2),F(3)]:
                assert P.eval(4-r-3/r)==sum(cj*r**(j-n) for j,cj in enumerate(c))*sum(cj*(3/r)**(j-n) for j,cj in enumerate(c))
            assert abs(c[n])**D0>= comb(D0,n)**D0 * 3**(n*(D0-n))
            if n<=2:
                lhs=mp.log(3)*c[n]+mp.mpf(a.numerator)/a.denominator
                right=mp.quad(lambda u:sum(cj*u**(j-n-1) for j,cj in enumerate(c)),[1,2,3])
                assert abs(lhs-right)<mp.mpf('1e-130')*max(mp.mpf(1),abs(lhs))
        print('index',n,'clearing, norm identity and residue for D=',n,'..',4*n)
if __name__=='__main__':main()
