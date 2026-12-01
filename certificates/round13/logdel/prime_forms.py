"""Positive-prime deletion and effective inhomogeneous logarithmic forms."""
from fractions import Fraction as F
from math import ceil, floor, lcm, comb, isqrt, gcd
from functools import reduce
from itertools import pairwise
from pathlib import Path
import hashlib,sys
import interval_arithmetic as I

def frac(x):return x-floor(x)

def chambers(B):
    a=(B-1)//2;b=B-a
    # y=N/p, with N=Bn; weights a/B,b/B,b/B.
    z=sorted(set([F(j) for j in range(B+1)]+[F(B*j,b) for j in range(b+1)]+[F(B*(2*j+1),2*a) for j in range(a)]))
    ans=[]
    for lo,hi in pairwise(z):
        m=(lo+hi)/2
        g=frac(a*m/B-F(1,2))+2*frac(b*m/B)-frac(m)
        end=min(hi,m-g*B/b)
        if lo<end: ans.append((lo,end))
    return ans

def counts(B,xmax,lerr,uerr):
    ch=chambers(B);grid=10**22;credit,nc,ep=0,0,0
    for w in range(0,xmax,B):
        for a,b in ch:
            lo=max(F(B,B+1),w+a);hi=min(w+b,xmax)
            if lo>=hi:continue
            nc+=1
            # Number of primes in a half-open theta interval, with possible
            # overcount of one boundary prime per interval charged separately.
            credit+=max(0,floor(grid*((1-lerr)/lo-(1+uerr)/hi)))
    return F(credit,grid),nc

def rates(B):
    a=(B-1)//2;b=B-a;R=F('24.43') if B==25 else F('24.364') if B==23 else F('24.486')
    fs=[((1,0),a),((1,-25),b),((1,-49),b)]
    I.set_profile(fs,B,R);assert R**2<28*70
    c=I.dot_log(I.contents(I.W),I.primes)[1];assert c==(4*B-7*b)/F(B)
    coeff=I.dot_log(I.W,[I.at(p,(35+R)**2) for p in I.P])[1]-I.log2_bounds(R*(R+70))[0]
    def brackets(weights,D):
        poly=I.stationary(weights,D);st=I.sturm(poly);ans=[]
        for lo,hi in ((F(0),F(25)),(F(25),F(49))):
            assert I.variations(st,lo)-I.variations(st,hi)==1
            sg=I.signat(poly,lo)
            for _ in range(72):
                md=(lo+hi)/2
                if I.signat(poly,md)==sg:lo=md
                else:hi=md
            ans.append((lo,hi))
        return ans
    boxes=brackets([a,b,b],B)
    U=max(I.logprofile(lo,hi)[1] for lo,hi in boxes)
    for n in range(1,9):
        for j in range(3):brackets([a*n+j,b*n,b*n],B*n+1)
    return c,coeff,U

def tail(B):
    c,coef,U=rates(B);a=(B-1)//2;b=B-a
    # At x>=2^52>exp(35), Table 8 bounds |psi-x|/x by 2.361e-8,
    # hence theta/x >=1-5e-8 and theta/x <=1+2.361e-8.
    cut=2**18;N0=2**70
    assert F(142620,100000)/isqrt(N0//cut)+F('2.361e-8')<F('5e-8')
    assert 52*I.LOGLN2>35
    s,k=counts(B,cut,F('5e-8'), F('2.361e-8'))
    # At N>=N0, k endpoint charges and the ten divisibility exceptions have
    # total log <= (k+10) log(4N); this divided by N decreases.
    # L <= exp((1+2.361e-8)((B+1)/B*N+3)). Multiplying by 70 incurs <5 nats.
    err=F((k+10)*72+9,N0)
    clearing=c+(((1+F('2.361e-8'))*F(B+1,B)-s+err)*I.LOG2E)
    h=-U-clearing; G=coef+clearing;assert h>0
    # n=ceil(N0/B)+ceil((log2 H+18)/Bh), hence N <= N0+2B+(log2 H+18)/h.
    # |I_j|<=5*49^2*2^(NU) <2^14*2^(NU); |A_j|<2^24*2^(coef N).
    assert (35+I.R)**4<2**24 and 5*49**2<2**14
    nu=G/h;loss=ceil(25+G*(N0+2*B)+18*nu)
    print('B',B,'prime chambers',len(chambers(B)),'trimmed',k,'mass lower (1e9)',floor(s*10**9),'physical/coeff/clear upper (1e9 log2)',*[ceil(x*10**9) for x in (U,coef,clearing)],'full form exponent (1e9)',ceil(nu*10**9),'loss bitlength',loss.bit_length(), 'loss',loss)
    return nu,loss

def primitive(B,n,j):
    a=(B-1)//2;b=B-a;N=B*n
    powers=(a*n+j,b*n,b*n)
    # Expand the numerator in D=1225-t; forms after integrating from u=0.
    cf=[1]
    for v,e in zip((1225,1200,1176),powers):
        row=[(-1)**i*comb(e,i)*v**(e-i) for i in range(e+1)]
        cf=I.multiply(cf,row)
    L=lcm(*range(1,(B+1)*n+4));C=70*2**((4*B-7*b)*n)*L
    values=[]
    for U in (0,5,7):
        w=F(1,70);d=F(0);lpart=cf[N]*w;rr=F(0)
        for t in range(2,N+2):
            h=F(2*t-3,2450*(t-1))
            d=h*d+F(U,2450*(t-1)*(1225-U**2)**(t-1))
            w*=h;lpart+=cf[N+1-t]*w;rr+=cf[N+1-t]*d
        for i in range(N+1,len(cf)):
            g=i-N-1
            rr+=cf[i]*sum(F(comb(g,l)*1225**(g-l)*(-1)**l*U**(2*l+1),2*l+1) for l in range(g+1))
        values.append((lpart,rr))
    assert len({l for l,r in values})==1 and not values[0][1]
    def isp(p):return p>=2 and all(p%j for j in range(2,isqrt(p)+1))
    P=1
    for p in range(11,(B+1)*n+4):
        if not isp(p):continue
        if all(gap(B,n,jj,p) for jj in range(3)):P*=p
    v=(values[0][0],values[1][1],values[2][1]-values[1][1])
    assert all((c*C/P).denominator==1 for c in v)
    return v,C//P,P

def gap(B,n,j,p):
    a=(B-1)//2;b=B-a
    r=(n*a+j)%p;z=((p-1)//2-r)%p+r
    return r+2*((n*b)%p)+p-1-(B*n%p)<z

def audit(B):
    import mpmath as mp
    mp.mp.dps=390
    digest=hashlib.sha256();rows=0;forms=0;pcount=0;maxerr=mp.mpf(0)
    a=(B-1)//2;b=B-a;mask=chambers(B)
    for n in range(1,165):
        for p in range(11,(B+1)*n+1):
            if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
            x=F(B*n,p);y=x%B
            if not any(l<=y<h for l,h in mask):continue
            if any((2*a*n+2*j+1)%p==0 for j in range(3)) or any((2*b*n+s)%p==0 for s in range(7)):continue
            assert all(gap(B,n,j,p) for j in range(3))
            pcount+=1
    for n in range(1,9):
        vv=[]
        for j in range(3):
            v,C,P=primitive(B,n,j);q=[int(s*C) for s in v]; vv.append(q);forms+=1
            digest.update(repr((B,n,j,q,C,P)).encode())
            if n>2:continue
            def dec(x):return mp.mpf(x.numerator)/x.denominator
            def integr(u):t=u*u;return t**(a*n+j)*(t-25)**(b*n)*(t-49)**(b*n)/(1225-t)**(B*n+1)
            for lo,hi,l,off in [(0,5,mp.log(mp.mpf(4)/3),v[1]),(5,7,mp.log(mp.mpf(9)/8),v[2])]:
                val=dec(v[0])*l+dec(off)
                with mp.workdps(170):
                    obs=mp.quad(integr,[lo,(lo+hi)/2,hi])
                err=abs(obs/val-1);assert err<mp.mpf('1e-100'),err;rows+=1;maxerr=max(maxerr,err)
        v1,v2,v3=vv
        assert sum(v1[i]*(v2[(i+1)%3]*v3[(i+2)%3]-v3[(i+1)%3]*v2[(i+2)%3]) for i in range(3))!=0
    print('B',B,'exact moment rows',forms,'quadratures',rows,'worst error exponent',ceil(float(mp.log10(maxerr))),'shared finite field checks',pcount,'hash',digest.hexdigest())


def global_row(B,blocks,eps):
    """An efficient all-height intercept from a finite prime-sum cover."""
    a=(B-1)//2;b=B-a;c,coef,U=rates(B)
    # theta >= (1-delta)x-A, psi <= (1+delta)x+B0 for ALL x>0.
    # delta0=2e-8; Broadbent Cor 15.1 and Table8, plus RS (3.36).
    e0=F(2,10**8)
    A=11+F(237,100)**2/(4*(eps-e0)); Bu=F('1.42620')**2/(4*(eps-e0))
    # Constants sum only for included chambers. For any chamber, theta upper
    # at smaller x follows from Cor.2.1. Ignore negative marginal mass.
    gain=F(0); cnt=0
    # Rational 1e-18 downward grid prevents rapidly-growing harmonic denominators.
    for k in range(blocks):
        for l,r in chambers(B):
            l=max(F(B,B+1),B*k+l);r+=B*k
            if r<=l:continue
            saving=(1-eps)/l-(1+e0)/r
            if saving>0:gain+=F(floor(saving*10**18),10**18);cnt+=1
    # All excluded boundary exceptions together cost <=10 log(4N).
    # For t=2^-15, 10 log(4N) <= t*N+120 (stationary at N=10/t).
    t=F(1,2**15)
    assert 10*I.log2_bounds(F(40)/t)[1]*I.ULOG2-10<140
    inter=(cnt*A+Bu+3*(1+eps)+140+5+6)*I.LOG2E
    clear=c+((1+eps)*F(B+1,B)-gain+t)*I.LOG2E
    h=-U-clear;mu=(coef+clear)/h
    K=ceil(25+inter+(coef+clear)*(B+(18+inter)/h))
    return ceil(mu*10**9),K,cnt

if __name__=='__main__':
    for B in (23,25,27):
        nu,loss=tail(B);assert nu<F('4.054') and loss<2**74
        audit(B)
    for blocks,eps in [(1,F(1,1000)),(4,F(1,800)),(10,F(1,2000)),(100,F(1,20000))]:
        nu,K,nc=global_row(23,blocks,eps)
        print('all-x psi envelopes, B=23, blocks',blocks,'positive chambers',nc,'slope 1e9',nu,'loss',K)
