"""Pure (2,5) reflected interval certificates. Standard Python, sympy and mpmath.
All headline comparisons use directed integer interval bounds. No LP solver needed.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import gcd, lcm, isqrt
import sys

Q=1<<66
@lru_cache(None)
def mantlog(a,b):
    # 1<=a/b<=2.  Enclose log(a/b)*Q by the first 26 atanh terms.
    assert b<=a<=2*b
    z=a-b; den=a+b
    lo=z*Q//den; hi=-(-z*Q//den)
    l,h=lo,hi; total_low=total_hi=0
    for j in range(26):
        i=2*j+1
        total_low+=l//i
        total_hi+=-(-h//i)
        l=l*lo*lo//Q**2
        h=-(-h*hi*hi//Q**2)
    # remaining 2*sum_{j>=26} z^{2j+1}/(2j+1)< 3/3^53 < 1/Q
    assert 3*Q<3**53
    return 2*total_low,2*total_hi+1
LN2=mantlog(2,1)
@lru_cache(None)
def ln(a,b=1):
    assert a>0 and b>0
    e=a.bit_length()-b.bit_length()
    if e>=0:
        if (b<<e)>a:e-=1
    elif b>(a<<-e):e-=1
    l,h=mantlog(a,b<<e) if e>=0 else mantlog(a<<-e,b)
    return l+e*LN2[e<0],h+e*LN2[e>=0]

def units(x):
    a=b=0
    while not x%2:x//=2;a+=1
    while not x%5:x//=5;b+=1
    return x,a,b

def triples(maxS):
    us=[None]+[units(x) for x in range(1,maxS+1)]
    for S in range(5,maxS+1):
        bins=defaultdict(list)
        for x in range((S+1)//2,S):
            ua,i,j=us[x];ub,ii,jj=us[S-x];g=gcd(ua,ub)
            bins[(ua//g,ub//g)].append((x,i-ii,j-jj))
        for rows in bins.values():
            for (x,a,b),(y,c,d),(z,e,f) in combinations(rows,3):
                if gcd(gcd(S,x),gcd(y,z))>1: continue
                if (c-a)*(f-b)==(d-b)*(e-a): continue
                yield S,(x,y,z)

@lru_cache(None)
def entlo(num,den):
    if num==den:return 0
    a=ln(num,den)[0];b=ln(num-den,den)[1]
    return (num*a-(num-den)*b)//den

# Fix a degree fraction interval [i/j,k/j]. All costs below are Q-scaled.
def matrix(S,row,mu,trace=None):
    vals=[x*(S-x) for x in row];L,U=vals[-1],vals[0];span=U-L
    T=S*lcm(S,*row,*(S-x for x in row))
    # zeta=(sqrt(U)+sqrt(L))^2 ; rho=zeta/span.
    d=isqrt(L*U*Q**2); zlo=(U+L)*Q+2*d; zhi=zlo+2
    logrlo,logrhi=ln(zlo,span*Q)[0],ln(zhi,span*Q)[1]
    Alo,Ahi=ln(zlo,4*Q)[0],ln(zhi,4*Q)[1]
    logL=ln(L)[0];logU=ln(U)[1];logT=ln(T)[0];logk=ln(span,4)[0]
    logt0=ln(T,U)[0];z0=ln(T*span,4*L*U)[0]
    eta=99995*Q//100000
    # For t<=1 the pole inequality increases as t decreases.
    assert z0+eta>0
    # For t>=20 the arcsine inequality increases and is positive.
    assert logk>=0 and 38*eta+20*logk>Ahi
    threehalf_pole=eta+z0-(logrhi+1)//2
    leaves=0;low=10**40;depth=0
    def check(i,k,j):
        nonlocal leaves,low,depth
        ell=eta*max(j,2*(i-j))//j
        # For t>=1 these bound the minimum of each function on the test interval.
        pole=z0-( (k-j)*logrhi+j-1)//j
        arcs=max(0,logT-(k*logU+j-1)//j)+i*logk//j-Ahi
        E=ell+max(pole,arcs)
        if trace is not None and k<=3*j:E=max(E,trace)
        C=ell+max(logt0,(i-j)*logL//j)+entlo(i,j)
        margin=E if mu==0 else C*mu.denominator+mu.numerator*E
        if margin>0:
            leaves+=1;low=min(low,margin);depth=max(depth,j.bit_length()-1);return
        assert j<2**35,(S,row,mu,i,k,j)
        check(2*i,i+k,2*j);check(i+k,2*k,2*j)
    check(1,20,1)
    return leaves,depth,low,threehalf_pole


def logf(x):
    return ln(x.numerator,x.denominator)

def logsqrtplus(l,u):
    # l,u rational, sqrt(l*u) enclosed to one scaled unit.
    a=l*u
    lo=isqrt(a.numerator*Q**2//a.denominator)
    v=l+u+F(2*lo,Q)
    return logf(v/4)[0],logf((v+F(2,Q))/4)[1]

def trace18():
    import json
    from pathlib import Path
    h=json.loads(Path(__file__).with_name('trace_dual.json').read_text())
    N=h['N'];scale=h['scale'];eta=F(99995,100000)
    kap=F(h['kappa'],scale);nu=[F(x,scale) for x in h['nu']]
    arcs=[(a,b,F(x,scale)) for (a,b),x in h['intervals']]
    assert 0<=kap<=1 and min(nu)>=0 and sum(nu)<=1
    assert all(0<=a<b<=N and v>0 for a,b,v in arcs) and sum(x[2] for x in arcs)==1
    vals=[72+F(9*i,N) for i in range(N+1)]
    samples=[(F(a),F(a),a) for a in (72,80,81)]+[(a,b,None) for a,b in zip(vals,vals[1:])]
    d=eta*(1-3*kap)*Q+sum(v*ln(r)[0] for v,r in zip(nu,[6480,72,80,81]))
    data=[]
    for a,b,w in arcs:
        l,u=vals[a],vals[b];cap=(u-l)/4;mid=(l+u)/2
        d-=w*logsqrtplus(l,u)[1]
        data.append((l,u,cap,mid,w,logf(cap)[0]))
    residual=F(0)
    for l,u,r in samples:
        v=2*eta*kap*Q
        for ref,weight in zip([0,72,80,81],nu):
            dist=F(ref) if r==ref else max(abs(ref-l),abs(ref-u))
            v-=weight*logf(dist)[1]
        for a,b,cap,mid,weight,logcap in data:
            dist=max(F(0),l-mid,mid-u)/(2*cap)
            surplus=0
            if dist>1:
                num=dist**2-1
                rt=isqrt(num.numerator*Q**2//num.denominator)
                surplus=logf(dist+F(rt,Q))[0]
            v+=weight*(logcap+surplus)
        residual=min(residual,v)
    minimum=(d+3*residual)//1
    assert minimum*100000> -13159*Q
    print("S=18 three exact endpoint-removal constraints, dual grid",N,"intervals",len(arcs),
          "scaled lower bound (1e-9)",minimum*10**9//Q)
    return minimum

def census(limit=3000):
    exceptions={(18,(9,10,12)):F('52.40'),(234,(117,130,144)):F('17.021'),(342,(171,190,192)):F('35.81')}
    count=exps=0;loose=0;worst_depth=0;worst=Q
    trace=trace18()
    for S,row in triples(limit):
        mu=exceptions.get((S,row),0)
        leaves,dep,mar,atcap=matrix(S,row,mu,trace if (S,row)==(18,(9,10,12)) else None);count+=1
        if mu:
            print("exception",S,row,"profile exponent lower bound",mu,"boxes",leaves,
                  "deepest bisection",dep,"smallest weighted lower bound/Q (scaled floor, 1e-9)",mar*10**9//Q)
        exps+=bool(mu);loose+=atcap<=0;worst_depth=max(worst_depth,dep)
        if not mu:worst=min(worst,mar)
    print("all primitive pure triples with S <=",limit,":",count,"no exponential decay:",count-exps,
          "three-half-degree pole test failures:",loose,"deepest bisection:",worst_depth,
          "minimum no-decay bound (scaled floor, 1e-9):",worst*10**9//Q)
    if limit==3000: assert (count,exps,loose)==(4360,3,1)

def stress():
    # A separate fixed S=18 test. Compute the primitive exactly in x.
    import sympy as sp
    from mpmath import mp
    mp.dps=170
    x,s=sp.symbols("x s")
    S=18; D=x*(18-x);T=6480
    for n in (1,3,5):
        N=2*n
        P=(s-72)**n*(s-80)**n*(s-81)**n
        num=sp.Poly(P.subs(s,D),x)
        den=sp.Poly(D**(N+1),x)
        qu,re=sp.div(num,den,domain=sp.QQ)
        # a_j=[x^{N+1-j}] num/(18-x)^(N+1)
        from math import comb,prod
        a={j:sum(F(int(num.nth(l))*comb(N+N+1-j-l,N),18**(N+1+N+1-j-l))
                 for l in range(N+2-j)) for j in range(1,N+2)}
        prim=sp.integrate(qu.as_expr(),x)
        for j in range(2,N+2):prim+=sp.Rational(a[j].numerator,a[j].denominator)*((18-x)**(1-j)-x**(1-j))/(j-1)
        residue=sp.Rational(a[1].numerator,a[1].denominator)
        assert sp.cancel(prim.diff(x)+residue*(1/x+1/(18-x))-num.as_expr()/den.as_expr())==0
        # coefficient content plus flat lcm. Here max(n_pole,deg_polypart+1)=N.
        content=sp.Poly(P,s)
        correct=1
        for p,h in ((2,4),(3,4),(5,1)):
            def vp(r):
                v=0
                while r%p==0:r//=p;v+=1
                return v
            got=min(vp(int(co))+j[0]*h for j,co in content.terms())
            correct*=p**max(0,h*N-got)
        clear=18*correct*lcm(*range(1,N+1))
        ints=[F(residue*clear)]
        for x0,x1 in ((9,10),(10,12)):
            rat=F(prim.subs(x,x1)-prim.subs(x,x0))
            ints.append(rat*clear)
            if n==1:
                ratio=mp.mpf(x1*(18-x0))/(x0*(18-x1))
                val=mp.mpf(rat.numerator)/rat.denominator+mp.mpf(a[1].numerator)/a[1].denominator*mp.log(ratio)
                def fun(u):
                    s0=u*(18-u)
                    return ((s0-72)*(s0-80)*(s0-81))**n/s0**(N+1)
                v=mp.quad(fun,[x0,x1])
                assert abs(v/val-1)<mp.mpf('1e-130')
        assert all(z.denominator==1 for z in ints)
        # Numerator of derivative in the physical variable s, after root factors cleared.
        ds=sp.Poly(n*sum(s*prod(s-r for r in (72,80,81) if r!=ri) for ri in (72,80,81))
                   -(N+1)*(s-72)*(s-80)*(s-81),s)
        for a0,b0 in [(72,80),(80,81)]:
            assert ds.count_roots(a0,b0)==1
        assert ds.count_roots(72,81)==2
        print("integral control n",n,"(Q,J1,J2)",*(int(z) for z in ints),"nonzero extrema 2")
    # Check the exact points and logarithm coefficients.
    assert F(10*(18-9),9*(18-10))==F(5,4)
    assert F(12*(18-10),10*(18-12))==F(8,5)
    assert tuple(F(i*(18-j),j*(18-i)) for j,i in [(9,10),(10,12)])==(F(5,4),F(8,5))
    print("quadrature for n=1: relative discrepancy < 1e-130 on both intervals")

if __name__=='__main__':
    stress()
    census(int(sys.argv[1]) if len(sys.argv)>1 else 3000)
