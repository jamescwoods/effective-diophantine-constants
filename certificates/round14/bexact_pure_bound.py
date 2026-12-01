"""Exact rational certificate for the finite endpoint-factor pure Laurent diagnostic.
Uses numpy only for bounded signed-integer comparisons and scalar products.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm
import numpy as np
P=10**8
def ceil(x):return -((-x.numerator)//x.denominator)
def series(q):
    z=(q-1)/(q+1)
    n=18
    assert 0<=z<=F(1,3)
    low=2*sum(z**(2*r+1)/(2*r+1) for r in range(n))
    return low, low+2*z**(2*n+1)/((2*n+1)*(1-z*z))
L2,U2=series(F(2))
@lru_cache(None)
def logbox(x):
    x=F(x); k=0
    while x<1:x*=2;k-=1
    while x>=2:x/=2;k+=1
    l,u=series(x)
    a=l+min(k*L2,k*U2)
    b=u+max(k*L2,k*U2)
    return ((a*P)//1,ceil(b*P))
def val(x,p):
    a=0
    while x%p==0:x//=p;a+=1
    return a
def lower_peak(E):
    tests=[]
    for l,r in zip(E,E[1:]):
        for i in range(1,32):
            x=l+F(i,32)*(r-l)
            tests.append([logbox(abs(x-e))[0] for e in E]+[-logbox(x)[1]])
    return np.asarray(tests,dtype=np.int64)
d=32
i=np.arange(d,32*d,dtype=np.int64) # cells [1,32)
# theta(Nd/i)−theta(Nd/(i+1)) ≤ N[(1+eps)d/i−(1-eps)d/(i+1)]
eps=F(1,10**6)
# Broadbent et al. (A.30), b=19 log10, is valid on all x>=10^19.
# Rosser--Schoenfeld (3.36) gives the difference between psi and theta.
assert 2**75>=10**19 and F('0.94')/10**9<F('1.93378e-8')
assert F('1.93378e-8')+F('1.42620')/2**37<eps
sizes=np.asarray([ceil(P*(d*(1+eps)/int(z)-d*(1-eps)/(int(z)+1))) for z in i],dtype=np.int64)
tail=ceil(P*(1+eps)/32)
@lru_cache(None)
def credit(b,sortw):
    slope=sum(sortw)-b
    hi=sum((w*(i+1)-1)//(d*b) for w in sortw)-i//d
    possible=(slope*i < d*b*hi)
    return tail+int(sizes@possible)
def main():
 for E in ((2,4,5),(4,5,10),(4,5,8),(5,8,10)):
    logtab=lower_peak(E)
    best=10**15;nb=0
    for b in range(2,21):
        for w1 in range(1,2*b):
         for w2 in range(1,2*b-w1):
          for w3 in range(max(1,b-w1-w2),2*b-w1-w2+1):
            w=(w1,w2,w3)
            if gcd(b,gcd(w1,gcd(w2,w3)))>1:continue
            nb+=1; vec=np.array([*w,b],dtype=np.int64)
            peak=int(max(logtab@vec))//b
            norm=0
            for p in (2,5):
                r=[val(t,p) for t in E]
                norm+=max(0,max(r)*b-sum(a*c for a,c in zip(r,w)))*logbox(F(p))[0]//b
            # Three extra lcm cut-off positions above N=Bn; at N>=2^80
            # 3 log(N+3)/N <1e-8, charged as one unit of P.
            cost=peak+norm+P-int(P*eps)-credit(b,tuple(sorted(w)))-1
            best=min(best,cost)
    assert best>int(0.07*P)
    print(E,'profiles',nb,'cleared log peak / (Bn) >=',best,'/ 100000000')
if __name__=='__main__':main()
