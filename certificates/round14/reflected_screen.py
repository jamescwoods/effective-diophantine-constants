"""Numerical diagnostics for half-integer endpoint triples. No theorem uses these scores."""
from itertools import combinations
from functools import reduce
from math import gcd,log
import numpy as np
from scipy.special import digamma
from mesh_data import chambers
from fractions import Fraction as F
from math import floor

def valuation(q,p):
    t=0
    while q%p==0:q//=p;t+=1
    return t
def factors(*l):
    v=set()
    for x in l:
        for i in range(2,x+1):
            if x%i==0 and not any(i%j==0 for j in range(2,int(i**.5)+1)):v.add(i)
    return sorted(v)
def cls(h,x):
    a,b=x,2*h-x
    u=valuation(a,2)-valuation(b,2);v=valuation(a,3)-valuation(b,3)
    a//=2**valuation(a,2)*3**valuation(a,3);b//=2**valuation(b,2)*3**valuation(b,3)
    return (u,v) if a==b else None

def mass(B,w):
    ar=np.array([(float(a),float(b)) for a,b in chambers(B,w,'A')])
    if not len(ar):return 0.
    lo,hi=ar.T;lb=B/max(B,2*(sum(w)-B))
    a=np.maximum(lo,lb);m=(hi>a)
    return np.sum(1/a[m]-1/hi[m])+np.sum(digamma(1+hi/B)-digamma(1+lo/B))/B
def screens():
    Ss=(14,16,20,25,34,42,50,70,98,126,145)
    tests={};orig={}
    for S in Ss:
        poss=[(x,cls(S,x)) for x in range(S+1,2*S) if cls(S,x)]
        for (x,a),(y,b) in combinations(poss,2):
            if a[0]*b[1]==a[1]*b[0]:continue
            g=gcd(S,gcd(x,y));key=(S//g,x//g,y//g)
            orig.setdefault(S,[]).append(key);tests[key]=0
    # Every primitive endpoint-only weight profile through B=12, plus near the 70 triple.
    ws=[(B,(a,b,c)) for B in range(2,13) for a in range(1,B) for b in range(1,B) for c in range(1,B)
        if B<a+b+c<2*B and gcd(B,gcd(a,gcd(b,c)))==1]
    ws+= [(B,((B-1)//2,(B+1)//2,(B+1)//2)) for B in (19,21,23,25,27,29,31)]
    W=np.array([np.array(w)/B for B,w in ws]);T=W.sum(axis=1);A,Bv,C=W.T
    deletion=np.array([mass(B,w) for B,w in ws])
    for h,x,y in tests:
        ss=2*h;c1=(x-h)**2;c2=(y-h)**2;hh=h*h
        primes=factors(h,x,y,ss-x,ss-y,ss)
        cash=np.maximum(1,2*(T-1))-deletion
        Rmax=(ss*(ss-y))**.5
        center=np.zeros(len(W))
        for p in primes:
            T0=valuation(ss,p);r=max([T0]+[valuation(t,p) for t in (h,x,y,ss-x,ss-y)])
            u=r+T0
            c=[sum(min(r,valuation(z,p)) for z in e) for e in ((h,h),(x,ss-x),(y,ss-y))]
            cash+=np.maximum(0,u-W@c)*log(p)
        def physical(t):
            return A*np.log(t)+Bv*np.log(abs(t-c1))+C*np.log(abs(t-c2))-np.log(abs(hh-t))
        def roots(left,right,increasing):
            l=np.full(len(W),float(left));r=np.full(len(W),float(right))
            for _ in range(50):
                v=(l+r)/2
                deriv=A/v+Bv/(v-c1)+C/(v-c2)-1/(v-hh)
                go=(deriv<0) if increasing else (deriv>0)
                l=np.where(go,v,l);r=np.where(go,r,v)
            return physical((l+r)/2)
        U=np.maximum(roots(0,c1,False),roots(c1,c2,False))
        V=roots(hh,(h+Rmax*.99999)**2,True)
        scores=np.where(U+cash<0,(V+cash)/np.maximum(-U-cash,1e-90),float('inf'))
        i=np.argmin(scores);tests[h,x,y]=(scores[i],ws[i])
    for S in Ss:
        keys=orig.get(S,[])
        if keys:
            key=min(keys,key=tests.get);print(S,'triples',len(keys),'best',key,tests[key])
        else:print(S,'no independent half-grid triple')
    print('distinct primitive triples',len(tests),'weight profiles per triple',len(ws))
if __name__=='__main__':screens()
