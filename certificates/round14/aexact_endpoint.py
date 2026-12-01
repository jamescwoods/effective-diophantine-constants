"""Necessary and sufficient top p-power denominator test on the actual 4-endpoint rows."""
from math import prod, lcm
from itertools import pairwise
from fractions import Fraction
import bexact

def coeff(poly,i):
    return poly[i] if 0<=i<len(poly) else 0

def test(n,weights=(41,61,41,41),B=100):
    ends=bexact.END
    N=B*n
    pol=[1]
    for x,w in zip(ends,weights):
        for _ in range(w*n):
            pol=bexact.multiply(pol,[-x,1])
    cutoff=max(N,len(pol)+2-N)
    L=lcm(*range(1,cutoff+1))
    checked=deleted=bonus=rigid=0;extra_examples=[]
    rows=bexact.ordinary_rows(pol,N,L)
    for p in bexact.primes(cutoff):
        if p<=5:continue
        checked+=1
        P=p
        while P*p<=cutoff:P*=p
        # Build using only the 4 integral rational columns; the log coefficient is already integral.
        ok=True
        for j in range(4):
            low=j-N;high=len(pol)-1+j-N
            raw=[0]*len(ends)
            for h in range(-((-low)//P),high//P+1):
                if h==0:continue
                assert h%p
                cf=coeff(pol,N-j+P*h)%p*pow(h,-1,p)
                for i,x in enumerate(ends):
                    raw[i]+=cf*pow(x,h,p)
            ser=[(b-a)%p for a,b in pairwise(raw)]
            reference=[(t.numerator%p)*pow(t.denominator,-1,p)%p for t in (P*q for q in rows[j][1:])]
            assert ser==reference
            ok=ok and not any(ser)
        cart=N%p-sum(w*n%p for w in weights)>=4
        if p*p>cutoff and max(weights)*n>=p and N//p+(len(pol)+2-N)//p<=3:
            assert ok==cart
            rigid+=1
        assert not cart or ok
        if ok:deleted+=1
        if ok and not cart:
            bonus+=1;extra_examples.append((p,P))
    print('4 endpoints, n',n,'top',cutoff,'prime denominators audited',checked,'Cartier-deleted',deleted-bonus,'extra endpoints',extra_examples,'in rigid band',rigid)

if __name__=='__main__':
    for n in range(1,9):
        test(n)
