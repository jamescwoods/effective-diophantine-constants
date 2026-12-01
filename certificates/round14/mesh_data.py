"""Prime cost bounds in natural log units per N=Bn, with rational endpoints."""
from fractions import Fraction as F
from math import floor,ceil,isqrt
from pathlib import Path
from itertools import pairwise
import sys
ROOT=Path(__file__).resolve().parent
def chambers(B,w,mode):
    slope=F(sum(w)-B,B)
    assert slope>0
    shifts=[F(-1,2) if i==0 and mode=='A' else F(0) for i in range(len(w))]
    cuts={F(i) for i in range(B+1)}
    for weight,offset in zip(w,shifts):
        for i in range(-1,weight+2):
            x=B*(i-offset)/weight
            if 0<x<B:cuts.add(x)
    frac=lambda x:x-floor(x)
    out=[]
    for l,r in pairwise(sorted(cuts)):
        mid=(l+r)/2
        E=sum(frac(F(v,B)*mid+off) for v,off in zip(w,shifts))-frac(mid)
        r=min(r,mid-E/slope)
        if r>l:out.append((l,r))
    return out
def usqrt(x):
    q=2**32
    return F(isqrt(floor(q*q*x))+1,q)
def generate(B,w,mode,tag,slopes):
    L=max(F(1),F((2 if mode=='A' else 1)*(sum(w)-B),B))
    H=1<<42
    period=chambers(B,w,mode)
    ranges=[]
    for i in range(420):
        for l,r in period:
            u,v=max(1/L,l+i*B),r+i*B
            if v>u:ranges.append((1/v,1/u))
    # Use only disjoint complete prime intervals. Dropping the rest is safe.
    bands=sorted(ranges,key=lambda ab:ab[1]-ab[0],reverse=True)[:680]
    K=2 if mode=='A' else 3
    slope=L+F(5,H)+(L+F(5,H))/50_000_000+F(94,100)*usqrt((L+F(5,H))/H)
    for lo,hi in bands:
        # strict endpoints: use theta(<N*hi) >= theta(N*hi)-log(4N) and
        # theta(N*lo) upper. min endpoint > e^11.
        assert lo*H>2**17 and hi<4
        slope-=hi-lo-(hi+lo)/50_000_000-F(237,100)*usqrt(hi/H)-F(H.bit_length()+2,H)
    exmul=ceil(F(2*(sum(w)-B),B))+1
    assert exmul<=5
    slope+=F(K*(H.bit_length()+4),H)
    print(tag,'tail N>=2^42: nat clearance slope ceil/1e8',ceil(slope*10**8),'intervals',len(bands))
    slopes=[v for v in slopes if F(v,10**8)>slope]
    p=ROOT/(tag+'.in')
    with p.open('w') as f:
        print(B,L.numerator,L.denominator,4,7 if mode=='A' else 5,K,exmul,H,len(bands),file=f)
        for l,r in bands:
            print(l.numerator,l.denominator,r.numerator,r.denominator,file=f)
        print(len(slopes),*slopes,file=f)
    return slope
if __name__=='__main__':
    for B in [23,25,27]:
        a=(B-1)//2 if B%2 else 25
        generate(B,[a,B-a,B-a],'A','m'+str(B),list(range(95000000,102500000,20000)))
