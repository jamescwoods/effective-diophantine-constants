"""Exact dual inequalities; no numerical optimization is needed for verification."""
from fractions import Fraction as F
from pathlib import Path
from math import gcd,isqrt,lcm
from functools import lru_cache
import json
S=1<<50
@lru_cache(250000)
def logs(a,b):
    if a<b:
        x,y=logs(b,a);return -y,-x
    h=max(0,a.bit_length()-b.bit_length())
    if a<b<<h:h-=1
    def raw(a,b):
        def up(a,b):return -(-a//b)
        z=(a-b)*S//(a+b);zz=up((a-b)*S,a+b)
        sq=z*z//S;ss=up(zz*zz,S)
        lo=0;hi=0
        for j in range(18):
            lo+=2*z//(2*j+1);hi+=up(2*zz,2*j+1);z=z*sq//S;zz=up(zz*ss,S)
        return lo,hi+up(2*zz*S,37*(S-ss))
    lo,hi=raw(a,b<<h);l,u=raw(2,1)
    return lo+h*l,hi+h*u

def vp(x,p):
    v=0
    while x%p==0:x//=p;v+=1
    return v

def polys(lo,hi,H):
    for a in range(1,H+1):
        for b in range(lo*a,hi*a+1):
            if gcd(a,b)==1:yield (-b,a)
        for b in range(2*lo*a,2*hi*a+1):
            for c in range(max(lo*(b-a*lo),hi*(b-a*hi)),b*b//(4*a)+1):
                disc=b*b-4*a*c
                if isqrt(disc)**2!=disc and gcd(gcd(a,b),c)==1:yield (c,-b,a)

def main():
    N=10**10
    for row in json.loads(Path(__file__).with_name('duals.json').read_text()):
        a,b,c=row['triple'];alpha=row['alpha'];rates=row['charges'];samples=row['sampling']
        assert 0<=alpha<=984*N//1000 and sum(y for i,y in samples)==N and all(y>0 for i,y in samples)
        for prime in [2,5]:
            assert sum(y for p,v,y in rates if p==prime)*S<=N*logs(prime,1)[0]
        assert all(y>=0 and v in [vp(e,p) for e in [a,b,c]] for p,v,y in rates)
        pts=[(F(a)+F(c-a,400)*(i+F(53,107)),y) for i,y in samples]
        C0=(984*N//1000-2*alpha +sum(v*y for p,v,y in rates))*S-sum(y*logs(t.numerator,t.denominator)[1] for t,y in pts)
        assert C0>0
        M=0
        for P in polys(a,c,row['ht']):
            d=len(P)-1;M+=1
            coef=(alpha*d-sum(y*min(vp(z,p)+v*j for j,z in enumerate(P)) for p,v,y in rates))*S
            for t,y in pts:
                u,v=t.numerator,t.denominator
                n=abs(sum(z*u**j*v**(d-j) for j,z in enumerate(P)));assert n
                coef+=y*logs(n,v**d)[0]
            assert coef>=0,(P,coef)
        print((a,b,c),M,'polynomials, certified objective >',C0*100000//(N*S)/100000)
if __name__=='__main__':main()
