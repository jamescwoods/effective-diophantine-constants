"""Exact falsification tests of the first-order Laurent deletion-mass formula."""
from fractions import Fraction as F
from math import floor,ceil,gcd
from itertools import product
def frac(x):return x-floor(x)
def condition(weights,ds,s,scale):
 return sum(d*frac(scale*w*s) for d,w in zip(ds,weights))<frac(s)
def eligible(ws,ds,k):return sum(d*frac(k*w) for d,w in zip(ds,ws))<1
def saturated_check(ws,ds,cs,B,eps):
 assert sum(c*w for c,w in zip(cs,ws))==1 and all(0<=c<=d for c,d in zip(cs,ds))
 assert all((w*B).denominator==1 for w in ws)
 d=sum(v*w for v,w in zip(ds,ws))
 K=floor(1/(4*B*(d+1)*eps))
 eligible_count=sum(eligible(ws,ds,i) for i in range(B))
 for i in range(B):
    if eligible(ws,ds,i):assert all((i*w).denominator==1 for c,w in zip(cs,ws) if c)
 # Full enumeration of all fractional discontinuities and exact integral over [1,K)
 scale=1+eps
 breaks={F(1),F(K)}
 for v in [F(1)]+[scale*w for w in ws]:
    breaks.update(F(k)/v for k in range(ceil(v),floor(K*v)+1))
 breaks=sorted(breaks);mass=F(0);computed=[]
 for l,r in zip(breaks,breaks[1:]):
    if l>=r:continue
    x=(l+r)/2;dv=sum(d0*scale*w for d0,w in zip(ds,ws))-1
    err=sum(di*frac(scale*w*x) for di,w in zip(ds,ws))-frac(x)
    end=min(r,x-err/dv)
    if end>l:
       mass+=1/l-1/end;computed.append((l,end))
 predicted=sum(eps/k for k in range(2,K+1) if eligible(ws,ds,k))
 assert mass==predicted,(computed,mass,predicted,K)
 return K,eligible_count,len(computed)
def main():
 rows=[([F(2,5),F(3,5),F(2,5),F(2,5)],[1]*4,[0,1,1,0],5),
       ([F(1,4),F(3,4),F(1,4),F(1,2)],[1,1,1,2],[0,1,1,0],4),
       ([F(1,3),F(1,3),F(1,3),F(1,2)],[2,1,1,1],[2,1,0,0],6)]
 for ws,ds,cs,B in rows:
    K,num,nc=saturated_check(ws,ds,cs,B,F(1,10000))
    print('denominator',B,'eligible residues',num,'truncation',K,'exact gap intervals',nc)
 # check independent structural bound on overshoot for a finite set of saturating rows
 total=0
 for B in range(3,8):
  for a,b,c in product(range(1,B),repeat=3):
    if a+b!=B:continue
    ws=[F(a,B),F(b,B),F(c,B)]
    for l in range(9,450):
     s=F(l,9)
     for eps in (F(1,13),F(1,50),F(1,100)):
      if condition(ws,[1]*3,s,1+eps):assert floor((1+eps)*s)>floor(s)
      total+=1
 print('necessary phase implications checked',total)
if __name__=='__main__':main()
