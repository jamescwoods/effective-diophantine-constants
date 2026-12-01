"""Exact certificates for the high-precision logarithm bounds and the five-row integrals."""
from pathlib import Path
import json,sys
from fractions import Fraction as F
from math import ceil,floor,prod,lcm,gcd
from itertools import accumulate
from functools import lru_cache
import sympy as sy
import mpmath as mp
from sturm import ev,log,L2,H2,arch, pes,vp
here=Path(__file__).resolve().parent
data=json.loads((here/(sys.argv[1] if len(sys.argv)>1 else 'five_win.json')).read_text())
ends=data['ends']; fs=[(F(a,data['scale']),c) for c,a in data['items']]
R=F(str(data['R']))
def val(e):return F(e) if not isinstance(e,sy.Rational) else F(int(e.p),int(e.q))
pr=[(p,max(vp(x,p) for x in ends)) for p in (2,3,5,7) if any(x%p==0 for x in ends)]
S=sy.Matrix([[vp(a,p) for p,r in pr] for a in ends]); Ts=S[1:,:]-S[:-1,:]
assert abs(Ts.det())==1
scale=sum(abs(a) for a in Ts.inv())
def env(c):
 P=pes(c);d=sum(i*abs(a)*ends[-1]**(i-1) for i,a in enumerate(c) if i)
 bounds=[F(1)]+[F(abs(ev(c,x))) for x in (ends[0],ends[-1])]
 for (a,b),mult in P.diff().intervals(inf=ends[0],sup=ends[-1],eps=sy.Rational(1,10**20)):
  a,b=val(a),val(b);bounds.append(abs(ev(c,a))+d*(b-a))
 return max(bounds)
def rates():
 rank=len(ends);U,G,ep=arch(F(1),fs,R,ends,pr);deg=sum(w*(len(c)-1) for w,c in fs)
 assert 1<deg<2 and ep>=0
 # Endpoint normalization is ceil(n center price), so small rounded denominators use below normalizer.
 # Five endpoints, five moments; all other factors rounded upward-even.
 costs=[1]*rank+[2]*(len(fs)-rank)
 W=sum(c*(len(f)-1) for c,(_,f) in zip(costs,fs))+rank-1
 I=log(F(max(b-a for a,b in zip(ends,ends[1:]))*ends[-1]**(rank-1),ends[0]))[1]
 I+=sum(t*log(env(c))[1] for t,(_,c) in zip(costs,fs))
 J=(rank-1)*log(R)[1]+sum(t*log(abs(ev(c,-R)))[1] for t,(_,c) in zip(costs,fs))
 rows=[]
 for delta in (F('1.93378e-8'),F(1,500),F(1,2000),F(1,5000),F(1,8000),F(1,20000),F(1,40000),F(1,60000),F(1,80000),F(1,100000),F(1,125000)):
  Cn=1+delta+ep; Cd=W*Cn+max(11,F('.94')**2/(4*delta))
  b=-U-Cn; a=G+Cn; assert b>0
  mu=a/b; K=ceil((J+Cd+H2+a+mu*(I+Cd+log(2*int(scale))[1]))/L2)
  nu=mu+(K+2*mu)/2**24
  print('psi excess',delta,'mu ceil /1e6',ceil(mu*10**6),'intercept K',K,'homogeneous exponent ceil /1e6',ceil(nu*10**6))
  rows.append((mu,K,nu))
 assert ep==0  # both fixed profiles clear endpoint content with upward exponent rounding
 return rows
def coeff(P,Q):
 out=[0]*(len(P)+len(Q)-1)
 for i,a in enumerate(P):
  for j,b in enumerate(Q):out[i+j]+=a*b
 return out
def quadrature(rows,ls,h):
 worst=200
 with mp.workdps(450):
  nodes,ws=mp.gauss_quadrature(96,'legendre')
  for t,(l,r) in enumerate(zip(ends,ends[1:])):
   vals=[mp.mpf(0)]*len(ends)
   for box in range(4):
    half=mp.mpf(r-l)/8; mid=l+(2*box+1)*half
    for node,weight in zip(nodes,ws):
     x=mid+half*node;b=half*weight*prod(ev(c,x)**d for c,d in ls)/x**(h+1)
     for j in range(len(ends)):vals[j]+=b;b*=x
   for j,row in enumerate(rows):
    rat=row[t+1];logct=row[0]
    f=mp.log(mp.mpf(r)/l)*logct+mp.mpf(rat.numerator)/rat.denominator
    rel=abs((f-vals[j])/f)
    assert rel<mp.mpf('1e-105')
    worst=min(worst,199 if rel==0 else int(-mp.log10(rel)))
 return worst
def audit():
 for h in range(1,9):
  ls=[(c,ceil(w*h) if i<len(ends) else 2*ceil(w*h/2)) for i,(w,c) in enumerate(fs)]
  P=[1]
  for c,d in ls:
   for i in range(d):P=coeff(P,c)
  K=max(h,len(P)-1+len(ends)-1-h);L=lcm(*range(1,K+1));rows=[]
  for j in range(len(ends)):
   A= P[h-j] if 0<=h-j<len(P) else 0
   def rational(x):
    return sum(F(x)**(i+j-h)*a/(i+j-h) for i,a in enumerate(P) if i+j!=h)
   out=list(map(rational,ends));row=[A]+[b-a for a,b in zip(out,out[1:])]
   rows.append(row)
   assert all(F(v*L).denominator==1 for v in row)
  assert sy.Matrix(rows).det()!=0
  print('n',h,'degree',len(P)-1,'rank',len(ends),'complete lcm clearing; quadrature digits',quadrature(rows,ls,h) if h<=2 else '-')
if __name__=='__main__':
 print('log transform det',Ts.det(),'sum |inverse|',scale)
 rows=rates();audit()
