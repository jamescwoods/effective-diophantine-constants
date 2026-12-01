"""Factor a numerical discovery profile, collect duplicate factors, and round to a legal cutoff."""
import json,sys,math
from fractions import Fraction as F
from pathlib import Path
import sympy as s
def build(src,dst):
 dat=json.load(open(src)); X=s.Symbol('x'); d0=3315;x=dat['scale'];rs={}
 end=[(d0**2,-4)]+[(y*(d0-y),-1) for y in (1755,1768,1785)]
 for p,w in dat['items']:
  pol=s.Poly(p[::-1],X);c,fac=pol.factor_list()
  assert abs(c)==1
  for f,k in fac:
   a=tuple(map(int,f.all_coeffs()[::-1]));rs[a]=rs.get(a,0)+k*w
 pp=[]
 for p in end:
  kk=p if p in rs else tuple(-t for t in p)
  pp.append([p,rs.pop(kk,1)])
 pp+= [[k,w] for k,w in rs.items()]
 deg=sum((len(f)-1)*w for f,w in pp)
 if 2*deg>3*x:pp[0][1]-=(2*deg-3*x+1)//2
 assert pp[0][1]>0 and sum((len(f)-1)*w for f,w in pp)<=3*x//2
 R=(math.sqrt(d0**2+4*dat['R'])-d0)/2
 json.dump(dict(scale=x,radius=round(R,6),items=pp),open(dst,'w'));print(len(pp),R)
if __name__=='__main__':build(*sys.argv[1:3])
