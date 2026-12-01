"""Floating-point column discovery on reflected basis only; certified winner verified separately."""
import numpy as np
from scipy.optimize import brentq,linprog
from math import comb,log,gcd,ceil
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import sympy as sp
import json,sys
h=3315
pr=(2,3,5,7,13,17); u=np.array([3,4,2,1,2,2]); du=2
def vp(a,p):
 if not a: return 10000
 i=0
 while a%p==0:a//=p;i+=1
 return i
def sh(p,c):
 return tuple(sum(comb(k,j)*p[k]*c**(k-j) for k in range(j,len(p)))for j in range(len(p)))
def ev(p,x):
 y=0
 for a in reversed(p):y=y*x+a
 return y
zc=2740000;lo=1785*(3315-1785);hi=(3315/2)**2
X=sp.symbols('x');U=F(h*h,4)-X
Z=[4*U]+[z*(h-z)-X for z in (1755,1768,1785)]+[15*U**2-F(7*5**6*11,2)*U+F(7*5**6*13**2*23*67,16),441*U-F(13*5**7*23,4),101*U-F(17*5**3*7*11*13,4),19*U-F(17*13**2*3**2*11,4),16*U**2-2876296*U+F(5**4*13**2*1174297,16)]
def norm(p):
 z=sp.Poly(p,X).clear_denoms(convert=True)[1].primitive()[1]
 if z.LC()<0:z=-z
 return tuple(map(int,z.all_coeffs()[::-1]))
base=[norm(z) for z in Z]
def content(pol,r,p):return min(vp(abs(v),p)+j*r for j,v in enumerate(pol) if v)
def active(ps,w):
 from scipy.optimize import minimize_scalar
 rr=[];wf=[]
 for i,p in enumerate(ps):
  if w[i]<1e-10:continue
  r0=np.roots(np.array(sh(p,zc)[::-1],dtype=float))
  rr.extend(r0+zc);wf.extend([w[i]]*len(r0))
 zz=np.array(rr,dtype=complex);ww=np.array(wf)
 vals=lambda x:np.log(np.maximum(abs(x-zz),1e-100))@ww-np.log(abs(x))
 deriv=lambda x:x*((1/(x-zz)).real@ww)-1
 cs=sorted(set([lo,hi]+list(zz.real[(zz.real>lo)&(zz.real<hi)])))
 cuts=[]
 for a,b in zip(cs,cs[1:]):
  if b-a<1e-7:continue
  local=np.linspace(a+(b-a)*1.e-6,b-(b-a)*1.e-6,33)
  sig=[deriv(x) for x in local]
  cuts+=[brentq(deriv,l,r) for l,r,fa,fb in zip(local,local[1:],sig,sig[1:]) if fa*fb<0]
 cuts+=cs
 R=-brentq(deriv,-1e15,-1.)
 return cuts,R
def solve(ps):
 xx=(np.arange(1400)+.3719)/1400*(hi-lo)+lo;theta=35.;R=5600000.
 s=len(pr);k=len(ps);d=np.array([len(p)-1 for p in ps]);v=np.array([[content(q,r,p) for q in ps]for p,r in zip(pr,u)])
 for t in range(32):
  E=np.log([float(abs(ev(z,-R))) for z in ps]);M=np.array([np.log(np.maximum(1e-25,abs(ev(sh(p,zc),xx-zc)))) for p in ps]).T
  A=np.block([[M,-np.ones((len(xx),1)),np.zeros((len(xx),s+1))],[-v,np.zeros((s,1)),-np.eye(s),np.zeros((s,1))],[2*d[None,:],np.zeros((1,s+1)),-np.ones((1,1))],[-d[None,:],np.zeros((1,s+2))]])
  b=np.r_[np.log(xx),-u,2,-1];obj=np.r_[E/theta,1,(1+1/theta)*np.log(pr),1+1/theta]
  ans=linprog(obj,A_ub=A,b_ub=b,bounds=[(1e-6 if j<4 else 0,None) for j in range(k)]+[(None,None)]+[(0,None)]*s+[(1,None)])
  w=ans.x[:k];U=ans.x[k];C=ans.x[-1]+ans.x[k+1:-1]@np.log(pr);G=E@w-log(R);mu=(G+C)/(-U-C) if U+C<0 else 500
  roots,Rn=active(ps,w);rs=np.array(roots)
  act=np.max(np.array([np.log(np.maximum(1e-25,abs(ev(sh(p,zc),rs-zc)))) for p in ps]).T@w-np.log(rs))-U
  if (act<1e-7 and abs(mu/theta-1)<1e-6) or t==31:break
  R=Rn;theta=mu;xx=np.r_[xx,rs]
 ix=np.flatnonzero(-ans.ineqlin.marginals[:len(xx)]>1e-7);ww=-ans.ineqlin.marginals[ix];piv=xx[ix];print('physical,cost,coef,exponent',U,C,G,mu,'R',R,'active',sum(w>1e-9),flush=True)
 return mu,w,R,piv,ww,-ans.ineqlin.marginals[len(xx):len(xx)+s], (-ans.ineqlin.marginals[-2]*2+ans.ineqlin.marginals[-1])
def save(ps,w,R):
 p=Path(__file__).with_name('bls_best.json')
 p.write_text(json.dumps(dict(base=3315,ends=[1755,1768,1785],scale=10**10,R=R,items=[[list(p),int(ceil(ww*10**10))] for p,ww in zip(ps,w) if ww>1e-12]),indent=1)+'\n')
if __name__=='__main__':
 if len(sys.argv)==1: print(base);print(solve(base)[:3])
