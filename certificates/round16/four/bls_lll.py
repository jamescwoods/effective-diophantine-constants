"""Weighted integer-lattice auxiliary-column discovery; does not enter the proof."""
from bls_opt import *
from bls_cols import price
from sympy.polys.matrices import DomainMatrix
import math,time,pickle
from itertools import combinations
from functools import reduce
def choose_targets(d,ls,dc,mu,number):
 W=(hi-lo)/4
 vv=np.array(list(product(*[list(range(du*d+1)) for du in u])),dtype='int16')
 M=np.array([np.maximum(0,vv-i*u)@np.log(pr) for i in range(d+1)]).T
 LT=M.mean(axis=1)+.5*d*log(W);LC=np.maximum(0,LT-d*log(W))+d*log(3*zc)
 ss=LT+LC/mu-vv@ls+d*dc
 ids0=np.flatnonzero((vv@np.log(pr)>d*log(zc)-8)&(M[:,0]<d*log(zc)+8)&(LT < d*log(W)+12))
 ids=ids0[np.argsort(ss[ids0])]
 # pairwise v-vectors one tick apart have heavily overlapping primitive short vectors
 out=[];seen=set()
 for j in ids:
  a=tuple(map(int,vv[j]))
  if a in seen:continue
  out.append(a);seen.add(a)
  for k in range(len(pr)):
   for t in (-1,1):b=list(a);b[k]+=t;seen.add(tuple(b))
  if len(out)==number:break
 return out
def combs(n):
 out=[]
 for t in product(range(-1,2),repeat=n):
  if not any(t) or next(x for x in t if x)!=1: continue
  out.append(t)
 for i in range(n):
  for j in range(n):
   if i!=j:
    for s in [-1,1]:
     t=[0]*n;t[i]=2;t[j]=s;out.append(tuple(t))
 return out
def newcols(vv,grid,cset):
 deg=len(grid)-2;r=deg+1
 m=[math.prod(p**max(0,v-j*int(rr)) for p,rr,v in zip(pr,u,vv)) for j in range(r)]
 L=sp.Matrix([[m[j]*x**j for x in grid] for j in range(r)])
 # elementary size reduction in physical eval coordinates before sympy's exact LLL
 try: _,T=L.lll_transform()
 except BaseException: return []
 raw=[[int(y)*m[j] for j,y in enumerate(row)] for row in T.tolist()]
 out=[]
 for co in cset:
  p=tuple(sum(k*row[j] for row,k in zip(raw,co)) for j in range(r))
  if not p[-1] or p[-1]<-100000 or p[-1]>100000:continue
  g=reduce(gcd,p);p=tuple(int(t//g) for t in p)
  if p[-1]<0:p=tuple(-x for x in p)
  dp=sp.Poly if False else sh(p,zc)
  rr=np.roots(np.array(dp[::-1],dtype=float))
  if np.max(np.abs(rr.imag))>10*(hi-lo):continue
  zz=rr.real+zc
  if min(zz)>0 and max(zz)<2*hi and min(zz)<hi and max(zz)>lo and any(lo<y<hi for y in zz):
   tf=[sum(p[i]*(-3315**2)**i*math.comb(2*(deg-i),k-i)*(-1)**(k-i) for i in range(deg+1) if 0<=k-i<=2*(deg-i)) for k in range(2*deg+1)]
   if min(tf)>=0 or max(tf)<=0:out.append(p)
 return out
def main():
 ps=[tuple(row[0]) for row in json.load(open(sys.argv[1]))['items']]
 mu,w,R,piv,ww,ls,dc=solve(ps); found=set();count=int(sys.argv[2]);tag=sys.argv[3]
 for d in range(int(sys.argv[4]) if len(sys.argv)>4 else 2,int(sys.argv[5])+1 if len(sys.argv)>5 else 5):
  tg=choose_targets(d,ls,dc,mu,count);comb0=combs(d+1);print('targets',len(tg),d,flush=True)
  nu=0
  for gridno in range(2):
   dr=[math.cos((i+.5)*math.pi/(d+2)) for i in range(d+2)]
   grid=[int((lo+hi)/2+dr[i]*(hi-lo)*(.499 if gridno==0 else .393)) for i in range(d+2)]
   for vv in tg:
    found.update(newcols(vv,grid,comb0));nu+=1
  print('finished',nu,'LLLs, found cols',len(found),flush=True)
 pool=list(found);buf=Path('/tmp/r16ll'+tag+'.pkl');buf.write_bytes(pickle.dumps(pool))
 for it in range(10):
  mu,w,R,piv,ww,ls,dc=solve(ps)
  data=dict(base=3315,ends=[1755,1768,1785],scale=10**10,R=R,items=[[list(p),int(ceil(x*1e10))]for p,x in zip(ps,w)if x>1e-12]);Path(__file__).with_name(tag+'.json').write_text(json.dumps(data))
  pp=price(pool,piv,ww,ls,dc,mu,R);new=[(m,p) for m,p in pp if p not in ps][:20];print('priced',new[:3],flush=True)
  if not new:break
  ps += [p for m,p in new]
if __name__=='__main__':main()
