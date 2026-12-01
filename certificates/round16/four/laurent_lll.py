"""Additional weighted LLL numerical four-endpoint screen in the ordinary Laurent variable."""
import numpy as np,sys,itertools,math,json,pickle
from pathlib import Path
from scipy.optimize import linprog,brentq
from functools import reduce
from math import log,gcd,ceil
from bls_opt import vp,sh,ev
from sympy import Matrix
def main():
   read=lambda ff:json.loads(Path(ff).read_text());z=read(sys.argv[1]);es=z['ends']
   ps=[tuple(p) for p,w in z['items']];s=[p for p in [2,3,5,7] if any(x%p==0 for x in es)]
   r=[max(vp(x,p) for x in es) for p in s];l,h=es[0],es[-1];center=(l+h)//2
   # Exact LLL sampling uses a scaled coordinate so that evaluations need not sit on integer y.
   allcols=set()
   for d in range(2,6):
    vecs=[t for t in itertools.product(range(-1,2),repeat=d+1) if any(t) and next(x for x in t if x)==1]
    mesh=list(itertools.product(*(range(d*u+1) for u in r)))
    targets=[]
    for v in mesh:
     m=[math.prod(p**max(0,y-j*up) for p,y,up in zip(s,v,r)) for j in range(d+1)]
     if not center**d*.0001<=m[0]<=center**d*200:continue
     shape=sum(map(log,m))/(d+1)+d*.5*log((h-l)/4); score=shape-.5*log(m[0])
     targets.append((score,m,v))
    for o in (0,1):
     T=32;G=[round(T*(center+math.cos(math.pi*(i+.5)/(d+2))*(h-l)*(.48-.07*o))) for i in range(d+2)]
     for _,m,v in sorted(targets)[:int(sys.argv[2])]:
      A=Matrix([[m[j]*q**j*T**(d-j) for q in G] for j in range(d+1)]);_,tr=A.lll_transform()
      rows=[[int(a)*m[i]for i,a in enumerate(row)] for row in tr.tolist()]
      for t in vecs:
       p=tuple(sum(t[i]*rows[i][j] for i in range(d+1)) for j in range(d+1))
       if not p[-1]:continue
       g=reduce(gcd,p);p=tuple(int(a//g) for a in p)
       if p[-1]<0:p=tuple(-a for a in p)
       if p in allcols:continue
       roots=np.roots(sh(p,center)[::-1]);zz=roots.real+center
       # For general 4-line rank, every nonzero coefficient of Q*N alternates: 
       # requiring (-1)^j*p_j to have fixed sign suffices, even for conjugate pairs.
       if min((-1)**j*v/p[0] for j,v in enumerate(p))<=0:continue
       if max(abs(roots.imag))>h-l or not any(l-.1*(h-l)<v<h+.1*(h-l) for v in zz):continue
       allcols.add(p)
    print('degree',d,'pool',len(allcols),flush=True)
   Path('/tmp/r16lpool'+str(es[0])+'.pkl').write_bytes(pickle.dumps(sorted(allcols)))
if __name__=='__main__':main()
