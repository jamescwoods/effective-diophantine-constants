from fractions import Fraction as F
from math import floor
import sys,subprocess,tempfile
from pathlib import Path
import old_sharp as z
W=[(F(w,z.DEN),len(f)-1) for f,w in z.FACTORS]
c=next(i for i,(f,w) in enumerate(z.FACTORS) if f==(1,0))
t=f'{z.DEN} {len(W)}\n'+''.join(f'{w} {len(f)-1}\n' for f,w in sorted(z.FACTORS,key=lambda t:t[1]))
with tempfile.TemporaryDirectory() as tmp:
 exe=Path(tmp)/'cell_filter'
 subprocess.run(['g++','-O2','-std=c++17',str(Path(__file__).with_name('filter.cpp')),'-o',str(exe)],check=True)
 res=subprocess.run([str(exe)],input=t,text=True,capture_output=True,check=True)
rr=[tuple(map(int,line.split())) for line in res.stdout.splitlines()]
print('possible unit cells',sum(h-l+1 for l,h in rr))
ans=[]
from operator import index
for l,h in rr:
 for j in range(l,h+1):
  pts={F(j),F(j+1)}
  for i,(v,d) in enumerate(W):
   for n in range(floor(v*j),floor(v*(j+1))+1):
    for a in ([F(0),F(1,2)] if i==c else [F(0)]):
     z0=(n+a)/v
     if j<z0<j+1:pts.add(z0)
  pp=sorted(pts);tot=sum(v*d for v,d in W)
  for a,b in zip(pp,pp[1:]):
   x=(a+b)/2;nc=floor(W[c][0]*x);r=W[c][0]*x-nc
   target=F(1,2)+(r>F(1,2))
   # interior U=1+(sum w*d-1)x +j-sum d floor(w*x)
   upper_cut=(target-1-j+sum(d*floor(v*x) for v,d in W))/(tot-1)
   bb=min(b,upper_cut)
   if a<bb:ans.append((a,bb))
assert rr==[(0,186),(696,747),(1682,1741),(99999999999,99999999999)] and not ans
print('retained blocks',rr,'open deletion windows',len(ans))
