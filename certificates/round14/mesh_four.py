"""Finite index cover for the four-dimensional form. Uses only Cor. 15.1 in the infinite tail."""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import json,sys
import numpy as np
from effective_b import arch,log,H2,L2,ev,pes,X
ROOT=Path(__file__).parent
L=10**12
def pmax(f):
    mx=max(F(1),abs(ev(f,36)),abs(ev(f,48)))
    dp=sum(j*abs(a)*48**(j-1) for j,a in enumerate(f) if j)
    for (lo,hi),_ in pes(f).diff().intervals(inf=36,sup=48,eps=F(1,10**18)):
        mx=max(mx,abs(ev(f,F(lo)))+(F(hi)-F(lo))*dp)
    return mx
def main(name):
    spec=json.loads((ROOT/name).read_text());B=spec['B'];a=spec['w'];fs=spec['factors'];R=F(str(spec['R']))
    v=[F(i,B)*(1+F(1,4*B)) for i in a]; endpoints=list(zip(v,fs))
    U,V,c=arch(1,endpoints,R,False); assert c==0
    assert 1<sum(w*(len(f)-1) for w,f in endpoints)<2 and 2*sum(len(f)-1 for f in fs)+3<=128
    extra=[1 if i<4 else 2 for i in range(len(fs))]
    EU=log(F(4*34*5*48**3,36))[1]+sum(d*log(pmax(f))[1] for d,f in zip(extra,fs))
    GV=H2+3*log(R)[1]+sum(d*log(abs(ev(f,-R)))[1] for d,f in zip(extra,fs))
    # Measured in binary logarithms. Round costs up on the trillionth-bit grid.
    ii,gg=ceil(EU/L2),ceil(GV/L2)
    i0=ceil(L/L2);aa=ceil(U*L/H2);bb=ceil(V*L/L2)
    def build():
        for l in (ROOT/'fourmesh.in.samples').open():
            n,c=map(int,l.split()); gain=(-aa*n-i0*c)//L-ii
            size=(bb*n+i0*c+L-1)//L+gg
            if gain>0:yield size,gain
    n0=1<<42; upper=(1+F(1,50_000_000))*(1+F(128,n0))+F(94*(2**21+1),100*n0)
    assert (2**21+1)**2>=n0+128
    h=-U-upper;g=V+upper;rho=g/h
    cut=ceil(h*n0/L2)
    k=ceil((GV+g+(EU+H2)*rho)/L2)
    data=np.fromiter((x for pt in build() for x in pt),dtype=np.int64).reshape(-1,2)
    data=data[np.argsort(data[:,0],kind='stable')]; front=data[np.r_[True,data[1:,1]>np.maximum.accumulate(data[:-1,1])]]
    assert front[-1,1]>=cut
    pts=front[:np.searchsorted(front[:,1],cut)+1];t0=np.r_[np.int64(0),pts[:-1,1]]
    print('four-form profile',name,'cost guards',ii,gg,'points',len(data),'advances',len(pts),'tail mu ceil/1e9',ceil(rho*10**9))
    for x in (1,2,3,5,8,12,15,20,30,50):
        mu=F(ceil(rho*10000)+x,10000)
        K=max(ceil(k+(rho-mu)*cut),max((int(g)*mu.denominator-mu.numerator*int(t)+mu.denominator-1)//mu.denominator for (g,_),t in zip(pts,t0)))
        print('all H exact slope',mu,'K',K)
    for typ,J,extra in [('ln5',1<<23,0),('ratio5',1<<24,2)]:
        mx=F(0);at=0
        for (g,e),t in zip(pts,t0):
            if e<J+extra:continue
            t=max(J,int(t)-extra)
            if int(g)*mx.denominator>mx.numerator*t:mx=F(int(g),t); at=t
        mx=max(mx, rho+(k+extra*rho)/(cut-extra))
        print('optimal coefficient',typ,'exponent ceiling/1e9',ceil(mx*10**9),'finite worst log2 denominator',at)
if __name__=='__main__': main(sys.argv[1] if len(sys.argv)>1 else 'bsearch_cubic_final.json')
