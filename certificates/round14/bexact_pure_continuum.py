"""Interval proof over every rational endpoint-weight profile, normalized by Bn.
Covers closed polytope 1-1/1024<=sum w<=2, including faces and all integer B, by dyadic subdivision.
Floating-point arithmetic is not used in certification.
"""
from bexact_pure_bound import P,eps,d,i,sizes,tail,logbox,val
from fractions import Fraction as F
from math import lcm,prod
from itertools import product
import numpy as np
L=1024
D=L*d
# For 0<=w_j<=upper/L, s<(i+1)/d, floor(w_j s)<= this table.
# At upper=0 the product vanishes exactly. Use nonnegative clamp.
HI=np.maximum(0,(np.arange(2*L+1,dtype=np.int64)[:,None]*(i[None,:]+1)-1)//D)
FLOOR=i//d
def logtabs(E):
    Lb=[];Ub=[];X=[]
    for a,b in zip(E,E[1:]):
        for z in range(1,32):
            x=a+(b-a)*F(z,32)
            bounds=[logbox(abs(x-v)) for v in E]
            Lb.append([t[0] for t in bounds]);Ub.append([t[1] for t in bounds]);X.append(-logbox(x)[1])
    return np.array(Lb),np.array(Ub),np.array(X)
def certify(E,goal):
    AA,_,X=logtabs(E)
    V=np.array([[val(t,p) for t in E] for p in (2,5)],dtype=np.int64)
    lp=np.array([logbox(F(p))[0] for p in (2,5)],dtype=np.int64)
    R=np.max(V,axis=1)*L
    width=2*L
    cells=[(0,0,0)]
    passed=skipped=0
    min_pass=10**15
    stats=[]
    while cells:
        cc=[]
        for chunk in range(0,len(cells),128):
            lo=np.array(cells[chunk:chunk+128],dtype=np.int64)
            hi=lo+width
            eligible=(lo.sum(1)<=2*L)&(hi.sum(1)>=L-1)
            skipped+=np.sum(~eligible)
            if not np.any(eligible):continue
            lo=lo[eligible];hi=hi[eligible]
            # (lo/L)*lower log on samples, add width/L only on negative lower logs.
            peak=np.max(lo@AA.T+width*np.minimum(AA,0).sum(1)[None,:]+X[None,:]*L,axis=1)//L
            norm=np.maximum(0,R[None,:]-hi@V.T)@lp//L
            ds=np.maximum(-1,lo.sum(1)-L)
            highsum=HI[hi[:,0]]+HI[hi[:,1]]+HI[hi[:,2]]-FLOOR
            poss=D*highsum > np.minimum(ds[:,None]*i,ds[:,None]*(i+1))
            credit=tail+poss@sizes
            cost=peak+norm+P-int(P*eps)-credit-1
            ok=cost>=goal
            if np.any(ok):min_pass=min(min_pass,np.min(cost[ok]))
            passed+=np.sum(ok)
            for row in lo[~ok]:
                if width==1:
                    print('failed',row,E,cost[~ok].min(),flush=True);return False
                for offset in product((0,width//2),repeat=3):
                    cc.append(tuple(row[j]+offset[j] for j in range(3)))
        stats.append(len(cells))
        cells=cc
        width//=2
    print(E,'dyadic box counts',stats,'passed',passed,'outside',skipped,
          'minimum accepted lower bound in 1e-8 units',min_pass,flush=True)
    return True
def reciprocal_audit():
    triples=((2,4,5),(4,5,10),(4,5,8),(5,8,10))
    checked=0
    for E in triples:
        L=lcm(*E);Fend=tuple(L//a for a in reversed(E))
        assert Fend in triples
        for w in product(range(4),repeat=3):
          W=w[::-1];T=sum(w)
          for h in range(T+3):
            v=T-h+2
            def normal(triple,w,h):
                return prod(p**max(0,max(val(a,p) for a in triple)*h
                           -sum(k*val(a,p) for k,a in zip(w,triple))) for p in (2,5))
            fact=F(normal(E,w,h)*prod(e**t for e,t in zip(E,w)),L**h*normal(Fend,W,v))
            assert F(1,L**2)<=fact<=1
            for pp in (7,11,13,17):
                r=sum(a%pp for a in w)
                assert (r+2<h%pp)==(r+2<v%pp)
            # Absolute j=2 and reversed j=0 differentials at one point.
            x=F(E[0]+E[1],2);y=F(L,x)
            A=prod(abs(x-e)**t for e,t in zip(E,w))*x**(1-h)
            A*=F(L,y*y)*normal(E,w,h)
            B=prod(abs(y-e)**t for e,t in zip(Fend,W))*y**(-v-1)*normal(Fend,W,v)
            assert A==L**2*fact*B
            checked+=1
    print('exact reciprocal, endpoint, derivative and degree-boundary checks',checked)
if __name__=='__main__':
    for E in ((2,4,5),(4,5,10),(4,5,8),(5,8,10)):
        assert certify(E,12*P//100)
    reciprocal_audit()
