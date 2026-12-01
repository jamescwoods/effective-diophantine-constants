"""Optional numerical aligned-factor and small-weight screen for S=70.
No floating-point result from this module is used in a theorem."""
import itertools, math
import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma

END = [(1,0),(1,-25),(1,-49)]
EXTRA=[(7,-71),(15,-151),(87,-883),(3,-35),(5,-49),(113,-1225),
       (121,-1225),(29,-245),(7,-334,2695)]
roots=[np.sort(np.roots(p).real) for p in END+EXTRA]
def v(z,p):
    if not z: return 10000
    u=0
    while z%p==0:u+=1; z//=p
    return u

def content(f):
    # f(1225-H) with H=x(70-x) at p^r*x; content H is u.
    a=list(f[::-1]); dd=[sum(math.comb(i,j)*1225**(i-j)*a[i] for i in range(j,len(a)))
                           for j in range(len(a))]
    return [min(v(z,p)+j*u for j,z in enumerate(dd)) for p,u in zip((2,3,5,7),(4,1,2,2))]
pool=END+EXTRA
V=np.array([content(f) for f in pool]);deg=np.array([len(p)-1 for p in pool])
def credit(ws, ds, cut):
    total=ws@ds; lower=1/max(1.,2*total-2)
    knots=np.unique(np.r_[lower, cut, np.arange(1,cut+1),
        (np.arange(0,int(ws[0]*cut+.5))+.5)/ws[0],
        *(np.arange(1,int(w*cut)+1)/w for w in ws[1:])])
    knots=knots[(knots>=lower)&(knots<=cut)]
    lo,hi=knots[:-1],knots[1:]; mid=(lo+hi)/2
    vals=np.outer(mid,ws); vals[:,0]-=.5
    hi=np.minimum(hi,(np.floor(vals)@ds+.5-np.floor(mid))/(total-1))
    keep=hi>lo+1e-10
    return sum(1/lo[keep]-1/hi[keep])
def test(inds,counts,B,cut):
    w=np.asarray(counts)/B;d=deg[inds]; pp=V[inds,:];
    if w@d<=1:return math.inf
    L=max(1.,2*(d@w)-2)
    C=L+np.maximum(0,np.array([4,1,2,2])-w@pp)@np.log([2,3,5,7])-credit(w,d,cut)
    r=np.concatenate([roots[i] for i in inds]); weights=np.repeat(w,d); leading=w@np.log([pool[i][0] for i in inds])
    uniq=np.unique(r)
    def der(x):return weights@(1/(x-r))-1/(x-1225)
    def val(x):return leading+weights@np.log(abs(x-r))-np.log(abs(1225-x))
    ex=[brentq(der,l+1e-10,h-1e-10) for l,h in zip(uniq,uniq[1:])]
    U=max(val(x) for x in ex)
    R=44.269
    maxT=(35+R)**2
    T=brentq(der,1225.00001,maxT) if der(maxT)>0 else maxT
    return (val(T)+C)/(-U-C) if -U>C else math.inf
def main():
    best=[]; tested=0
    for r in (1,2,3):
        for extra in itertools.combinations(range(3,len(pool)),r):
            inds=[0,1,2,*extra]
            for B in (23,27,43,54,100,270):
                a=round(B*13/27); b=B-a
                # Match threatened five- and seven-content breakpoints by integer weights.
                for eps in (1,2):
                    bump=V[list(extra),:].sum(axis=0)*eps
                    for da in (-1,0,1):
                        counts=[a+da,b-da-bump[2]//2,b-da-bump[3]//2,*([eps]*r)]
                        if min(counts)<=0:continue
                        tested+=1;s=test(inds,counts,B,60)
                        if math.isfinite(s): best.append((s,B,inds,counts))
    print('aligned positive profiles screened',tested,'candidate factors',EXTRA)
    refined=sorted((test(idx,ct,B,3000),B,idx,ct) for _,B,idx,ct in sorted(best)[:30])
    for s,b,idx,ct in refined[:5]:print('numerical',round(s,10),'B',b,'indices',idx,'weights',ct)
    print('Unperturbed at same 3000 cutoff',round(test([0,1,2],[13,14,14],27,3000),10))
if __name__=='__main__':main()
