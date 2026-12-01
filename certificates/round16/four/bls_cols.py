"""Price primitive integer columns with high scaled p-adic content on the BLS center."""
from bls_opt import *
from math import isqrt
from itertools import product
from functools import reduce,lru_cache
@lru_cache(None)
def smooth(cap):
    v=[1]
    for p in pr:
        w=[]
        for x in v:
            while x<=cap:w.append(x);x*=p
        v=w
    return sorted(v)
def candidate(ps,nn,cap):
    L,H=lo,hi
    nmax=int(cap*H**nn); nmin=int(L**nn)
    ms=smooth(nmax)
    print('smooth',len(ms),nn,cap,flush=True)
    co0=[]
    # Require at least this much arithmetic contribution in the constant, or no column can compete on a coarse mesh
    for mult in (1,11,19,23,29,31,37):
        for x in ms:
            c=x*mult
            if not nmin<=c<=nmax:continue
            low,high=math.ceil(c/H**nn),math.floor(c/L**nn)
            for a in range(max(1,low),min(cap,high)+1):
                if nn==1:
                    if gcd(a,c)==1:co0.append((-c,a))
                else:
                    x0=L+c/(a*L);x1=H+c/(a*H)
                    b0=isqrt(4*a*c)+1;b1=int(a*min(x0,x1))
                    if b0>b1:continue
                    highc=[min(vp(c,p),du*r+vp(a,p)) for p,r in zip(pr,u)]
                    mod0=math.prod(p**max(0,kk-r) for p,r,kk in zip(pr,u,highc))
                    # try full scaled content, or sacrificing one to three prime powers
                    scales={1}
                    for p in pr:
                        if mod0%p==0:scales|={p,p*p}
                    scales|=set(a*b for a in list(scales) for b in list(scales) if a*b<=128)
                    for sc in scales:
                        if mod0%sc:continue
                        m=mod0//sc
                        if m<max(1,a//14):continue
                        for j in range((b0+m-1)//m,b1//m+1):
                            b=j*m
                            if gcd(a,gcd(b,c))!=1:continue
                            dd=b*b-4*a*c
                            if isqrt(dd)**2==dd:continue
                            co0.append((c,-b,a))
    return sorted(set(co0)-set(ps))
import math
def price(pool,x,vv,lambda_,dc,mu,R):
   out=[]
   for i in range(0,len(pool),8192):
    pp=pool[i:i+8192]; k=max(map(len,pp))
    convert=lambda pp,c:np.array([list(sh(p,c))+[0]*(k-len(p)) for p in pp],dtype=float)
    logvals=np.log(np.maximum(1e-35,np.abs(convert(pp,zc)@np.array([(x-zc)**j for j in range(k)]))))
    G=np.log(np.abs(convert(pp,0)@np.array([(-R)**j for j in range(k)])))
    v=np.array([[content(p,r,q)for q,r in zip(pr,u)] for p in pp])
    o=logvals@vv+G/mu+np.array([dc*(len(p)-1) for p in pp])-v@lambda_
    out += [(o[j],p) for j,p in enumerate(pp) if o[j]<-1e-7]
   return sorted(out)
def main():
    ps=base[:4]+[base[7]]
    fo=Path(__file__).with_name('bls_base.json')
    if len(sys.argv)>1 and sys.argv[1]!='self':
        ps=[tuple(z[0]) for z in json.load(open(sys.argv[1]))['items']]
    import pickle
    T=Path('/tmp/r16_bls_pool.pkl')
    if T.exists():pool=pickle.loads(T.read_bytes())
    else:
        pool=candidate(ps,1,1000)+candidate(ps,2,40);pool=[tuple(map(int,p)) for p in pool];T.write_bytes(pickle.dumps(pool))
    print('pool',len(pool),flush=True)
    for it in range(10):
        mu,w,R,piv,ww,ls,dc=solve(ps); save(ps,w,R)
        pp=price(pool,piv,ww,ls,dc,mu,R)
        new=[(z,p) for z,p in pp if p not in ps][:20]
        print('new',new[:3],flush=True)
        if not new:break
        ps += [p for z,p in new]
if __name__=='__main__':main()
