from pathlib import Path
"""Explicit four-number integral certificate, using only the displayed prime envelope."""
from fractions import Fraction as F
from itertools import product
from math import prod,lcm
from functools import lru_cache
from laurent_obstruction import log_bounds
import sympy as sy
import mpmath as mp
x=sy.Symbol('x')
COEFF=[[-36,1],[-40,1],[-45,1],[-48,1],[-75,2],[1740,-84,1],[-140,3],
       [8880,-424,5],[7020,-337,4],[19440,-930,11]]
WNUM=[43155706560,57982291657,37789785260,33737333778,1863072213,2242037842,
      2217522,2978031,89258127,28359448]
W=[F(a,10**11) for a in WNUM]
R=F(5226,100)
P=[sy.Poly(sum(c*x**i for i,c in enumerate(z)),x,domain='QQ') for z in COEFF]
B=sum(p.degree() for p in P)
def ev(z,x0):
    r=0
    for c in z[::-1]:r=r*x0+c
    return r
def vp(x,p):
    if not x:return 10**6
    t=0
    while not x%p:x//=p;t+=1
    return t
def ceil(x):return -(-x//1)
ln2=log_bounds(F(2))
def log2upper(x):
    y=log_bounds(F(x))[1]
    return y/(ln2[0] if y>=0 else ln2[1])
def dp(w,d):
    Z=prod(P)
    return sum((Z.exquo(p)*p.diff()*a for p,a in zip(P,w)),sy.Poly(0,x))*sy.Poly(x,x)-d*Z
def boxes(f,want):
    brackets=f.intervals(eps=sy.Rational(1,10**15),inf=36,sup=48)
    chain=f.sturm()
    def var(q):
        ss=[sy.sign(g.eval(q)) for g in chain]
        return sum(u!=v for u,v in zip(ss,ss[1:])) if 0 not in ss else sum(u!=v for u,v in zip([w for w in ss if w],[w for w in ss if w][1:]))
    assert var(36)-var(48)==len(brackets)==want
    for ((u,v),k) in brackets:assert u<v and k==1 and var(u)-var(v)==1
    return [(F(u),F(v)) for ((u,v),_) in brackets]
def profile():
    for prime,e in [(2,4),(3,2),(5,1)]:
        assert sum(w*min(vp(c,prime)+e*i for i,c in enumerate(z)) for w,z in zip(W,COEFF))>=e
    assert 1<sum((len(z)-1)*w for z,w in zip(COEFF,W))<2
    vertices=[F(-p[1],2*p[2]) for p in COEFF if len(p)==3]
    assert all(36<v<48 and ev(p,v)<0 and ev(p,36)>0 and ev(p,48)>0 for p,v in zip((p for p in COEFF if len(p)==3),vertices))
    peaks=[]
    for l,r in boxes(dp(W,1),B-1):
        assert all(not l<=v<=r for v in vertices)
        peaks.append(sum(w*log2upper(max(abs(ev(p,l)),abs(ev(p,r)))) for w,p in zip(W,COEFF))+log2upper(1/l))
    circ=sum(w*log2upper(abs(ev(p,-R))) for w,p in zip(W,COEFF))+log2upper(1/R)
    U=log2upper(F(34*12,36)*prod(max(abs(ev(p,v)) for v in [F(36),F(48),*vertices])**2 for p in COEFF))
    V=log2upper(prod(abs(ev(p,-R))**2 for p in COEFF))
    print('stationary boxes',len(peaks),'upper log2 profiles in 1e-9 units',[ceil(y*10**9) for y in peaks])
    rows=[(F(1,d), (F(827) if d==8000 else F('1.42620')**2/(4*(F(1,d)-F('0.0000000193378')))), None) for d in (8000,100000,1000000,3000000,40000000)]
    for line in Path(__file__).with_name('psi_transition.out').read_text().splitlines():
        d,A,Bt=map(int,line.split())
        rows.extend([(F(1,d),A,(23,16000000)),(F(1,d),Bt,(24,32000000))])
    best={}
    for delta,intercept,tail in rows:
        ell=(1+delta)/ln2[0]
        c0=2*B*(1+delta)+intercept
        c=c0/ln2[int(c0<0)]
        h=-max(peaks)-ell;j=circ+ell
        mu=j/h
        loss=ceil(2+c+V+j+mu*(2+c+U))
        if tail is None:
            print('all H: delta',delta,'K',loss,'mu ceiling',ceil(mu*10**8)/10**8)
            assert mu<F('14.56')
        else:
            cap,nmin=tail
            assert h*nmin<(1<<cap)+c+U+2
            nu=mu+F(max(0,loss),1<<cap)
            if cap not in best or nu<best[cap][0]:best[cap]=(nu,delta,loss,mu)
    for cap,(nu,delta,loss,mu) in sorted(best.items()):
        print('tail log2(log2 height)',cap,'delta',delta,'K',loss,'mu ceiling',ceil(mu*10**8)/10**8,'effective exponent',ceil(nu*10**8)/10**8)
def replay():
    mp.mp.dps=200
    for n in [1,3,5]:
        hcache={}
        for s in product(range(2),repeat=3):
            for direction in (0,1):
                w=[ceil(n*t) for t in W]
                for i,g in enumerate([s[0]^s[1],s[1]^s[2],s[2]]+[0]*(len(P)-4),1):w[i]+=(g-w[i])%2
                deg=sum(u*q.degree() for u,q in zip(w,P))
                w[0]+=(direction-(deg-n))%2
                QP=prod((p**t for p,t in zip(P,w)))
                z=[int(QP.nth(i)) for i in range(QP.degree()+1)]
                L=lcm(*range(1,n+2*B+1))
                assert (z[n]<0)==bool(direction)
                if tuple(w) not in hcache:
                    # Strict decrease of x times the logarithmic derivative puts
                    # one nonzero maximum in each gap; this exact chain checks the total.
                    f=dp(w,n+1);hcache[tuple(w)]=f.count_roots(36,48)
                assert hcache[tuple(w)]==B-1
                for t,(a,b) in enumerate([(36,40),(40,45),(45,48)]):
                    J=L*sum(F(val,j-n)*(F(b)**(j-n)-F(a)**(j-n)) for j,val in enumerate(z) if j!=n)
                    assert J.denominator==1
                    if n==1:
                        truth=L*z[n]*mp.log(mp.mpf(b)/a)+int(J)
                        v=mp.quad(lambda v:L*prod(ev(p,v)**e for p,e in zip(COEFF,w))/v**(n+1),[a,b])
                        assert (v<0)==bool(s[t]) and abs(v-truth)<mp.mpf('1e-105')*abs(v)
        print('n',n,'48 exact primitives/replay; n=1 integrates independently to 105 digits')
if __name__=='__main__':profile();replay()
