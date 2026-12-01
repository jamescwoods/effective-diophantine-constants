"""Exact atanh logarithms and primitive signed Sturm chains for the four-moment certificates."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import pairwise
from math import floor,ceil,prod
import sympy as sy
X=sy.Symbol("x")
GRID=10**22
def ev(c,x):
    y=0
    for a in reversed(c): y=y*x+a
    return y

@lru_cache(None)
def mantlog(x):
    """1 <= x <= 2. Rational enclosure of log x using atanh series."""
    z=(x-1)/(x+1)
    val=y=z;s=z*z
    for j in range(1,27):
        y*=s; val+=y/(2*j+1)
    val*=2
    rest=2*y*s/(55*(1-s))
    return (Q(floor(val*GRID), GRID),Q(ceil((val+rest)*GRID),GRID))
L2,H2=mantlog(Q(2))
def log(x):
    x=Q(x);assert x>0
    e=x.numerator.bit_length()-x.denominator.bit_length()
    if x < Q(2)**e: e-=1
    m=x/(Q(2)**e); assert 1<=m<2
    l,u=mantlog(m)
    return (l+min(e*L2,e*H2),u+max(e*L2,e*H2))

def vp(x,p):
    if not x: return 10**20
    v=0
    while not x%p: x//=p;v+=1
    return v
def pes(z):return sy.Poly(sum(k*X**j for j,k in enumerate(z)), X)
def arch(B,fs,R,ends,pr,verbose=True):
    polys=[pes(c) for w,c in fs]
    Z=prod(polys);deg=Z.degree()
    assert Z.sqf_part().degree()==deg and Z.count_roots(ends[0],ends[-1])==deg
    P=sum((w*Z.exquo(f)*f.diff() for (w,c),f in zip(fs,polys)),sy.Poly(0,X))*pes([0,1])-B*Z
    # Signed Sturm chain over Z with a positive normalization after each step.
    # prem(P,Q)=lc(Q)^(deg P-deg Q+1) rem(P,Q), so its sign is corrected before normalization.
    base=P.clear_denoms(convert=True)[1].primitive()[1]
    chain=[base,base.diff().primitive()[1]]
    while chain[-1].degree()>0:
        f,g=chain[-2:]
        sign=-1 if g.LC()>0 or (f.degree()-g.degree()+1)%2==0 else 1
        rem=(sign*f.prem(g)).primitive()[1];assert rem
        chain.append(rem)
    integer_chain=[[int(a) for a in g.all_coeffs()] for g in chain]
    def var(x):
        v=Q(x);A,B=v.as_integer_ratio();sg=[]
        for coeff in integer_chain:
            h=coeff[0];power=B
            for c in coeff[1:]:h=h*A+c*power;power*=B
            if h: sg.append(1 if h>0 else -1)
        return sum(u!=v for u,v in pairwise(sg))
    boxes=P.intervals(inf=ends[0],sup=ends[-1],eps=sy.Rational(1,10**20))
    assert var(ends[0])-var(ends[-1])==len(boxes)==deg-1 and all(mult==1 for _,mult in boxes)
    bounds=[]
    for (l,r),_ in boxes:
        l,r=Q(l),Q(r)
        assert l==r or var(l)-var(r)==1
        def bound(c):
            # Mean-value polynomial bound on [l,r], rational.
            return abs(ev(c,l))+(r-l)*sum(j*abs(a)*ends[-1]**(j-1) for j,a in enumerate(c) if j)
        bounds.append(sum(w*log(bound(c))[1] for w,c in fs)-B*log(l)[0])
    U=max(bounds)
    G=sum(w*log(abs(ev(c,-R)))[1] for w,c in fs)-B*log(R)[0]
    E=sum(max(0,e*B-sum(w*min(vp(a,p)+e*j for j,a in enumerate(c)) for w,c in fs))*log(p)[1]
           for p,e in pr)
    if verbose: print('Sturm counted',len(boxes),'interior extrema; upper natural logs of physical maxima per Bn',*[ceil(z/B*10**10) for z in bounds],'/1e10; coefficient',ceil(G/B*10**10),'/1e10; endpoint cost',ceil(E/B*10**10),'/1e10')
    return U,G,E

