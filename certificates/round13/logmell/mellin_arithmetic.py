"""Exact Newton denominator obstruction for direct log(3) Mellin polynomials."""
from fractions import Fraction as F
from math import comb, factorial, lcm, prod
from itertools import permutations
import sympy as sp

def vp(a,p):
    assert a>0
    k=0
    while a%p==0:a//=p;k+=1
    return k

def coefficient(a,b,n):
    """The exact pair from the ordinary Mellin row and its derivative."""
    z=sp.Symbol('z')
    L=[(ai+bi)*n for ai,bi in zip(a,b)]
    d=sum(L)
    logs,ders=[],[]
    for r in range(d+1):
        vals=[comb(r+bi*n,li) for bi,li in zip(b,L)]
        logs.append(prod(vals));dvals=[]
        for bi,li in zip(b,L):
            # Coefficient of t^li in (1+t)^(r+bi*n) log(1+t).
            dvals.append(sum((F((-1)**(k-1)*comb(r+bi*n,li-k),k)
                          for k in range(1,li+1)),F()))
        ders.append(sum(dx*prod(vals[:i]+vals[i+1:]) for i,dx in enumerate(dvals)))
    def newton(x):
        numerator=0
        while x:
            numerator+=x[0]*2**(len(x)-1)
            x=[y-z for y,z in zip(x[1:],x)]
        return F(3*numerator,2**(d+1))
    A,B=newton(logs),newton(ders)
    lim=max(L)
    # Max after adding factorial valuations at all powers for each fixed permutation.
    def vfac(k,p):
        v=0
        while k:k//=p;v+=k
        return v
    Delta=1
    for p in sp.primerange(2,lim+1):
        m=max(sum(vfac((ai+bi)*n,p) for ai,bi in zip(a,bp)) for bp in permutations(b))
        Delta*=p**(m-sum(vfac(l,p) for l in L))
    common=F(lcm(*range(1,lim+1))*2**(d+1),3**(b[-2]*n+1)*Delta)
    assert (A*common).denominator==(B*common).denominator==1
    return A,B

def tailcoeff(l,b,n,j):
    # Δ^(dn-j)c(0) / Δ^(dn)c(0) by extracting the elementary occupancy polynomial.
    from itertools import combinations
    iv=tuple(range(len(l)))
    cats=[((i,),1) for i in iv]+[(s,len(s)-1) for k in range(2,len(iv)+1) for s in combinations(iv,k)]
    dn=sum(l)*n
    def falling(a,b):return prod(range(a-b+1,a+1))
    total=F()
    def walk(h,cost,used,fac):
        nonlocal total
        if h==len(cats):
            if cost==j:
                total+=fac*prod(falling(a*n,k) for a,k in zip(l,used))
            return
        inds,c=cats[h]
        for v in range((j-cost)//c+1):
            w=comb(b[inds[0]]*n,v) if len(inds)==1 else F(1,factorial(v))
            if not w:continue
            d=list(used)
            for i in inds:d[i]+=v
            walk(h+1,cost+v*c,d,fac*w)
    walk(0,0,[0]*len(l),F(1,falling(dn,j)))
    return total

def run():
    import mpmath as mp
    mp.mp.dps=155
    # Includes each best profile from the bounded 3..5 factor searches.
    for a,b in [((3,4,5),(0,1,2)),((2,3,4,5),(0,1,2,3)),((1,1,2,3,3),(0,0,1,2,2))]:
        l=tuple(ai+bi for ai,bi in zip(a,b));d=sum(l)
        v=vp(factorial(d)//prod(factorial(i) for i in l),2)
        T=max(1,v.bit_length()+vp(d,2)+2*v+1)
        for n in range(1,9):
            A,B=coefficient(a,b,n)
            if n in (1,2):
                R=mp.mpf('0.5')
                def kernel(t):
                    s=R+mp.j*t
                    c=mp.fprod(mp.fprod(s+k for k in range(1-ai*n,bi*n+1))/factorial((ai+bi)*n) for ai,bi in zip(a,b))
                    return mp.re(c*mp.power(3,-s)*mp.pi/mp.sin(mp.pi*s)**2)
                est=mp.quad(kernel,[0,mp.mpf('.1'),mp.mpf('.5'),1,2,5,12,28,64,mp.inf])
                ref=mp.mpf(A.numerator)/A.denominator*mp.log(3)-mp.mpf(B.numerator)/B.denominator
                assert abs(est/ref-1)<mp.mpf('1e-110')
        for j in range(1,v+1):
            ratio=tailcoeff(l,b,2**T,j)
            if ratio:
                assert vp(ratio.numerator,2)-vp(ratio.denominator,2)>=1
        print(f'{len(l)} factors d={d} v={v}; n=1..8 Fraction integrality; n=1,2 contour error < 1e-110; threshold 2-adic t={T}')
    # Independent finite difference versus combinatorial recount on small degrees.
    for l,b in [((1,2),(0,1)),((2,2,3),(0,0,1)),((2,3,4),(0,1,1))]:
        for n in (1,2,4):
            D=sum(l)*n
            vals=[prod(comb(r+bi*n,li*n) for bi,li in zip(b,l)) for r in range(D+1)]
            coef=[]
            while vals:
                coef.append(vals[0]);vals=[y-x for x,y in zip(vals,vals[1:])]
            for j in range(1,min(4,D)+1):
                assert F(coef[-1-j],coef[-1])==tailcoeff(l,b,n,j)
    print('35 independent Newton top-coefficient comparisons.')
if __name__=='__main__':run()
