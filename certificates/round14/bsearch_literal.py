"""Unrounded B=2981 audit. Standalone exact Python integers/Fraction; mpmath quadratures.
Stream O(deg(product of distinct factors)) coefficients with U N'=V N;
recover the primitive in the grid 1/lcm, using NO prime deletion for recovery.
"""
from fractions import Fraction as F
from pathlib import Path
from math import prod
from hashlib import sha256
import json,argparse
import bexact
from bexact import multiply, primes
from itertools import accumulate
PFILE=Path(__file__).with_name('bsearch_align_2981.json')

def stream(fs,N,store=False):
    U=[1]
    for f,w in fs:U=multiply(U,f)
    D=len(U)-1;V=[0]*D
    for i,(f,w) in enumerate(fs):
        v=[j*f[j]*w for j in range(1,len(f))]
        for j,(g,u) in enumerate(fs):
            if i!=j:v=multiply(v,g)
        for j,a in enumerate(v):V[j]+=a
    tail=[prod(f[0]**w for f,w in fs)]
    all_coeff=tail.copy() if store else None
    for k in range(N):
        a=sum((v-(k-h)*u)*p for h,(v,u,p) in enumerate(zip(V,U[1:],reversed(tail))))
        q,r=divmod(a,(k+1)*U[0]);assert not r
        tail.append(q)
        if store:all_coeff.append(q)
        if len(tail)>D:del tail[0]
    return all_coeff if store else list(reversed(tail[-4:]))

def log_window(n,bits):
    # log((n+1)/(n-1))=2 sum 1/(n^(2j+1)(2j+1)).
    # Keep a lower fixed-point floor for 2^bits/n^(2j+1). Its accumulated
    # error stays <2 ulps by contraction by n²>=289. Division by (2j+1)
    # adds <1 ulp. At termination the geometric tail is <3 ulps.
    a=(1<<bits)//n;j=s=0
    while a:
        s+=a//(2*j+1);a//=n*n;j+=1
    return 2*s,2*(s+3*j+3)
def prim(fs,N,coeff,nlist,baseL):
    rows=[[F(A)] for A in coeff]
    bits=max(abs(A*baseL).bit_length() for A in coeff)+65
    den=1<<bits;distance=[]
    for u in nlist:
        lo,hi=log_window(u,bits)
        for A,row in zip(coeff,rows):
            a,b=sorted((-A*baseL*lo,-A*baseL*hi))
            r1=(2*a+den)//(2*den);r2=(2*b+den)//(2*den);assert r1==r2
            # Coarse integrality places L*r on Z and the integral is tiny,
            # so it is precisely nearest integer to -A L log.
            assert max(abs(den*r1-a),abs(den*r1-b))*4<den
            row.append(F(r1,baseL))
    return rows

def check(indices,quad):
    d=json.loads(PFILE.read_text());B=d['B'];dg=sha256()
    # 2*lo*hi/(lo+hi) denominators of inverse-atanh arguments for log endpoints
    nums=[19,17,31];assert [F(t+1,t-1) for t in nums]==[F(b,a) for a,b in zip(bexact.END,bexact.END[1:])]
    for n in indices:
        N=B*n;fs=list(zip(d['factors'],[n*w for w in d['w']]))
        deg=sum(w*(len(f)-1) for f,w in fs);T=max(N,deg+3-N)
        L=1;ps=primes(T)
        for p in ps:
            pk=p
            while pk<=T//p:pk*=p
            L*=pk
        # Profile extrema in bsearch_compact_certificate prove F(x)/x^N
        # <= exp(-1.35728 N) <2^(-1.9 N). 5*48^3/36 <2^14.
        assert 1357*100>19*7000 and L.bit_length()+15 <(19*N)//10
        # No endpoint normalizer is needed; L*r rational part integer before deletion.
        assert all(sum(z*bexact.factor_v(c,p,r) for c,z in fs)>=r*N for p,r in ((2,4),(3,2),(5,1)))
        coeff=stream(fs,N); rows=prim(fs,N,coeff,nums,L)
        if n==1:
            # Independent direct Fraction antiderivative of the literal 5,340-degree polynomial.
            all_coeff=stream(fs,deg,store=True)
            assert bexact.ordinary_rows(all_coeff,N,L)==rows
        deleted=[p for p in ps if p>5 and sum((len(c)-1)*(z%p)for c,z in fs)+3<N%p]
        cle=L//prod(deleted)
        for row in rows:
            for z in row:
                assert cle%z.denominator==0
                dg.update((hex(z.numerator)+'/'+hex(z.denominator)+'\n').encode())
        # Verify mod a prime independent of the analytic rank proof, avoiding
        # a large rational determinant. A nonzero modular determinant suffices.
        rankp=None
        for p in [1000003,1000033,1000037,1000039]:
            rr=[[int(z.numerator%p)*pow(int(z.denominator%p),-1,p)%p for z in row] for row in rows]
            if bexact.det4(rr)%p:rankp=p;break
        assert rankp is not None
        digits=(bexact.quadrature(rows,fs,N,panels=64,nodes=96) if n<=2 and quad else '--')
        print('n',n,'pole',N,'degree',deg,'deleted primes',len(deleted),'dividing with p^2<=Lcut',sum(p*p<=T for p in deleted),'det prime',rankp,'quad digits',digits,flush=True)
    print('rational pairs SHA256',dg.hexdigest(),flush=True)
if __name__=='__main__':
    par=argparse.ArgumentParser(__doc__);par.add_argument('--no-quad',action='store_true');par.add_argument('--through',type=int,default=8)
    a=par.parse_args();check(range(1,a.through+1),not a.no_quad)
