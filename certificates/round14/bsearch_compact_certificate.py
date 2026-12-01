"""Four auxiliaries, rational clock 2981, effective benefit of one deletion chamber."""
from effective_b import Q,arch,ev,log,L2,H2
from math import ceil,floor
from pathlib import Path
import json
def verify():
    data=json.loads(Path(__file__).with_name('bsearch_align_2981.json').read_text())
    B=data['B'];R=Q(str(data['R']));w=[Q(a,B) for a in data['w']];co=data['factors'];assert B==2981 and all(t%2==0 for t in data['w'])
    fs=list(zip(w,co));D=sum(z*(len(c)-1) for z,c in fs);dd=sum(len(c)-1 for c in co);assert 1<D<2
    U,G,EP=arch(1,fs,R)
    n0=2**100;lo=Q(B,2);hi=lo+Q(1,2);bound=2*dd+3
    # At moment j<=3 and when all exponents are rounded up (auxiliaries even),
    # the residual-degree error over all factors is <2DD+3. The literal t-block
    # N=B*t also satisfies this condition, with fewer rounding errors.
    assert D/2+Q(bound,2**89)<1 and (2-D)*n0>bound and n0/hi>2**89
    # Broadbent et al., Cor. 15.1 (A.30), p. 25, at b=19 log(10)
    # bounds |psi(x)/x-1| by max(.94/10^{9.5},1.93378e-8)
    # for ALL x>=10^19. Rosser--Schoenfeld, Thm. 13 (3.36),
    # p. 71, then bounds psi-theta by 1.42620 sqrt(x).
    assert 2**89>10**19
    psi=Q('1.93378e-8')
    assert Q('.94')/10**9<psi
    eta=Q('2.4e-8');ep=Q('2.361e-8')
    assert psi+Q('1.42620')/2**44<eta and psi<ep
    raw=1/lo-1/hi;mass=(1-eta)/lo-(1+eta)/hi;assert 0<mass<raw
    I0=log(Q(4*34*5*48**3,36))[1]+sum(2*log(max(1,sum(abs(a)*48**i for i,a in enumerate(c))))[1] for c in co)
    J0=H2+3*log(R)[1]+sum(2*log(abs(ev(c,-R)))[1] for c in co)
    def solve(cr):
        cost=1+ep+EP-cr
        h=-U-cost;g=G+cost;assert h>0
        mu=g/h;K=ceil((J0+g*(n0+1)+mu*I0)/L2)
        return mu,K
    mu0,K0=solve(0);mu,K=solve(mass)
    print('profile denominator',B,'endpoint costs nats ceiling (1e10)',ceil(EP*10**10))
    print('support mass raw',raw,'rigorous log(Phi)/N >',floor(mass*10**16),'/1e16 for N>=2^100')
    print('same-profile rate; raw / deleted (ceil 1e11)',ceil(mu0*10**11),ceil(mu*10**11),'saving exceeds',floor((mu0-mu)*10**11),'/1e11; K=',K,'<2^',K.bit_length())
    assert mu<Q('14.54273') and mu0-mu>Q('9e-6')
    import bexact
    # A literal nonempty example inside the proven chamber, independent of
    # the huge sufficient threshold for the prime-sum density bound.
    nstar,pstar=1500,2999
    assert pstar in bexact.primes(pstar)
    sstar=Q(B*nstar,pstar)
    assert lo<sstar<hi
    degres=sum((len(c)-1)*((a*nstar)%pstar) for c,a in zip(co,data['w']))
    assert degres==2670 and B*nstar%pstar==2990 and degres+3<2990
    print('literal n=1500 deletes p=2999: residual numerator degree 2670; pole residue 2990')
    import hashlib
    from math import lcm,prod
    dg=hashlib.sha256()
    for n in range(1,9):
        powers=[ceil(n*t) if i<4 else 2*ceil(n*t/2) for i,t in enumerate(w)]
        f=list(zip(co,powers));poly=[1]
        for t,power in f:
            for _ in range(power):poly=bexact.multiply(poly,t)
        cut=max(n,len(poly)-1+3-n);L=lcm(*range(1,cut+1));assert cut<=n+bound
        rem=[p for p in bexact.primes(cut) if p>5 and sum((len(c)-1)*(a%p) for c,a in f)+3<n%p]
        epmul=prod(p**max(0,r*n-sum(a*bexact.factor_v(c,p,r) for c,a in f)) for p,r in ((2,4),(3,2),(5,1)))
        mat=bexact.ordinary_rows(poly,n,L);assert bexact.det4(mat)
        for row in mat:
            for z in row:
                assert (z*epmul*(L//prod(rem))).denominator==1
                dg.update((hex(z.numerator)+'/'+hex(z.denominator)+'\n').encode())
        if n<=2:print('N',n,'independent quadrature digits',bexact.quadrature(mat,f,n))
    print('128 exact rational entries; SHA256',dg.hexdigest())
if __name__=='__main__':verify()
