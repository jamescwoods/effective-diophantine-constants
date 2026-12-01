"""Full inhomogeneous and optimal-prefactor certificates for the frozen four-moment profile."""
from effective_b import *
from pathlib import Path
import json,sys
import bexact
from hashlib import sha256
from math import lcm
BASE=Path(__file__).parent
MODE=sys.argv[1] if __name__=='__main__' and len(sys.argv)>1 else 'wide'
FILES={'wide':'effective_profile.json','raw':'effective_raw_profile.json','compact':'effective_compact_profile.json'}
spec=json.loads((BASE/FILES[MODE]).read_text())
B=spec['B'];NUM=spec['w'];COEFF=spec['factors'];R=Q(str(spec['R']))
WW=[Q(a,B)*(1+Q(1,2*B) if MODE=="wide" else 1) for a in NUM]
FS=list(zip(WW,COEFF))
DD=sum(len(f)-1 for f in COEFF)
D=sum(w*(len(f)-1) for w,f in FS)
RANK=4
def pmax(f):
    polynomial=pes(f)
    upper=max(Q(1),abs(ev(f,36)),abs(ev(f,48)))
    deriv=sum(j*abs(a)*48**(j-1) for j,a in enumerate(f) if j)
    for (left,right),_ in polynomial.diff().intervals(inf=36,sup=48,eps=sy.Rational(1,10**18)):
        left,right=Q(left),Q(right)
        upper=max(upper,abs(ev(f,left))+(right-left)*deriv)
    return upper
def constants():
    U,G,ep=arch(1,FS,R)
    assert 1<D<2
    assert ep>=0
    bound=2*DD+3
    # Endpoint powers rounded up, other factors rounded up to an even integer.
    losses=[1]*4+[2]*(len(FS)-4)
    CI=log(Q(4*5*48**3,36))[1]+sum(z*log(pmax(f))[1] for z,f in zip(losses,COEFF))
    CJ=H2+3*log(R)[1]+sum(z*log(abs(ev(f,-R)))[1] for z,f in zip(losses,COEFF))
    def row(cost, inter, nmin=0, cap=0, scale=34):
        h=-U-cost;g=G+cost;assert h>0 and g>0
        i=CI+log(scale)[1]
        if cap:
            assert (Q(2**cap)*L2+i+inter)/h>nmin and (2**cap*L2+i+inter)>0
            nmin=0
        mu=g/h;K=ceil((CJ+inter+g*(nmin+1)+mu*(i+inter))/L2)
        return mu,K
    # Cor.15.1 at b=19 log(10), global at x>=1e19. (3.36) subtracts sqrt(x).
    eps=Q('1.94e-8'); psi_eps=Q('1.93378e-8')
    assert Q('0.94')/10**9 < psi_eps and Q('1.42620')/2**35+psi_eps<eps
    if MODE=='wide':
        lo=B-Q(49,100);hi=B;assert (1+Q(1,2*B))*lo>B and (1+Q(1,2*B))*hi==B+Q(1,2)
        assert D/2+Q(bound,2**70)<1 and sum(Q(a,B)*(len(c)-1) for a,c in zip(NUM,COEFF))>1
    if MODE=='compact':
        lo=Q(B,2);hi=lo+Q(1,2)
        assert B%2 and all(a%2==0 for a in NUM) and D/2+Q(bound,2**70)<1
    if MODE!='raw':
        assert Q(2**96,hi)>2**70>10**19
        gain=(1-eps)/lo-(1+eps)/hi;assert gain>0
        nu,K=row(1+psi_eps-gain+ep,bound*(1+psi_eps),2**96)
        print('positive chamber mass >',floor(gain*10**20),'/1e20; global effective exponent ceil(1e12 mu) =',ceil(nu*10**12),'loss < 2^',K.bit_length(),'exact loss',K)
    # For x<=10^19 Cor.15.1 gives max(.94 sqrt x, psi_eps*x);
    # difference after absorbing slope psi_eps is <=.94^2/(4*psi_eps).
    intercept=Q('.94')**2/(4*psi_eps)
    assert intercept>11
    nu,K=row(1+psi_eps+ep,bound*(1+psi_eps)+intercept)
    print('raw no-deletion exponent ceil(1e12 mu) =',ceil(nu*10**12),'loss K',K)
    # Computer-audited elementary asymptotic-tail lemma, with an explicit onset.
    # Choose nstart=2^(2^437), without materializing it. Then every log n>=2^435.
    if MODE=='raw':
        from asearch_pnt import run as tail_audit
        tail_audit()
        eps_tail=Q(1,2**41)
        kstart_coeff=(G+1+eps_tail+ep)/L2
        mu_far,K_base=row(1+eps_tail+ep,bound*(1+eps_tail))
        assert kstart_coeff<16 and K_base<2**30 and 2**437*L2>2**435
        print('far tail pure raw all-height ceil(1e12 mu) =',ceil(mu_far*10**12),'formal loss K<2^(2^438)')
    
    eps=Q(1,8000)
    sieve=[list(map(int,l.split())) for l in (BASE/'effective_psi_all.out').read_text().splitlines()]
    assert next(Dglob for den,A,C,Dglob in sieve if den==8000)==824
    mu1,K=row(1+eps+ep,824+bound*(1+eps))
    print('moderate all-height (new global psi 1+1/8000 with +824)',ceil(mu1*10**9),'/1e9, K',K)
    delta=Q(1,100000); buf=Q('.94')**2/(4*delta)
    mu,K=row(1+delta+ep,buf+bound*(1+delta))
    print('standalone all-height',ceil(mu*10**9),'/1e9, K',K)
    for cap,scale,cut in [(23,16,16000000),(24,2,32000000)]:
        z=[]
        for den,A,C,Dglob in sieve:
            delta=Q(1,den);beta=A if cap==23 else C
            mu,K=row(1+delta+ep,beta+bound*(1+delta),cut,cap,scale)
            z.append((mu+Q(max(0,K),2**cap),K,den,mu))
        exp,K,den,m=min(z)
        print('optimal prefactor',cap,'sieve denominator',den,'K',K,'raw slope',ceil(m*10**9),'/1e9, endpoint exponent',ceil(exp*10**9),'/1e9')
def audit():
    dg=sha256()
    for n in range(1,9):
        ex=[ceil(n*w) if i<4 else 2*ceil(n*w/2) for i,w in enumerate(WW)]
        f=list(zip(COEFF,ex));N=[1]
        for c,w in f:
            for _ in range(w):N=bexact.multiply(N,c)
        top=max(n,len(N)-1+3-n);L=lcm(*range(1,top+1));assert top<=n+2*DD+3
        epmul=prod(p**max(0,r*n-sum(z*bexact.factor_v(c,p,r) for c,z in f)) for p,r in [(2,4),(3,2),(5,1)])
        rem=[p for p in bexact.primes(top) if p>5 and sum((len(c)-1)*(z%p) for c,z in f)+3<n%p]
        G=prod(rem)
        rows=bexact.ordinary_rows(N,n,L)
        assert bexact.det4(rows) and all((z*epmul*(L//G)).denominator==1 for row in rows for z in row)
        for row in rows:
            for z in row:dg.update((hex(z.numerator)+'/'+hex(z.denominator)+'\n').encode())
        if n in (1,2):print('n',n, 'independent 96-point composite Gauss–Legendre, relative digits capped 139',bexact.quadrature(rows,f,n))
        print('n',n,'cutoff',top,'rank 4','all deleted',rem)
    print('128 rational entries SHA256',dg.hexdigest())
    if MODE=='raw':
        for n in range(1,9):
            alt=[w*(1+Q(1,4*B)) for w in WW]
            assert [ceil(n*w) if i<4 else 2*ceil(n*w/2) for i,w in enumerate(alt)]==[ceil(n*w) if i<4 else 2*ceil(n*w/2) for i,w in enumerate(WW)]
        print('all 32 rounded mesh moments coincide with exact audit')
    else:
        p=1009
        n=(p*B-250 if MODE=='wide' else (p*B+500)//2)
        assert p in bexact.primes(1010)
        ex=[ceil(n*w) if i<4 else 2*ceil(n*w/2) for i,w in enumerate(WW)]
        res=sum((len(f)-1)*(a%p) for a,f in zip(ex,COEFF))
        assert res+3<n%p and n>=p*p
        # Explicit polynomial on reduction modulo 1009, Frobenius removes p-th powers.
        poly=[1]
        for f,a in zip(COEFF,ex):
            for _ in range(a%p):poly=[v%p for v in bexact.multiply(poly,f)]
        assert len(poly)-1==res and any(poly)
        print('positive deletion witness n,p,residual degree, threshold, cutoff>=p^2:',n,p,res,n%p)

if __name__=='__main__':
    constants();audit()
