"""Exact reflected S=70 arithmetic, all three moments; optional numerical quadrature.

Run: python aexact.py [a b1 b2 B] [--aux ROOT EVEN_WEIGHT] [--no-quad].
For the arithmetic and integration code, linear optional factors have rational-integer roots.
Proof of the deletion and rank statements allows arbitrary integer auxiliary polynomials
of the stipulated sign/root type. Coefficients of poles and rational offsets are Fractions.
"""
import argparse
import hashlib
import json
import math
from fractions import Fraction as F
from functools import reduce

ENDPOINTS = (0, 5, 7)
RADIUS = 1225

def primes(stop):
    s = bytearray([1]) * (stop + 1)
    s[:2] = b'\0\0'
    for p in range(2, math.isqrt(stop) + 1):
        if s[p]:
            s[p*p::p] = bytes(1 + (stop-p*p)//p)
    return [p for p in range(11, stop+1) if s[p]]

def val(z, p):
    assert z
    k = 0
    while not z % p:
        z //= p
        k += 1
    return k

def content_at(root, p, r):
    # t(p^r X) - root = p^(2r) X² - 70 p^r X + 1225 - root
    return min(2*r, r + val(70,p), val(1225-root,p))

def mul(a,b):
    c = [0] * (len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c

def coeffs(at):
    # Ascending D-coefficients of product (h-D)^t by its logarithmic derivative.
    roots = [r for r,k in at if k]
    exp = [k for r,k in at if k]
    poly = [1]
    for r in roots:
        poly = mul(poly, [r,-1])
    deriv = [0] * len(roots)
    for i,k in enumerate(exp):
        partial = [1]
        for j,r in enumerate(roots):
            if j!=i:
                partial = mul(partial,[r,-1])
        for j,x in enumerate(partial):
            deriv[j] -= k*x
    seq = [math.prod(r**k for r,k in zip(roots,exp))]
    for i in range(sum(exp)):
        num = sum(deriv[j]*seq[i-j] for j in range(min(i+1,len(deriv))))
        num -= sum(poly[j]*(i+1-j)*seq[i+1-j] for j in range(1,min(i+1,len(poly))))
        c,t = divmod(num, (i+1)*poly[0])
        assert t==0
        seq.append(c)
    assert seq[-1] == (-1)**sum(exp)
    return seq

def primitive(bn, profile, n, j):
    exps = [(RADIUS-r,k*n) for r,k in profile]
    exps[0] = (RADIUS,exps[0][1]+j)
    coeff=coeffs(exps)
    vals=[]
    for u in ENDPOINTS:
        d=1225-u*u
        lr=F(1,70)
        rf=F(0)
        log_coef=coeff[bn]*lr
        rational=F(0)
        for t in range(2,bn+2):
            h=F(2*t-3,2450*(t-1))
            rf=h*rf+F(u,2450*(t-1)*d**(t-1))
            lr*=h
            rational+=coeff[bn+1-t]*rf
            log_coef+=coeff[bn+1-t]*lr
        poly=F(u)
        for idx in range(bn+1,len(coeff)):
            g=idx-bn-1
            if g:
                poly=(u*d**g+2450*g*poly)/(2*g+1)
            rational+=coeff[idx]*poly
        vals.append((log_coef,rational))
    assert vals[0][0]==vals[1][0]==vals[2][0] and not vals[0][1]
    return vals[0][0], vals[1][1], vals[2][1]-vals[1][1]

def support(n,p,profile,B):
    an = profile[0][1]*n
    v = an%p
    l = sum(k*n%p for r,k in profile[1:])
    ee = ((2*an-p)%(2*p)) + 2*l - 2*(B*n%p) # 2p E
    dist = ((p-1)//2-v)%p
    spread = l + p-1-B*n%p
    assert (spread+2 < dist) == (ee < -3)
    # Compare to three separately reduced intervals (the all-row union criterion is exact).
    assert (ee < -3) == all(spread < ((p-1)//2-((an+j)%p))%p for j in (0,1,2))
    if ee < 0 and not ee < -3:
        k=2*(sum(k for _,k in profile)-B)*n
        assert ee in (-3,-1) and (k+1)*(k+3)%p==0
    return ee

def det(rows):
    a,b,c=rows
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-c[(i+1)%3]*b[(i+2)%3]) for i in range(3))

def digest(d,z):
    for x in z:
        for k in (x.numerator,x.denominator):
            d.update((hex(k)+'\n').encode('ascii'))

def quad(n,j,row,profile,B):
    import mpmath as mp
    # Analytic evaluation and quadrature use independent algorithms. The
    # quadrature is scaled so its adaptive absolute precision is meaningful.
    a,rs,rt=row
    errs=[]
    for lo,hi,l,r in ((0,5,(4,3),rs),(5,7,(9,8),rt)):
        with mp.workdps(145):
            def func(u):
                t=u*u
                num = t**j*math.prod((t-rt)**(k*n) for rt,k in profile)
                return num/(1225-t)**(B*n+1)
            scale=func(mp.mpf(lo)+(hi-lo)*mp.mpf('0.4142135623730950488'))
            assert scale
            v = scale*mp.quadgl(lambda x: func(x)/scale,[lo,(lo+hi)/2,hi])
        with mp.workprec(max(800, math.ceil(mp.log(abs(a.numerator)/mp.mpf(a.denominator)+1,2))-int(mp.floor(mp.log(abs(v),2)))+650)):
            def cv(t):return mp.mpf(t.numerator)/t.denominator
            w=cv(a)*mp.log(mp.mpf(l[0])/l[1])+cv(r)
            err=abs(w/v-1)
            assert err<mp.mpf('1e-100'), (n,j,mp.nstr(err,8))
            errs.append(int(mp.ceil(mp.log10(err))) if err else -140)
    return errs

def sturm(profile,B):
    import sympy as sy
    t = sy.symbols('t')
    def one(pow0,den):
        prof=[(r,k) for r,k in pow0 if k]
        # (1225-t) (log numer)' + den = 0, cleared at all distinct roots.
        unique=sorted({r for r,_ in prof})
        prod=sy.prod(t-r for r in unique)
        poly=sy.Poly(den*prod+(1225-t)*sum(k*sy.div(prod,t-r)[0] for r,k in prof),t)
        series=poly.sturm()
        def vv(x):
            vals=[sy.sign(q.eval(x)) for q in series if q.eval(x)]
            return sum(a!=b for a,b in zip(vals,vals[1:]))
        assert all(poly.eval(x)!=0 for x in unique)
        return [(a,b,vv(a)-vv(b)) for a,b in zip(unique,unique[1:])]
    assert all(x[2]==1 for x in one(profile,B))
    for n in range(1,9):
        for j in range(3):
            assert all(x[2]==1 for x in one([(r,n*k+(j if i==0 else 0)) for i,(r,k) in enumerate(profile)],n*B+1))

def audit(a,b1,b2,B,aux=(),withquad=True):
    profile=[(0,a),(25,b1),(49,b2)]+list(aux)
    assert all(0<r<49 and k>0 and not k%2 for r,k in aux)
    T = sum(k for _,k in profile)
    assert min(a,b1,b2,B)>0 and T>=B
    caps=(3,1,1,1)
    ps=(2,3,5,7)
    v=[[content_at(root,p,r) for p,r in zip(ps,caps)] for root,_ in profile]
    assert v[:3]==[[0,0,2,2],[4,1,2,0],[3,1,0,2]]
    sturm(profile,B)
    d=hashlib.sha256()
    worst=-1000
    totalq=0
    square_primes=[]
    print('S70',a,b1,b2,B,'aux',aux)
    for n in range(1,9):
        N=B*n
        cut=max(N,2*(T-B)*n+3)
        L=math.lcm(*range(1,cut+1))
        C=70*L
        for i,(p,r) in enumerate(zip(ps,caps)):
            V=sum(vec[i]*k*n for vec,(_,k) in zip(v,profile))
            C*=p**max(0,(r+(70%p==0))*N-V)
        check=primes(cut)
        pred=[p for p in check if support(n,p,profile,B)<-3]
        square_primes.extend((n,p) for p in pred if p*p<=cut)
        C//=math.prod(pred)
        rows=[]
        for j in (0,1,2):
            row=primitive(N,profile,n,j)
            assert all((C*u).denominator==1 for u in row)
            rows.append([int(C*u) for u in row])
            digest(d,row)
            if n<=2 and withquad:
                errors=quad(n,j,row,profile,B)
                worst=max(worst,*errors)
                totalq+=len(errors)
        assert det(rows)
        print('n',n,'cut',cut,'eligible primes',len(check),'deleted',pred,'rank 3')
    print('audited prime-square cases',square_primes,'exact row hash',d.hexdigest(),'quadratures',totalq,'worst log10 relative error <=',worst if withquad else None)
    return d.hexdigest()

def audit_rounded():
    """Rounded equal positive shifts; input powers may depend on n."""
    dig=hashlib.sha256()
    worst=-1000
    for n in range(1,9):
        N=27*n
        shift=(N+19999999)//20000000
        profile=[(0,13*n+shift),(25,14*n+shift),(49,14*n+shift)]
        T=sum(k for _,k in profile)
        sturm(profile,N)
        cutoff=max(N,2*(T-N)+3)
        ps=(2,3,5,7)
        caps=(3,1,1,1)
        clear=70*math.lcm(*range(1,cutoff+1))
        for p,r in zip(ps,caps):
            V=sum(content_at(root,p,r)*k for root,k in profile)
            clear*=p**max(0,(r+(70%p==0))*N-V)
        pred=[p for p in primes(cutoff) if support(1,p,profile,N)<-3]
        clear//=math.prod(pred)
        rows=[]
        for j in (0,1,2):
            row=primitive(N,profile,1,j)
            assert all((q*clear).denominator==1 for q in row)
            rows.append([int(clear*q) for q in row])
            digest(dig,row)
            if n<=2:
                worst=max(worst,*quad(1,j,row,profile,N))
        assert det(rows)
        print('rounded',n,'A,B1,B2;N',*[k for _,k in profile],N,'cutoff',cutoff,'primes',pred,'rank 3')
    print('rounded 24 exact rows sha256',dig.hexdigest(),'12 quadratures <= 10^',worst)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile',nargs='*',type=int)
    parser.add_argument('--aux',nargs=2,type=int,action='append',default=[])
    parser.add_argument('--no-quad',action='store_true')
    parser.add_argument('--rounded',action='store_true')
    args=parser.parse_args()
    if args.rounded:
        audit_rounded()
        raise SystemExit
    audit(*(args.profile or (12,14,13,25)),aux=args.aux,withquad=not args.no_quad)
