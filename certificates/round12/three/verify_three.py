"""Verify the effective form for every positive coefficient height. Run from any directory."""
from decimal import Decimal,localcontext
from fractions import Fraction as F
from functools import reduce
from math import ceil,floor
from pathlib import Path
import sys,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent))
import interval_arithmetic as L
from profile_compact import FACTORS,DEN,STATIONARY,R_MILLIONTHS
if "--sharp" in sys.argv:
    from profile_sharp import FACTORS,DEN,STATIONARY,R_MILLIONTHS

def verify():
    L.set_profile(FACTORS,DEN,F(R_MILLIONTHS,10**6))
    c,b,coefloss=L.parameters()
    assert L.R*L.R<70*28
    Q=reduce(L.multiply,L.P,[1])
    qs=L.sturm(Q)
    assert len(qs[-1])==1 and Q[0]==L.at(Q,49)==0
    assert L.variations(qs,0)-L.variations(qs,49)==len(Q)-2
    # All factors have simple, distinct roots on the closed integration interval.
    # The root at zero does not enter the half-open Sturm count (0,49].
    poly=L.stationary(L.NUM,DEN)
    st=L.sturm(poly)
    assert L.variations(st,0)-L.variations(st,49)==len(STATIONARY)==len(Q)-2
    assert len(st[-1])==1 and all(y>x+4 for x,y in zip(STATIONARY,STATIONARY[1:]))
    upper=[]
    lower=[]
    unit=10**10
    for z in STATIONARY:
        l,u=F(z-2,unit),F(z+2,unit)
        assert L.variations(st,l)-L.variations(st,u)==1
        left=L.signat(poly,l)
        for _ in range(59):
            t=(l+u)/2
            if L.signat(poly,t)==left:l=t
            else:u=t
        hi=L.logprofile(l,u)[1]
        upper.append(hi)
        v,w=F(z*10**9-1,unit*10**9),F(z*10**9+1,unit*10**9)
        low=L.logprofile(v,w)[0]
        rnd=L.dot_log([F(2)]*len(L.P),[min(1,L.bounds(p,v,w)[0]) for p in L.P])[0]
        lowloss=max(0,ceil(-rnd))+ceil(14*1225/(w-v)).bit_length()
        lower.append((low,lowloss,z))
    maxima=[max(cell,key=lambda k:k[0]) for cell in (
            [v for v in lower if v[2]<25*unit],
            [v for v in lower if v[2]>25*unit])]
    U=max(upper); u=min(x[0] for x in maxima); lowloss=max(x[1] for x in maxima)
    Eup=ceil(L.dot_log([F(2)]*len(L.P),[max(1,L.bounds(p,F(0),F(49))[1]) for p in L.P])[1])
    offset=4*(len(Q)-1)
    print('degree, maxima, offset, upper/lower/coeff rounding bits',len(Q)-1,len(upper),offset,Eup,lowloss,ceil(coefloss))
    print('maxima centers and certified upper log2 in billionths',[(a,ceil(v*10**9)) for a,v in zip(STATIONARY,upper)])
    print('two lower lower-profile billionths',[(z,floor(v*10**9),f) for v,f,z in maxima])
    orig=L.powerlist
    with localcontext() as ctx:
        ctx.prec=1000 if len(FACTORS)>18 else 600
        for even in (() if "--quick" in sys.argv else (False,True)):
            if even:
                L.powerlist=lambda n:[v+v%2 for w in L.W for v in [ceil(n*w)]]
            for n in (1,3,5):
                ss=L.sturm(L.stationary(L.powerlist(n),n+1))
                assert L.variations(ss,0)-L.variations(ss,49)==len(STATIONARY)
                I,C=L.exact_triple(n)
                vals=[(I[0]*(Decimal(a)/d).ln()+ii)/C for (a,d),ii in zip(((4,3),(9,8)),I[1:])]
                assert vals[0]>0 and (vals[1]>0)==even
                err=max(abs(L.quad(n,180 if len(FACTORS)>18 else 120,Decimal(a),Decimal(d))/v-1) for (a,d),v in zip(((35,40),(40,42)),vals))
                assert err<Decimal('1e-100'),err
                print('orientation, n, exact normalized triple and denominator SHA-256; quad rel.err. < 1e-100',even,n,hashlib.sha256(repr((I,C)).encode()).hexdigest())
        L.powerlist=orig

    def row(d,A,hom=False):
        rate=(1+F(1,d))*L.LOG2E
        dc=A+offset*(1+F(1,d))
        C=7+dc*(L.LOG2E if dc>=0 else 1/L.ULOG2)
        h=-U-c-rate
        j=b+c+rate
        s=b-(maxima[0][0] if hom else u)
        F0=maxima[0][1] if hom else lowloss
        extra=1 if hom else 4
        mu=max(j/h,s/h-1)
        loss=ceil(max(1+C+coefloss+j*(C+Eup+extra)/h+j,
                      3+F0+coefloss+s*(C+Eup+extra)/h+s))
        return loss,mu,h,C
    inhom_results={}
    for d in (8000,20000,100000,1000000,3000000,10000000):
        A=F(827) if d==8000 else F('1.42620')**2/(4*(F(1,d)-F('.0000000193378')))
        loss,mu,_,_=row(d,A)
        print('inhomogeneous (psi slope excess reciprocal, loss, exponent billionths)',d,loss,ceil(mu*10**9))
        inhom_results[d]=(loss,mu)
    if len(FACTORS)>18:
        assert inhom_results[100000][0]<=386700 and inhom_results[100000][1]<F('4.110075')
        assert inhom_results[3000000][0]<=11950400 and inhom_results[3000000][1]<F('4.110038')
    else:
        assert inhom_results[8000][0]==12122 and inhom_results[8000][1]<F('4.110543')
    # For p and q integer, q>=1, apply the full form at (u,v)=(0,q).
    natural_J=2**24
    loss,natmu,_,_=row(8000,F(827))
    natstrong=natmu+F(loss,natural_J)
    # ln(3)-1 is positive and less than 1. The natural-log CF bridge verifies
    # the optimal-prefactor bound below this cutoff, independently of this integral.
    print('natural ln3 tail loss, mu, optimal-prefactor exponent billionths',
          loss,ceil(natmu*10**9),ceil(natstrong*10**9))
    if len(FACTORS)<=18:
        assert natstrong<F('4.111265')
    # The all-real-x tail row psi(t) <= (1+1/6700)t - 427, t>=16,000,000
    # and the best-approximation bridge through J=2^25 bits are banked Round 11 inputs.
    J=2**25;d=6700
    loss,mu,h,C=row(d,F(-427),True)
    assert J+C+Eup+1>16_000_000*h
    strong=mu+F(max(0,loss),J)
    print('homogeneous tail: loss, exponent billionths, exponent with optimal prefactor, billionths',loss,ceil(10**9*mu),ceil(10**9*strong))
    if len(FACTORS)<=18:
        assert strong<F('4.110715')
    for claim in (F('4.112'),F('4.111'),F('4.110'),F('4.109'),F('4.108'),F('4.107')):
        print('margin bits at exponent',float(claim),floor(J*(claim-strong)))
if __name__=='__main__':
    verify()
