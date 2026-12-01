"""Rounded 14-factor four-moment profile with a forced simultaneous deletion chamber."""
from effective_b import *
COEFF=[[-36,1],[-40,1],[-45,1],[-48,1],[-75,2],[1740,-84,1],[-140,3],[8880,-424,5],[7020,-337,4],[19440,-930,11],[59940,-2871,34],[19200,-925,11],[49680,-2373,28],[124416,-5976,71]]
NUM=[43146692917,57974891460,37791104900,33756558715,1882178176,2227441182,4737365,2276047,90945791,23407999,466492,1164241,222206,34485]
N=10**11
WW=[Q(a,N)*(1+Q(1,4*N)) for a in NUM]
D=sum(a*(len(c)-1) for a,c in zip(WW,COEFF))
R=Q('52.266')
from decimal import Decimal, localcontext
def audit():
    vs=[min(vp(c,5)+i for i,c in enumerate(f)) for f in COEFF]
    assert all(v<=len(f)-1 for v,f in zip(vs,COEFF))
    assert sum(a*v for a,v in zip(NUM,vs))-N==100
    eps=Q(100,N);J=int(1/eps)
    bound=eps*(1+log(J)[1])+(1+eps)/(J+1)
    assert bound<Q('2.4e-8')
    print('Round 12 fourteen-factor v5 saturation error and universal support mass upper:',eps,ceil(bound*10**13),'/1e13')
if __name__=='__main__':audit()
