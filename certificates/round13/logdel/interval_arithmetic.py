"""Rational enclosure primitives and partial-fraction audit. The formulas for the symmetric integrals are shared with Round 11."""
from fractions import Fraction as F
from functools import reduce
from math import comb,gcd,lcm
def log2_bounds(x):
    """Log enclosure by powers of two and a positive atanh series."""
    e=x.numerator.bit_length()-x.denominator.bit_length()
    z=x/F(2)**e
    if z<1: z*=2;e-=1
    def log_range(q):
        y=(q-1)/(q+1)
        t=y
        val=0
        for k in range(24):
            val+=2*t/(2*k+1)
            t*=y*y
        return val,val+2*t/(49*(1-y*y))
    def ration(z):
        j=z*2**70
        return F(j.__floor__(),2**70),F(j.__ceil__(),2**70)
    l,u=ration(z)
    a,b=log_range(l)[0],log_range(u)[1]
    c,d=log_range(F(2))
    return e+a/d,e+b/c

def multiply(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def at(p,x):
    s=0
    for c in reversed(p):s=s*x+c
    return s

def derivative(p):return [i*c for i,c in enumerate(p) if i]

def variation(seq):return sum(a!=b for a,b in zip(seq,seq[1:]))

def vp(n,p):
    if n==0:return 100000
    a=0
    while n%p==0:a+=1;n//=p
    return a

def as_x(poly):
    total=[0]*(2*len(poly)-1)
    term=[1]
    for c in poly:
        for j,v in enumerate(term):total[j]+=c*v
        term=multiply(term,[1225,-70,1])
    return total

def contents(v):
    return [max(0,need-sum(w*y for w,y in zip(v,c))) for c,need in zip(CONT,req)]

def dot_log(v,values):
    v=list(v);values=list(values)
    assert min(v)>=0 and min(values)>0
    # Round the individual logs on a rational mesh before adding them.
    up=lambda x:F((x*10**13).__ceil__(),10**13)
    return tuple(sum(w*(up(z[s]) if s else -up(-z[s])) for w,z in zip(v,[log2_bounds(F(z)) for z in values])) for s in (0,1))

def primitive(p):
    q=reduce(lcm,[F(x).denominator for x in p],1)
    b=[int(x*q) for x in p];g=reduce(gcd,b,0)
    return [v//g for v in b] if g else []

def add_scaled(p,q,v):
    if len(p)<len(q):p.extend([0]*(len(q)-len(p)))
    for i,c in enumerate(q):p[i]+=c*v

def stationary(weights,N):
    # numerator of sum e_i(1225-t)P_i'/P_i+N
    whole=reduce(multiply,P,[1]);a=[N*z for z in whole]
    for i,w in enumerate(weights):
        b=reduce(multiply,[p for j,p in enumerate(P)if j!=i],[1])
        add_scaled(a,multiply(multiply(b,derivative(P[i])),[1225,-1]),w)
    return primitive(a)

def logprofile(l,u):
    bb=[bounds(p,l,u) for p in P]
    return dot_log(W,[a for a,b in bb])[0]-log2_bounds(1225-l)[1],dot_log(W,[b for a,b in bb])[1]-log2_bounds(1225-u)[0]

def powerlist(n):
    # First two factors odd give opposite signs on the two integration intervals.
    return [v+(v%2!=int(i<2)) for i,w in enumerate(W) for v in [(w*n).__ceil__()]]

def parameters():
    assert sum(w*(len(p)-1)for p,w in zip(P,W))==F(3,2)
    q=F(1,3);v=sum(2*q**(2*i+1)/(2*i+1) for i in range(20))
    assert LOGLN2<v<v+2*q**41/(41*(1-q*q))<ULOG2
    assert LOG2E*LOGLN2>1
    cup=dot_log(contents(W),primes)[1]
    up=dot_log(W,[at(p,(35+R)**2) for p in P])[1]-log2_bounds(R*(70+R))[0]
    # Additional exponents each lie in [0,2), at all sample sizes.
    qup=dot_log([F(2)]*len(P),[max(1,at(p,(35+R)**2)) for p in P])[1]
    print('base rates log2 (clear, a1) and a1 rounding bits:',
        (cup*10**9).__ceil__(),(up*10**9).__ceil__(),qup.__ceil__())
    return cup,up,qup

def exact_triple(n):
    # Integrate via U=x-35 and H=1225-U². D_j = integral H^(-j)dU.
    ns=powerlist(n); coef=[1]
    for a,p in zip(ns,P):
        # P(1225-H).
        q=[(-1)**j*sum(comb(i,j)*1225**(i-j)*p[i] for i in range(j,len(p))) for j in range(len(p))]
        for _ in range(a):coef=multiply(coef,q)
    assert len(coef)-1<=F(3*n,2)+2*sum(len(p)-1 for p in P)
    C=70*lcm(*range(1,n+4*sum(len(p)-1 for p in P)+1))
    for p,cvar,need in zip(primes,CONT,req):
        C*=p**max(0,need*n-sum(a*y for a,y in zip(ns,cvar)))
    sums=[]
    for U in (0,5,7):
        L=F(1,70);r=F(0);total=coef[n]*L;rational=F(0)
        for j in range(2,n+2):
            h=F(2*j-3,2450*(j-1))
            r=h*r+F(U,2450*(j-1)*(1225-U*U)**(j-1))
            L*=h;total+=coef[n+1-j]*L;rational+=coef[n+1-j]*r
        for i in range(n+1,len(coef)):
            j=i-(n+1)
            rational+=coef[i]*sum(F(comb(j,h)*1225**(j-h)*(-1)**h*U**(2*h+1),2*h+1) for h in range(j+1))
        sums.append((total,rational))
    assert sums[0][0]==sums[1][0]==sums[2][0] and not sums[0][1]
    V=[C*x for x in [sums[0][0],sums[1][1],sums[2][1]-sums[1][1]]]
    assert all(x.denominator==1 for x in V)
    return [x.numerator for x in V],C

def quad(n,nodes,a,b):
    from decimal import Decimal as D
    from math import cos,pi
    ns=powerlist(n);ans=0;half=(b-a)/D(2);mid=(b+a)/D(2)
    for j in range(nodes//2):
        x=D(str(cos(pi*(j+.75)/(nodes+.5))))
        for step in range(10):
            Pn,old=D(1),D(0)
            for i in range(1,nodes+1):Pn,old=((2*i-1)*x*Pn-(i-1)*old)/i,Pn
            der=nodes*(old-x*Pn)/(1-x*x)
            x-=Pn/der
        assert abs(Pn)<D('1e-150')
        w=2/((1-x*x)*der*der)
        for y in (mid+half*x,mid-half*x):
            t=(y-35)**2; val=D(1)
            for z,p in zip(ns,P):val*=at(p,t)**z
            ans+=half*w*val/(1225-t)**(n+1)
    return ans

def ip(poly,l,u):
    # Exact rational interval Horner evaluation.
    lo=hi=poly[-1]
    for a in poly[-2::-1]:
        v=(lo*l,lo*u,hi*l,hi*u);lo=min(v)+a;hi=max(v)+a
    return (0 if lo<=0<=hi else min(abs(lo),abs(hi))),max(abs(lo),abs(hi))
bounds=ip
primes=(2,3,5,7)
scales=(3,1,1,1)
req=(4,1,2,2)
LOG2E=F("1.442695041")
LOGLN2=F(".69314718055")
ULOG2=F(".69314718057")

def sturm(p):
    """Primitive signed pseudo-remainders, with positive multipliers only."""
    chain=[primitive(p),primitive(derivative(p))]
    while chain[-1]:
        a=chain[-2][:]
        b=chain[-1]
        while len(a)>=len(b):
            shift=len(a)-len(b)
            mul=abs(b[-1])
            lc=a[-1]*(1 if b[-1]>0 else -1)
            a=[z*mul for z in a]
            for i,v in enumerate(b):
                a[i+shift]-=lc*v
            while a and not a[-1]:
                a.pop()
            if a:
                common=reduce(gcd,a,0)
                a=[v//common for v in a]
        if not a:
            break
        chain.append([-x for x in a])
    return chain

def signat(p,x):
    x=F(x)
    n,d=x.as_integer_ratio()
    v=0
    dpow=1
    for a in reversed(p):
        v=v*n+a*dpow
        dpow*=d
    return (v>0)-(v<0)

def variations(chain,x):
    return variation([s for p in chain if (s:=signat(p,x))])

def set_profile(factors,den,R0):
    global P,W,DEN,NUM,R,CONT
    P=[list(reversed(poly)) for poly,w in factors]
    NUM=[w for poly,w in factors]
    DEN=den
    W=[F(w,den) for w in NUM]
    R=R0
    CONT=[[min(vp(c,pr)+scale*i for i,c in enumerate(as_x(poly))) for poly in P] for pr,scale in zip(primes,scales)]
