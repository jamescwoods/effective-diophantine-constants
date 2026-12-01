"""Certificate for the reflected, perturbed (13,14,14;27) model.
Integer chamber masses, rational log enclosures and Sturm isolation.
Usage: python asearch_cert.py (with asearch_interval.py alongside).
"""
from fractions import Fraction as F
from math import ceil, floor
from asearch_pnt import run as check_prime_tail
import asearch_interval as ar
Q = 20_000_000
S = 10**15
MASS = 10**25
UNIT = (13,14,14)
J = 8192
N0 = 2**216

def ceildiv(a,b):
    return -((-a)//b)

def chambers(h, end, exact):
    """Safe intervals for x=s-27h (scaled by S), valid for every h<=j<end."""
    direct = int(exact)
    stop = h if exact else end
    den = 54*Q*S
    terms = [(2*(c*Q+27*direct),(54*27*h-(27*Q if i==0 else 0))*S)
             for i,c in enumerate(UNIT)]
    points = {i*S for i in range(28)}
    for A, off in terms:
        for v in range(ceildiv(off,den),(27*S*A+off)//den+1):
            q,r=divmod(den*v-off,A)
            if 0<=q<=27*S: points.add(q)
            if r and 0<q+1<27*S: points.add(q+1)
    pts = sorted(points)
    ab = []
    # Upper bound for the sum of fractional parts minus {s}.
    # Keep E <= -1/S; every actual (rounded) support test loses < 6/p.
    for left,right in zip(pts,pts[1:]):
        if right-left<=1: continue
        c=sum((A*left+off)//den for A,off in terms)-left//S
        cap=(c*den - 3*54*27*stop*S+27*Q*S-54*Q)//(2*(14*Q+3*27*direct))
        right=min(right,cap)
        if h==0: left=max(left,S)
        if left<right: ab.append((left,right))
    assert len(ab)<=100
    return ab

def mass(tol=256,limit=12):
    last=(limit*Q)//27
    h=0; total=groups=largest=endsum=0
    while h<last:
        direct=h<128
        end=h+1 if direct else min(last,h+max(1,min(h,Q//27)//tol))
        ab=chambers(h,end,direct)
        for l,r in ab:
            # Upper sum of reciprocal theta endpoints in the block, measured in units 1e-15.
            if h:
                endsum+=ceildiv(2*S*(end-h),27*h)
            else:
                endsum+=ceildiv(S*S,l)+ceildiv(S*S,r)
            for j in range(h,min(end,J)):
                total+=(r-l)*S*MASS//((27*j*S+l)*(27*j*S+r))
            if end>J:
                j=max(h,J)
                # Decreasing minorant (r-l)/(27t+r)^2 integrated from j to end.
                total+=(r-l)*S*MASS*(end-j)//((27*j*S+r)*(27*end*S+r))
        groups+=1; largest=max(largest,len(ab)); h=end
    return F(total,MASS),groups,last,largest,F(endsum,S)

def upper_log(x):
    return ar.log2_bounds(F(x))[1]
def lower_log(x):
    return ar.log2_bounds(F(x))[0]
def baseline_chambers():
    pts={F(i) for i in range(28)} | {F(27*i,14) for i in range(15)} | {F(27*(2*i+1),26) for i in range(13)}
    pts=sorted(pts)
    out=[]
    for l,r in zip(pts,pts[1:]):
        x=(l+r)/2; fz=(F(13,27)*x-F(1,2),F(14,27)*x,F(14,27)*x)
        E=sum(v-floor(v) for v in fz)-(x-floor(x))
        end=min(r,x-F(27,14)*E)
        if l<end:
            slack=-(E+(end-x)*F(14,27))
            assert slack==(27-end)/54 and slack>=F(1,54) and l-end+1>=F(1,2)
            out.append((l,end))
    assert [r for _,r in out]==list(range(2,27,2))
    return out

def calc():
    baseline_chambers()
    sp=F(1,Q)
    w=[F(c,27)+sp for c in UNIT]
    B=27*Q
    W=[int(B*v) for v in w]
    R=F('24.485727')
    fs=[((1,0),W[0]),((1,-25),W[1]),((1,-49),W[2])]
    ar.set_profile(fs,B,R)
    assert R**2<70*28 and ((35+R)**2)**5 < 2**61
    P=ar.stationary(W,B)
    st=ar.sturm(P)
    assert len(P)==4
    roots=[]
    for low,high in [(0,25),(25,49),(1225,5000)]:
        l,r=F(low),F(high)
        assert ar.variations(st,l)-ar.variations(st,r)==1
        sign=ar.signat(P,l)
        for _ in range(90):
            c=(l+r)/2
            if ar.signat(P,c)==sign:l=c
            else:r=c
        roots.append((l,r))
    U=max(ar.logprofile(l,r)[1] for l,r in roots[:2])
    t=(35+R)**2
    V=sum(v*upper_log(t-r) for v,r in zip(w,(0,25,49))) - lower_log(R*(70+R))
    credit,groups,last,maxch,esum=mass()
    eps=F('2.46e-12')
    assert 27*last<2**29 and N0//(27*last)>2**180 and 180*ar.LOGLN2>100
    assert F('2.45299e-12')+F('1.42620')/2**90<eps
    # 100 intervals per period including h=0; 1+ln(last)<22.
    assert last<2**24 and 1+24*ar.ULOG2 < 22
    thetaerr=eps*200*(1+F(22,27))
    # Charge boundary primes (unnecessary for [l,r) but cheap), all three
    # exceptional 2(A+j)+1, and lcm+additive endpoint overhead.
    pcharge=F((100*last+3)*220+20,N0)
    c=4-7*w[1] + ((1+eps)*(F(28,27)+6*sp)-credit+thetaerr+pcharge)/ar.LOGLN2
    h=-U-c;G=V+c
    mu=G/h
    K=ceil(62+G*(N0+54)+39*mu)
    check_prime_tail()
    assert G<9 and h>2 and mu<5
    assert 37003*ar.ULOG2<26000 and (2**437-29)*ar.LOGLN2>2**435
    assert 5*49**5 < 2**31 and K<2**220
    print("N0=2^216, Q=",Q,"groups",groups,"horizon",last,"maximum retained pieces per period",maxch)
    print("physical extrema boxes (floor,ceil t*1e9)",[(l*10**9//1,ceil(r*10**9)) for l,r in roots])
    print("prime mass lower (ideal, times 1e15):",credit*10**15//1,"theta error upper in 1e12",ceil(thetaerr*10**12))
    print("rates upper 1e12 U,V,c",*[ceil(v*10**12) for v in (U,V,c)])
    global_eps = F('1.934e-8')
    cg=4-7*w[1]+((1+global_eps)*(F(28,27)+6*sp)-credit+global_eps*esum+pcharge)/ar.LOGLN2
    mg=(V+cg)/(-U-cg)
    kg=ceil(62+(V+cg)*(N0+54)+39*mg)
    assert kg<2**220 and esum<F("19.124") and mg<F("4.052932674136")
    print("Cor15.1 global alone, K<2^220; full-log exponent upper (1e12)",ceil(mg*10**12),"sum reciprocal endpoints < (in millionths)",ceil(esum*10**6))
    print("exponent upper 1e12",ceil(mu*10**12),"K finite-range bit_length",K.bit_length(),"global bound K<2^(2^438)","headline 4.0529314 margin in 1e12",int((F('4.0529314')-mu)*10**12))
    assert mu<F('4.0529314')
    return mu,K
if __name__=='__main__': calc()
