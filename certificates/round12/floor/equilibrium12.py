"""Exact fixed-degree archimedean relaxations and a content counterexample. Standard library only."""
from fractions import Fraction as Q
from math import isqrt

class Iv:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(lo if hi is None else hi)
        assert self.lo <= self.hi
    def __add__(self, other):
        w = iv(other)
        return Iv(self.lo+w.lo, self.hi+w.hi)
    __radd__ = __add__
    def __neg__(self):
        return Iv(-self.hi,-self.lo)
    def __sub__(self, w):
        return self + -iv(w)
    def __rsub__(self, w):
        return iv(w) + -self
    def __mul__(self, other):
        w=iv(other)
        p=[a*b for a in (self.lo,self.hi) for b in (w.lo,w.hi)]
        return Iv(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,other):
        w=iv(other)
        assert w.lo*w.hi > 0
        return self*Iv(1/w.hi,1/w.lo)
    def __rtruediv__(self,w):
        return iv(w)/self
    def __pow__(self,n):
        assert self.lo>0 and n>=0
        return Iv(self.lo**n,self.hi**n)
    def sqrt(self):
        assert self.lo>=0
        d=1<<120
        lower=isqrt(self.lo.numerator*d*d//self.lo.denominator)
        upper=isqrt(self.hi.numerator*d*d//self.hi.denominator)+1
        return Iv(Q(lower,d),Q(upper,d))
    def log(self):
        return Iv(log_scalar(self.lo).lo,log_scalar(self.hi).hi)

def iv(v):
    return v if isinstance(v,Iv) else Iv(v)

def log_normalized(x):
    # log(x)=2 atanh((x-1)/(x+1)); restrict to 1 <= x <= 2.
    assert 1<=x<=2
    y=(x-1)/(x+1)
    f=y
    s=Q(0)
    for j in range(32):
        s+=f/(2*j+1)
        f*=y*y
    return Iv(2*s,2*(s+f/(65*(1-y*y))))

TWO=log_normalized(Q(2))
def log_scalar(x):
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    while x<Q(2)**k:
        k-=1
    return k*TWO+log_normalized(x/(Q(2)**k))

def verify(bnd,x,l,u):
    lo,hi=Q(l),Q(u)
    assert lo<x.lo<=x.hi<hi,bnd
    print(f"{bnd} in ({l}, {u})")

def mmul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def cdif(a,b,k=1):
    n=max(len(a),len(b))
    return [(a[i] if i<len(a) else 0) - k*(b[i] if i<len(b) else 0) for i in range(n)]

def val2(x):
    x=abs(x)
    return (x & -x).bit_length()-1

def main():
    D=35+Iv(1176).sqrt()
    l=49/D
    t=3*(D**2)-l**2
    z=((t+(t**2-4*2401).sqrt())/2).sqrt()
    R=(z+49/z)/2-35
    verify("minimizing Cauchy radius",R,"25.21212","25.21213")
    assert (R**2).hi<70*28
    B=z/2*(z**2-l**2)/(z**2-D**2)
    U=343/(2*D**2)
    no_fee=(1+B.log())/(-1-U.log())
    verify("monic real-root relaxation",no_fee,"2.35835954","2.35835956")
    V=Q(3,2)*(D**2/4).log()+2*(1-l**2/D**2).log()
    fee=iv(58800).log()-V
    assert fee.lo>0
    single_fee=(1+B.log()+fee)/(-1-U.log()-fee)
    verify("joint evaluation P(1225) relaxation",single_fee,"2.94445757","2.94445759")
    assert no_fee.lo>2 and single_fee.lo>2
    arith_floor=(1+(72*iv(3).sqrt()).log())/(-1+iv(50).log()/2-Q(3,4)*iv(Q('0.4213')).log())
    verify("four-prime arithmetic floor (Pritsker input)",arith_floor,"3.63142987","3.63142989")
    # Check the transformed cleared numerator symbolically for the initial three factors.
    # Their product is (t-49)(t-25)t, so at n=2 the degree is exactly three.
    # Exact equality checks at four interpolation nodes certify the degree-three identity.
    c,A=1225,58800
    coeff=[1]
    for a in (49,25,0):
        coeff=mmul(coeff,[c-a,1])
    def valuation(w,p):
        if not w:
            return 1000000
        result=0
        while w%p==0:
            w//=p
            result+=1
        return result
    C=1
    for p,loss in zip((2,3,5,7),(4,1,2,2)):
        v=min(valuation(a,p)+j*loss for j,a in enumerate(coeff))
        C*=p**max(0,2*loss-v)
    assert all((Q(C*a)*Q(A)**(j-2)).denominator==1 for j,a in enumerate(coeff))
    for w in [-2,0,1,3]:
        z=49+w
        t=c-Q(A,z)
        l=Q(C*z**3,A**2)*t*(t-25)*(t-49)
        rr=sum(Q(C*a)*Q(-1)**j*Q(A)**(j-2)*z**(3-j) for j,a in enumerate(coeff))
        assert l==rr
    # Evaluate F_n((8X-35)^2) coefficientwise, F_n=2*2^n*T_n((t-25)/4).
    prev,cur=[2],[1200,-560,64]
    vals=[]
    for n in range(1,21):
        shifted=cdif(cur,[1])
        a=min(val2(x) for x in cur if x)
        b=min(val2(x) for x in shifted if x)
        assert a>=n and b==0
        vals.append(a)
        prev,cur=cur,cdif(mmul([1200,-560,64],cur),prev,4)
    print("2-adic contents through degree 20:", vals, "against all zero")
if __name__=="__main__":
    main()
