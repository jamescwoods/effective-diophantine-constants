"""Small, independent tests of the prime-layer bound in dual_floor12.md."""
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd
from sympy import Poly, symbols, resultant

X=symbols("X")
def val(n,p):
    assert n
    n=abs(n)
    v=0
    while n%p==0:
        v+=1;n//=p
    return v

def disk(f,p,h):
    return min(val(int(c),p) for c in Poly(f.as_expr().subs(X,p**h*X-49),X).all_coeffs() if c)

def test():
    raw=[]
    for d in range(1,3):
        for a in (1,2):
            for rest in product(range(-2,3),repeat=d):
                if gcd(a,*rest)==1:raw.append(Poly.from_list((a,*rest),X))
    # Close p-adic roots, fractional slopes and nonprimitive remainders.
    raw += [Poly(X+49+2**j,X) for j in (1,2,3,4,5)]
    raw += [Poly((X+49)**2-p,X) for p in (2,3,5,7)]
    raw=list(dict.fromkeys(raw))
    rem=raw+[6*f for f in raw[:7]]+[Poly(24,X)]
    primes=[(2,4),(3,1),(5,2),(7,2)]
    cache={(f,p):[disk(f,p,i) for i in range(h+1)] for f in set(raw+rem) for p,h in primes}
    checks=0
    for f in raw:
        for g in rem:
            res=int(f.resultant(g))
            if not res:continue
            for p,h in primes:
                v=val(res,p)
                fv,gv=cache[f,p],cache[g,p]
                # Independently compute all local values by direct substitution into Poly,
                # rather than the Taylor/binomial calculation in the primary verifier.
                assert Q(fv[h]*gv[h],h)<=v
                dif=[fv[j]-fv[j-1] for j in range(1,h+1)]+[0]
                assert all(dif[i]>=dif[i+1] for i in range(h))
                assert sum((dif[i]-dif[i+1])*gv[1+i] for i in range(h))<=v
                checks+=1
    print(checks,"single-scale and refined local resultant tests passed")
if __name__=="__main__":
    test()
