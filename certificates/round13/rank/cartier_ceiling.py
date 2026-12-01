"""Test actual common prime removals in the top lcm band by exact modular arithmetic."""
from finite_rank import primitive, primes
from functools import lru_cache


def convolution(f,g,p):
    # Kronecker substitution with an exact carry-free digit bound.
    radix_bits=(min(len(f),len(g))*(p-1)**2).bit_length()
    def pack(coefficients):
        value=0
        for term in reversed(coefficients): value=(value<<radix_bits)+(term%p)
        return value
    mult=pack(f)*pack(g);mask=(1<<radix_bits)-1
    out=[]
    for _ in range(len(f)+len(g)-1):
        out.append((mult&mask)%p)
        mult>>=radix_bits
    assert mult==0
    return out


def coeffs(f,a,p):
    g=[1]
    while a:
        if a%2:g=convolution(g,f,p)
        a//=2
        if a:f=convolution(f,f,p)
    return g


@lru_cache(maxsize=1024)
def small_part(a,b,c):
    return primitive(a,b,c,0)[0]


def endpoint_cartier(a,b,c,j,p):
    """Return residue of p times the real rational endpoint primitive, at p^2>D."""
    a1,ar=divmod(a,p)
    b1,br=divmod(b,p)
    c1,cr=divmod(c,p)
    residual=convolution(coeffs([25,6,1],br,p),coeffs([25,-1],p-1-cr,p),p)
    result=0
    for shift in range(4):
        index=(p-1)//2+p*shift-ar-j
        if 0<=index<len(residual):
            value=small_part(a1+shift,b1,c1)
            result+=residual[index]*value.numerator*pow(value.denominator,-1,p)
    return (1 if p%4==1 else -1)*result%p


def test():
    bands=0
    exact=0
    zeroes=0
    for row in (0,1):
        for n in range(1,121):
            a,b,c=(1857*n//5570,3714*n//5570,n) if row==0 else (n,2*n,(5570*n+1856)//1857)
            D=max(c,2*(a+2*b-c)+4)
            rational=[primitive(a,b,c,j)[0] for j in range(3)] if n<=12 else []
            for p in primes(D):
                if p<=c or p in (2,3,5): continue
                assert D<=2*p and 2*a<=p-1 and b<=c
                R=(3*p-1)//2
                h=convolution(coeffs([25,6,1],b,p),coeffs([25,-1],p-1-c,p),p)
                nz=[int(h[R-j-a])!=0 if 0<=R-j-a<len(h) else False for j in range(3)]
                assert any(nz)
                bands+=1
                zeroes+=nz.count(False)
                if rational:
                    assert nz==[v.denominator%p==0 for v in rational]
                    exact+=1
    print("Top-band actual nonremovability:",bands,"schedule/prime pairs;",zeroes,"single moments vanish")
    print("Direct rational endpoint denominators confirm all three columns in",exact,"small schedule/prime pairs")

    for n,p in [(14,7),(22,11),(23,11)]:
        a,b,c=1857*n//5570,3714*n//5570,n
        D=max(c,2*(a+2*b-c)+4)
        assert p<=c and p*p>D
        for j in range(3):
            start=a%p+j
            stop=start+2*(b%p)+p-1-c%p
            assert any((2*i+1)%p==0 for i in range(start,stop+1))
            u,v=primitive(a,b,c,j)[:2]
            assert u.denominator%p and v.denominator%p
    print("Below that band all three moments permit additional deletions beyond the support test at (n,p)=(14,7),(22,11),(23,11).")
    checked=0
    for a,b,c in [(n//3,2*n//3,n) for n in range(1,43)]+[(n,2*n,3*n) for n in range(1,25)]:
        D=max(c,2*(a+2*b-c)+4)
        for j in range(3):
            value=primitive(a,b,c,j)[0]
            for p in primes(D):
                if p<=5 or p*p<=D:continue
                reduced=p*value
                observed=reduced.numerator*pow(reduced.denominator,-1,p)%p
                assert observed==endpoint_cartier(a,b,c,j,p)
                checked+=1
    print("Exact endpoint Cartier formula agrees with direct Fraction primitive including Frobenius sign:",checked,"moment-prime comparisons.")


if __name__=="__main__": test()
